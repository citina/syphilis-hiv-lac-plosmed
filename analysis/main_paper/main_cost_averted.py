#!/usr/bin/env python3
"""
main_cost_averted.py - net cost when the lifetime medical cost of each averted infection counts as a saving
(revision runs only: MAIN_RUNSET=rev2026).

Net cost = change in cost vs the status quo (main_cost.py, Rev2026 rule)
           - early syphilis infections averted x lifetime medical cost per syphilis infection
           - new HIV infections averted x lifetime medical cost per HIV infection.
The lifetime syphilis cost is almost entirely the cost of treating the infection, which the model also charges
(syphilis treatment and symptom-driven visits, at lower unit costs). To count each averted case once, the model's
own change in those two components is taken out before the lifetime cost is credited. The model's HIV costs
(2027-2035) stay: they hold the added treatment of men diagnosed earlier; the treatment that an averted HIV
infection would have had inside 2027-2035 is counted twice, a small part of its lifetime cost.
Savings are credited in the year the infection is averted. Per-infection costs: analysis/py_cost.py
(LIFETIME_COST_2024: undiscounted, 2024 US dollars; a 3%-discounted HIV value for comparison).

Writes paper_main/data/main_cost_averted_rev2026.csv: one row per intervention and period (each year 2027-2035 and
"2027-2035"), full (100%) costs: incremental_cost (model), model_syphilis_care (the part taken out),
averted_syphilis_cost, averted_hiv_cost, net_cost and net_cost_syphilis_only (HIV averted not credited), each net
with its UI; pct_* = net cost / the status quo's cost in the model that year (the Table 4 denominator);
net_cost_hiv_discounted uses the 3%-discounted HIV value.

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_averted.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import main_cost as mcost  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

MODEL_SYPHILIS_CARE = ["trt_early_cost", "trt_late_cost", "sy_symptom_visit_cost"]
SY, HIV, HIV_D = (pc.LIFETIME_COST_2024[k] for k in ("syphilis", "hiv", "hiv_discounted"))


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_cost_averted.py is for the revision runs: set MAIN_RUNSET=rev2026")
    idx = pb.boot_indices(len(mc.ITERATIONS))
    periods = [str(y) for y in mc.YEARS] + [mcost.OVERALL]
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        have = mc.available([0] + [s.num for s in mc.INTERVENTIONS], suffix)
        if 0 not in have or len(have) < 2:
            continue
        costs = mcost.scenario_costs(suffix, [n for n in have if n != 0])
        sq = costs[0]
        sq_total = mcost._with_overall(sq.total)
        for num, c in costs.items():
            if num == 0:
                continue
            incr = mcost._with_overall(c.total - sq.total)
            care = mcost._with_overall(sum(c.comps[k] - sq.comps[k] for k in MODEL_SYPHILIS_CARE))
            sy_av = mcost._with_overall(sq.cases - c.cases)
            hiv_av = mcost._with_overall(sq.hiv_cases - c.hiv_cases)
            series = {
                "incremental_cost": incr,
                "model_syphilis_care": care,
                "syphilis_cases_averted": sy_av,
                "hiv_cases_averted": hiv_av,
                "averted_syphilis_cost": sy_av * SY,
                "averted_hiv_cost": hiv_av * HIV,
                "net_cost": incr - care - sy_av * SY - hiv_av * HIV,
                "net_cost_syphilis_only": incr - care - sy_av * SY,
                "net_cost_hiv_discounted": incr - care - sy_av * SY - hiv_av * HIV_D,
            }
            stats = {k: mcost._stat(v, idx) for k, v in series.items()}
            pct = {k: mcost._ratio(series[k], sq_total, idx, 100.0)
                   for k in ("incremental_cost", "net_cost", "net_cost_syphilis_only", "net_cost_hiv_discounted")}
            for j, period in enumerate(periods):
                row = {**mcost._meta(intensity, num), "year": period}
                for k, (m, lo, hi) in stats.items():
                    row[k] = m[j]
                    if k.startswith("net_cost"):
                        row[f"{k}_lower_95ui"], row[f"{k}_upper_95ui"] = lo[j], hi[j]
                for k, (m, lo, hi) in pct.items():
                    row[f"pct_{k}"] = m[j]
                    row[f"pct_{k}_lower_95ui"], row[f"pct_{k}_upper_95ui"] = lo[j], hi[j]
                rows.append(row)
    mc.write_csv(pd.DataFrame(rows), "main_cost_averted")
    print(f"  per infection, 2024 dollars: syphilis ${SY:,.0f}; HIV ${HIV:,.0f} undiscounted, ${HIV_D:,.0f} discounted at 3%")


if __name__ == "__main__":
    main()
