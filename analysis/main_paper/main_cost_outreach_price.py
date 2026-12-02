#!/usr/bin/env python3
"""
main_cost_outreach_price.py - sensitivity analysis on the outreach cost per person (revision runs only:
MAIN_RUNSET=rev2026).

Outreach costs $50 per not-EIC and $15 per EIC person (py_cost.COST "dp_outreach_new" / "dp_outreach_est"). It is
charged for every person screened by an outreach screening program (part of the outreach screening program
component, sy_program_cost) and, in strategies that expand DoxyPEP (mc.DP_EXPANSION), for every DoxyPEP initiation visit
above the status quo (dp_outreach_cost). The status quo has neither, so multiplying both per-person values by a factor m changes only the cost of the intervention, and
the result is exact without new model runs:
    change in cost at factor m = change in cost at the base values + (m - 1) x outreach cost of the intervention,
iteration by iteration (program outreach from each iteration's program screens; DoxyPEP outreach, as in the base
case, from the iteration-mean tallies, py_cost.rev2026_dp_outreach).
Factors: 0.5, 2, 5 and 10 (manuscript Methods, 2026-11-20) and 1, the base case.
The two equal-budget programs (Screening, EIC / not-EIC with the budget of 4k Screening) are left out: their sizes were
set so that their program budget equals that of 4k Screening at the base-case outreach costs, so at another factor they
would no longer be budget-matched (their base-case results are in main_ce_plane_rev2026.csv).

Writes paper_main/data/main_cost_outreach_price_rev2026.csv: one row per transmission intensity, intervention and
factor: the per-person outreach costs, the program and DoxyPEP outreach costs and their share of the change in cost,
the change in cost and the cost per early syphilis case averted (95% UIs), the rank of that cost among the
interventions at that intensity and factor (all the interventions run at that intensity: 55 at the base case, 21 at
the others, since batch 10 on 2026-11-24), its rank among the 19 interventions of Table 3 of the main text (rank_cost_per_case_averted_main; blank for
the others), and the change in cost as a percent of the status quo cost.

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_outreach_price.py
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

FACTORS = (0.5, 1.0, 2.0, 5.0, 10.0)
EQUAL_BUDGET = {64, 65}           # program sizes set from the base-case outreach costs (Table S6): not rescaled
MAIN = {s.num for s in mc.INTERVENTIONS if s.main}
PROGRAM_COLS = ["new_prog_screen_new", "new_prog_screen_est"]   # program screens of not-EIC / EIC individuals


def program_outreach(suffix: str, num: int) -> np.ndarray:
    """(n_iterations, len(mc.YEARS)) outreach cost of the outreach screening program at the base per-person values."""
    t = mc.read_tallies(mc.run_name(num, suffix), PROGRAM_COLS)
    per_month = (t["new_prog_screen_new"] * pc.COST["dp_outreach_new"]
                 + t["new_prog_screen_est"] * pc.COST["dp_outreach_est"])
    return mc.yearly(per_month, t["year"], mc.YEARS)


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_cost_outreach_price.py is for the revision runs: set MAIN_RUNSET=rev2026")
    idx = pb.boot_indices(len(mc.ITERATIONS))
    tot = lambda a: a.sum(axis=1, keepdims=True)
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        have = mc.available([0] + [s.num for s in mc.INTERVENTIONS], suffix)
        if 0 not in have or len(have) < 2:
            continue
        costs = mcost.scenario_costs(suffix, [n for n in have if n != 0])
        sq = costs[0]
        sq_prog = program_outreach(suffix, 0)
        # the status quo screens no one through a program; its DoxyPEP outreach is zero by construction (it is not in
        # mc.DP_EXPANSION and would be measured against itself), so only the program half of this check can fail
        if np.abs(sq_prog).max() > 0 or np.abs(sq.comps["dp_outreach_cost"]).max() > 0:
            raise SystemExit(f"status quo at {intensity} has outreach costs; the linear rule does not apply")
        block: List[dict] = []
        for num, c in costs.items():
            if num == 0 or num in EQUAL_BUDGET:
                continue
            prog = program_outreach(suffix, num)
            dp = c.comps["dp_outreach_cost"]
            outreach = prog + dp                                   # outreach cost of the intervention, base values
            dC = c.total - sq.total
            S = sq.cases - c.cases
            for m in FACTORS:
                dC_m = dC + (m - 1.0) * outreach
                inc, cpc = mcost._stat(tot(dC_m), idx), mcost._ratio(tot(dC_m), tot(S), idx)
                pct = mcost._ratio(tot(dC_m), tot(sq.total), idx, 100.0)
                block.append({**mcost._meta(intensity, num), "factor": m,
                              "outreach_per_person_not_eic": m * pc.COST["dp_outreach_new"],
                              "outreach_per_person_eic": m * pc.COST["dp_outreach_est"],
                              "program_outreach_cost": m * tot(prog).mean(),
                              "dp_outreach_cost": m * tot(dp).mean(),
                              "outreach_cost": m * tot(outreach).mean(),
                              "pct_outreach_of_incremental_cost": 100.0 * m * tot(outreach).mean() / tot(dC_m).mean(),
                              "incremental_cost": inc[0][0], "incremental_cost_lower_95ui": inc[1][0],
                              "incremental_cost_upper_95ui": inc[2][0],
                              "cost_per_case_averted": cpc[0][0], "cost_per_case_averted_lower_95ui": cpc[1][0],
                              "cost_per_case_averted_upper_95ui": cpc[2][0],
                              "status_quo_cost": tot(sq.total).mean(),
                              "pct_cost_difference": pct[0][0], "pct_cost_difference_lower_95ui": pct[1][0],
                              "pct_cost_difference_upper_95ui": pct[2][0]})
        df = pd.DataFrame(block)
        df["rank_cost_per_case_averted"] = df.groupby("factor").cost_per_case_averted.rank(method="min").astype(int)
        main = df[df.num.isin(MAIN)]
        df["rank_cost_per_case_averted_main"] = main.groupby("factor").cost_per_case_averted.rank(method="min").astype("Int64")
        rows += df.to_dict("records")
    out = pd.DataFrame(rows)
    mc.write_csv(out, "main_cost_outreach_price")
    base = out[out.intensity == mc.BASE_INTENSITY]
    for m in FACTORS:
        b = base[(base.factor == m) & base.num.isin(MAIN)].sort_values("rank_cost_per_case_averted_main")
        print(f"  x{m:g}: " + "; ".join(f"{r.label} ${r.cost_per_case_averted:,.0f}" for r in b.head(4).itertuples()))


if __name__ == "__main__":
    main()
