#!/usr/bin/env python3
"""
main_cost_prep_price.py - sensitivity analysis on the PrEP price (revision runs only: MAIN_RUNSET=rev2026).

The PrEP component is the number of PrEP users (December stock, summed over 2027-2035) x one price per person-year,
so results at another price are exact without new model runs:
    change in cost at price p = change in cost at the base price + (p - base price) x PrEP person-years added.
Prices (analysis/py_cost.py; drug only, Medi-Cal rates, 360 tablets a year):
    base      REV2026_PREP          53.4% generic emtricitabine/tenofovir disoproxil fumarate ($0.49 a tablet in 2026, $0.46 in 2024 dollars) and
                                    46.6% brand emtricitabine/tenofovir alafenamide ($71.28 a tablet), the US
                                    product mix of 2023 (Citina, 2026-11-15)
    brand     REV2026_PREP_BRAND    every user on the brand tablet ($25,660.80; the submitted value)
    generic   REV2026_PREP_GENERIC  every user on the generic tablet ($166.29 in 2024 dollars)

Writes paper_main/data/main_cost_prep_price_rev2026.csv: one row per transmission intensity, intervention and price:
the price, the PrEP / HIV treatment price ratio, the status quo cost and the PrEP share of it, the change in cost
and the cost per early syphilis infection averted (95% UIs), and the change in cost as a percent of the status quo
cost (the Table 4 "Overall" value).

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_prep_price.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import List

import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import main_cost as mcost  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

PRICES = {"base": pc.REV2026_PREP, "brand": pc.REV2026_PREP_BRAND, "generic": pc.REV2026_PREP_GENERIC}
PRICE_LABEL = {
    "base": "Generic and brand tablets at the US product mix of 2023 (base case)",
    "brand": "Brand emtricitabine/tenofovir alafenamide for every user",
    "generic": "Generic emtricitabine/tenofovir disoproxil fumarate for every user",
}


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_cost_prep_price.py is for the revision runs: set MAIN_RUNSET=rev2026")
    idx = pb.boot_indices(len(mc.ITERATIONS))
    tot = lambda a: a.sum(axis=1, keepdims=True)
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        have = mc.available([0] + [s.num for s in mc.INTERVENTIONS], suffix)
        if 0 not in have or len(have) < 2:
            continue
        costs = mcost.scenario_costs(suffix, [n for n in have if n != 0])
        sq = costs[0]
        sq_py = sq.comps["prep_cost"] / pc.REV2026_PREP              # status quo PrEP person-years
        for num, c in costs.items():
            if num == 0:
                continue
            py_added = (c.comps["prep_cost"] - sq.comps["prep_cost"]) / pc.REV2026_PREP
            dC = c.total - sq.total
            S = sq.cases - c.cases
            for key, price in PRICES.items():
                shift = price - pc.REV2026_PREP
                dC_p, sq_p = dC + shift * py_added, sq.total + shift * sq_py
                inc, cpc = mcost._stat(tot(dC_p), idx), mcost._ratio(tot(dC_p), tot(S), idx)
                pct = mcost._ratio(tot(dC_p), tot(sq_p), idx, 100.0)
                rows.append({**mcost._meta(intensity, num), "price_case": key, "price_label": PRICE_LABEL[key],
                             "prep_price": price, "prep_to_hiv_treatment_price_ratio": price / pc.REV2026_ART,
                             "status_quo_cost": tot(sq_p).mean(),
                             "pct_prep_of_status_quo_cost": 100.0 * price * tot(sq_py).mean() / tot(sq_p).mean(),
                             "prep_person_years_added": tot(py_added).mean(),
                             "incremental_cost": inc[0][0], "incremental_cost_lower_95ui": inc[1][0],
                             "incremental_cost_upper_95ui": inc[2][0],
                             "cost_per_case_averted": cpc[0][0], "cost_per_case_averted_lower_95ui": cpc[1][0],
                             "cost_per_case_averted_upper_95ui": cpc[2][0],
                             "pct_cost_difference": pct[0][0], "pct_cost_difference_lower_95ui": pct[1][0],
                             "pct_cost_difference_upper_95ui": pct[2][0]})
    out = pd.DataFrame(rows)
    mc.write_csv(out, "main_cost_prep_price")
    base = out[out.intensity == mc.BASE_INTENSITY]
    for key in PRICES:
        b = base[base.price_case == key]
        print(f"  {key} (${PRICES[key]:,.2f}): status quo ${b.status_quo_cost.iloc[0] / 1e6:,.0f}M; "
              + "; ".join(f"{r.label} {r.pct_cost_difference:.2f}%" for r in b.head(3).itertuples()))


if __name__ == "__main__":
    main()
