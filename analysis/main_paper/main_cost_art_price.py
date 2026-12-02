#!/usr/bin/env python3
"""
main_cost_art_price.py - sensitivity analysis on the HIV treatment price (revision runs only: MAIN_RUNSET=rev2026).

The HIV treatment component is the number of individuals on HIV treatment (December stock, summed over 2027-2035)
x one price per person-year, so the change in cost at another price is exact without new model runs:
    change in cost at price p = change in cost at the base price + (p - base price) x treated person-years added.
Prices (analysis/py_cost.py):
    unconverted      $12,988.40  the drug cost in 2019 dollars, as in the submitted paper
    base             REV2026_ART the same drug cost in 2024 dollars (Citina, 2026-11-12), one viral load test, two visits
    list_low         dolutegravir + generic tenofovir disoproxil fumarate / emtricitabine, list price May 2026 in 2024 dollars
    list_high        bictegravir / emtricitabine / tenofovir alafenamide, list price May 2026 in 2024 dollars
List prices are wholesale acquisition costs before rebates (DHHS adult antiretroviral guidelines, cost
considerations, Tables 22a and 22c), 2026 prices converted to 2024 dollars (py_cost.CPI_2026_TO_2024).

Writes paper_main/data/main_cost_art_price_rev2026.csv: one row per transmission intensity, intervention and price:
the price, the change in cost and the cost per early syphilis infection averted (95% UIs), the rank of that cost
among the interventions at that intensity and price, the HIV treatment share of the change in cost, the status quo
cost and the change in cost as a percent of it (the Table 4 "Overall" value), and the PrEP price / HIV treatment
price ratio.

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_art_price.py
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

PRICES = {
    "unconverted": pc.COST["hiv_treatment_reach_vls"],
    "base": pc.REV2026_ART,
    "list_low": pc.REV2026_ART_LIST_LOW,
    "list_high": pc.REV2026_ART_LIST_HIGH,
}
PRICE_LABEL = {
    "unconverted": "Drug cost in 2019 dollars (as submitted)",
    "base": "Drug cost in 2024 dollars (base case)",
    "list_low": "Dolutegravir + generic TDF/FTC, list price May 2026 (2024 $)",
    "list_high": "Bictegravir/FTC/TAF, list price May 2026 (2024 $)",
}


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_cost_art_price.py is for the revision runs: set MAIN_RUNSET=rev2026")
    idx = pb.boot_indices(len(mc.ITERATIONS))
    tot = lambda a: a.sum(axis=1, keepdims=True)
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        have = mc.available([0] + [s.num for s in mc.INTERVENTIONS], suffix)
        if 0 not in have or len(have) < 2:
            continue
        costs = mcost.scenario_costs(suffix, [n for n in have if n != 0])
        sq = costs[0]
        sq_py = sq.comps["hiv_trt_cost"] / pc.REV2026_ART            # status quo treated person-years
        block: List[dict] = []
        for num, c in costs.items():
            if num == 0:
                continue
            py_added = (c.comps["hiv_trt_cost"] - sq.comps["hiv_trt_cost"]) / pc.REV2026_ART
            dC = c.total - sq.total
            S = sq.cases - c.cases
            for key, price in PRICES.items():
                shift = price - pc.REV2026_ART
                dC_p = dC + shift * py_added
                sq_p = sq.total + shift * sq_py
                inc, cpc = mcost._stat(tot(dC_p), idx), mcost._ratio(tot(dC_p), tot(S), idx)
                pct = mcost._ratio(tot(dC_p), tot(sq_p), idx, 100.0)
                block.append({**mcost._meta(intensity, num), "price_case": key, "price_label": PRICE_LABEL[key],
                              "hiv_treatment_price": price, "prep_to_hiv_treatment_price_ratio": pc.REV2026_PREP / price,
                              "hiv_treatment_person_years_added": tot(py_added).mean(),
                              "incremental_cost": inc[0][0], "incremental_cost_lower_95ui": inc[1][0],
                              "incremental_cost_upper_95ui": inc[2][0],
                              "cost_per_case_averted": cpc[0][0], "cost_per_case_averted_lower_95ui": cpc[1][0],
                              "cost_per_case_averted_upper_95ui": cpc[2][0],
                              "pct_hiv_treatment_of_incremental_cost": 100.0 * (price * tot(py_added).mean()) / tot(dC_p).mean(),
                              "status_quo_cost": tot(sq_p).mean(),
                              "pct_cost_difference": pct[0][0], "pct_cost_difference_lower_95ui": pct[1][0],
                              "pct_cost_difference_upper_95ui": pct[2][0]})
        df = pd.DataFrame(block)
        df["rank_cost_per_case_averted"] = df.groupby("price_case").cost_per_case_averted.rank(method="min").astype(int)
        rows += df.to_dict("records")
    out = pd.DataFrame(rows)
    mc.write_csv(out, "main_cost_art_price")
    base = out[(out.intensity == mc.BASE_INTENSITY)]
    for key in PRICES:
        b = base[base.price_case == key].sort_values("rank_cost_per_case_averted")
        print(f"  {key} (${PRICES[key]:,.2f}): " + "; ".join(f"{r.label} ${r.cost_per_case_averted:,.0f}" for r in b.head(4).itertuples()))


if __name__ == "__main__":
    main()
