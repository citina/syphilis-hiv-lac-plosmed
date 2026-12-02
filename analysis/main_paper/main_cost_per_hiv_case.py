#!/usr/bin/env python3
"""
main_cost_per_hiv_case.py - cost per early syphilis case and per HIV case averted, 2027-2035, with 95% UIs
(revision runs only: MAIN_RUNSET=rev2026). Fig 3C of the revision (manuscript_figures.ipynb) and the review figures
in paper_main/revision_notes/review_figures_2026-11-21/ (Figs S13a.3 C and S13b-S13d C) read it.

Moved here on 2026-11-22 from revision_notes/review_figures_2026-11-21/make_cost_per_hiv_case.py, when Citina made
review Fig 3b panel C of Fig 3; same rows and values, except the rule below (also 2026-11-22).

Rows:
  base intensity (0.097)       every strategy run (51): the 19 main strategies; 4k Screening, EIC / not-EIC (S66 / S67); Screening, EIC /
                               not-EIC with the program spending of 4k Screening (S64 / S65)
  0.088, 0.095 and 0.100       the 19 main strategies and 4k Screening, EIC / not-EIC (S66 / S67). Until batch 9
                               (2026-11-22) 8k Screening, EIC / not-EIC were run at the base case only and 4k
                               Screening, EIC / not-EIC stood in for them here; the figures now show 8k.

Same rule as main_cost.py's cost per early syphilis case averted: ratio of means (incremental cost / cases averted),
UI from the same ratio in each of the 2000 shared bootstrap resamples (py_bootstrap, seed 666), paired with the status
quo. The cost is the full incremental cost (all costs, as in Fig 3); none of it is assigned to syphilis or HIV, so the
two ratios divide the same cost by different outcomes. As in main_doxypep_sensitivity.py, a ratio is left empty (with its
UI) where the 95% UI of its denominator (early syphilis cases or HIV infections averted) includes zero: the ratio then
has no interval (its bootstrap values fall in two branches, one for each sign of the denominator). That leaves out the
cost per HIV infection averted of 8k and 4k Screening, EIC and 12x DoxyPEP, EIC at 0.088 (C of Fig 3 at 0.088,
review Fig S13b, marks 8k Screening, EIC and 12x DoxyPEP, EIC n.e.), and that of 2x DP at the base case.
iterations_hiv_averted_le0 counts iterations with no HIV infection averted.

Also recomputes the early syphilis ratio and the means, and checks them against main_ce_plane_rev2026.csv.

Writes paper_main/data/main_cost_per_hiv_case_rev2026.csv.

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_cost_per_hiv_case.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ.setdefault("MAIN_RUNSET", "rev2026")
_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import main_config as mc  # noqa: E402
import main_cost as mcost  # noqa: E402
import py_bootstrap as pb  # noqa: E402

assert mc.RUNSET == "rev2026", "revision runs only (MAIN_RUNSET=rev2026)"
MAIN19 = [50, 51, 52, 14, 32, 35, 55, 56, 57, 58, 59, 60, 61, 62, 63, 70, 71, 48, 49]   # as manuscript_figures.ipynb
NUMS = MAIN19 + [66, 67, 64, 65]   # + 4k Screening, EIC / not-EIC; 4k-budget Screening, EIC / not-EIC (4k's spending)
# + the additional intervention levels of appendix Table S6 (base case only), so appendix Table S9 can list every
# strategy run (Citina, 2026-11-22): 1k / 2k / 16k Screening; 2x-20x DP; the targeted strategies at other levels
NUMS += [68, 69, 53, 2, 6, 15, 3, 33, 34, 16, 72, 73, 74, 75, 76, 77, 78, 79, 82, 83, 84, 85, 86, 87, 88, 89, 80, 81]
NUMS += [90, 91, 92, 93, 94, 95]   # 4k / 8k / 12k Screening + 12x DP, EIC / not-EIC (batch 10, 2026-11-24)
SA_NUMS = MAIN19 + [66, 67]      # the sensitivity intensities: 8k targeted run there since batch 9 (2026-11-22)
CASES = {mc.BASE_INTENSITY: NUMS, 0.088: SA_NUMS, 0.095: SA_NUMS, 0.100: SA_NUMS}


def one_intensity(intensity: float, nums, idx) -> pd.DataFrame:
    costs = mcost.scenario_costs(mc.INTENSITIES[intensity], nums)
    sq = costs[0]
    rows = []
    for num in nums:
        c = costs[num]
        incr = (c.total - sq.total).sum(axis=1)
        sy = sq.cases.sum(axis=1) - c.cases.sum(axis=1)
        hiv = sq.hiv_cases.sum(axis=1) - c.hiv_cases.sum(axis=1)
        none = (np.nan, np.nan, np.nan)
        r_hiv = mcost._ratio(incr, hiv, idx) if mcost._stat(hiv, idx)[1] > 0 else none   # no ratio where the UI of
        r_sy = mcost._ratio(incr, sy, idx) if mcost._stat(sy, idx)[1] > 0 else none      # the denominator includes 0
        rows.append({**mcost._meta(intensity, num), "incremental_cost": incr.mean(), "cases_averted": sy.mean(),
                     "hiv_cases_averted": hiv.mean(),
                     "cost_per_case_averted": r_sy[0], "cost_per_case_averted_lower_95ui": r_sy[1],
                     "cost_per_case_averted_upper_95ui": r_sy[2],
                     "cost_per_hiv_case_averted": r_hiv[0], "cost_per_hiv_case_averted_lower_95ui": r_hiv[1],
                     "cost_per_hiv_case_averted_upper_95ui": r_hiv[2],
                     "iterations_hiv_averted_le0": int((hiv <= 0).sum())})
    return pd.DataFrame(rows)


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    df = pd.concat([one_intensity(i, nums, idx) for i, nums in CASES.items()], ignore_index=True)
    mc.write_csv(df, "main_cost_per_hiv_case")
    # check against the CSV of Fig 3A / 3B
    ce_all = pd.read_csv(mc.DATA_DIR / f"main_ce_plane{mc.CSV_SUFFIX}.csv")
    for intensity, nums in CASES.items():
        ce = ce_all[np.isclose(ce_all.intensity, intensity)].set_index("num").loc[nums]
        mine = df[np.isclose(df.intensity, intensity)].set_index("num")
        for col in ("incremental_cost", "cases_averted", "hiv_cases_averted", "cost_per_case_averted",
                    "cost_per_case_averted_lower_95ui", "cost_per_case_averted_upper_95ui"):
            diff = np.abs(mine[col] - ce[col]).max()
            print(f"  {intensity:.3f}: max |difference| vs main_ce_plane{mc.CSV_SUFFIX}.csv, {col}: {diff:.6g}")
    print(df[["intensity", "label", "hiv_cases_averted", "cost_per_hiv_case_averted",
              "cost_per_hiv_case_averted_lower_95ui", "cost_per_hiv_case_averted_upper_95ui",
              "iterations_hiv_averted_le0"]].to_string(index=False))


if __name__ == "__main__":
    main()
