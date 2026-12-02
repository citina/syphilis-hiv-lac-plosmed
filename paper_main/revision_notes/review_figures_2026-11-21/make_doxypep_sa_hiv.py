#!/usr/bin/env python3
"""Temporary data step for review Fig SA-2 (review_figures.ipynb in this folder; 2026-11-21).

HIV results of the DoxyPEP sensitivity cases (protection as in the base case, 80% or 50% of it, and 50% with recovery
after treatment x 0.9; 6x, 12x and 18x DP; base transmission intensity), as main_doxypep_sensitivity.py computes the
early syphilis ones: each case against its own status quo run (the lower-recovery case against the 50% one), HIV
infections averted 2027-2035 as a percent of the status quo's, and the cost per HIV infection averted (the full
incremental cost, all costs, divided by the HIV infections averted). Ratios of means; 95% UIs from the same ratio in
the 2000 shared bootstrap resamples (py_bootstrap, seed 666), paired with the status quo. As in that script, no cost
per infection averted is given where the 95% UI of infections averted includes zero.

Also writes the HIV infections averted again, to check them against main_doxypep_sensitivity_rev2026.csv.
If the figure is kept, move these columns into analysis/main_paper/main_doxypep_sensitivity.py instead.

Run from the repository root:
    MAIN_RUNSET=rev2026 python3 paper_main/revision_notes/review_figures_2026-11-21/make_doxypep_sa_hiv.py
"""
import os
import sys
from pathlib import Path

os.environ.setdefault("MAIN_RUNSET", "rev2026")
ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "analysis"), str(ROOT / "analysis" / "main_paper")]

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import main_config as mc  # noqa: E402
import main_cost as mcost  # noqa: E402
import main_doxypep_sensitivity as mds  # noqa: E402
import py_bootstrap as pb  # noqa: E402

assert mc.RUNSET == "rev2026"
OUT = Path(__file__).resolve().parent / "doxypep_sa_hiv_rev2026.csv"


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    rows, sq_cache = [], {}
    for key, label, protection, cure_mult, prefix, sq_prefix in mds.CASES:
        sq_run = f"{sq_prefix}S0_{mds.SUFFIX}"
        if sq_run not in sq_cache:
            sq_cache[sq_run] = mds.run_costs(sq_run)
        sq, sq_t = sq_cache[sq_run]
        sq_mean = mcost._mean_tally(sq_t)
        sq_hiv = sq.hiv_cases.sum(axis=1)
        for num in mds.SCENARIOS:
            c, _ = mds.run_costs(f"{prefix}S{num}_{mds.SUFFIX}", sq_mean)
            hiv = sq_hiv - c.hiv_cases.sum(axis=1)
            incr = (c.total - sq.total).sum(axis=1)
            st = mcost._stat(hiv, idx)
            pct = mcost._ratio(hiv, sq_hiv, idx, 100.0)
            cpc = mcost._ratio(incr, hiv, idx) if st[1] > 0 else (np.nan, np.nan, np.nan)
            rows.append({"case": key, "case_label": label, "num": num, "label": mc.BY_NUM[num].label,
                         "status_quo_hiv_cases": sq_hiv.mean(),
                         "hiv_cases_averted": st[0], "hiv_cases_averted_lower_95ui": st[1],
                         "hiv_cases_averted_upper_95ui": st[2],
                         "pct_hiv_cases_averted": pct[0], "pct_hiv_cases_averted_lower_95ui": pct[1],
                         "pct_hiv_cases_averted_upper_95ui": pct[2],
                         "cost_per_hiv_case_averted": cpc[0], "cost_per_hiv_case_averted_lower_95ui": cpc[1],
                         "cost_per_hiv_case_averted_upper_95ui": cpc[2],
                         "iterations_hiv_averted_le0": int((hiv <= 0).sum())})
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(f"Wrote {OUT}")
    ref = pd.read_csv(ROOT / "paper_main" / "data" / "main_doxypep_sensitivity_rev2026.csv").set_index(["case", "num"])
    mine = df.set_index(["case", "num"])
    for col in ("hiv_cases_averted", "hiv_cases_averted_lower_95ui", "hiv_cases_averted_upper_95ui"):
        print(f"  max |difference| vs main_doxypep_sensitivity_rev2026.csv, {col}: "
              f"{np.abs(mine[col] - ref.loc[mine.index, col]).max():.6g}")
    print(df[["case", "label", "pct_hiv_cases_averted", "cost_per_hiv_case_averted",
              "cost_per_hiv_case_averted_lower_95ui", "cost_per_hiv_case_averted_upper_95ui",
              "iterations_hiv_averted_le0"]].to_string(index=False))


if __name__ == "__main__":
    main()
