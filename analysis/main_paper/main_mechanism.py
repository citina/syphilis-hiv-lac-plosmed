#!/usr/bin/env python3
"""
main_mechanism.py - why the scenario levels were chosen (main-paper appendix), with 95% UIs.

Writes to paper_main/data/ (base-case intensity 0.086):
  main_diagnosis_rate_monthly.csv  Fig S3 and Table S2: for the status quo and 1.1x-1.5x
                                   diagnosis expansion, monthly new early syphilis diagnoses
                                   (new_aware_early_total), early syphilis prevalence
                                   (sy_early_total, a stock) and the monthly detection rate
                                   100 * diagnoses / prevalence. Month 0 = initial state
                                   (2012-12); month m = 2013 + (m-1)//12, ((m-1)%12)+1.
                                   Revision runs (MAIN_RUNSET=rev2026): status quo and the
                                   outreach screening programs, with program and routine
                                   screens and the early diagnoses each makes (means;
                                   routine = scheduled screens and symptom-driven visits).
  main_doxypep_prep_yearly.csv     Fig S4, Fig S5 and Table S3: for the status quo and
                                   2x-20x DoxyPEP expansion, DoxyPEP users (yearly mean of
                                   the monthly on_dp_total stock), PrEP users (on_prep, a
                                   year-end count) and DoxyPEP users as a % of PrEP users.

Percentages are ratios of means, 100 * mean(numerator) / mean(denominator), with the UI from
the same ratio in each shared resample (analysis/py_bootstrap.py: B = 2000, seed 666).

Run from the repo root:  python analysis/main_paper/main_mechanism.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import List, Sequence

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import py_bootstrap as pb  # noqa: E402

SUFFIX = mc.INTENSITIES[mc.BASE_INTENSITY]
# Revision runs: screens and the early diagnoses they make, by route (care-status columns summed)
SCREEN_COLS = {
    "program_screens": ["new_prog_screen_new", "new_prog_screen_est"],
    "program_early_diagnoses": ["new_prog_aware_early_new", "new_prog_aware_early_est"],
    "routine_screens": ["new_routine_screen_new", "new_routine_screen_est"],
    "routine_early_diagnoses": ["new_routine_aware_early_new", "new_routine_aware_early_est"],
}
PROGRAM_COLS = [c for cols in SCREEN_COLS.values() for c in cols]
DP_YEARS = list(range(2013, mc.END_YEAR + 1))


def year_month(m: int) -> str:
    if m == 0:
        return "2012-12"
    return f"{2013 + (m - 1) // 12:04d}-{(m - 1) % 12 + 1:02d}"


def _stat(values: np.ndarray, idx: np.ndarray, point: str):
    boot = pb.boot_means(values, idx)
    lo, hi = pb.ui(boot)
    return (values.mean(axis=0) if point == "plain" else boot.mean(axis=0)), lo, hi


def _pct(num: np.ndarray, den: np.ndarray, idx: np.ndarray, point: str):
    if point == "plain":
        return pb.ratio_pct(num, den, idx)
    with np.errstate(divide="ignore", invalid="ignore"):   # old convention: ratio of resample-mean means
        mean = 100.0 * pb.boot_means(num, idx).mean(axis=0) / pb.boot_means(den, idx).mean(axis=0)
    return mean, np.full_like(mean, np.nan), np.full_like(mean, np.nan)


def diagnosis_rows(nums: Sequence[int], idx: np.ndarray, point: str = "plain") -> List[dict]:
    rows: List[dict] = []
    for num in nums:
        s = mc.BY_NUM[num]
        t = mc.read_tallies(mc.run_name(num, SUFFIX), ["new_aware_early_total", "sy_early_total"],
                            optional=PROGRAM_COLS if mc.RUNSET == "rev2026" else ())
        diag, prev = t["new_aware_early_total"], t["sy_early_total"]
        prog = {k: sum(t[c] for c in cols if c in t).mean(axis=0) if any(c in t for c in cols) else None
                for k, cols in SCREEN_COLS.items()}
        d = _stat(diag, idx, point)
        p = _stat(prev, idx, point)
        r = _pct(diag, prev, idx, point)
        for m in range(diag.shape[1]):
            rows.append(dict(num=num, scenario=s.name, label=s.label, month=m, year_month=year_month(m),
                             diagnoses=d[0][m], diagnoses_lower_95ui=d[1][m], diagnoses_upper_95ui=d[2][m],
                             prevalence=p[0][m], prevalence_lower_95ui=p[1][m], prevalence_upper_95ui=p[2][m],
                             pct_diagnosed=r[0][m], pct_lower_95ui=r[1][m], pct_upper_95ui=r[2][m]))
            if mc.RUNSET == "rev2026":
                rows[-1].update({k: 0.0 if v is None else v[m] for k, v in prog.items()})
        print(f"  S{num}: diagnosis rate done")
    return rows


def doxypep_rows(nums: Sequence[int], idx: np.ndarray, point: str = "plain") -> List[dict]:
    rows: List[dict] = []
    for num in nums:
        s = mc.BY_NUM[num]
        t = mc.read_tallies(mc.run_name(num, SUFFIX), ["on_dp_total", "on_prep"])
        dp = mc.yearly(t["on_dp_total"], t["year"], DP_YEARS, stock=True)
        prep = mc.yearly(t["on_prep"], t["year"], DP_YEARS)        # year-end count, once a year
        d = _stat(dp, idx, point)
        p = _stat(prep, idx, point)
        r = _pct(dp, prep, idx, point)
        for j, y in enumerate(DP_YEARS):
            rows.append(dict(num=num, scenario=s.name, label=s.label, year=y,
                             doxypep_users=d[0][j], doxypep_lower_95ui=d[1][j], doxypep_upper_95ui=d[2][j],
                             prep_users=p[0][j], prep_lower_95ui=p[1][j], prep_upper_95ui=p[2][j],
                             pct_doxypep_of_prep=r[0][j], pct_lower_95ui=r[1][j], pct_upper_95ui=r[2][j]))
        print(f"  S{num}: DoxyPEP/PrEP done")
    return rows


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    mc.write_csv(pd.DataFrame(diagnosis_rows(mc.available(mc.DX_SWEEP, SUFFIX), idx)), "main_diagnosis_rate_monthly")
    mc.write_csv(pd.DataFrame(doxypep_rows(mc.available(mc.DP_SWEEP, SUFFIX), idx)), "main_doxypep_prep_yearly")


if __name__ == "__main__":
    main()
