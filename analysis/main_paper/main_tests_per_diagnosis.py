#!/usr/bin/env python3
"""
main_tests_per_diagnosis.py - screening tests needed per early syphilis diagnosis when test positivity
falls with prevalence (main-paper sensitivity analysis; same method as the young-adults paper,
analysis/intervention_results/young_process_runs/young_cost_tests_per_diagnosis.py).

Base case (k = 0): every early syphilis diagnosis made by routine screening takes 413 tests
(100 / 0.242% positivity), whatever the prevalence. Sensitivity, in month t of scenario s:

    tests per routine diagnosis  T_s(t) = 413 x (P_0(t) / P_s(t)) ** k,   k = 0.5 and 1

P_s(t) = early syphilis prevalence (sy_early_total: MSM with primary, secondary or early latent
syphilis), mean over iterations; P_0(t) the same in the status quo, which keeps 413 under every k.
Routine diagnoses = new_aware_early_{new,est} minus the diagnoses made by the test in DoxyPEP care
(py_cost.screened_diagnoses(..., exclude_dp_detected=True)), which are never rescaled.

Base case 0.086, the 19 main-text scenarios, iterations 1-300, 2027-2035. Writes to paper_main/data/:
  main_tests_per_diagnosis_by_year.csv   scenario x year: prevalence relative to the status quo,
                                         routine diagnoses, tests per routine diagnosis under each k
                                         (weighted by that year's monthly routine diagnoses)
  main_tests_per_diagnosis_summary.csv   scenario x k, 2027-2035: relative prevalence, routine
                                         diagnoses, tests per diagnosis, screening tests (and the
                                         status quo's), all means over iterations
Costs under each k are left to the cost scripts (the main paper's base-case cost rule is set there).

Run from the repo root:  python analysis/main_paper/main_tests_per_diagnosis.py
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
import py_cost as pc  # noqa: E402

INTENSITY = 0.086
K_VALUES = (0.0, 0.5, 1.0)
PREV_COL = "sy_early_total"
COLS = [PREV_COL, "new_aware_early_new", "new_aware_early_est", pc.DP_DETECTED_COL]


def load(num: int, suffix: str) -> dict:
    """2027-2035 monthly arrays: routine diagnoses (n, months) and iteration-mean prevalence (months,)."""
    t = mc.read_tallies(mc.run_name(num, suffix), COLS)
    w = (t["year"] >= mc.START_YEAR) & (t["year"] <= mc.END_YEAR)
    dn, de = pc.screened_diagnoses(t, True)
    return dict(dx=(dn + de)[:, w], prev=t[PREV_COL][:, w].mean(axis=0), year=t["year"][w])


def main() -> None:
    suffix = mc.INTENSITIES[INTENSITY]
    sq = load(0, suffix)
    sq_tests = float(sq["dx"].sum(axis=1).mean() * pc.NUM_SCREENINGS)
    rows: List[dict] = []
    year_rows: List[dict] = []
    for s in (x for x in mc.INTERVENTIONS if x.main):
        d = load(s.num, suffix)
        rel = d["prev"] / sq["prev"]                                  # P_s(t) / P_0(t), by month
        dx_mean = d["dx"].mean(axis=0)
        common = {"num": s.num, "scenario": s.name, "label": s.label, "category": s.category,
                  "intensity": INTENSITY, "iterations": d["dx"].shape[0]}
        for k in K_VALUES:
            f = rel ** -k                                             # tests per diagnosis / 413, by month
            rows.append({**common, "k": k,
                         "relative_prevalence": float(d["prev"].sum() / sq["prev"].sum()),
                         "routine_diagnoses": float(dx_mean.sum()),
                         "tests_per_diagnosis": float(pc.NUM_SCREENINGS * (dx_mean * f).sum() / dx_mean.sum()),
                         "screening_tests": float((d["dx"] * f).sum(axis=1).mean() * pc.NUM_SCREENINGS),
                         "status_quo_screening_tests": sq_tests})
        for y in np.unique(d["year"]):
            t = d["year"] == y
            year_rows.append({**common, "year": int(y),
                              "relative_prevalence": float(d["prev"][t].sum() / sq["prev"][t].sum()),
                              "routine_diagnoses": float(dx_mean[t].sum()),
                              **{f"tests_per_diagnosis_k{k:g}":
                                 float(pc.NUM_SCREENINGS * (dx_mean[t] * rel[t] ** -k).sum() / dx_mean[t].sum())
                                 for k in K_VALUES}})
        r05, r1 = rows[-2], rows[-1]
        print(f"  {s.label:<28} prevalence {r05['relative_prevalence']:.3f} of SQ; tests/dx "
              f"k=0.5 {r05['tests_per_diagnosis']:.0f}, k=1 {r1['tests_per_diagnosis']:.0f}")
    mc.write_csv(pd.DataFrame(year_rows), "main_tests_per_diagnosis_by_year")
    mc.write_csv(pd.DataFrame(rows), "main_tests_per_diagnosis_summary")


if __name__ == "__main__":
    main()
