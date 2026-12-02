#!/usr/bin/env python3
"""
main_calibration.py - calibration fit 2013-2023 (main-paper Figs S6-S12), with 95% UIs.

Writes paper_main/data/main_calibration_fit.csv: the status quo base case (Jun2026_S0_hi,
iterations 1-50) against the LAC surveillance data, by year 2013-2023:
  diagnoses  new early and late syphilis diagnoses, tally new_aware_<stage>_<group>; observed
             from input_data/calibration_targets/calibration_sy_aware.csv. Groups: total
             (Fig S6), pwh (S7), b/h/w (S8), age1-age5 (S9), peh (S10).
  treated    successfully treated early and late syphilis, tally new_com_trt_<stage>_<group>;
             observed from Early_Yearly_AdeTre.xlsx / Late_Yearly_AdeTre.xlsx. Groups: total
             (S11), b/h/w (S12).
Columns: outcome, stage, group, group_label, year, model_mean, model_lower_95ui,
model_upper_95ui, observed. Model = sum of the 12 monthly counts; point estimate = mean over
iterations; UI = 2.5/97.5 percentiles over 2000 resamples of the 50 iterations
(analysis/py_bootstrap.py boot_indices(50), seed 666).

Iterations 1-50 because the submitted calibration figures came from Apr082026_S0_hi, a
50-iteration run whose realisations are the first 50 Jun2026_S0_hi iterations (the archived
April CI files, archive/archived_results/Apr082026_runs_csv_only.zip, agree to within 0.6% on
every mean; the gap is the old mean-of-resample-means point estimate).

The submitted Fig S6 plotted simulated infections (new_<stage>_infect_total) against observed
diagnoses; this file has simulated diagnoses, as the Fig S6 caption says.

Run from the repo root:  python analysis/main_paper/main_calibration.py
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
import py_bootstrap as pb  # noqa: E402
from path_config import CALIBRATION_TARGETS_DIR  # noqa: E402

RUN = mc.run_name(0, mc.INTENSITIES[mc.BASE_INTENSITY])
ITERATIONS = range(1, 51)        # as the submitted calibration run
YEARS = list(range(2013, 2024))
STAGES = ("early", "late")

# (tally group, label, column suffix in calibration_sy_aware.csv)
DIAGNOSIS_GROUPS = [
    ("total", "Total", "total"), ("pwh", "People with HIV", "pwh"),
    ("b", "Black", "b"), ("h", "Hispanic", "h"), ("w", "White", "w"),
    ("age1", "Age 15–24", "15_24"), ("age2", "Age 25–29", "25_29"), ("age3", "Age 30–34", "30_34"),
    ("age4", "Age 35–44", "35_44"), ("age5", "Age 45+", "45_plus"),
    ("peh", "People experiencing homelessness", "peh"),
]
# (tally group, label, sheet and column in the *_Yearly_AdeTre.xlsx files)
TREATED_GROUPS = [
    ("total", "Total", "ALL", "Total"),
    ("b", "Black", "Race", "Black"), ("h", "Hispanic", "Race", "Hispanic"), ("w", "White", "Race", "White"),
]


def observed() -> dict:
    """{(outcome, stage, group): {year: count}}."""
    out = {}
    aware = pd.read_csv(CALIBRATION_TARGETS_DIR / "calibration_sy_aware.csv").set_index("year")
    for stage in STAGES:
        for group, _, col in DIAGNOSIS_GROUPS:
            out[("diagnoses", stage, group)] = aware[f"new_aware_{stage}_{col}"].to_dict()
        sheets = pd.read_excel(CALIBRATION_TARGETS_DIR / f"{stage.title()}_Yearly_AdeTre.xlsx", sheet_name=None)
        for group, _, sheet, col in TREATED_GROUPS:
            s = sheets[sheet].assign(year=lambda d: d.year.astype(int)).set_index("year")[col]
            out[("treated", stage, group)] = s.to_dict()
    return out


def main() -> None:
    idx = pb.boot_indices(len(ITERATIONS))
    specs = ([("diagnoses", st, g, lab, f"new_aware_{st}_{g}") for st in STAGES for g, lab, _ in DIAGNOSIS_GROUPS]
             + [("treated", st, g, lab, f"new_com_trt_{st}_{g}") for st in STAGES for g, lab, _, _ in TREATED_GROUPS])
    tallies = mc.read_tallies(RUN, [s[-1] for s in specs], iterations=ITERATIONS)
    obs = observed()
    rows: List[dict] = []
    for outcome, stage, group, label, col in specs:
        yr = mc.yearly(tallies[col], tallies["year"], YEARS)
        lo, hi = pb.ui(pb.boot_means(yr, idx))
        mean = yr.mean(axis=0)
        for j, y in enumerate(YEARS):
            rows.append(dict(outcome=outcome, stage=stage, group=group, group_label=label, year=y,
                             model_mean=mean[j], model_lower_95ui=lo[j], model_upper_95ui=hi[j],
                             observed=obs[(outcome, stage, group)].get(y, float("nan"))))
    print(f"  {RUN}, iterations {ITERATIONS[0]}-{ITERATIONS[-1]}: {len(specs)} series")
    mc.write_csv(pd.DataFrame(rows), "main_calibration_fit")


if __name__ == "__main__":
    main()
