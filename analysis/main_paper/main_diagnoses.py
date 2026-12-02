#!/usr/bin/env python3
"""
main_diagnoses.py - new early syphilis diagnoses by scenario and by how they were found.

Writes paper_main/data/main_diagnoses_by_year.csv: every scenario, both transmission
intensities, by year 2027-2035 (kind = yearly) and cumulative from 2027 (kind = cumulative):
  total                new early syphilis diagnoses by every route (tally new_aware_early_total)
  hiv_prep             found by the syphilis test at HIV diagnosis or at PrEP start (hiv_shellMod.m adds
                       these to new_aware_early_total only): total - (new_aware_early_new + _est)
  doxypep              found by the syphilis test in DoxyPEP care (new_early_sy_aware_byDP; everyone on
                       DoxyPEP is tested every month); these are inside new_aware_early_new / _est
  routine              routine screening only: new_aware_early_new + _est - doxypep (the diagnoses
                       py_cost charges screening tests for when exclude_dp_detected is on)
  routine_and_doxypep  routine + doxypep = new_aware_early_new + _est (total without hiv_prep)
total = routine + doxypep + hiv_prep.
Columns: intensity, num, scenario, label, category, measure, kind, year, mean, lower_95ui,
upper_95ui. Point estimate = mean over iterations 1-300; UI over the shared resamples
(analysis/py_bootstrap.py: B = 2000, seed 666); every measure is formed in each iteration first.

Run from the repo root:  python analysis/main_paper/main_diagnoses.py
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
import py_bootstrap as pb  # noqa: E402

TOTAL, DOXYPEP = "new_aware_early_total", "new_early_sy_aware_byDP"
NEW, EST = "new_aware_early_new", "new_aware_early_est"


def rows_for(num: int, suffix: str, intensity: float, idx: np.ndarray) -> List[dict]:
    s = mc.BY_NUM[num]
    t = mc.read_tallies(mc.run_name(num, suffix), [TOTAL, DOXYPEP, NEW, EST])
    total = mc.yearly(t[TOTAL], t["year"], mc.YEARS)
    doxypep = mc.yearly(t[DOXYPEP], t["year"], mc.YEARS)
    new_est = mc.yearly(t[NEW] + t[EST], t["year"], mc.YEARS)
    base = dict(intensity=intensity, num=num, scenario=s.name, label=s.label, category=s.category)
    rows: List[dict] = []
    for measure, values in (("total", total), ("hiv_prep", total - new_est), ("doxypep", doxypep),
                            ("routine", new_est - doxypep), ("routine_and_doxypep", new_est)):
        for kind, v in (("yearly", values), ("cumulative", np.cumsum(values, axis=1))):
            lo, hi = pb.ui(pb.boot_means(v, idx))
            mean = v.mean(axis=0)
            rows += [{**base, "measure": measure, "kind": kind, "year": y,
                      "mean": mean[j], "lower_95ui": lo[j], "upper_95ui": hi[j]} for j, y in enumerate(mc.YEARS)]
    return rows


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        print(f"Intensity {intensity} (_{suffix})")
        for s in mc.SCENARIOS:
            rows += rows_for(s.num, suffix, intensity, idx)
    mc.write_csv(pd.DataFrame(rows), "main_diagnoses_by_year")


if __name__ == "__main__":
    main()
