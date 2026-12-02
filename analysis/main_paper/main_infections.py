#!/usr/bin/env python3
"""
main_infections.py - new syphilis infections by scenario, with 95% UIs (main paper).

Writes to paper_main/data/:
  main_infections_by_year.csv   Fig 2A (yearly early infections), Fig 2B and Fig S16
                                (cumulative early infections 2027-2035): every scenario,
                                both transmission intensities, early and late syphilis;
                                with MAIN_RUNSET=rev2026 also new HIV infections (measure
                                hiv: revision Fig 2C-D).
                                Columns: intensity, num, scenario, label, category, measure
                                (early/late/hiv), kind (yearly/cumulative), year, mean,
                                lower_95ui, upper_95ui.
  main_timeline_diagnoses.csv   Fig S1: observed LAC new early syphilis diagnoses
                                (2013-2023) and the modeled status quo's new early
                                diagnoses (new_aware_early_total) by year at the four
                                projection-period intensities (submitted 0.081/0.086/0.088/0.090;
                                rev2026 0.088/0.095/0.097/0.100, main_timeline_diagnoses_rev2026.csv).

Yearly = sum of the 12 monthly counts; cumulative = running sum from 2027. Point estimate =
mean over iterations 1-300; UI = 2.5/97.5 percentiles over the shared resamples
(analysis/py_bootstrap.py: B = 2000, seed 666), so the cumulative band reuses the yearly
resamples.

Run from the repo root:  python analysis/main_paper/main_infections.py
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
from path_config import CALIBRATION_TARGETS_DIR  # noqa: E402

MEASURES = {"early": "new_early_infect_total", "late": "new_late_infect_total"}
if mc.RUNSET == "rev2026":       # new HIV infections, revision Fig 2C-D (Citina, 2026-11-15)
    MEASURES["hiv"] = "new_hiv_infect"
ALL_YEARS = list(range(2013, mc.END_YEAR + 1))


def summarize(values: np.ndarray, idx: np.ndarray, point: str = "plain"):
    """(n_iter, n_periods) -> mean, lower, upper. point='plain' = mean over iterations;
    'boot' = mean of the resample means (the old compute_ci.py convention)."""
    boot = pb.boot_means(values, idx)
    lo, hi = pb.ui(boot)
    mean = values.mean(axis=0) if point == "plain" else boot.mean(axis=0)
    return mean, lo, hi


def infection_rows(nums: Sequence[int], suffix: str, intensity: float,
                   idx: np.ndarray, point: str = "plain") -> List[dict]:
    rows: List[dict] = []
    for num in nums:
        s = mc.BY_NUM[num]
        run = mc.run_name(num, suffix)
        tallies = mc.read_tallies(run, list(MEASURES.values()))
        for measure, col in MEASURES.items():
            yr = mc.yearly(tallies[col], tallies["year"], ALL_YEARS)
            mean, lo, hi = summarize(yr, idx, point)
            win = [ALL_YEARS.index(y) for y in mc.YEARS]
            cum = np.cumsum(yr[:, win], axis=1)
            cmean, clo, chi = summarize(cum, idx, point)
            base = dict(intensity=intensity, num=num, scenario=s.name, label=s.label,
                        category=s.category, measure=measure)
            for j, y in enumerate(ALL_YEARS):
                rows.append({**base, "kind": "yearly", "year": y,
                             "mean": mean[j], "lower_95ui": lo[j], "upper_95ui": hi[j]})
            for j, y in enumerate(mc.YEARS):
                rows.append({**base, "kind": "cumulative", "year": y,
                             "mean": cmean[j], "lower_95ui": clo[j], "upper_95ui": chi[j]})
        print(f"  {run}: done")
    return rows


def timeline_rows() -> pd.DataFrame:
    obs = pd.read_excel(CALIBRATION_TARGETS_DIR / "Early_Yearly.xlsx", sheet_name="ALL")
    obs = obs.rename(columns={obs.columns[0]: "year", obs.columns[1]: "diagnoses"})
    obs["year"] = obs["year"].astype(int)
    obs = obs[(obs["year"] >= 2013) & (obs["year"] <= 2023)]
    rows = [dict(source="observed", intensity=np.nan, year=int(r.year), diagnoses=float(r.diagnoses))
            for r in obs.itertuples()]
    for intensity, suffix in mc.TIMELINE_INTENSITIES.items():
        run = mc.run_name(0, suffix)
        t = mc.read_tallies(run, ["new_aware_early_total"])
        yr = mc.yearly(t["new_aware_early_total"], t["year"], ALL_YEARS).mean(axis=0)
        rows += [dict(source="model", intensity=intensity, year=y, diagnoses=yr[j])
                 for j, y in enumerate(ALL_YEARS)]
        print(f"  {run}: timeline done")
    return pd.DataFrame(rows)


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    rows: List[dict] = []
    for intensity, suffix in mc.INTENSITIES.items():
        print(f"Intensity {intensity} (_{suffix})")
        rows += infection_rows(mc.available([s.num for s in mc.SCENARIOS], suffix), suffix, intensity, idx)
    mc.write_csv(pd.DataFrame(rows), "main_infections_by_year")
    mc.write_csv(timeline_rows(), "main_timeline_diagnoses")


if __name__ == "__main__":
    main()
