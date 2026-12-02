#!/usr/bin/env python3
"""
main_covid_monthly_diagnoses.py - monthly early and late latent syphilis diagnoses among MSM in LAC,
2013-2023 (response to reviewers: Reviewer 1, "did you calibrate removing the COVID years?").

Reads the record-level LAC DPH surveillance sheets (one row per diagnosis month x stage x race/ethnicity x
age group x homelessness x methamphetamine use x treatment flags, with a COUNT of MSM diagnoses):
  2013-2022  input_data/raw/PLWHSyHIV_2013to2022_surv_nolbp_08-13-24 copy.xlsx, sheet ASOF060124
             (the extract main_treatment_uptake.py reads)
  2023       input_data/raw/Sy_2023_nolbp_IHolloway.xlsx, sheet ASOF041925
Stage: early = primary, secondary and early latent; late = late latent (the model's two stages).

Writes to paper_main/data/:
  rr_monthly_diagnoses.csv  stage x month, 2013-01 to 2023-12: diagnoses, the same month of 2019, the
                            ratio to it, the calendar year's total and its change from the year before.

Stops if the yearly or monthly sums differ from the calibration targets
(input_data/calibration_targets/calibration_sy_aware.csv and calibration_sy_aware_monthly.csv).

Run from the repo root:  python analysis/main_paper/main_covid_monthly_diagnoses.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
if str(_HERE.parent) not in sys.path:
    sys.path.insert(0, str(_HERE.parent))

from path_config import CALIBRATION_TARGETS_DIR, DATA_DIR as INPUT_DATA_DIR, MAIN_PAPER_DATA_DIR  # noqa: E402

SOURCES = [
    (INPUT_DATA_DIR / "raw" / "PLWHSyHIV_2013to2022_surv_nolbp_08-13-24 copy.xlsx", "ASOF060124"),
    (INPUT_DATA_DIR / "raw" / "Sy_2023_nolbp_IHolloway.xlsx", "ASOF041925"),
]
STAGES = {"early": "Early syphilis", "late": "Late latent syphilis"}
OUT = MAIN_PAPER_DATA_DIR / "rr_monthly_diagnoses.csv"


def monthly() -> pd.DataFrame:
    parts = []
    for path, sheet in SOURCES:
        d = pd.read_excel(path, sheet_name=sheet)
        date = pd.to_datetime(d["mdate"])
        d = d.assign(year=date.dt.year, month=date.dt.month,
                     stage=np.where(d["STAGE_P11"] == "D:Late Latent", "late", "early"))
        parts.append(d.groupby(["stage", "year", "month"], as_index=False)["COUNT"].sum())
    out = pd.concat(parts, ignore_index=True).rename(columns={"COUNT": "diagnosed"})
    full = pd.MultiIndex.from_product([list(STAGES), range(2013, 2024), range(1, 13)],
                                      names=["stage", "year", "month"])
    out = out.set_index(["stage", "year", "month"]).reindex(full, fill_value=0).reset_index()
    out["stage_label"] = out["stage"].map(STAGES)
    out["date"] = pd.to_datetime(dict(year=out.year, month=out.month, day=1)).dt.strftime("%Y-%m")
    ref = out[out.year == 2019].set_index(["stage", "month"])["diagnosed"]
    out["diagnosed_same_month_2019"] = [ref[(s, m)] for s, m in zip(out.stage, out.month)]
    out["ratio_to_same_month_2019"] = out["diagnosed"] / out["diagnosed_same_month_2019"]
    yearly = out.groupby(["stage", "year"])["diagnosed"].sum()
    out["diagnosed_year"] = [yearly[(s, y)] for s, y in zip(out.stage, out.year)]
    prev = {(s, y): yearly.get((s, y - 1), np.nan) for s, y in yearly.index}
    out["year_change_from_previous"] = [out.diagnosed_year[i] / prev[(s, y)] - 1
                                        for i, (s, y) in enumerate(zip(out.stage, out.year))]
    return out.sort_values(["stage", "year", "month"]).reset_index(drop=True)


def check(out: pd.DataFrame) -> None:
    """The sums must equal the calibration targets built from the same extracts."""
    cols = {"early": "new_aware_early_total", "late": "new_aware_late_total"}
    yearly = pd.read_csv(CALIBRATION_TARGETS_DIR / "calibration_sy_aware.csv").set_index("year")
    by_month = pd.read_csv(CALIBRATION_TARGETS_DIR / "calibration_sy_aware_monthly.csv").set_index(["year", "month"])
    for stage, col in cols.items():
        s = out[out.stage == stage]
        mine_y = s.groupby("year")["diagnosed"].sum()
        assert (mine_y == yearly.loc[mine_y.index, col]).all(), f"{stage}: yearly sums differ from {col}"
        mine_m = s.set_index(["year", "month"])["diagnosed"]
        assert (mine_m == by_month.loc[mine_m.index, col]).all(), f"{stage}: monthly sums differ from {col}"
    print("Yearly and monthly sums equal the calibration targets (2013-2023).")


def main() -> None:
    out = monthly()
    check(out)
    cols = ["stage", "stage_label", "year", "month", "date", "diagnosed", "diagnosed_same_month_2019",
            "ratio_to_same_month_2019", "diagnosed_year", "year_change_from_previous"]
    MAIN_PAPER_DATA_DIR.mkdir(parents=True, exist_ok=True)
    out[cols].to_csv(OUT, index=False)
    print(f"Wrote {OUT.relative_to(MAIN_PAPER_DATA_DIR.parent.parent)} ({len(out)} rows)")
    e = out[out.stage == "early"]
    for months, label in (([(2020, 3), (2020, 4)], "Mar-Apr 2020"),
                          ([(2020, 11), (2020, 12), (2021, 1), (2021, 2)], "Nov 2020-Feb 2021")):
        sel = e.set_index(["year", "month"]).loc[months]
        print(f"Early syphilis, {label}: {sel.diagnosed.sum():,} vs {sel.diagnosed_same_month_2019.sum():,} "
              f"in the same months of 2019 ({sel.diagnosed.sum() / sel.diagnosed_same_month_2019.sum() - 1:+.0%})")
    for stage in STAGES:
        y = out[(out.stage == stage) & (out.month == 1)].set_index("year")
        print(f"{STAGES[stage]}, yearly: " + ", ".join(f"{yr} {n:,}" for yr, n in y.diagnosed_year.items())
              + f"; 2020 vs 2019 {y.year_change_from_previous[2020]:+.1%}, 2021 vs 2020 {y.year_change_from_previous[2021]:+.1%}")


if __name__ == "__main__":
    main()
