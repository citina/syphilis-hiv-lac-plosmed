"""
Build the monthly extra DoxyPEP start visits that the targeted DoxyPEP scenarios force in one care-status group.

Revision runs only (MAIN_RUNSET=rev2026 is set here). For each DoxyPEP level m (6x, 12x, 18x), the extra start visits
in month (y, m) are the 300-iteration mean of

    new_on_dp_total + new_dp_init_sy_pos_new + new_dp_init_sy_pos_est

in the base-case run of m x DoxyPEP for all (Rev2026_S14_hi / S32_hi / S35_hi) minus the same in the status quo
(Rev2026_S0_hi): men who start, plus men who test positive for syphilis at the start visit and so do not start. The
model forces this many start visits a month in the targeted group (sy_shellMod.m, section 4) and tests them the same
way.

Output: input_data/transitions/targeted_dp_extra_starts_rev2026.csv (year, month, extra_6x, extra_12x, extra_18x;
2027-2035), read by hiv_shellMod.m for the targeted DoxyPEP rows of outreach_screening_programs.csv. The 12x column
must equal the s48 / s49 columns of subgroup_targeted_extra_doses_monthly_rev2026.csv (built the same way on
2026-11-10); the script stops if it does not.

It also writes input_data/transitions/age_targeted_extra_doses_monthly_rev2026.csv (year, month, s45_monthly_extra,
s46_monthly_extra, s47_monthly_extra; 2027-2035) for the young-adults paper: the same extra start visits of 2x / 4x /
6x DoxyPEP for all (Rev2026_S2_hi / S6_hi / S14_hi) minus the status quo, which S45 / S46 / S47 force among men aged
18-24 (read by hiv_shellMod.m). The s47 column equals extra_6x.

Usage, from the project root:  python3 analysis/main_paper/build_targeted_dp_starts.py
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

os.environ["MAIN_RUNSET"] = "rev2026"
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import main_config as mc  # noqa: E402
from path_config import INPUTS_DIR  # noqa: E402

COLS = ["month", "new_on_dp_total", "new_dp_init_sy_pos_new", "new_dp_init_sy_pos_est"]
LEVELS = {6: 14, 12: 32, 18: 35}          # DoxyPEP level -> scenario of that level for all MSM
OUT = INPUTS_DIR / "transitions" / "targeted_dp_extra_starts_rev2026.csv"
AGE_LEVELS = {"s45": 2, "s46": 6, "s47": 14}   # column -> scenario of that level for all MSM (2x / 4x / 6x DoxyPEP)
OUT_AGE = INPUTS_DIR / "transitions" / "age_targeted_extra_doses_monthly_rev2026.csv"
CHECK_12X = INPUTS_DIR / "transitions" / "subgroup_targeted_extra_doses_monthly_rev2026.csv"


def start_visits(num: int) -> pd.DataFrame:
    """Mean monthly start visits (starts + men positive at the start visit) over iterations 1-300, 2027-2035."""
    run = mc.run_name(num, "hi")
    if not mc.run_complete(run):
        raise SystemExit(f"{run}: not every iteration of 1-300 has a tally")
    t = mc.read_tallies(run, COLS[1:] + ["month"])
    visits = t["new_on_dp_total"] + t["new_dp_init_sy_pos_new"] + t["new_dp_init_sy_pos_est"]
    month = t["month"][0].astype(int)
    keep = (t["year"] >= mc.START_YEAR) & (t["year"] <= mc.END_YEAR)
    return pd.DataFrame({"year": t["year"][keep].astype(int), "month": month[keep],
                         "visits": visits.mean(axis=0)[keep]})


_VISITS: dict[int, pd.DataFrame] = {}


def cached_visits(num: int) -> pd.DataFrame:
    if num not in _VISITS:
        _VISITS[num] = start_visits(num)
    return _VISITS[num]


def write_age_targeted(sq: pd.DataFrame, extra_6x: np.ndarray) -> None:
    """S45-S47 table: extra start visits of 2x / 4x / 6x DoxyPEP for all, forced among men aged 18-24."""
    out = sq[["year", "month"]].copy()
    for col, num in AGE_LEVELS.items():
        arm = cached_visits(num)
        assert (arm[["year", "month"]].to_numpy() == sq[["year", "month"]].to_numpy()).all()
        out[f"{col}_monthly_extra"] = np.round(arm["visits"].to_numpy() - sq["visits"].to_numpy(), 2)
    if (out.iloc[:, 2:] <= 0).any().any():
        raise SystemExit("An 18-24 level has a month with no extra start visits")
    if not np.array_equal(out["s47_monthly_extra"].to_numpy(), extra_6x):
        raise SystemExit("s47 column differs from extra_6x")
    header = (
        "# Monthly extra DoxyPEP start visits for S45 / S46 / S47 (the 2x / 4x / 6x DoxyPEP budgets redirected to men\n"
        "# aged 18-24; young-adults paper), Rev2026 runs. Built by analysis/main_paper/build_targeted_dp_starts.py from\n"
        "# the base-case runs (raw intensity 0.0967 from 2027), monthly means over iterations 1-300 of the per-iteration\n"
        "# Tally files:\n"
        "#   s<k>_monthly_extra(y,m) = [new_on_dp_total + new_dp_init_sy_pos_new + new_dp_init_sy_pos_est] of 2x / 4x / 6x\n"
        "#   DoxyPEP for all (Rev2026_S2_hi / S6_hi / S14_hi for s45 / s46 / s47) minus the same for the status quo\n"
        "#   (Rev2026_S0_hi): men who start plus men who test positive for syphilis at the start visit.\n"
        "# s47 equals extra_6x of targeted_dp_extra_starts_rev2026.csv. Read by hiv_shellMod.m; the Jun2026 table\n"
        "# (age_targeted_extra_doses_monthly.csv, new_on_dp_total differences) is read with SYPHILIS_DP_TARGET_DOSES_JUN2026=1.\n"
    )
    with open(OUT_AGE, "w") as f:
        f.write(header)
        out.to_csv(f, index=False, float_format="%.2f")
    tot = out.iloc[:, 2:].sum()
    print(f"wrote {OUT_AGE.relative_to(INPUTS_DIR.parent)} ({len(out)} months); 2027-2035 totals: "
          + ", ".join(f"{c} {v:,.0f}" for c, v in tot.items()))


def main() -> None:
    sq = cached_visits(0)
    out = sq[["year", "month"]].copy()
    for level, num in LEVELS.items():
        arm = cached_visits(num)
        assert (arm[["year", "month"]].to_numpy() == sq[["year", "month"]].to_numpy()).all()
        out[f"extra_{level}x"] = np.round(arm["visits"].to_numpy() - sq["visits"].to_numpy(), 2)
    if (out.iloc[:, 2:] <= 0).any().any():
        raise SystemExit("A level has a month with no extra start visits")

    old = pd.read_csv(CHECK_12X, comment="#")
    merged = out.merge(old, on=["year", "month"], how="outer", validate="one_to_one")
    diff = np.abs(merged["extra_12x"] - merged["s48_monthly_extra"]).max()
    if merged.isna().any().any() or diff > 0.005:
        raise SystemExit(f"12x column differs from {CHECK_12X.name} (max difference {diff})")
    print(f"12x column equals {CHECK_12X.name} (max difference {diff:.3f})")

    header = (
        "# Monthly extra DoxyPEP start visits for the targeted DoxyPEP scenarios, Rev2026 runs (PLOS Medicine revision).\n"
        "# Built by analysis/main_paper/build_targeted_dp_starts.py from the base-case runs (raw intensity 0.0967 from\n"
        "# 2027), monthly means over iterations 1-300 of the per-iteration Tally files:\n"
        "#   extra_<m>x(y,m) = [new_on_dp_total + new_dp_init_sy_pos_new + new_dp_init_sy_pos_est] of m x DoxyPEP for all\n"
        "#   (Rev2026_S14_hi / S32_hi / S35_hi for 6x / 12x / 18x) minus the same for the status quo (Rev2026_S0_hi): men\n"
        "#   who start plus men who test positive for syphilis at the start visit and so do not start.\n"
        "# extra_12x equals the s48 / s49 columns of subgroup_targeted_extra_doses_monthly_rev2026.csv (S48 / S49 keep\n"
        "# reading that file). Read by hiv_shellMod.m for outreach_screening_programs.csv rows with dp_target est / new.\n"
    )
    with open(OUT, "w") as f:
        f.write(header)
        out.to_csv(f, index=False, float_format="%.2f")
    tot = out.iloc[:, 2:].sum()
    print(f"wrote {OUT.relative_to(INPUTS_DIR.parent)} ({len(out)} months); 2027-2035 totals: "
          + ", ".join(f"{c} {v:,.0f}" for c, v in tot.items()))
    for c in out.columns[2:]:
        print(f"  {c}: {out[c].min():,.1f}-{out[c].max():,.1f} a month")

    write_age_targeted(sq, out["extra_6x"].to_numpy())


if __name__ == "__main__":
    main()
