#!/usr/bin/env python3
"""
generate_dp_prep_summary.py

For each selected scenario, merge the yearly bootstrap CI files for DoxyPEP
users and PrEP users (produced by compute_ci.py), then concatenate all
scenarios into ONE combined CSV.

Inputs (per scenario folder under results/runs/):
    on_dp_total*_yr.csv   — yearly bootstrap CI for DoxyPEP user count
    on_prep*_yr.csv       — yearly bootstrap CI for PrEP user count
Each input file has columns: Year, Mean, LowerBound, UpperBound.

Output (one file, wide format — year on rows, scenarios across columns):
    results/processed/scenario_reasons/dp_prep_summary_<SET_NAME>.csv
with columns:
    year,
    <SCENARIO>_avg_dp_user, <SCENARIO>_dp_ub, <SCENARIO>_dp_lb,
    <SCENARIO>_avg_prep_user, <SCENARIO>_prep_ub, <SCENARIO>_prep_lb,
    <SCENARIO>_pct_dp_over_prep,
    ... (the seven metric columns repeated for each scenario, in SCENARIOS order)

`pct_dp_over_prep` = avg_dp_user / avg_prep_user * 100 (NaN when PrEP == 0).

How to run:
    Edit the SCENARIOS list below, then:
        python3 generate_dp_prep_summary.py
    Or pass scenario folder names as positional arguments:
        python3 generate_dp_prep_summary.py Jun2026_S0_hi Jun2026_S14_hi

Prerequisite: run compute_ci.py first (its `dp_prep` pass bootstraps
on_dp_total and on_prep yearly) for every scenario listed here.
"""

import glob
import os
import sys
from typing import Optional

import numpy as np
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import PROJECT_ROOT, RUNS_DIR, SCENARIO_REASONS_RESULTS_DIR

# ==================== PATH ANCHOR ====================
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

try:
    import plot_config as pc
    SIMULATION_BASE_DIR = pc.SIMULATION_BASE_DIR
except ImportError:
    SIMULATION_BASE_DIR = str(RUNS_DIR)

if not os.path.isabs(SIMULATION_BASE_DIR):
    SIMULATION_BASE_DIR = os.path.join(PROJECT_ROOT, SIMULATION_BASE_DIR)

# ==================== CONFIG ====================

# Name of the scenario set (appended to all output filenames so different sets
# of scenarios don't overwrite each other).  Must match SET_NAME in
# plot_dp_prep_summary.py when you run the plots.
SET_NAME = "set2"

# Scenario folder names under results/runs/.  Edit this list together
# with SET_NAME when switching to a new set.
#
# set1 (DoxyPEP expansion: 6x / 12x / 18x and base case):
#   Jun2026_S0_hi, Jun2026_S14_hi, Jun2026_S32_hi, Jun2026_S35_hi
#
# set2 (full DoxyPEP intensity sweep, baseline -> 20x in intensity order):
#   S0, S2, S6, S14, S15, S3, S32, S33, S34, S35, S16
SCENARIOS = [
    "Jun2026_S0_hi",    # Status Quo
    "Jun2026_S2_hi",    # 2x DP
    "Jun2026_S6_hi",    # 4x DP
    "Jun2026_S14_hi",   # 6x DP
    "Jun2026_S15_hi",   # 8x DP
    "Jun2026_S3_hi",    # 10x DP
    "Jun2026_S32_hi",   # 12x DP
    "Jun2026_S33_hi",   # 14x DP
    "Jun2026_S34_hi",   # 16x DP
    "Jun2026_S35_hi",   # 18x DP
    "Jun2026_S16_hi",   # 20x DP
]
# Combined Dx+DP scenarios (S36-S44) are intentionally excluded here: this
# summary isolates the pure DoxyPEP intensity sweep (DP vs PrEP uptake).

# Input glob patterns (yearly bootstrap CI files from compute_ci.py)
DP_GLOB = "on_dp_total*_yr.csv"
PREP_GLOB = "on_prep*_yr.csv"

# Single combined output file (all scenarios in wide format).
OUT_FILE = os.path.join(SCENARIO_REASONS_RESULTS_DIR, f"dp_prep_summary_{SET_NAME}.csv")

# Column names in the input CI files
COL_YEAR = "Year"
COL_MEAN = "Mean"
COL_LB = "LowerBound"
COL_UB = "UpperBound"


# ==================== HELPERS ====================

def find_one(folder: str, pattern: str, scenario: str) -> Optional[str]:
    """Glob `pattern` in `folder` and pick the best match.

    Prefer a filename that contains the scenario name; otherwise fall back
    to the first match.  Returns None if nothing matches.
    """
    matches = sorted(glob.glob(os.path.join(folder, pattern)))
    if not matches:
        return None
    preferred = [m for m in matches if scenario in os.path.basename(m)]
    return preferred[0] if preferred else matches[0]


def load_ci(path: str) -> pd.DataFrame:
    """Load a bootstrap CI CSV and verify the required columns are present."""
    df = pd.read_csv(path)
    df.columns = df.columns.str.strip()
    required = [COL_YEAR, COL_MEAN, COL_LB, COL_UB]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"{path} is missing required columns {missing}. "
            f"Found: {df.columns.tolist()}"
        )
    return df[required].copy()


def build_scenario_frame(scenario: str) -> Optional[pd.DataFrame]:
    """Return the per-scenario summary DataFrame, or None if inputs are missing.

    The returned frame has a leading `scenario` column followed by the same
    columns used in the combined output.
    """
    folder = os.path.join(SIMULATION_BASE_DIR, scenario)
    if not os.path.isdir(folder):
        print(f"  [skip] {scenario}: folder not found ({folder})")
        return None

    dp_path = find_one(folder, DP_GLOB, scenario)
    prep_path = find_one(folder, PREP_GLOB, scenario)
    if dp_path is None:
        print(f"  [skip] {scenario}: no file matching {DP_GLOB} in {folder}")
        return None
    if prep_path is None:
        print(f"  [skip] {scenario}: no file matching {PREP_GLOB} in {folder}")
        return None

    dp = load_ci(dp_path).rename(columns={
        COL_MEAN: "avg_dp_user",
        COL_UB: "dp_ub",
        COL_LB: "dp_lb",
    })
    prep = load_ci(prep_path).rename(columns={
        COL_MEAN: "avg_prep_user",
        COL_UB: "prep_ub",
        COL_LB: "prep_lb",
    })

    merged = dp.merge(prep, on=COL_YEAR, how="outer").sort_values(COL_YEAR)

    # Percentage of PrEP users who are also on DoxyPEP.  NaN if prep == 0.
    prep_users = merged["avg_prep_user"].replace(0, np.nan)
    merged["pct_dp_over_prep"] = (merged["avg_dp_user"] / prep_users) * 100.0
    merged["pct_dp_over_prep"] = merged["pct_dp_over_prep"].replace(
        [np.inf, -np.inf], np.nan
    )

    out = merged.rename(columns={COL_YEAR: "year"})
    out.insert(0, "scenario", scenario)
    out = out[
        [
            "scenario", "year",
            "avg_dp_user", "dp_ub", "dp_lb",
            "avg_prep_user", "prep_ub", "prep_lb",
            "pct_dp_over_prep",
        ]
    ]

    print(f"  [ok]   {scenario}: {len(out)} rows")
    print(f"           dp:   {os.path.basename(dp_path)}")
    print(f"           prep: {os.path.basename(prep_path)}")
    return out


# ==================== MAIN ====================

def main() -> None:
    # CLI override: any positional args replace the SCENARIOS list
    scenarios = sys.argv[1:] if len(sys.argv) > 1 else SCENARIOS
    if not scenarios:
        print("No scenarios specified. Edit the SCENARIOS list at the top "
              "or pass folder names as positional arguments.")
        sys.exit(1)

    print(f"SIMULATION_BASE_DIR = {SIMULATION_BASE_DIR}")
    print(f"OUT_FILE            = {OUT_FILE}")
    print(f"Scenarios ({len(scenarios)}): {scenarios}\n")

    frames = []
    for scenario in scenarios:
        df = build_scenario_frame(scenario)
        if df is not None:
            frames.append(df)

    if not frames:
        print("\nNo scenarios produced data; nothing to write.")
        sys.exit(1)

    # Pivot to wide format: year on rows, scenario-prefixed metric columns.
    # Preserves the order of scenarios as listed in SCENARIOS.
    wide_blocks = []
    for df in frames:
        sc = df["scenario"].iloc[0]
        block = df.drop(columns=["scenario"]).set_index("year")
        block.columns = [f"{sc}_{c}" for c in block.columns]
        wide_blocks.append(block)
    wide = pd.concat(wide_blocks, axis=1).reset_index()

    os.makedirs(os.path.dirname(OUT_FILE), exist_ok=True)
    wide.to_csv(OUT_FILE, index=False)

    print(
        f"\nDone. Wrote {len(wide)} rows × {len(wide.columns)} cols from "
        f"{len(frames)}/{len(scenarios)} scenario(s) -> {OUT_FILE}"
    )
    if len(frames) < len(scenarios):
        sys.exit(1)


if __name__ == "__main__":
    main()
