#!/usr/bin/env python3
"""
generate_diagnosis_summary.py

For each selected scenario, merge the MONTHLY bootstrap CI files for early
syphilis diagnoses and early syphilis prevalence (produced by compute_ci.py's
`diagnosis` pass), then concatenate all scenarios into ONE combined
wide-format CSV.

Inputs (per scenario folder under results/runs/):
    new_aware_early_total*.csv  — monthly bootstrap CI for new early
                                  diagnoses (flow)
    sy_early_total*.csv         — monthly bootstrap CI for early-syphilis
                                  prevalence (stock)
Each input file has columns: Month, Mean, LowerBound, UpperBound.

Output (wide format — year_month on rows, scenario-prefixed columns):
    results/processed/scenario_reasons/diagnosis_summary_<SET_NAME>.csv
with columns:
    year_month,
    <SCENARIO>_diagnoses, <SCENARIO>_diag_ub, <SCENARIO>_diag_lb,
    <SCENARIO>_prevalence, <SCENARIO>_prev_ub, <SCENARIO>_prev_lb,
    <SCENARIO>_pct_diag_over_prev
    ... (seven metric columns repeated per scenario, in SCENARIOS order)

`pct_diag_over_prev` = diagnoses / prevalence * 100
(monthly detection rate — fraction of currently-infected individuals
diagnosed this month). NaN when prevalence == 0.

`year_month` is a "YYYY-MM" string derived from the Month index:
    Month index 0  -> initial state, mapped to "2012-12"
    Month index 1  -> "2013-01"
    Month index M  -> 2013 + (M-1)//12, ((M-1)%12)+1

How to run:
    Edit the SCENARIOS / SET_NAME below, then:
        python3 generate_diagnosis_summary.py
    Or pass scenario folder names as positional arguments:
        python3 generate_diagnosis_summary.py Jun2026_S0_hi Jun2026_S5_hi

Prerequisite: run compute_ci.py first (its `diagnosis` pass bootstraps
new_aware_early_total and sy_early_total monthly) for every scenario listed here.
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

# Name of the scenario set (appended to all output filenames so different
# sets don't overwrite each other).  Must match SET_NAME in
# plot_diagnosis_summary.py when you run the plots.
SET_NAME = "diag_main"

# Scenario folder names under results/runs/.
#
# diag_main  (4 scenarios): S0, S4, S29, S5 — appendix Fig S3 (status quo + 1.1-1.3x)
# diag_sweep (6 scenarios): S0, S4, S29, S5, S30, S31 — full 1.0x..1.5x sweep
SCENARIOS = [
    "Jun2026_S0_hi",    # Status Quo  (1.0x)
    "Jun2026_S4_hi",    # 1.1x Dx
    "Jun2026_S29_hi",   # 1.2x Dx
    "Jun2026_S5_hi",    # 1.3x Dx
]
# Combined Dx+DP scenarios (S36-S44) are intentionally excluded here: this
# summary isolates the pure diagnosis-scale-up sweep (monthly detection rate
# vs early-syphilis prevalence), so mixing in DoxyPEP arms would confound it.

# Input glob patterns (monthly bootstrap CI files from compute_ci.py's
# `diagnosis` pass).
DIAG_GLOB = "new_aware_early_total*.csv"
PREV_GLOB = "sy_early_total*.csv"

# Single combined output file (all scenarios in wide format).
OUT_FILE = os.path.join(SCENARIO_REASONS_RESULTS_DIR, f"diagnosis_summary_{SET_NAME}.csv")

# Column names in the input CI files (monthly bootstrap output)
COL_MONTH = "Month"
COL_MEAN = "Mean"
COL_LB = "LowerBound"
COL_UB = "UpperBound"

# Simulation calendar anchor: Month index 1 corresponds to January 2013.
SIM_FIRST_YEAR = 2013


# ==================== HELPERS ====================

def find_one(folder: str, pattern: str, scenario: str) -> Optional[str]:
    """Glob `pattern` in `folder`, prefer files containing the scenario name.

    Patterns may match yearly outputs too (`*_yr.csv`); since we explicitly
    want the monthly variant, exclude files containing `_yr` in the name.
    """
    matches = sorted(
        m for m in glob.glob(os.path.join(folder, pattern))
        if "_yr" not in os.path.basename(m)
    )
    if not matches:
        return None
    preferred = [m for m in matches if scenario in os.path.basename(m)]
    return preferred[0] if preferred else matches[0]


def load_ci(path: str) -> pd.DataFrame:
    """Load a monthly bootstrap CI CSV and verify required columns."""
    df = pd.read_csv(path)
    df.columns = df.columns.str.strip()
    required = [COL_MONTH, COL_MEAN, COL_LB, COL_UB]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"{path} is missing required columns {missing}. "
            f"Found: {df.columns.tolist()}"
        )
    return df[required].copy()


def month_to_year_month(m: int) -> str:
    """Convert bootstrap Month index to a 'YYYY-MM' calendar label.

    Month index 0 is the pre-simulation initial state — mapped to the month
    just before SIM_FIRST_YEAR (Dec of SIM_FIRST_YEAR - 1).
    """
    if m == 0:
        return f"{SIM_FIRST_YEAR - 1:04d}-12"
    year = SIM_FIRST_YEAR + (m - 1) // 12
    month = ((m - 1) % 12) + 1
    return f"{year:04d}-{month:02d}"


def build_scenario_frame(scenario: str) -> Optional[pd.DataFrame]:
    """Return the per-scenario summary DataFrame, or None if inputs missing."""
    folder = os.path.join(SIMULATION_BASE_DIR, scenario)
    if not os.path.isdir(folder):
        print(f"  [skip] {scenario}: folder not found ({folder})")
        return None

    diag_path = find_one(folder, DIAG_GLOB, scenario)
    prev_path = find_one(folder, PREV_GLOB, scenario)
    if diag_path is None:
        print(f"  [skip] {scenario}: no monthly file matching {DIAG_GLOB} "
              f"in {folder}")
        return None
    if prev_path is None:
        print(f"  [skip] {scenario}: no monthly file matching {PREV_GLOB} "
              f"in {folder}")
        return None

    diag = load_ci(diag_path).rename(columns={
        COL_MEAN: "diagnoses",
        COL_UB: "diag_ub",
        COL_LB: "diag_lb",
    })
    prev = load_ci(prev_path).rename(columns={
        COL_MEAN: "prevalence",
        COL_UB: "prev_ub",
        COL_LB: "prev_lb",
    })

    merged = diag.merge(prev, on=COL_MONTH, how="outer").sort_values(COL_MONTH)

    # Monthly detection rate.  NaN when prevalence == 0.
    prev_users = merged["prevalence"].replace(0, np.nan)
    merged["pct_diag_over_prev"] = (merged["diagnoses"] / prev_users) * 100.0
    merged["pct_diag_over_prev"] = merged["pct_diag_over_prev"].replace(
        [np.inf, -np.inf], np.nan
    )

    # Convert Month integer to YYYY-MM string.
    merged["year_month"] = merged[COL_MONTH].astype(int).map(month_to_year_month)

    out = merged.copy()
    out.insert(0, "scenario", scenario)
    out = out[[
        "scenario", "year_month",
        "diagnoses", "diag_ub", "diag_lb",
        "prevalence", "prev_ub", "prev_lb",
        "pct_diag_over_prev",
    ]]

    print(f"  [ok]   {scenario}: {len(out)} rows")
    print(f"           diag: {os.path.basename(diag_path)}")
    print(f"           prev: {os.path.basename(prev_path)}")
    return out


# ==================== MAIN ====================

def main() -> None:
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

    # Pivot to wide format: year_month on rows, scenario-prefixed columns.
    wide_blocks = []
    for df in frames:
        sc = df["scenario"].iloc[0]
        block = df.drop(columns=["scenario"]).set_index("year_month")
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
