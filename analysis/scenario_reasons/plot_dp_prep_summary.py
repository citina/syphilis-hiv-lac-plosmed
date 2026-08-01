#!/usr/bin/env python3
"""
plot_dp_prep_summary.py

Reads the wide-format combined CSV produced by generate_dp_prep_summary.py
and creates three figures plus one snapshot table, all saved alongside the
input:

1. dp_users_by_scenario.png
   DoxyPEP user count over time per scenario, with shaded 95% CI band AND
   capped error bars at each year.  Capped error bars are used because the
   bootstrap CIs on aggregate counts are very tight (often <1% of the mean)
   and continuous shaded bands alone are invisible.

2. prep_users_by_scenario.png
   PrEP user count over time per scenario, same style as plot 1.

3. pct_dp_over_prep_by_scenario.png
   Line plot of pct_dp_over_prep over time per scenario.  Colour encodes
   scenario.  A reference line at 100% is drawn for context (DP users
   equalling PrEP users).

4. dp_prep_pct_<SNAPSHOT_YEAR>.csv
   Per-scenario snapshot for a single year.  Columns:
       scenario, scenario_name, dp, prep, pct

Input:  results/processed/scenario_reasons/dp_prep_summary_<SET_NAME>.csv
Output: results/processed/scenario_reasons/<name>.{png,csv}

Run:    python3 plot_dp_prep_summary.py
"""

import os
import re
import sys
from typing import Dict, List, Optional

import matplotlib.pyplot as plt
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import SCENARIO_REASONS_RESULTS_DIR

# ==================== PATHS ====================
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_RESULTS_DIR = str(SCENARIO_REASONS_RESULTS_DIR)

# Name of the scenario set (must match SET_NAME in generate_dp_prep_summary.py).
# All input/output filenames are suffixed with this so different sets don't
# overwrite each other's artifacts.
SET_NAME = "set2"

INPUT_CSV = os.path.join(_RESULTS_DIR, f"dp_prep_summary_{SET_NAME}.csv")
PLOT_DP_FILE = os.path.join(_RESULTS_DIR, f"dp_users_by_scenario_{SET_NAME}.png")
PLOT_PREP_FILE = os.path.join(_RESULTS_DIR, f"prep_users_by_scenario_{SET_NAME}.png")
PLOT_PCT_FILE = os.path.join(_RESULTS_DIR, f"pct_dp_over_prep_by_scenario_{SET_NAME}.png")

# Snapshot table (one row per scenario for a single year).
SNAPSHOT_YEAR = 2035
SNAPSHOT_FILE = os.path.join(_RESULTS_DIR, f"dp_prep_pct_{SNAPSHOT_YEAR}_{SET_NAME}.csv")

# ==================== CONFIG ====================

# Restrict the x-axis on every plot to this range.  None = no limit.
YEAR_START: Optional[int] = 2027
YEAR_END:   Optional[int] = 2035

FIGURE_SIZE_USERS = (11, 6.5)
FIGURE_SIZE_PCT   = (10, 6)

DPI = 150
SAVE_FORMAT = "png"
LINE_WIDTH = 2
MARKER_SIZE = 5
CI_ALPHA = 0.18        # shaded CI band (often invisibly thin; bars below carry the load)
ERRORBAR_CAPSIZE = 4   # cap size for the error bars at each year
ERRORBAR_CAPTHICK = 1.3
REF_LINE_PCT = 100.0   # horizontal reference at 100% in the pct plot

# Map S-code (e.g. "S14") to a human-readable legend label. Folder-name
# matches (e.g. "Jun2026_S14_hi") also work and take precedence.
SCENARIO_LABEL_MAP: Dict[str, str] = {
    "S0":  "Status Quo",
    "S2":  "2x DP",
    "S6":  "4x DP",
    "S14": "6x DP",
    "S15": "8x DP",
    "S3":  "10x DP",
    "S32": "12x DP",
    "S33": "14x DP",
    "S34": "16x DP",
    "S35": "18x DP",
    "S16": "20x DP",
    "S20": "18x DP (EIC)",
    "S28": "18x DP (not-EIC)",
}

# Column-name suffixes (must match generate_dp_prep_summary.py)
SFX_DP_MEAN   = "_avg_dp_user"
SFX_DP_UB     = "_dp_ub"
SFX_DP_LB     = "_dp_lb"
SFX_PREP_MEAN = "_avg_prep_user"
SFX_PREP_UB   = "_prep_ub"
SFX_PREP_LB   = "_prep_lb"
SFX_PCT       = "_pct_dp_over_prep"

_ALL_SUFFIXES = (
    SFX_DP_MEAN, SFX_DP_UB, SFX_DP_LB,
    SFX_PREP_MEAN, SFX_PREP_UB, SFX_PREP_LB,
    SFX_PCT,
)


# ==================== HELPERS ====================

def discover_scenarios(columns: List[str]) -> List[str]:
    """Return the unique scenario names (column prefixes) in column order."""
    seen: List[str] = []
    seen_set = set()
    for col in columns:
        if col == "year":
            continue
        for sfx in _ALL_SUFFIXES:
            if col.endswith(sfx):
                sc = col[: -len(sfx)]
                if sc not in seen_set:
                    seen.append(sc)
                    seen_set.add(sc)
                break
    return seen


def label_for(scenario: str) -> str:
    """Human-readable legend label for a scenario folder name."""
    if scenario in SCENARIO_LABEL_MAP:
        return SCENARIO_LABEL_MAP[scenario]
    match = re.search(r"(S\d+)", scenario)
    code = match.group(1) if match else None
    if code and code in SCENARIO_LABEL_MAP:
        return SCENARIO_LABEL_MAP[code]
    return code or scenario


def assign_colors(n: int) -> List[tuple]:
    """Return n distinct colours from matplotlib's tab10."""
    cmap = plt.get_cmap("tab10")
    return [cmap(i % cmap.N) for i in range(n)]


def filter_year_range(df: pd.DataFrame) -> pd.DataFrame:
    """Restrict to the configured [YEAR_START, YEAR_END] window."""
    mask = pd.Series(True, index=df.index)
    if YEAR_START is not None:
        mask &= df["year"] >= YEAR_START
    if YEAR_END is not None:
        mask &= df["year"] <= YEAR_END
    return df[mask].reset_index(drop=True)


# ==================== PLOTS ====================

def _plot_metric(
    df: pd.DataFrame,
    scenarios: List[str],
    colors: List[tuple],
    *,
    mean_sfx: str,
    lb_sfx: str,
    ub_sfx: str,
    title: str,
    ylabel: str,
    out_path: str,
) -> str:
    """Generic per-metric plot: line + shaded band + capped error bars per year."""
    fig, ax = plt.subplots(figsize=FIGURE_SIZE_USERS)
    years = df["year"].values

    for sc, col in zip(scenarios, colors):
        mean = df[sc + mean_sfx].values
        lb = df[sc + lb_sfx].values
        ub = df[sc + ub_sfx].values

        # Shaded CI band (often invisibly narrow for aggregate counts).
        ax.fill_between(years, lb, ub, color=col, alpha=CI_ALPHA, zorder=2)

        # Mean line + capped error bars at each year.  Error bars stay visible
        # even when the band is too narrow to see, because their caps are
        # drawn in pixel units.
        ax.errorbar(
            years, mean,
            yerr=[mean - lb, ub - mean],
            color=col,
            linewidth=LINE_WIDTH,
            marker="o", markersize=MARKER_SIZE,
            capsize=ERRORBAR_CAPSIZE,
            capthick=ERRORBAR_CAPTHICK,
            elinewidth=1.0,
            label=label_for(sc),
            zorder=3,
        )

    ax.set_xlabel("Year", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=10, loc="upper left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_dp_users(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    return _plot_metric(
        df, scenarios, colors,
        mean_sfx=SFX_DP_MEAN, lb_sfx=SFX_DP_LB, ub_sfx=SFX_DP_UB,
        title="DoxyPEP users by scenario (mean, 95% CI)",
        ylabel="DoxyPEP user count",
        out_path=PLOT_DP_FILE,
    )


def plot_prep_users(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    return _plot_metric(
        df, scenarios, colors,
        mean_sfx=SFX_PREP_MEAN, lb_sfx=SFX_PREP_LB, ub_sfx=SFX_PREP_UB,
        title="PrEP users by scenario (mean, 95% CI)",
        ylabel="PrEP user count",
        out_path=PLOT_PREP_FILE,
    )


def plot_pct(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    """Plot pct_dp_over_prep over time, one line per scenario."""
    fig, ax = plt.subplots(figsize=FIGURE_SIZE_PCT)
    years = df["year"].values

    for sc, col in zip(scenarios, colors):
        pct = df[sc + SFX_PCT].values
        ax.plot(
            years, pct,
            color=col, linewidth=LINE_WIDTH,
            marker="o", markersize=MARKER_SIZE,
            label=label_for(sc),
        )
        # Annotate each year's value (1 decimal) in the scenario's colour.
        for x, y in zip(years, pct):
            if pd.notna(y):
                ax.annotate(
                    f"{y:.1f}%",
                    xy=(x, y),
                    xytext=(0, 6),
                    textcoords="offset points",
                    ha="center", va="bottom",
                    fontsize=8, fontweight="bold",
                    color=col,
                )

    if REF_LINE_PCT is not None:
        # Reference line kept on the plot but not added to the legend.
        ax.axhline(
            REF_LINE_PCT, color="grey", linestyle="--", linewidth=1, alpha=0.6,
        )

    ax.set_xlabel("Year", fontsize=12)
    ax.set_ylabel("DoxyPEP users / PrEP users (%)", fontsize=12)
    ax.set_title(
        "DoxyPEP users as a percentage of PrEP users by scenario",
        fontsize=14, fontweight="bold",
    )
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=9, loc="upper left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(PLOT_PCT_FILE, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    plt.close(fig)
    return PLOT_PCT_FILE


# ==================== SNAPSHOT TABLE ====================

def write_snapshot(df: pd.DataFrame, scenarios: List[str]) -> Optional[str]:
    """Write a one-row-per-scenario CSV for SNAPSHOT_YEAR.

    Columns: scenario (folder name), scenario_name (human-readable label),
             dp, prep, pct.
    """
    row_df = df[df["year"] == SNAPSHOT_YEAR]
    if row_df.empty:
        print(f"  [skip snapshot] year {SNAPSHOT_YEAR} not in {INPUT_CSV}")
        return None
    row = row_df.iloc[0]

    out = pd.DataFrame({
        "scenario":      scenarios,
        "scenario_name": [label_for(sc) for sc in scenarios],
        "dp":   [row[sc + SFX_DP_MEAN]   for sc in scenarios],
        "prep": [row[sc + SFX_PREP_MEAN] for sc in scenarios],
        "pct":  [row[sc + SFX_PCT]       for sc in scenarios],
    })
    out.to_csv(SNAPSHOT_FILE, index=False)
    return SNAPSHOT_FILE


# ==================== MAIN ====================

def main() -> None:
    if not os.path.isfile(INPUT_CSV):
        print(
            f"Input not found: {INPUT_CSV}\n"
            "Run generate_dp_prep_summary.py first."
        )
        sys.exit(1)

    df = pd.read_csv(INPUT_CSV)
    df.columns = df.columns.str.strip()
    if "year" not in df.columns:
        print(f"'year' column missing from {INPUT_CSV}")
        sys.exit(1)

    scenarios = discover_scenarios(df.columns.tolist())
    if not scenarios:
        print("No scenarios detected from column names.")
        sys.exit(1)

    colors = assign_colors(len(scenarios))

    print(f"Input:      {INPUT_CSV}")
    print(f"Scenarios:  {scenarios}")
    print(f"Labels:     {[label_for(s) for s in scenarios]}")
    print(f"Year range: {YEAR_START}-{YEAR_END}\n")

    df_filt = filter_year_range(df)

    os.makedirs(_RESULTS_DIR, exist_ok=True)
    p1 = plot_dp_users(df_filt, scenarios, colors)
    print(f"  Wrote {p1}")
    p2 = plot_prep_users(df_filt, scenarios, colors)
    print(f"  Wrote {p2}")
    p3 = plot_pct(df_filt, scenarios, colors)
    print(f"  Wrote {p3}")
    # Snapshot table uses the unfiltered df so SNAPSHOT_YEAR can be any year
    # in the input, independent of the plot year window.
    p4 = write_snapshot(df, scenarios)
    if p4 is not None:
        print(f"  Wrote {p4}")


if __name__ == "__main__":
    main()
