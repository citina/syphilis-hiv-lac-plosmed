#!/usr/bin/env python3
"""
plot_diagnosis_summary.py

Reads the wide-format combined CSV produced by generate_diagnosis_summary.py
and creates three figures plus one snapshot table, all saved alongside the
input.

Time axis is calendar year-month parsed from the `year_month` column.  All
plots are limited to the intervention window [YM_START, YM_END].

1. diagnoses_by_scenario_<SET>.png
   Monthly new early-syphilis diagnoses (mean, 95% CI band, capped error
   bars).  Capped error bars are used because the bootstrap CIs are very
   tight relative to the y-axis range; the bands alone are often invisible.

2. prevalence_by_scenario_<SET>.png
   Monthly early-syphilis prevalence (sy_early_total), same style.

3. pct_diag_over_prev_by_scenario_<SET>.png
   Monthly detection percentage (diagnoses / prevalence * 100).  Annotated
   at Jan of each year for readability (276 monthly × N scenarios is too
   many points to annotate individually).

4. diagnosis_pct_<SNAPSHOT_YM>_<SET>.csv
   Per-scenario snapshot for one calendar month.  Columns:
       scenario, scenario_name, diagnoses, prevalence, pct

Input:  results/processed/scenario_reasons/diagnosis_summary_<SET_NAME>.csv
Output: results/processed/scenario_reasons/<name>.{png,csv}

Run:    python3 plot_diagnosis_summary.py
"""

import os
import re
import sys
from typing import Dict, List, Optional

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import SCENARIO_REASONS_RESULTS_DIR

# ==================== PATHS ====================
_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_RESULTS_DIR = str(SCENARIO_REASONS_RESULTS_DIR)

# Name of the scenario set (must match SET_NAME in generate_diagnosis_summary.py).
SET_NAME = "diag_main"

INPUT_CSV = os.path.join(_RESULTS_DIR, f"diagnosis_summary_{SET_NAME}.csv")
PLOT_DIAG_FILE = os.path.join(_RESULTS_DIR, f"diagnoses_by_scenario_{SET_NAME}.png")
PLOT_PREV_FILE = os.path.join(_RESULTS_DIR, f"prevalence_by_scenario_{SET_NAME}.png")
PLOT_PCT_FILE  = os.path.join(_RESULTS_DIR, f"pct_diag_over_prev_by_scenario_{SET_NAME}.png")

# Snapshot calendar months (format 'YYYY-MM').  One CSV is written per
# entry — e.g. a pre-intervention baseline (Dec 2026) and an end-of-sim
# snapshot (Dec 2035).
SNAPSHOT_YMS: List[str] = ["2027-01", "2035-12"]

# ==================== CONFIG ====================

# Restrict the x-axis on every plot to this calendar-month range (inclusive).
YM_START: Optional[str] = "2025-12"
YM_END:   Optional[str] = "2035-12"

FIGURE_SIZE_USERS = (12, 6.5)
FIGURE_SIZE_PCT   = (12, 6.5)

DPI = 150
SAVE_FORMAT = "png"
LINE_WIDTH = 1.6
MARKER_SIZE = 3
CI_ALPHA = 0.18
ERRORBAR_CAPSIZE = 3
ERRORBAR_CAPTHICK = 1.0

# Map S-code (e.g. "S4") to a human-readable legend label.
SCENARIO_LABEL_MAP: Dict[str, str] = {
    "S0":  "Status Quo",
    "S4":  "1.1x Dx",
    "S29": "1.2x Dx",
    "S5":  "1.3x Dx",
    "S7":  "1.3x Dx (EIC)",
    "S27": "1.3x Dx (not-EIC)",
    "S30": "1.4x Dx",
    "S31": "1.5x Dx",
}

# Column-name suffixes (must match generate_diagnosis_summary.py)
SFX_DIAG_MEAN = "_diagnoses"
SFX_DIAG_UB   = "_diag_ub"
SFX_DIAG_LB   = "_diag_lb"
SFX_PREV_MEAN = "_prevalence"
SFX_PREV_UB   = "_prev_ub"
SFX_PREV_LB   = "_prev_lb"
SFX_PCT       = "_pct_diag_over_prev"

_ALL_SUFFIXES = (
    SFX_DIAG_MEAN, SFX_DIAG_UB, SFX_DIAG_LB,
    SFX_PREV_MEAN, SFX_PREV_UB, SFX_PREV_LB,
    SFX_PCT,
)


# ==================== HELPERS ====================

def discover_scenarios(columns: List[str]) -> List[str]:
    """Return scenarios (column prefixes) in column order."""
    seen: List[str] = []
    seen_set = set()
    for col in columns:
        if col == "year_month":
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


def parse_year_month(s: pd.Series) -> pd.Series:
    """Parse 'YYYY-MM' strings to datetime (first of the month)."""
    return pd.to_datetime(s + "-01", format="%Y-%m-%d")


def filter_ym_range(df: pd.DataFrame) -> pd.DataFrame:
    """Restrict to [YM_START, YM_END]."""
    mask = pd.Series(True, index=df.index)
    if YM_START is not None:
        mask &= df["year_month"] >= YM_START
    if YM_END is not None:
        mask &= df["year_month"] <= YM_END
    return df[mask].reset_index(drop=True)


def _format_time_axis(ax: plt.Axes) -> None:
    """Year-ticks on the x-axis."""
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.xaxis.set_minor_locator(mdates.MonthLocator())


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
    """Mean line + shaded band + capped error bars at every January."""
    fig, ax = plt.subplots(figsize=FIGURE_SIZE_USERS)
    dates = parse_year_month(df["year_month"])

    # Indices of January rows (for error bar caps).  Caps at every month
    # would clutter the plot when there are ~108 months.
    jan_mask = dates.dt.month == 1
    jan_idx = jan_mask[jan_mask].index.tolist()
    jan_dates = dates.iloc[jan_idx]

    for sc, col in zip(scenarios, colors):
        mean = df[sc + mean_sfx].values
        lb = df[sc + lb_sfx].values
        ub = df[sc + ub_sfx].values

        # Shaded CI band (continuous over all months).
        ax.fill_between(dates, lb, ub, color=col, alpha=CI_ALPHA, zorder=2)

        # Mean line (no marker — too dense with monthly data).
        ax.plot(
            dates, mean,
            color=col, linewidth=LINE_WIDTH,
            label=label_for(sc),
            zorder=3,
        )

        # Capped error bars only at Jan of each year (readable).
        jan_mean = pd.Series(mean).iloc[jan_idx].values
        jan_lb = pd.Series(lb).iloc[jan_idx].values
        jan_ub = pd.Series(ub).iloc[jan_idx].values
        ax.errorbar(
            jan_dates, jan_mean,
            yerr=[jan_mean - jan_lb, jan_ub - jan_mean],
            fmt="o", color=col,
            markersize=MARKER_SIZE + 1,
            capsize=ERRORBAR_CAPSIZE,
            capthick=ERRORBAR_CAPTHICK,
            elinewidth=1.0,
            zorder=4,
        )

    ax.set_xlabel("Year-month", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    _format_time_axis(ax)
    ax.legend(fontsize=10, loc="upper left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(out_path, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_diagnoses(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    return _plot_metric(
        df, scenarios, colors,
        mean_sfx=SFX_DIAG_MEAN, lb_sfx=SFX_DIAG_LB, ub_sfx=SFX_DIAG_UB,
        title="New early-syphilis diagnoses by scenario (monthly, mean + 95% CI)",
        ylabel="New diagnoses per month",
        out_path=PLOT_DIAG_FILE,
    )


def plot_prevalence(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    return _plot_metric(
        df, scenarios, colors,
        mean_sfx=SFX_PREV_MEAN, lb_sfx=SFX_PREV_LB, ub_sfx=SFX_PREV_UB,
        title="Early-syphilis prevalence by scenario (monthly stock, mean + 95% CI)",
        ylabel="Current early-syphilis cases",
        out_path=PLOT_PREV_FILE,
    )


def plot_pct(df: pd.DataFrame, scenarios: List[str], colors: List[tuple]) -> str:
    """Monthly detection percentage line plot; annotate Jan of each year."""
    fig, ax = plt.subplots(figsize=FIGURE_SIZE_PCT)
    dates = parse_year_month(df["year_month"])
    jan_mask = dates.dt.month == 1
    jan_idx = jan_mask[jan_mask].index.tolist()
    jan_dates = dates.iloc[jan_idx]

    for sc, col in zip(scenarios, colors):
        pct = df[sc + SFX_PCT].values
        ax.plot(
            dates, pct,
            color=col, linewidth=LINE_WIDTH,
            label=label_for(sc),
        )
        # Annotate each January in the scenario's colour.
        jan_pct = pd.Series(pct).iloc[jan_idx].values
        for x, y in zip(jan_dates, jan_pct):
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

    ax.set_xlabel("Year-month", fontsize=12)
    ax.set_ylabel("Diagnoses / prevalence (%)", fontsize=12)
    ax.set_title(
        "Monthly detection rate: diagnoses as % of early-syphilis prevalence",
        fontsize=14, fontweight="bold",
    )
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    _format_time_axis(ax)
    ax.legend(fontsize=10, loc="upper left", framealpha=0.9)
    fig.tight_layout()
    fig.savefig(PLOT_PCT_FILE, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    plt.close(fig)
    return PLOT_PCT_FILE


# ==================== SNAPSHOT TABLE ====================

def write_snapshot(
    df: pd.DataFrame,
    scenarios: List[str],
    ym: str,
) -> Optional[str]:
    """Write a per-scenario snapshot CSV for the calendar month `ym`."""
    row_df = df[df["year_month"] == ym]
    if row_df.empty:
        print(f"  [skip snapshot] year_month {ym} not in {INPUT_CSV}")
        return None
    row = row_df.iloc[0]

    out = pd.DataFrame({
        "scenario":      scenarios,
        "scenario_name": [label_for(sc) for sc in scenarios],
        "diagnoses":     [row[sc + SFX_DIAG_MEAN] for sc in scenarios],
        "prevalence":    [row[sc + SFX_PREV_MEAN] for sc in scenarios],
        "pct":           [row[sc + SFX_PCT]       for sc in scenarios],
    })
    out_path = os.path.join(_RESULTS_DIR, f"diagnosis_pct_{ym}_{SET_NAME}.csv")
    out.to_csv(out_path, index=False)
    return out_path


# ==================== MAIN ====================

def main() -> None:
    if not os.path.isfile(INPUT_CSV):
        print(
            f"Input not found: {INPUT_CSV}\n"
            "Run generate_diagnosis_summary.py first."
        )
        sys.exit(1)

    df = pd.read_csv(INPUT_CSV, dtype={"year_month": str})
    df.columns = df.columns.str.strip()
    if "year_month" not in df.columns:
        print(f"'year_month' column missing from {INPUT_CSV}")
        sys.exit(1)

    scenarios = discover_scenarios(df.columns.tolist())
    if not scenarios:
        print("No scenarios detected from column names.")
        sys.exit(1)

    colors = assign_colors(len(scenarios))

    print(f"Input:        {INPUT_CSV}")
    print(f"Scenarios:    {scenarios}")
    print(f"Labels:       {[label_for(s) for s in scenarios]}")
    print(f"Window:       {YM_START} .. {YM_END}")
    print(f"Snapshots:    {SNAPSHOT_YMS}\n")

    df_filt = filter_ym_range(df)

    os.makedirs(_RESULTS_DIR, exist_ok=True)
    p1 = plot_diagnoses(df_filt, scenarios, colors)
    print(f"  Wrote {p1}")
    p2 = plot_prevalence(df_filt, scenarios, colors)
    print(f"  Wrote {p2}")
    p3 = plot_pct(df_filt, scenarios, colors)
    print(f"  Wrote {p3}")
    # Snapshots use unfiltered df so a SNAPSHOT_YM can lie outside the
    # plot window (e.g. a 2026-12 baseline when plots start in 2027).
    for ym in SNAPSHOT_YMS:
        path = write_snapshot(df, scenarios, ym)
        if path is not None:
            print(f"  Wrote {path}")


if __name__ == "__main__":
    main()
