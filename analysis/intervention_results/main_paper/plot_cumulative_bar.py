#!/usr/bin/env python3
"""
Bar plot of cumulative early syphilis incident cases by scenario.

Reads cumulative bootstrap CI files produced by compute_ci.py
(its infection pass writes the cumul_* files):
    results/runs/<SCENARIO>/cumul_new_early_infect_total_<SCENARIO>_yr.csv

Each bar shows the cumulative early-infection count at CUMUL_REFERENCE_YEAR
(or the last available year when None) with 95% CI error bars and a bold
mean-count annotation above each bar.  Bar colour encodes the intervention
category using an Excel-style palette.
"""

import os
import re
import sys
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import PROJECT_ROOT, RUNS_DIR, SCENARIO_COMPARISON_RESULTS_DIR

# ==================== SHARED CONFIGURATION ====================

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

try:
    import plot_config as pc
    SIMULATION_BASE_DIR = pc.SIMULATION_BASE_DIR
    OUTPUT_DIR = getattr(
        pc,
        "SCENARIO_COMPARISON_OUTPUT_DIR",
        str(SCENARIO_COMPARISON_RESULTS_DIR),
    )
    DPI = pc.DPI
    SAVE_FORMAT = pc.SAVE_FORMAT
except ImportError:
    SIMULATION_BASE_DIR = str(RUNS_DIR)
    OUTPUT_DIR = str(SCENARIO_COMPARISON_RESULTS_DIR)
    DPI = 150
    SAVE_FORMAT = "png"

# If a relative path slipped through, resolve it against the project root.
if not os.path.isabs(SIMULATION_BASE_DIR):
    SIMULATION_BASE_DIR = os.path.join(PROJECT_ROOT, SIMULATION_BASE_DIR)
if not os.path.isabs(OUTPUT_DIR):
    OUTPUT_DIR = os.path.join(PROJECT_ROOT, OUTPUT_DIR)

# ==================== BAR PLOT CONFIGURATION ====================

# Year at which to read the cumulative total.
# Set to None to use the last available year in the file.
CUMUL_REFERENCE_YEAR: Optional[int] = 2035

# Cumulative file prefix added by compute_ci.py
CUMULATIVE_FILE_PREFIX = "cumul_"
COL_EARLY = "new_early_infect_total"

# Bootstrap CI column names
CI_COL_YEAR = "Year"
CI_COL_MEAN = "Mean"
CI_COL_LB   = "LowerBound"
CI_COL_UB   = "UpperBound"

# ---- Intervention category order ----
# Bars are displayed in this order left-to-right.
# Categories with no assigned scenarios are silently skipped.
CATEGORY_ORDER: List[str] = [
    "Status Quo",
    "Diagnosis Expansion",
    "DoxyPEP Expansion",
    "Combined strategies",
    "Targeted Strategies",
]

# ---- Scenario → category mapping ----
# Each key is a folder name under results/runs/.
# Within each category, bars appear in the order listed here.
SCENARIO_CATEGORY: Dict[str, str] = {
    # Status Quo
    "Jun2026_S0_hi":  "Status Quo",
    # Diagnosis Expansion (population-wide)
    "Jun2026_S4_hi":  "Diagnosis Expansion",   # 1.1x Dx
    "Jun2026_S29_hi": "Diagnosis Expansion",   # 1.2x Dx
    "Jun2026_S5_hi":  "Diagnosis Expansion",   # 1.3x Dx
    # DoxyPEP Expansion (population-wide)
    "Jun2026_S14_hi": "DoxyPEP Expansion",     # 6x DP
    "Jun2026_S32_hi": "DoxyPEP Expansion",     # 12x DP
    "Jun2026_S35_hi": "DoxyPEP Expansion",     # 18x DP
    # Combined (Dx + DoxyPEP)
    "Jun2026_S36_hi": "Combined strategies",              # 1.1x Dx + 6x DP
    "Jun2026_S37_hi": "Combined strategies",              # 1.1x Dx + 12x DP
    "Jun2026_S38_hi": "Combined strategies",              # 1.1x Dx + 18x DP
    "Jun2026_S39_hi": "Combined strategies",              # 1.2x Dx + 6x DP
    "Jun2026_S40_hi": "Combined strategies",              # 1.2x Dx + 12x DP
    "Jun2026_S41_hi": "Combined strategies",              # 1.2x Dx + 18x DP
    "Jun2026_S42_hi": "Combined strategies",              # 1.3x Dx + 6x DP
    "Jun2026_S43_hi": "Combined strategies",              # 1.3x Dx + 12x DP
    "Jun2026_S44_hi": "Combined strategies",              # 1.3x Dx + 18x DP
    # Targeted Strategies (intervention targeted to est./new sub-populations)
    "Jun2026_S7_hi":  "Targeted Strategies",  # 1.3x Dx (est.)
    "Jun2026_S27_hi": "Targeted Strategies",  # 1.3x Dx (new)
    "Jun2026_S20_hi": "Targeted Strategies",  # 18x DP  (est.)
    "Jun2026_S28_hi": "Targeted Strategies",  # 18x DP  (new)
    # NOTE: age-targeted DoxyPEP S45/S46/S47 belong to the young-adults paper
    # (600-iter young set) and are excluded from the previous-paper bar chart.
}

# ---- Human-readable x-axis label for each scenario ----
# Key can be a short code ("S0") or the full folder name.
# Full folder name takes precedence if both are present.
SCENARIO_LABEL_MAP: Dict[str, str] = {
    "S0":  "Status Quo",
    "S1":  "2x Dx",
    "S2":  "2x DP",
    "S3":  "10x DP",
    "S4":  "1.1x Dx",
    "S5":  "1.3x Dx",
    "S6":  "4x DP",
    "S7":  "1.3x Dx\n(EIC)",
    "S8":  "4x DP\n(EIC)",
    "S11": "2x DP\n(EIC)",
    "S13": "20x DP\n(18-24)",
    "S14": "6x DP",
    "S15": "8x DP",
    "S16": "20x DP",
    "S17": "15x DP",
    "S18": "DP (15-18)",
    "S19": "20x DP\n(15-24)",
    "S20": "18x DP\n(EIC)",
    "S21": "DP (15-24)",
    "S22": "DP (18-24)",
    "S23": "DP (15-18)",
    "S24": "13x DP",
    "S25": "20x DP\n(15-18)",
    "S26": "No DP",
    "S27": "1.3x Dx\n(not-EIC)",
    "S28": "18x DP\n(not-EIC)",
    "S29": "1.2x Dx",
    "S30": "1.4x Dx",
    "S31": "1.5x Dx",
    "S32": "12x DP",
    "S33": "14x DP",
    "S34": "16x DP",
    "S35": "18x DP",
    "S36": "1.1x Dx\n+6x DP",
    "S37": "1.1x Dx\n+12x DP",
    "S38": "1.1x Dx\n+18x DP",
    "S39": "1.2x Dx\n+6x DP",
    "S40": "1.2x Dx\n+12x DP",
    "S41": "1.2x Dx\n+18x DP",
    "S42": "1.3x Dx\n+6x DP",
    "S43": "1.3x Dx\n+12x DP",
    "S44": "1.3x Dx\n+18x DP",
    "S45": "2x DP budget\nto 18-24",
    "S46": "4x DP budget\nto 18-24",
    "S47": "6x DP budget\nto 18-24",
}

# ---- Excel-style colour palette per category ----
CATEGORY_COLORS: Dict[str, str] = {
    "Status Quo":          "#A5A5A5",   # Excel grey
    "Diagnosis Expansion": "#4472C4",   # Excel blue
    "DoxyPEP Expansion":   "#FFC000",   # Excel gold/yellow
    "Combined strategies":            "#70AD47",   # Excel green
    "Targeted Strategies":"#ED7D31",   # Excel orange
}

# ---- Figure layout ----
FIGURE_WIDTH  = 18
FIGURE_HEIGHT = 6
BAR_WIDTH     = 0.6
ANNOT_FONTSIZE      = 11
AXIS_LABEL_FONTSIZE = 13
TITLE_FONTSIZE      = 14

# ==================== HELPER FUNCTIONS ====================


def _find_cumul_ci_file(scenario_folder: str, metric: str) -> Optional[str]:
    """Return path to cumul_<metric>_<scenario>_yr.csv, or None if absent."""
    path = os.path.join(
        SIMULATION_BASE_DIR, scenario_folder,
        f"{CUMULATIVE_FILE_PREFIX}{metric}_{scenario_folder}_yr.csv",
    )
    return path if os.path.isfile(path) else None


def _load_cumul_ci(csv_path: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load (years, mean, lb, ub) from a cumulative CI CSV."""
    df = pd.read_csv(csv_path)
    required = [CI_COL_YEAR, CI_COL_MEAN, CI_COL_LB, CI_COL_UB]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns {missing} in {csv_path}. Found: {df.columns.tolist()}")
    return (
        df[CI_COL_YEAR].to_numpy(),
        df[CI_COL_MEAN].to_numpy(),
        df[CI_COL_LB].to_numpy(),
        df[CI_COL_UB].to_numpy(),
    )


def _extract_code(name: str) -> Optional[str]:
    match = re.search(r"(S\d+)", name)
    return match.group(1) if match else None


def _bar_label(scenario_folder: str) -> str:
    """Return the x-axis tick label for a scenario."""
    if scenario_folder in SCENARIO_LABEL_MAP:
        return SCENARIO_LABEL_MAP[scenario_folder]
    code = _extract_code(scenario_folder)
    if code and code in SCENARIO_LABEL_MAP:
        return SCENARIO_LABEL_MAP[code]
    return code or scenario_folder


def _get_year_range(
    scenario_folders: List[str], metric: str
) -> Tuple[Optional[int], Optional[int]]:
    """
    Return (first_year, last_year) from the first loadable cumulative CI file.
    Returns (None, None) if no file can be read.
    """
    for sf in scenario_folders:
        path = _find_cumul_ci_file(sf, metric)
        if path is None:
            continue
        try:
            years, *_ = _load_cumul_ci(path)
            if len(years) > 0:
                return int(years[0]), int(years[-1])
        except Exception:
            continue
    return None, None


def _get_cumul_value(
    scenario_folder: str, metric: str
) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """
    Return (mean, lb, ub) at CUMUL_REFERENCE_YEAR, or last row if None.
    Returns (None, None, None) on missing file or parse error.
    """
    path = _find_cumul_ci_file(scenario_folder, metric)
    if path is None:
        print(f"  Warning: cumulative CI file not found for {scenario_folder} / {metric}")
        return None, None, None
    try:
        years, mean, lb, ub = _load_cumul_ci(path)
    except Exception as exc:
        print(f"  Warning: could not read {path}: {exc}")
        return None, None, None

    if CUMUL_REFERENCE_YEAR is not None:
        idx = np.where(years == CUMUL_REFERENCE_YEAR)[0]
        row = idx[0] if len(idx) > 0 else -1
        if len(idx) == 0:
            print(f"  Warning: year {CUMUL_REFERENCE_YEAR} not in {path}; using last row.")
    else:
        row = -1

    return float(mean[row]), float(lb[row]), float(ub[row])


# ==================== MAIN ====================


def main() -> None:
    # Build ordered scenario list (by category order, then insertion order within each)
    ordered_scenarios: List[str] = []
    for cat in CATEGORY_ORDER:
        for sf, c in SCENARIO_CATEGORY.items():
            if c == cat:
                ordered_scenarios.append(sf)

    if not ordered_scenarios:
        print("No scenarios assigned in SCENARIO_CATEGORY. Please edit the script.")
        sys.exit(1)

    # Load early-infection cumulative data. SYPHILIS_BAR_SUFFIX targets a
    # transmission-intensity variant (e.g. "extrahi" for the 0.088 runs / Fig S16)
    # while keeping the _hi keys for category and label lookup.
    bar_suffix = os.environ.get("SYPHILIS_BAR_SUFFIX", "hi")

    def _variant(sf: str) -> str:
        return sf[:-2] + bar_suffix if sf.endswith("_hi") else sf

    early_data: Dict[str, Tuple[Optional[float], Optional[float], Optional[float]]] = {
        sf: _get_cumul_value(_variant(sf), COL_EARLY) for sf in ordered_scenarios
    }

    if all(v[0] is None for v in early_data.values()):
        print(
            "No cumulative CI data found for any scenario.\n"
            "Ensure compute_ci.py (infection pass) was run."
        )
        sys.exit(1)

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    timestamp = datetime.now().strftime("%b%d%Y%H%M")

    # Derive actual year range from the data for use in the title
    first_year, last_year = _get_year_range(ordered_scenarios, COL_EARLY)
    if CUMUL_REFERENCE_YEAR is not None:
        last_year = CUMUL_REFERENCE_YEAR
    year_range_str = (
        f"{first_year}\u2013{last_year}"   # en-dash
        if first_year is not None and last_year is not None
        else "simulation period"
    )

    # ==================== FIGURE ====================
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTH, FIGURE_HEIGHT))

    bar_positions = np.arange(len(ordered_scenarios), dtype=float)
    max_ub = 0.0

    for pos, sf in zip(bar_positions, ordered_scenarios):
        cat   = SCENARIO_CATEGORY.get(sf, CATEGORY_ORDER[0])
        color = CATEGORY_COLORS.get(cat, "#999999")
        mean, lb, ub = early_data[sf]

        if mean is None:
            ax.bar(pos, 0, width=BAR_WIDTH, color=color, alpha=0.4,
                   edgecolor="white", linewidth=0.8)
            ax.text(pos, 1, "N/A", ha="center", va="bottom",
                    fontsize=ANNOT_FONTSIZE - 1, color="grey")
            continue

        err_lo = mean - lb
        err_hi = ub - mean

        ax.bar(
            pos, mean,
            width=BAR_WIDTH,
            color=color,
            alpha=0.88,
            edgecolor="white",
            linewidth=0.8,
            zorder=2,
        )
        ax.errorbar(
            pos, mean,
            yerr=[[err_lo], [err_hi]],
            fmt="none",
            color="#333333",
            capsize=5,
            capthick=1.4,
            linewidth=1.4,
            zorder=3,
        )

        # Bold mean-count annotation above the upper CI whisker
        annotation_y = ub + (ub - lb) * 0.06
        ax.text(
            pos, annotation_y,
            f"{mean:,.0f}",
            ha="center", va="bottom",
            fontsize=ANNOT_FONTSIZE,
            fontweight="bold",
            zorder=4,
        )

        max_ub = max(max_ub, ub)

    # ---- Axes formatting ----
    bar_labels = [_bar_label(sf) for sf in ordered_scenarios]
    ax.set_xticks(bar_positions)
    ax.set_xticklabels(bar_labels, fontsize=9, ha="center")
    ax.set_ylabel("Cumulative early syphilis infections", fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_title(
        f"Cumulative Early Syphilis Infections ({year_range_str})",
        fontsize=TITLE_FONTSIZE, pad=10,
    )
    ax.set_xlim(-0.6, len(ordered_scenarios) - 0.4)
    ax.set_ylim(0, max_ub * 1.22 if max_ub > 0 else 1)
    ax.grid(axis="y", alpha=0.35, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # ---- Legend: one patch per category (only categories present in data) ----
    present_cats = dict.fromkeys(
        SCENARIO_CATEGORY[sf] for sf in ordered_scenarios
        if sf in SCENARIO_CATEGORY
    )
    legend_patches = [
        mpatches.Patch(
            facecolor=CATEGORY_COLORS.get(cat, "#999999"),
            alpha=0.88,
            label=cat,
        )
        for cat in CATEGORY_ORDER if cat in present_cats
    ]
    ax.legend(
        handles=legend_patches,
        loc="upper right",
        fontsize=12,
        framealpha=0.9,
        title="Intervention type",
        title_fontsize=12,
    )

    plt.tight_layout()

    suffix_tag = "" if bar_suffix == "hi" else f"{bar_suffix}_"
    output_file = os.path.join(
        OUTPUT_DIR,
        f"cumulative_early_bar_{suffix_tag}{timestamp}.{SAVE_FORMAT}",
    )
    fig.savefig(output_file, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    print(f"Saved bar plot to: {output_file}")

    plt.show()


if __name__ == "__main__":
    main()
