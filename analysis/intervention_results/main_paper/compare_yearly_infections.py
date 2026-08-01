#!/usr/bin/env python3
"""
User instructions:

- Purpose:
    Compare yearly infection counts for early and late syphilis across multiple scenarios.

- Data source:
    For each selected scenario folder under results/runs/, this script reads the
    corresponding YearlyMetrics CSV file, e.g.:
        results/runs/<SCENARIO_NAME>/YearlyMetrics_<SCENARIO_NAME>.csv

    Optionally, if bootstrap CI files produced by compute_ci.py are present, the script
    also loads them to overlay 95% confidence intervals as shaded bands. Expected filenames:
        results/runs/<SCENARIO_NAME>/new_early_infect_total_<SCENARIO_NAME>_yr.csv
        results/runs/<SCENARIO_NAME>/new_late_infect_total_<SCENARIO_NAME>_yr.csv
    Each CI file must have columns: Year, Mean, LowerBound, UpperBound.

- What is plotted:
    - X-axis: calendar year (column "year" in the CSV)
    - Y-axis: yearly infection counts
    - Top subplot: early syphilis infections ("new_early_infect_total")
    - Bottom subplot: late syphilis infections ("new_late_infect_total")
    - Each line color corresponds to a different scenario.
    - Shaded bands show 95% CI when bootstrap files are available.

- Scenario selection:
    Edit the SCENARIO_FOLDERS list below to include the scenario folder names
    (these are subdirectories of results/runs/), for example:
        SCENARIO_FOLDERS = [
            "Feb2026_S0_foi0.088",
            "Feb2026_S13_3",
            "Feb2026_S2_3",
        ]

- Legend labels:
    The script infers a short scenario code (e.g., "S0", "S2", "S13") from the
    scenario name and then maps it to a human-readable label when possible.
    For example:
        "S0" -> "Status quo"
    If a scenario code is not in the mapping, its raw code (e.g., "S13")
    is used directly as the legend entry.

- Year range:
    Set PLOT_YEAR_START and PLOT_YEAR_END to restrict the x-axis to a
    calendar-year window. Set either to None for no bound.
        PLOT_YEAR_START = 2027
        PLOT_YEAR_END   = 2035

- Cumulative incidence:
    Set PLOT_CUMULATIVE = True to generate a second figure showing
    cumulative new infections from PLOT_YEAR_START onwards. This requires compute_ci.py to have been run (its infection pass writes
    cumulative CIs), which
    writes files named:
        results/runs/<SCENARIO>/cumul_<metric>_<SCENARIO>_yr.csv
    If those files are absent the cumulative figure is skipped with a warning.

- Running the script:
    From the repository root:
        python analysis/intervention_results/main_paper/compare_yearly_infections.py
    The script will display the figure and also save it (by default as PNG)
    under results/processed/scenario_comparisons/.
"""

import os
import re
import sys
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import colorsys

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import PROJECT_ROOT, RUNS_DIR, SCENARIO_COMPARISON_RESULTS_DIR

# ==================== CONFIGURATION ====================

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# Try to load shared plotting configuration (paths, figure size, etc.)
try:
    import plot_config as pc

    SIMULATION_BASE_DIR = pc.SIMULATION_BASE_DIR
    OUTPUT_DIR = getattr(
        pc,
        "SCENARIO_COMPARISON_OUTPUT_DIR",
        str(SCENARIO_COMPARISON_RESULTS_DIR),
    )
    FIGURE_WIDTH = pc.FIGURE_WIDTH
    FIGURE_HEIGHT = pc.FIGURE_HEIGHT
    DPI = pc.DPI
    SAVE_FORMAT = pc.SAVE_FORMAT
except ImportError:
    # Fallback defaults if plot_config.py is not available
    SIMULATION_BASE_DIR = str(RUNS_DIR)
    OUTPUT_DIR = str(SCENARIO_COMPARISON_RESULTS_DIR)
    FIGURE_WIDTH = 18
    FIGURE_HEIGHT = 12
    DPI = 150
    SAVE_FORMAT = "png"

# If a relative path slipped through, resolve it against the project root.
if not os.path.isabs(SIMULATION_BASE_DIR):
    SIMULATION_BASE_DIR = os.path.join(PROJECT_ROOT, SIMULATION_BASE_DIR)
if not os.path.isabs(OUTPUT_DIR):
    OUTPUT_DIR = os.path.join(PROJECT_ROOT, OUTPUT_DIR)


# Scenarios to compare (subdirectory names under results/runs/).
# Order here controls left-to-right display; keep in category order for clarity.
SCENARIO_FOLDERS: List[str] = [
    # Status Quo
    "Jun2026_S0_hi",
    # Diagnosis Expansion (ascending intensity)
    "Jun2026_S4_hi",
    "Jun2026_S29_hi",
    "Jun2026_S5_hi",
    # DoxyPEP Expansion (ascending intensity)
    "Jun2026_S14_hi",
    "Jun2026_S32_hi",
    "Jun2026_S35_hi",
    # NOTE: Fig 2A shows only the single-strategy sweeps (status quo, diagnosis
    # expansion, DoxyPEP expansion). Combined (S36-S44) and targeting (S7/S27/
    # S20/S28) scenarios are dropped here for legibility; they remain in the
    # cumulative bar (plot_cumulative_bar.py) and the CEA figures. Age-targeted
    # DoxyPEP S45/S46/S47 belong to the young-adults paper.
]

# ---- Intervention category system (mirrors plot_cumulative_bar.py) ----
CATEGORY_ORDER: List[str] = [
    "Status Quo",
    "Diagnosis Expansion",
    "DoxyPEP Expansion",
    "Combined strategies",
    "Targeting Strategies",
]

SCENARIO_CATEGORY: Dict[str, str] = {
    "Jun2026_S0_hi":  "Status Quo",
    "Jun2026_S4_hi":  "Diagnosis Expansion",
    "Jun2026_S29_hi": "Diagnosis Expansion",
    "Jun2026_S5_hi":  "Diagnosis Expansion",
    "Jun2026_S14_hi": "DoxyPEP Expansion",
    "Jun2026_S32_hi": "DoxyPEP Expansion",
    "Jun2026_S35_hi": "DoxyPEP Expansion",
    "Jun2026_S36_hi": "Combined strategies",
    "Jun2026_S37_hi": "Combined strategies",
    "Jun2026_S38_hi": "Combined strategies",
    "Jun2026_S39_hi": "Combined strategies",
    "Jun2026_S40_hi": "Combined strategies",
    "Jun2026_S41_hi": "Combined strategies",
    "Jun2026_S42_hi": "Combined strategies",
    "Jun2026_S43_hi": "Combined strategies",
    "Jun2026_S44_hi": "Combined strategies",
    "Jun2026_S7_hi":  "Targeting Strategies",
    "Jun2026_S27_hi": "Targeting Strategies",
    "Jun2026_S20_hi": "Targeting Strategies",
    "Jun2026_S28_hi": "Targeting Strategies",
}

# Excel-style base colour per category (same as plot_cumulative_bar.py)
CATEGORY_BASE_COLORS: Dict[str, str] = {
    "Status Quo":          "#A5A5A5",
    "Diagnosis Expansion": "#4472C4",
    "DoxyPEP Expansion":   "#FFC000",
    "Combined strategies":            "#70AD47",
    "Targeting Strategies":"#ED7D31",
}

# Optional mapping from scenario code (e.g. "S0") to human-readable label
SCENARIO_LABEL_MAP: Dict[str, str] = {
    "S0": "Status quo",
    "S1": "2x Dx",
    "S2": "2x DP",
    "S3": "10x DP",
    "S4": "1.1x Dx",
    "S5": "1.3x Dx",
    "S6": "4x DP",
    "S7": "1.3x Dx, engaged in care",
    "S8": "4x DP, engaged in care",
    "S11": "2x DP, engaged in care",
    "S13": "20x DP for people 18-24",
    "S14": "6x DP",
    "S15": "8x DP",
    "S16": "20x DP",
    "S17": "15x DP",
    "S18": "DP allowed for people 15-18",
    "S19": "20x DP for all people 15-24",
    "S20": "18x DP, engaged in care",
    "S21": "DP for all people 15-24",
    "S22": "DP for all people 18-24",
    "S23": "DP for all people 15-18",
    "S24": "13x DP",
    "S25": "20x DP for people 15-18",
    "S26": "no DP for anyone",
    "S27": "1.3x Dx, not engaged in care",
    "S28": "18x DP, not engaged in care",
    "S29": "1.2x Dx",
    "S30": "1.4x Dx",
    "S31": "1.5x Dx",
    "S32": "12x DP",
    "S33": "14x DP",
    "S34": "16x DP",
    "S35": "18x DP",
    "S36": "1.1x Dx + 6x DP",
    "S37": "1.1x Dx + 12x DP",
    "S38": "1.1x Dx + 18x DP",
    "S39": "1.2x Dx + 6x DP",
    "S40": "1.2x Dx + 12x DP",
    "S41": "1.2x Dx + 18x DP",
    "S42": "1.3x Dx + 6x DP",
    "S43": "1.3x Dx + 12x DP",
    "S44": "1.3x Dx + 18x DP",
    "S45": "2x DP budget redirected to 18-24",
    "S46": "4x DP budget redirected to 18-24",
    "S47": "6x DP budget redirected to 18-24",
}

# Column names in YearlyMetrics CSV for infection counts
COL_YEAR = "year"
COL_EARLY = "new_early_infect_total"
COL_LATE = "new_late_infect_total"

# Bootstrap CI file column names (produced by compute_ci.py)
CI_COL_YEAR = "Year"
CI_COL_MEAN = "Mean"
CI_COL_LB = "LowerBound"
CI_COL_UB = "UpperBound"

# Alpha for CI shading
CI_ALPHA = 0.2

# ---- Year range filter ----
# Restrict the x-axis to this calendar-year window.
# Set to None for no bound (show all available years).
PLOT_YEAR_START: Optional[int] = 2027   # e.g. 2027 to show intervention period only
PLOT_YEAR_END:   Optional[int] = None   # e.g. 2035

# ---- Cumulative incidence ----
# If True, generate a second figure showing cumulative new infections.
# Requires compute_ci.py (infection pass) to have been run.
PLOT_CUMULATIVE: bool = True
CUMULATIVE_FILE_PREFIX = "cumul_"  # prefix added by compute_ci.py to cumulative CI files

# ---- Age-group breakdown ----
# If True, generate figures 3 and 4: one panel per age group showing early
# infections (yearly and cumulative) across scenarios.
# Files expected:  new_early_infect_age{1..N_AGE_GROUPS}_{scenario}_yr.csv
# Cumul files:   cumul_new_early_infect_age{1..N_AGE_GROUPS}_{scenario}_yr.csv
PLOT_AGE_BREAKDOWN: bool = False
N_AGE_GROUPS: int = 5
# Human-readable label for each age group (index 0 = age group 1 in the file)
AGE_GROUP_LABELS: List[str] = ["15-24", "25-34", "35-44", "45-54", "55+"]


def find_yearly_metrics_file(scenario_folder: str) -> Optional[str]:
    """
    Locate the YearlyMetrics CSV file for a given scenario folder.

    Expected pattern: YearlyMetrics_<SCENARIO_NAME>.csv inside the folder.
    Falls back to the first CSV file starting with "YearlyMetrics" if needed.
    """
    scenario_path = os.path.join(SIMULATION_BASE_DIR, scenario_folder)
    if not os.path.isdir(scenario_path):
        print(f"Warning: scenario folder not found: {scenario_path}")
        return None

    candidates = [
        f for f in os.listdir(scenario_path)
        if f.startswith("YearlyMetrics") and f.lower().endswith(".csv")
    ]

    if not candidates:
        print(f"Warning: no YearlyMetrics CSV found in {scenario_path}")
        return None

    # Prefer the file that includes the scenario folder name, if present
    preferred = [
        f for f in candidates
        if scenario_folder in f
    ]
    filename = preferred[0] if preferred else candidates[0]
    return os.path.join(scenario_path, filename)


def find_bootstrap_ci_file(scenario_folder: str, metric_name: str) -> Optional[str]:
    """
    Locate the bootstrap CI file produced by compute_ci.py for a given metric.

    Expected filename: {metric_name}_{scenario_folder}_yr.csv
    inside results/runs/{scenario_folder}/.
    Returns None if the file does not exist.
    """
    scenario_path = os.path.join(SIMULATION_BASE_DIR, scenario_folder)
    filename = f"{metric_name}_{scenario_folder}_yr.csv"
    full_path = os.path.join(scenario_path, filename)
    if os.path.isfile(full_path):
        return full_path
    return None


def load_bootstrap_ci(
    csv_path: str,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Load bootstrap CI data produced by compute_ci.py.

    Returns:
        years      (np.ndarray)
        mean       (np.ndarray)
        lower_bound (np.ndarray)
        upper_bound (np.ndarray)
    """
    df = pd.read_csv(csv_path)
    required = [CI_COL_YEAR, CI_COL_MEAN, CI_COL_LB, CI_COL_UB]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns {missing} in {csv_path}. "
            f"Available columns: {df.columns.tolist()}"
        )
    return (
        df[CI_COL_YEAR].to_numpy(),
        df[CI_COL_MEAN].to_numpy(),
        df[CI_COL_LB].to_numpy(),
        df[CI_COL_UB].to_numpy(),
    )


def extract_scenario_code(name: str) -> Optional[str]:
    """
    Extract a short scenario code like 'S0', 'S2', 'S13' from a folder or file name.
    Returns None if no such pattern is found.
    """
    match = re.search(r"(S\d+)", name)
    return match.group(1) if match else None


def build_legend_label(scenario_folder: str) -> str:
    """Return the human-readable legend label for a scenario folder."""
    code = extract_scenario_code(scenario_folder) or scenario_folder
    return SCENARIO_LABEL_MAP.get(code, code)


def load_yearly_infections(csv_path: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Load year, early infections, and late infections from a YearlyMetrics CSV.

    Returns:
        years (np.ndarray)
        early (np.ndarray)
        late (np.ndarray)
    """
    df = pd.read_csv(csv_path)

    missing = [c for c in (COL_YEAR, COL_EARLY, COL_LATE) if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns {missing} in {csv_path}. "
            f"Available columns: {df.columns.tolist()}"
        )

    years = df[COL_YEAR].to_numpy()
    early = df[COL_EARLY].to_numpy()
    late = df[COL_LATE].to_numpy()
    return years, early, late


def ensure_output_dir(path: str) -> None:
    """Create the output directory if it does not exist."""
    os.makedirs(path, exist_ok=True)


def _plot_series_with_ci(
    ax: plt.Axes,
    years: np.ndarray,
    mean: np.ndarray,
    lb: Optional[np.ndarray],
    ub: Optional[np.ndarray],
    label: str,
    color: str,
) -> None:
    """Plot a line with an optional shaded 95% CI band on the given axes."""
    ax.plot(years, mean, marker="o", linewidth=2, label=label, color=color)
    if lb is not None and ub is not None:
        ax.fill_between(years, lb, ub, color=color, alpha=CI_ALPHA)


def find_cumulative_ci_file(scenario_folder: str, metric_name: str) -> Optional[str]:
    """
    Locate the cumulative bootstrap CI file written by compute_ci.py.

    Expected filename: cumul_{metric_name}_{scenario_folder}_yr.csv
    """
    return find_bootstrap_ci_file(scenario_folder, CUMULATIVE_FILE_PREFIX + metric_name)


def _load_age_ci(
    scenario_folder: str,
    age_idx: int,
    cumulative: bool = False,
) -> Optional[Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """
    Load bootstrap CI for new_early_infect_age{age_idx} for a given scenario,
    filtered to the current plot year range.

    Returns (years, mean, lb, ub) or None if the file does not exist.
    """
    metric = f"new_early_infect_age{age_idx}"
    if cumulative:
        path = find_bootstrap_ci_file(scenario_folder, CUMULATIVE_FILE_PREFIX + metric)
    else:
        path = find_bootstrap_ci_file(scenario_folder, metric)
    if path is None:
        return None
    try:
        yr, mean, lb, ub = load_bootstrap_ci(path)
        yr, mean, lb, ub = filter_by_year(
            yr, mean, lb, ub,
            year_start=PLOT_YEAR_START, year_end=PLOT_YEAR_END,
        )
        return (yr, mean, lb, ub)
    except Exception as e:
        print(f"  Warning: could not load age-{age_idx} CI from {path}: {e}")
        return None


def _make_age_panels_figure(
    all_series: List[Tuple],
    colors: List[str],
    cumulative: bool = False,
) -> plt.Figure:
    """
    Create a figure with N_AGE_GROUPS panels side by side, one per age group.

    all_series: list of (label, age_data) where
        age_data = [data_age1, ..., data_ageN],
        each data_ageN is (years, mean, lb, ub) or None.
    """
    n = N_AGE_GROUPS
    age_labels = (
        AGE_GROUP_LABELS
        if len(AGE_GROUP_LABELS) >= n
        else [f"Age group {i + 1}" for i in range(n)]
    )

    fig, axes = plt.subplots(
        1, n,
        figsize=(4 * n, 5),
        sharex=True,
        sharey=True,
    )
    if n == 1:
        axes = [axes]

    for age_i, ax in enumerate(axes):
        for s_idx, (label, age_data) in enumerate(all_series):
            data = age_data[age_i]
            if data is None:
                continue
            color = colors[s_idx % len(colors)]
            yr, mean, lb, ub = data
            _plot_series_with_ci(ax, yr, mean, lb, ub, label, color)

        prefix = "Cumul. " if cumulative else ""
        ax.set_title(f"{prefix}Early infections\nAge {age_labels[age_i]}", fontsize=10)
        ax.set_xlabel("Year", fontsize=9)
        ax.grid(True, alpha=0.3)

        if PLOT_YEAR_START is not None or PLOT_YEAR_END is not None:
            xmin = PLOT_YEAR_START if PLOT_YEAR_START is not None else ax.get_xlim()[0]
            xmax = PLOT_YEAR_END   if PLOT_YEAR_END   is not None else ax.get_xlim()[1]
            ax.set_xlim(xmin, xmax)

    y_label = (
        "Cumulative early syphilis infections"
        if cumulative
        else "New early syphilis infections (yearly)"
    )
    axes[0].set_ylabel(y_label, fontsize=9)

    # Single legend on the last panel
    handles, lbs = axes[-1].get_legend_handles_labels()
    if handles:
        axes[-1].legend(handles, lbs, fontsize=9, loc="upper left")

    fig.tight_layout()
    return fig


def filter_by_year(
    years: np.ndarray,
    *arrays: Optional[np.ndarray],
    year_start: Optional[int],
    year_end: Optional[int],
) -> Tuple:
    """
    Return (years, *arrays) restricted to [year_start, year_end].
    Elements of `arrays` that are None are passed through unchanged.
    """
    mask = np.ones(len(years), dtype=bool)
    if year_start is not None:
        mask &= years >= year_start
    if year_end is not None:
        mask &= years <= year_end
    filtered = [years[mask]]
    for arr in arrays:
        filtered.append(arr[mask] if arr is not None else None)
    return tuple(filtered)


def _shade_colors(base_hex: str, n: int, lighten_max: float = 0.55) -> List[str]:
    """
    Return n hex colours ranging from a lightened tint (index 0) to the
    original base colour (index n-1).  Higher-index = higher intensity = darker.

    lighten_max: how much to blend the lightest shade toward white (0–1).
    """
    if n == 1:
        return [base_hex]
    r, g, b = mcolors.to_rgb(base_hex)
    result: List[str] = []
    for i in range(n):
        t = i / (n - 1)              # 0 = lightest, 1 = original/darkest
        blend = lighten_max * (1 - t)
        ri = r + (1 - r) * blend
        gi = g + (1 - g) * blend
        bi = b + (1 - b) * blend
        result.append(mcolors.to_hex((ri, gi, bi)))
    return result


def _build_scenario_color_map(scenario_folders: List[str]) -> Dict[str, str]:
    """
    Map each scenario folder to a colour.

    Within each category, scenarios are assigned shades from light (lowest
    intensity, i.e. first in folder list) to the full base colour (highest
    intensity, i.e. last in folder list).
    """
    cat_members: Dict[str, List[str]] = {cat: [] for cat in CATEGORY_ORDER}
    for sf in scenario_folders:
        cat = SCENARIO_CATEGORY.get(sf)
        if cat and cat in cat_members:
            cat_members[cat].append(sf)

    color_map: Dict[str, str] = {}
    for cat in CATEGORY_ORDER:
        members = cat_members[cat]
        if not members:
            continue
        shades = _shade_colors(CATEGORY_BASE_COLORS[cat], len(members))
        for sf, shade in zip(members, shades):
            color_map[sf] = shade
    return color_map


def _styled_ax(ax: plt.Axes, xlabel: str, ylabel: str, title: str,
               year_start: Optional[int], year_end: Optional[int]) -> None:
    """Apply shared axis formatting for yearly/cumulative line plots."""
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(title, fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if year_start is not None or year_end is not None:
        xmin = year_start if year_start is not None else ax.get_xlim()[0]
        xmax = year_end   if year_end   is not None else ax.get_xlim()[1]
        ax.set_xlim(xmin, xmax)


def _add_legend(ax: plt.Axes) -> None:
    """Place a compact two-column legend outside the right edge of the axes."""
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(1.01, 1),
        borderaxespad=0,
        fontsize=7.5,
        ncol=1,
        framealpha=0.9,
    )


def main() -> None:
    if not SCENARIO_FOLDERS:
        print("No scenarios specified in SCENARIO_FOLDERS. Please edit the script and try again.")
        sys.exit(1)

    # Each entry: (label, years, early_mean, early_lb, early_ub, late_mean, late_lb, late_ub)
    # lb/ub are None when bootstrap CI files are not available.
    all_series = []
    # Cumulative entries: (label, early_cumul_data, late_cumul_data)
    # where *_cumul_data = (years, mean, lb, ub) or None
    all_cumul_series = []
    # Age-breakdown entries: (label, [data_age1, ..., data_ageN])
    all_age_series: List[Tuple] = []
    all_cumul_age_series: List[Tuple] = []

    for scenario in SCENARIO_FOLDERS:
        # --- Try bootstrap CI files first ---
        early_ci_path = find_bootstrap_ci_file(scenario, COL_EARLY)
        late_ci_path = find_bootstrap_ci_file(scenario, COL_LATE)

        early_years = early_mean = early_lb = early_ub = None
        late_years = late_mean = late_lb = late_ub = None

        if early_ci_path:
            try:
                early_years, early_mean, early_lb, early_ub = load_bootstrap_ci(early_ci_path)
                print(f"  Loaded bootstrap CI (early) from: {early_ci_path}")
            except Exception as e:
                print(f"  Warning: could not read {early_ci_path}: {e}")
                early_ci_path = None

        if late_ci_path:
            try:
                late_years, late_mean, late_lb, late_ub = load_bootstrap_ci(late_ci_path)
                print(f"  Loaded bootstrap CI (late)  from: {late_ci_path}")
            except Exception as e:
                print(f"  Warning: could not read {late_ci_path}: {e}")
                late_ci_path = None

        # --- Fall back to YearlyMetrics for any metric that has no CI file ---
        need_yearly = (early_ci_path is None) or (late_ci_path is None)
        if need_yearly:
            ym_path = find_yearly_metrics_file(scenario)
            if ym_path is None:
                continue
            try:
                ym_years, ym_early, ym_late = load_yearly_infections(ym_path)
                print(f"Loaded YearlyMetrics from: {ym_path}")
            except Exception as e:
                print(f"Error reading {ym_path}: {e}")
                continue

            if early_ci_path is None:
                early_years, early_mean = ym_years, ym_early
            if late_ci_path is None:
                late_years, late_mean = ym_years, ym_late

        # --- Apply year-range filter ---
        early_years, early_mean, early_lb, early_ub = filter_by_year(
            early_years, early_mean, early_lb, early_ub,
            year_start=PLOT_YEAR_START, year_end=PLOT_YEAR_END,
        )
        late_years, late_mean, late_lb, late_ub = filter_by_year(
            late_years, late_mean, late_lb, late_ub,
            year_start=PLOT_YEAR_START, year_end=PLOT_YEAR_END,
        )

        label = build_legend_label(scenario)
        all_series.append(
            (label, early_years, early_mean, early_lb, early_ub,
             late_years, late_mean, late_lb, late_ub)
        )

        # --- Load cumulative CI files if requested ---
        if PLOT_CUMULATIVE:
            early_cumul = late_cumul = None
            ec_path = find_cumulative_ci_file(scenario, COL_EARLY)
            lc_path = find_cumulative_ci_file(scenario, COL_LATE)

            if ec_path:
                try:
                    ec_yr, ec_mean, ec_lb, ec_ub = load_bootstrap_ci(ec_path)
                    ec_yr, ec_mean, ec_lb, ec_ub = filter_by_year(
                        ec_yr, ec_mean, ec_lb, ec_ub,
                        year_start=PLOT_YEAR_START, year_end=PLOT_YEAR_END,
                    )
                    early_cumul = (ec_yr, ec_mean, ec_lb, ec_ub)
                    print(f"  Loaded cumulative CI (early) from: {ec_path}")
                except Exception as e:
                    print(f"  Warning: could not read cumulative early CI {ec_path}: {e}")
            else:
                print(f"  Warning: cumulative early CI file not found for {scenario}. "
                      "Run compute_ci.py (infection pass).")

            if lc_path:
                try:
                    lc_yr, lc_mean, lc_lb, lc_ub = load_bootstrap_ci(lc_path)
                    lc_yr, lc_mean, lc_lb, lc_ub = filter_by_year(
                        lc_yr, lc_mean, lc_lb, lc_ub,
                        year_start=PLOT_YEAR_START, year_end=PLOT_YEAR_END,
                    )
                    late_cumul = (lc_yr, lc_mean, lc_lb, lc_ub)
                    print(f"  Loaded cumulative CI (late)  from: {lc_path}")
                except Exception as e:
                    print(f"  Warning: could not read cumulative late CI {lc_path}: {e}")
            else:
                print(f"  Warning: cumulative late CI file not found for {scenario}. "
                      "Run compute_ci.py (infection pass).")

            all_cumul_series.append((label, early_cumul, late_cumul))

        # --- Load age-group CI files if requested ---
        if PLOT_AGE_BREAKDOWN:
            age_data = []
            for age_i in range(1, N_AGE_GROUPS + 1):
                d = _load_age_ci(scenario, age_i, cumulative=False)
                if d is None:
                    print(f"  Warning: age-{age_i} yearly CI file not found for {scenario}")
                age_data.append(d)
            all_age_series.append((label, age_data))

            if PLOT_CUMULATIVE:
                cumul_age_data = []
                for age_i in range(1, N_AGE_GROUPS + 1):
                    d = _load_age_ci(scenario, age_i, cumulative=True)
                    if d is None:
                        print(f"  Warning: age-{age_i} cumulative CI file not found for {scenario}")
                    cumul_age_data.append(d)
                all_cumul_age_series.append((label, cumul_age_data))

    if not all_series:
        print("No valid data found for the specified scenarios.")
        sys.exit(1)

    ensure_output_dir(OUTPUT_DIR)
    timestamp = datetime.now().strftime("%b%d%Y%H%M")

    # Build scenario → colour mapping (category-based, intensity-shaded)
    color_map = _build_scenario_color_map(SCENARIO_FOLDERS)
    # Fall back to matplotlib default cycle for any scenario not in the map
    _default_colors = [c["color"] for c in plt.rcParams["axes.prop_cycle"]]

    def _color(scenario_folder: str, fallback_idx: int) -> str:
        return color_map.get(scenario_folder, _default_colors[fallback_idx % len(_default_colors)])

    # ==================== FIGURE 1a: yearly early infections ====================

    fig1e, ax_early = plt.subplots(figsize=(FIGURE_WIDTH, max(4, FIGURE_HEIGHT - 2)))
    for idx, (label, ey, em, elb, eub, _ly, _lm, _llb, _lub) in enumerate(all_series):
        sf = SCENARIO_FOLDERS[idx] if idx < len(SCENARIO_FOLDERS) else ""
        _plot_series_with_ci(ax_early, ey, em, elb, eub, label, _color(sf, idx))
    _styled_ax(ax_early, "Year", "New early syphilis infections (yearly count)",
               "Yearly Early Syphilis Infections by Scenario",
               PLOT_YEAR_START, PLOT_YEAR_END)
    _add_legend(ax_early)
    fig1e.tight_layout()
    early_file = os.path.join(OUTPUT_DIR, f"yearly_early_infections_compare_{timestamp}.{SAVE_FORMAT}")
    fig1e.savefig(early_file, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    print(f"Saved early figure to: {early_file}")

    # ==================== FIGURE 1b: yearly late infections ====================

    fig1l, ax_late = plt.subplots(figsize=(FIGURE_WIDTH, max(4, FIGURE_HEIGHT - 2)))
    for idx, (label, _ey, _em, _elb, _eub, ly, lm, llb, lub) in enumerate(all_series):
        sf = SCENARIO_FOLDERS[idx] if idx < len(SCENARIO_FOLDERS) else ""
        _plot_series_with_ci(ax_late, ly, lm, llb, lub, label, _color(sf, idx))
    _styled_ax(ax_late, "Year", "New late syphilis infections (yearly count)",
               "Yearly Late Syphilis Infections by Scenario",
               PLOT_YEAR_START, PLOT_YEAR_END)
    _add_legend(ax_late)
    fig1l.tight_layout()
    late_file = os.path.join(OUTPUT_DIR, f"yearly_late_infections_compare_{timestamp}.{SAVE_FORMAT}")
    fig1l.savefig(late_file, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
    print(f"Saved late figure to: {late_file}")

    # ==================== FIGURE 2a/2b: cumulative incidence (optional) ====================

    if PLOT_CUMULATIVE and all_cumul_series:
        has_early = any(ec is not None for _, ec, _ in all_cumul_series)
        has_late  = any(lc is not None for _, _, lc in all_cumul_series)
        start_label = str(PLOT_YEAR_START) if PLOT_YEAR_START is not None else "simulation start"

        if has_early:
            fig2e, ax_ce = plt.subplots(figsize=(FIGURE_WIDTH, max(4, FIGURE_HEIGHT - 2)))
            for idx, (label, early_cumul, _lc) in enumerate(all_cumul_series):
                sf = SCENARIO_FOLDERS[idx] if idx < len(SCENARIO_FOLDERS) else ""
                if early_cumul is not None:
                    _plot_series_with_ci(ax_ce, *early_cumul, label, _color(sf, idx))
            _styled_ax(ax_ce, "Year", "Cumulative early syphilis infections",
                       f"Cumulative Early Syphilis Infections by Scenario (from {start_label})",
                       PLOT_YEAR_START, PLOT_YEAR_END)
            _add_legend(ax_ce)
            fig2e.tight_layout()
            cumul_early_file = os.path.join(
                OUTPUT_DIR, f"cumulative_early_infections_compare_{timestamp}.{SAVE_FORMAT}"
            )
            fig2e.savefig(cumul_early_file, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
            print(f"Saved cumulative early figure to: {cumul_early_file}")

        if has_late:
            fig2l, ax_cl = plt.subplots(figsize=(FIGURE_WIDTH, max(4, FIGURE_HEIGHT - 2)))
            for idx, (label, _ec, late_cumul) in enumerate(all_cumul_series):
                sf = SCENARIO_FOLDERS[idx] if idx < len(SCENARIO_FOLDERS) else ""
                if late_cumul is not None:
                    _plot_series_with_ci(ax_cl, *late_cumul, label, _color(sf, idx))
            _styled_ax(ax_cl, "Year", "Cumulative late syphilis infections",
                       f"Cumulative Late Syphilis Infections by Scenario (from {start_label})",
                       PLOT_YEAR_START, PLOT_YEAR_END)
            _add_legend(ax_cl)
            fig2l.tight_layout()
            cumul_late_file = os.path.join(
                OUTPUT_DIR, f"cumulative_late_infections_compare_{timestamp}.{SAVE_FORMAT}"
            )
            fig2l.savefig(cumul_late_file, dpi=DPI, format=SAVE_FORMAT, bbox_inches="tight")
            print(f"Saved cumulative late figure to: {cumul_late_file}")

        if not has_early and not has_late:
            print("PLOT_CUMULATIVE is True but no cumulative CI files were found. "
                  "Run compute_ci.py (infection pass) first.")

    # ==================== FIGURE 3: yearly by-age early incidence ====================

    colors_list = [_color(sf, i) for i, sf in enumerate(SCENARIO_FOLDERS)]

    if PLOT_AGE_BREAKDOWN and all_age_series:
        has_age_data = any(
            any(d is not None for d in age_data)
            for _, age_data in all_age_series
        )
        if has_age_data:
            fig3 = _make_age_panels_figure(all_age_series, colors_list, cumulative=False)
            age_file = os.path.join(
                OUTPUT_DIR,
                f"yearly_by_age_early_infections_{timestamp}.{SAVE_FORMAT}",
            )
            fig3.savefig(age_file, dpi=DPI, format=SAVE_FORMAT)
            print(f"Saved yearly by-age figure to: {age_file}")
        else:
            print("PLOT_AGE_BREAKDOWN is True but no age-group CI files were found. "
                  "Ensure compute_ci.py includes new_early_infect_age1..5 in its metrics.")

    # ==================== FIGURE 4: cumulative by-age early incidence ====================

    if PLOT_AGE_BREAKDOWN and PLOT_CUMULATIVE and all_cumul_age_series:
        has_cumul_age_data = any(
            any(d is not None for d in age_data)
            for _, age_data in all_cumul_age_series
        )
        if has_cumul_age_data:
            fig4 = _make_age_panels_figure(all_cumul_age_series, colors_list, cumulative=True)
            cumul_age_file = os.path.join(
                OUTPUT_DIR,
                f"cumulative_by_age_early_infections_{timestamp}.{SAVE_FORMAT}",
            )
            fig4.savefig(cumul_age_file, dpi=DPI, format=SAVE_FORMAT)
            print(f"Saved cumulative by-age figure to: {cumul_age_file}")
        else:
            print("PLOT_AGE_BREAKDOWN + PLOT_CUMULATIVE is True but no cumulative "
                  "age-group CI files were found.")

    plt.show()


if __name__ == "__main__":
    main()
