"""
Plot 2027 incremental cost breakdown for four scenario groups:
  (A) Diagnosis Expansion   – 1.1x / 1.2x / 1.3x Dx
  (B) DoxyPEP Expansion     – 6x / 12x / 18x DP
  (C) Targeted Strategies   – 1.3x Dx and 18x DP, engaged / not engaged in care
  (D) Combined (Dx + DP)    – the nine S36-S44 combinations

Data source: the long-format `cost_components` sheet written by
process_intervention_scenarios.R (columns: year, scenario, component,
incremental_cost). The four panels are subsets of that single sheet, so no
manual Excel curation is needed. By default the most recent 300-iter-aligned
run (results/processed/results_<date>_hi) is used.

Edit the CONFIG section below to change inputs, output, and visual style.
"""

import glob
import os
import sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import ANALYSIS_RESULTS_DIR

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ══════════════════════════════════════════════════════════════════════════════
# CONFIG
# ══════════════════════════════════════════════════════════════════════════════

# ─── Input / output ───────────────────────────────────────────────────────────
# Directory (under results/processed/) holding cost_components_yearly.xlsx.
# None -> auto-select the most recent 300-iter-aligned run results_<date>_hi.
# Set to a folder name (e.g. "results_main_hi") to pin a specific run.
RESULTS_FOLDER = None
COST_SHEET     = "cost_components"   # long-format sheet from the R script

# Cost-allocation scale applied to every incremental_cost value before plotting.
# The public-health-department perspective assigns the uncompensated-care share
# (10% of total cost) to all cost categories, matching the convention used for
# Fig 3 and the cost-difference tables. Set to 1.0 to plot full (100%) costs.
COST_SCALE     = 0.10

# Scenario membership of each panel, using the R scenario_names. The order here
# is the left-to-right bar order within the panel.
SCEN_DIAG      = ["1.1x Dx", "1.2x Dx", "1.3x Dx"]
SCEN_DP        = ["6x DP", "12x DP", "18x DP"]
SCEN_TARGETING = ["1.3x Dx, engaged in care", "1.3x Dx, not engaged in care",
                  "18x DP, engaged in care", "18x DP, not engaged in care"]
SCEN_COMBINED  = ["1.1x Dx + 6x DP", "1.1x Dx + 12x DP", "1.1x Dx + 18x DP",
                  "1.2x Dx + 6x DP", "1.2x Dx + 12x DP", "1.2x Dx + 18x DP",
                  "1.3x Dx + 6x DP", "1.3x Dx + 12x DP", "1.3x Dx + 18x DP"]

# Output filename (saved inside the resolved results dir)
OUTPUT_FILENAME = "incremental_cost_2027.png"
OUTPUT_DPI      = 150          # resolution in dots per inch
OUTPUT_FORMAT   = "png"        # 'png', 'pdf', or 'svg'

# ─── Panel titles ─────────────────────────────────────────────────────────────
TITLE_DIAG     = "(A) Diagnosis Expansion"
TITLE_DP       = "(B) DoxyPEP Expansion"
TITLE_TARGETING= "(C) Targeted Strategies"
TITLE_COMBINED = "(D) Combined (Dx + DP)"
TITLE_FIGURE   = ""

# ─── Figure dimensions ────────────────────────────────────────────────────────
FIGURE_WIDTH   = 18            # inches
FIGURE_HEIGHT  = 12            # inches
HSPACE         = 0.4          # vertical space between rows
WSPACE         = 0.2          # horizontal space between columns

# ─── Font sizes ───────────────────────────────────────────────────────────────
FONT_TITLE_FIGURE  = 16        # overall figure suptitle
FONT_TITLE_PANEL   = 16        # individual panel titles
FONT_AXIS_LABEL    = 14         # y-axis label
FONT_TICK_X        = 11         # x-axis tick labels
FONT_TICK_Y        = 12         # y-axis tick labels
FONT_ANNOTATION    = 14       # net-total dollar annotations on bars
FONT_LEGEND        = 13       # legend text

# ─── Legend ───────────────────────────────────────────────────────────────────
LEGEND_NCOL        = 5         # number of columns in the legend
LEGEND_Y_ANCHOR    = 0     # vertical anchor (negative = below figure)

# ─── Bar style ────────────────────────────────────────────────────────────────
BAR_WIDTH          = 0.6
NET_MARKER_SIZE    = 6         # size of the net-total diamond marker

# ══════════════════════════════════════════════════════════════════════════════
# END CONFIG – no need to edit below this line for typical use
# ══════════════════════════════════════════════════════════════════════════════

def _resolve_results_dir():
    if RESULTS_FOLDER:
        return os.path.join(ANALYSIS_RESULTS_DIR, RESULTS_FOLDER)
    cands = sorted(glob.glob(os.path.join(str(ANALYSIS_RESULTS_DIR), "results_[0-9]*_hi")))
    if not cands:
        raise FileNotFoundError(
            f"No results_<date>_hi under {ANALYSIS_RESULTS_DIR}; run "
            "process_intervention_scenarios.R first or set RESULTS_FOLDER.")
    return cands[-1]

RESULTS_DIR = _resolve_results_dir()
DATA_FILE   = os.path.join(RESULTS_DIR, "cost_components_yearly.xlsx")
OUTPUT_FILE = os.path.join(RESULTS_DIR, OUTPUT_FILENAME)

# ─── Component grouping: raw → display ────────────────────────────────────────
# Components listed here are summed into a single "HIV-related costs" bar.
HIV_COMPONENTS = {"hiv_trt_cost", "hiv_diag_cost", "prep_cost"}
HIV_GROUP_KEY  = "hiv_related_cost"

# ─── Load one panel from the long cost_components frame ───────────────────────
def load_panel(df_all, scenarios):
    """Filter the long frame to one panel (year 2027, the given scenarios) and
    collapse the HIV sub-components into a single group key."""
    df = df_all[(df_all["year"] == 2027) & (df_all["scenario"].isin(scenarios))].copy()
    # Remap HIV sub-components to a single group key
    df["component"] = df["component"].apply(
        lambda c: HIV_GROUP_KEY if c in HIV_COMPONENTS else c
    )
    return df

# ─── Component display names & order ─────────────────────────────────────────
COMPONENT_LABELS = {
    "dp_init_cost":          "DoxyPEP initiation",
    "dp_ongoing_cost":       "DoxyPEP ongoing",
    "dp_outreach_cost":      "DoxyPEP outreach",
    "sy_diag_test_cost":     "Syphilis screening",
    "sy_diag_outreach_cost": "Syphilis screening outreach",
    "trt_early_cost":        "Early syphilis treatment",
    "trt_late_cost":         "Late syphilis treatment",
    HIV_GROUP_KEY:           "HIV-related costs",
}
COMPONENT_ORDER = list(COMPONENT_LABELS.keys())

COMPONENT_COLORS = {
    "dp_init_cost":          "#1f77b4",
    "dp_ongoing_cost":       "#4da6e8",
    "dp_outreach_cost":      "#aec7e8",
    "sy_diag_test_cost":     "#d62728",
    "sy_diag_outreach_cost": "#ff7f7f",
    "trt_early_cost":        "#2ca02c",
    "trt_late_cost":         "#98df8a",
    HIV_GROUP_KEY:           "#9467bd",
}

# ─── Short x-axis labels (no rotation needed) ─────────────────────────────────
# For combined2 scenario names that are long, use "\n" to wrap
def shorten_label(name):
    replacements = {
        "1.3x Dx, engaged in care":     "1.3x Dx, EIC",
        "1.3x Dx, not engaged in care": "1.3x Dx, not-EIC",
        "18x DP, engaged in care":      "18x DP, EIC",
        "18x DP, not engaged in care":  "18x DP, not-EIC",
        "1.1x Dx + 6x DP":  "1.1x Dx\n+6x DP",
        "1.1x Dx + 12x DP": "1.1x Dx\n+12x DP",
        "1.1x Dx + 18x DP": "1.1x Dx\n+18x DP",
        "1.2x Dx + 6x DP":  "1.2x Dx\n+6x DP",
        "1.2x Dx + 12x DP": "1.2x Dx\n+12x DP",
        "1.2x Dx + 18x DP": "1.2x Dx\n+18x DP",
        "1.3x Dx + 6x DP":  "1.3x Dx\n+6x DP",
        "1.3x Dx + 12x DP": "1.3x Dx\n+12x DP",
        "1.3x Dx + 18x DP": "1.3x Dx\n+18x DP",
    }
    return replacements.get(name, name)

# ─── Pivot to wide format ─────────────────────────────────────────────────────
def make_wide(df, order=None):
    """Pivot to scenario x component; preserve the given left-to-right order."""
    if order is None:
        order = df["scenario"].drop_duplicates().tolist()
    wide = df.pivot_table(
        index="scenario", columns="component",
        values="incremental_cost", aggfunc="sum"
    ).reindex(columns=[c for c in COMPONENT_ORDER if c in df["component"].unique()])
    return wide.loc[order]

# ─── Draw one panel ───────────────────────────────────────────────────────────
def draw_panel(ax, wide_df, title, ylim, show_ylabel=True):
    n = len(wide_df)
    x = np.arange(n)

    pos_bottom = np.zeros(n)
    neg_bottom = np.zeros(n)

    for comp in COMPONENT_ORDER:
        if comp not in wide_df.columns:
            continue
        vals      = wide_df[comp].fillna(0).values
        pos_vals  = np.where(vals > 0, vals, 0)
        neg_vals  = np.where(vals < 0, vals, 0)
        color     = COMPONENT_COLORS[comp]

        ax.bar(x, pos_vals, BAR_WIDTH, bottom=pos_bottom,
               color=color, edgecolor="white", linewidth=0.4)
        ax.bar(x, neg_vals, BAR_WIDTH, bottom=neg_bottom,
               color=color, edgecolor="white", linewidth=0.4)
        pos_bottom += pos_vals
        neg_bottom += neg_vals

    # Net total diamond marker
    net = wide_df.fillna(0).sum(axis=1).values
    ax.plot(x, net, "D", color="black", markersize=NET_MARKER_SIZE, zorder=5)

    # Net total annotations
    for xi, val in zip(x, net):
        va     = "bottom" if val >= 0 else "top"
        offset = ylim[1] * 0.02 if val >= 0 else ylim[1] * -0.02
        label  = (f"${val/1e6:.2f}M" if abs(val) >= 1e6
                  else f"${val/1e3:.0f}K")
        ax.text(xi, val + offset, label,
                ha="center", va=va, fontsize=FONT_ANNOTATION,
                fontweight="bold", color="black")

    ax.axhline(0, color="black", linewidth=0.8, linestyle="--", alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels([shorten_label(s) for s in wide_df.index],
                       fontsize=FONT_TICK_X, ha="center")
    ax.set_ylim(ylim)
    ax.set_title(title, fontsize=FONT_TITLE_PANEL, fontweight="bold", pad=8)
    if show_ylabel:
        ax.set_ylabel("Incremental cost (2024 USD)", fontsize=FONT_AXIS_LABEL)
    ax.yaxis.set_major_formatter(
        plt.FuncFormatter(lambda v, _: f"${v/1e6:.1f}M" if abs(v) >= 1e6 else f"${v/1e3:.0f}K")
    )
    ax.tick_params(axis="y", labelsize=FONT_TICK_Y)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# ─── Load the long cost_components sheet once, split into panels ───────────────
print(f"Reading '{COST_SHEET}' from {DATA_FILE}")
_raw = pd.read_excel(DATA_FILE, sheet_name=COST_SHEET, header=0)
df_all = _raw[["year", "scenario", "component", "incremental_cost"]].copy()
df_all["incremental_cost"] = df_all["incremental_cost"] * COST_SCALE

diag_df = load_panel(df_all, SCEN_DIAG)
dp_df   = load_panel(df_all, SCEN_DP)
tgt_df  = load_panel(df_all, SCEN_TARGETING)
comb_df = load_panel(df_all, SCEN_COMBINED)

diag_wide = make_wide(diag_df, SCEN_DIAG)
dp_wide   = make_wide(dp_df,   SCEN_DP)
tgt_wide  = make_wide(tgt_df,  SCEN_TARGETING)
comb_wide = make_wide(comb_df, SCEN_COMBINED)

# ─── Compute shared y-axis range ─────────────────────────────────────────────
def panel_extremes(wide_df):
    """Return (min_neg_stack, max_pos_stack) across all bars."""
    pos_top = wide_df.clip(lower=0).fillna(0).sum(axis=1).max()
    neg_bot = wide_df.clip(upper=0).fillna(0).sum(axis=1).min()
    return neg_bot, pos_top

all_dfs = [diag_wide, dp_wide, tgt_wide, comb_wide]
global_min = min(panel_extremes(w)[0] for w in all_dfs)
global_max = max(panel_extremes(w)[1] for w in all_dfs)
pad = (global_max - global_min) * 0.18      # extra headroom for annotations
ylim = (global_min - pad * 0.3, global_max + pad)

# ─── Figure: 2×2 grid ────────────────────────────────────────────────────────
fig, axes = plt.subplots(
    2, 2, figsize=(FIGURE_WIDTH, FIGURE_HEIGHT),
    gridspec_kw={"width_ratios": [5, 5], "hspace": HSPACE, "wspace": WSPACE}
)

draw_panel(axes[0, 0], diag_wide,  TITLE_DIAG,      ylim, show_ylabel=True)
draw_panel(axes[0, 1], dp_wide,    TITLE_DP,         ylim, show_ylabel=False)
draw_panel(axes[1, 0], tgt_wide,   TITLE_TARGETING,  ylim, show_ylabel=True)
draw_panel(axes[1, 1], comb_wide,  TITLE_COMBINED,   ylim, show_ylabel=False)

# ─── Shared legend at bottom ──────────────────────────────────────────────────
legend_handles = [
    mpatches.Patch(color=COMPONENT_COLORS[c], label=COMPONENT_LABELS[c])
    for c in COMPONENT_ORDER
]
legend_handles.append(
    plt.Line2D([0], [0], marker="D", color="black",
               linestyle="None", markersize=NET_MARKER_SIZE, label="Net total")
)
fig.legend(handles=legend_handles, loc="lower center",
           ncol=LEGEND_NCOL, fontsize=FONT_LEGEND, frameon=True,
           bbox_to_anchor=(0.5, LEGEND_Y_ANCHOR))

fig.suptitle(TITLE_FIGURE, fontsize=FONT_TITLE_FIGURE, fontweight="bold", y=1.01)

plt.savefig(OUTPUT_FILE, dpi=OUTPUT_DPI, format=OUTPUT_FORMAT, bbox_inches="tight")
print(f"Saved: {OUTPUT_FILE}")
