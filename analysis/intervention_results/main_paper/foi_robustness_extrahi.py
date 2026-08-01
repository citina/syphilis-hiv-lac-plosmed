#!/usr/bin/env python3
"""
foi_robustness_extrahi.py

Previous-paper FOI robustness check: recompute cumulative cases averted and net
incremental cost for every intervention scenario under the "stable-epidemic"
projection FOI (0.088, `_extrahi`) and compare against the base case (0.086,
`_hi`), to confirm the paper's conclusions hold.

Inputs come from process_intervention_scenarios.R, run once per FOI variant:
    results/processed/results_<date>_hi/       (base, 0.086)
    results/processed/results_<date>_extrahi/  (robustness, 0.088)
Each provides:
    incidence.csv               monthly new early infections, one col per scenario
    incremental_cost_yearly.xlsx yearly incremental total cost vs Status Quo

Metrics (cumulative over the 2027-2035 projection window):
    cases_averted = sum(Status Quo incidence) - sum(scenario incidence)
    net_cost      = sum(yearly incremental total cost vs Status Quo)
    A scenario is "dominant" when net_cost < 0 (cost-saving) and cases_averted > 0.

Outputs (results/processed/scenario_comparisons/):
    foi_robustness_extrahi_<ts>.csv   full per-scenario table, both FOI levels
    foi_robustness_extrahi_<ts>.png   cost-effectiveness plane, 0.086 vs 0.088

Run:  python analysis/intervention_results/foi_robustness_extrahi.py
"""

import glob
import os
import sys
import warnings
from datetime import datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import PROCESSED_RESULTS_DIR, SCENARIO_COMPARISON_RESULTS_DIR

BASE_SCENARIO_NAME = "Status Quo"
YEAR_START, YEAR_END = 2027, 2035

# Category assignment from the R scenario_names.
DIAG = {"1.1x Dx", "1.2x Dx", "1.3x Dx", "1.4x Dx", "1.5x Dx"}
DP = {"2x DP", "4x DP", "6x DP", "8x DP", "10x DP", "12x DP",
      "14x DP", "16x DP", "18x DP", "20x DP"}
TARGET = {"1.3x Dx, engaged in care", "1.3x Dx, not engaged in care",
          "18x DP, engaged in care", "18x DP, not engaged in care"}


def categorize(name: str) -> str:
    if name in DIAG:
        return "Diagnosis Expansion"
    if name in DP:
        return "DoxyPEP Expansion"
    if name in TARGET:
        return "Targeting Strategies"
    if "+" in name:
        return "Combined strategies"
    return "Other"


CAT_COLORS = {
    "Diagnosis Expansion": "#4472C4",
    "DoxyPEP Expansion":   "#FFC000",
    "Combined strategies":            "#70AD47",
    "Targeting Strategies": "#ED7D31",
}


def latest_dir(suffix: str) -> str:
    """Most recent timestamped results_<date>_<suffix> dir under processed/.

    The date prefix ([0-9]*) restriction avoids matching the stale canonical
    dirs (results_main_hi, results_full_hi, ...) that also end in the suffix.
    """
    cands = sorted(glob.glob(os.path.join(str(PROCESSED_RESULTS_DIR),
                                          f"results_[0-9]*_{suffix}")))
    if not cands:
        raise FileNotFoundError(
            f"No results_<date>_{suffix} dir under {PROCESSED_RESULTS_DIR}")
    return cands[-1]


def load_metrics(run_dir: str) -> pd.DataFrame:
    """Return per-scenario cases_averted and net_cost from one R output dir."""
    inc = pd.read_csv(os.path.join(run_dir, "incidence.csv"))
    inc = inc[(inc["year"] >= YEAR_START) & (inc["year"] <= YEAR_END)]
    scen_cols = [c for c in inc.columns if c not in ("month", "year")]
    cum_inc = inc[scen_cols].sum(axis=0)
    cases_averted = cum_inc[BASE_SCENARIO_NAME] - cum_inc

    cost = pd.read_excel(os.path.join(run_dir, "incremental_cost_yearly.xlsx"))
    cost = cost[(cost["year"] >= YEAR_START) & (cost["year"] <= YEAR_END)]
    cost_cols = [c for c in cost.columns
                 if c not in ("year",) and not str(c).startswith("Unnamed")]
    net_cost = cost[cost_cols].sum(axis=0)

    out = pd.DataFrame({
        "scenario": scen_cols,
        "cases_averted": cases_averted.reindex(scen_cols).values,
        "net_cost": net_cost.reindex(scen_cols).values,
    })
    return out


def classify(net_cost: float, cases_averted: float) -> str:
    if cases_averted <= 0:
        return "no benefit"
    if net_cost < 0:
        return "dominant (cost-saving)"
    return f"${net_cost / cases_averted:,.0f}/case"


def main() -> None:
    hi_dir = latest_dir("hi")
    ex_dir = latest_dir("extrahi")
    print(f"base  (0.086): {hi_dir}")
    print(f"extrahi(0.088): {ex_dir}")

    hi = load_metrics(hi_dir).rename(
        columns={"cases_averted": "cases_averted_086", "net_cost": "net_cost_086"})
    ex = load_metrics(ex_dir).rename(
        columns={"cases_averted": "cases_averted_088", "net_cost": "net_cost_088"})

    df = hi.merge(ex, on="scenario")
    df["category"] = df["scenario"].map(categorize)
    df = df[df["scenario"] != BASE_SCENARIO_NAME].reset_index(drop=True)

    df["class_086"] = [classify(c, a) for c, a in zip(df.net_cost_086, df.cases_averted_086)]
    df["class_088"] = [classify(c, a) for c, a in zip(df.net_cost_088, df.cases_averted_088)]

    os.makedirs(str(SCENARIO_COMPARISON_RESULTS_DIR), exist_ok=True)
    ts = datetime.now().strftime("%b%d%Y%H%M")

    cols = ["scenario", "category",
            "cases_averted_086", "cases_averted_088",
            "net_cost_086", "net_cost_088", "class_086", "class_088"]
    csv_path = os.path.join(str(SCENARIO_COMPARISON_RESULTS_DIR),
                            f"foi_robustness_extrahi_{ts}.csv")
    df[cols].round(0).to_csv(csv_path, index=False)
    print(f"Saved table: {csv_path}")

    # ---- Robustness summary ----
    n = len(df)
    save086 = int((df.net_cost_086 < 0).sum())
    save088 = int((df.net_cost_088 < 0).sum())
    avert086 = int((df.cases_averted_086 > 0).sum())
    avert088 = int((df.cases_averted_088 > 0).sum())
    rho = df[["cases_averted_086", "cases_averted_088"]].corr(method="spearman").iloc[0, 1]
    print("\n=== Robustness summary (0.086 base vs 0.088 stable) ===")
    print(f"  interventions: {n}")
    print(f"  avert cases (>0):   0.086 {avert086}/{n}   0.088 {avert088}/{n}")
    print(f"  cost-saving (<0):   0.086 {save086}/{n}   0.088 {save088}/{n}")
    print(f"  Spearman rank corr of cases averted (0.086 vs 0.088): {rho:.4f}")

    # ---- Cost-effectiveness plane ----
    fig, ax = plt.subplots(figsize=(11, 7))
    for _, r in df.iterrows():
        color = CAT_COLORS.get(r.category, "#999999")
        x0, y0 = r.cases_averted_086, r.net_cost_086 / 1e6
        x1, y1 = r.cases_averted_088, r.net_cost_088 / 1e6
        ax.plot([x0, x1], [y0, y1], color=color, alpha=0.35, lw=1, zorder=1)
        ax.scatter(x0, y0, color=color, marker="o", s=55, zorder=3,
                   edgecolor="white", linewidth=0.6)
        ax.scatter(x1, y1, color=color, marker="^", s=70, zorder=3,
                   edgecolor="white", linewidth=0.6)

    ax.axhline(0, color="#333333", lw=1)
    ax.text(ax.get_xlim()[1], 0, "  cost-neutral", va="bottom", ha="right",
            fontsize=9, color="#333333")
    ax.set_xlabel("Cumulative early syphilis cases averted vs status quo, 2027-2035", fontsize=12)
    ax.set_ylabel("Net incremental cost vs status quo ($M)", fontsize=12)
    ax.set_title("FOI robustness: cost-effectiveness plane, base 0.086 (circles) vs "
                 "stable 0.088 (triangles)", fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], marker="s", color="w", markerfacecolor=CAT_COLORS[c],
                      markersize=10, label=c) for c in CAT_COLORS]
    handles += [
        Line2D([0], [0], marker="o", color="#555", markerfacecolor="#555",
               markersize=9, lw=0, label="FOI 0.086 (base)"),
        Line2D([0], [0], marker="^", color="#555", markerfacecolor="#555",
               markersize=10, lw=0, label="FOI 0.088 (stable)"),
    ]
    ax.legend(handles=handles, fontsize=9, loc="upper left", framealpha=0.9)

    fig.tight_layout()
    png_path = os.path.join(str(SCENARIO_COMPARISON_RESULTS_DIR),
                            f"foi_robustness_extrahi_{ts}.png")
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    print(f"Saved figure: {png_path}")


if __name__ == "__main__":
    main()
