#!/usr/bin/env python3
"""
plot_cost_savings_over_time_lines.py

Annual cost savings vs status quo (S0) over time, as lines with 95% UI ribbons,
faceted into the four main-paper intervention types (one panel each):

    Diagnosis expansion   1.1x / 1.2x / 1.3x Dx
    DoxyPEP expansion     6x / 12x / 18x DP
    Combined strategies   1.1-1.3x Dx x 6-18x DP  (S36-S44)
    Targeted strategies   1.3x Dx and 18x DP, by care-engagement (EIC / not-EIC)

All panels share the x-axis (year, 2027-2035) and the y-axis (annual cost savings
vs S0, in millions of 2024 US dollars). Line = per-iteration mean, band = 95% UI,
horizontal line at 0 (above 0 = cheaper than the status quo).

The annual incremental cost equation matches plot_cea.py / the R cost pipeline:
per-iteration non-outreach cost differenced against S0, plus the clamped outreach
term evaluated on the iteration-mean tally and added as a deterministic per-year
offset (avoids the Jensen bias of averaging the clamp per iteration).

Run:  python analysis/intervention_results/main_paper/plot_cost_savings_over_time_lines.py
Saves PNG (+ CSV) to results/processed/scenario_comparisons/.
"""

from __future__ import annotations

import os
import sys
from datetime import datetime

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import SCENARIO_COMPARISON_RESULTS_DIR
from py_cost import (
    BASE_SCENARIO,
    DEFAULT_START_YEAR,
    DEFAULT_END_YEAR,
    READ_COLS,
    common_iterations,
    nonoutreach_per_period,
    outreach_per_period,
    read_tally,
)

BOOTSTRAP_SAMPLES = 2000
SEED = 666

# Scenario -> display label.
LABELS = {
    "Jun2026_S4_hi": "1.1x Dx", "Jun2026_S29_hi": "1.2x Dx", "Jun2026_S5_hi": "1.3x Dx",
    "Jun2026_S14_hi": "6x DP", "Jun2026_S32_hi": "12x DP", "Jun2026_S35_hi": "18x DP",
    "Jun2026_S36_hi": "1.1x Dx + 6x DP", "Jun2026_S37_hi": "1.1x Dx + 12x DP",
    "Jun2026_S38_hi": "1.1x Dx + 18x DP", "Jun2026_S39_hi": "1.2x Dx + 6x DP",
    "Jun2026_S40_hi": "1.2x Dx + 12x DP", "Jun2026_S41_hi": "1.2x Dx + 18x DP",
    "Jun2026_S42_hi": "1.3x Dx + 6x DP", "Jun2026_S43_hi": "1.3x Dx + 12x DP",
    "Jun2026_S44_hi": "1.3x Dx + 18x DP",
    "Jun2026_S7_hi": "1.3x Dx (EIC)", "Jun2026_S27_hi": "1.3x Dx (not-EIC)",
    "Jun2026_S20_hi": "18x DP (EIC)", "Jun2026_S28_hi": "18x DP (not-EIC)",
}

# (panel title, [scenarios], matplotlib colormap or explicit color list)
PANELS = [
    ("Diagnosis expansion",
     ["Jun2026_S4_hi", "Jun2026_S29_hi", "Jun2026_S5_hi"], "Blues"),
    ("DoxyPEP expansion",
     ["Jun2026_S14_hi", "Jun2026_S32_hi", "Jun2026_S35_hi"], "YlOrBr"),
    ("Combined strategies",
     ["Jun2026_S36_hi", "Jun2026_S37_hi", "Jun2026_S38_hi", "Jun2026_S39_hi",
      "Jun2026_S40_hi", "Jun2026_S41_hi", "Jun2026_S42_hi", "Jun2026_S43_hi",
      "Jun2026_S44_hi"], "Greens"),
    ("Targeted strategies",
     ["Jun2026_S7_hi", "Jun2026_S27_hi", "Jun2026_S20_hi", "Jun2026_S28_hi"],
     ["#4472C4", "#8FAADC", "#ED7D31", "#F4B183"]),
]


def panel_colors(spec, n):
    if isinstance(spec, list):
        return spec[:n]
    cmap = plt.get_cmap(spec)
    return [cmap(x) for x in np.linspace(0.40, 0.92, n)]


def annual_savings(scenarios, years, iterations):
    """Return {scenario: savings[n_iter, n_year]} in dollars (savings vs S0)."""
    n = len(iterations)
    incr = {s: np.zeros((n, len(years))) for s in scenarios}
    sum_base = None
    sum_scen = {s: None for s in scenarios}
    for i, it in enumerate(iterations):
        base_df = read_tally(BASE_SCENARIO, it)
        base_nonout = nonoutreach_per_period(base_df)
        byr = base_df["year"].to_numpy()
        base_arr = base_df[READ_COLS].to_numpy(float)
        sum_base = base_arr.copy() if sum_base is None else sum_base + base_arr
        for s in scenarios:
            sdf = read_tally(s, it)
            diff = nonoutreach_per_period(sdf) - base_nonout
            yr = sdf["year"].to_numpy()
            for j, y in enumerate(years):
                incr[s][i, j] = diff[yr == y].sum()
            sarr = sdf[READ_COLS].to_numpy(float)
            sum_scen[s] = sarr.copy() if sum_scen[s] is None else sum_scen[s] + sarr
        if (i + 1) % 100 == 0:
            print(f"    processed {i + 1}/{n} iterations")

    # Clamped outreach: evaluate on the iteration-mean tally, add as a per-year offset.
    mean_base = pd.DataFrame(sum_base / n, columns=READ_COLS)
    mbyr = mean_base["year"].to_numpy()
    for s in scenarios:
        mean_scen = pd.DataFrame(sum_scen[s] / n, columns=READ_COLS)
        outreach = outreach_per_period(mean_scen, mean_base)
        for j, y in enumerate(years):
            incr[s][:, j] += outreach[mbyr == y].sum()
    return {s: -incr[s] for s in scenarios}  # savings = -incremental cost


def main():
    years = list(range(DEFAULT_START_YEAR, DEFAULT_END_YEAR + 1))
    all_scen = [s for _, scs, _ in PANELS for s in scs]
    iterations = common_iterations([BASE_SCENARIO] + all_scen)
    n = len(iterations)
    print(f"Base {BASE_SCENARIO}; {n} common iterations ({iterations[0]}-{iterations[-1]})")

    savings = annual_savings(all_scen, years, iterations)

    rng = np.random.default_rng(SEED)
    boot_idx = rng.integers(0, n, size=(BOOTSTRAP_SAMPLES, n))

    rows = []
    stats = {}
    for s in all_scen:
        sv = savings[s]
        mean = sv.mean(axis=0)
        lo = np.empty(len(years)); hi = np.empty(len(years))
        for j in range(len(years)):
            yb = sv[:, j][boot_idx].mean(axis=1)
            lo[j], hi[j] = np.percentile(yb, [2.5, 97.5])
        stats[s] = (mean, lo, hi)
        for j, y in enumerate(years):
            rows.append({"scenario": s, "label": LABELS[s], "year": y,
                         "mean_cost_savings": mean[j], "savings_lower": lo[j],
                         "savings_upper": hi[j]})

    out_dir = str(SCENARIO_COMPARISON_RESULTS_DIR)
    os.makedirs(out_dir, exist_ok=True)
    ts = datetime.now().strftime("%b%d%Y%H%M")
    csv_path = os.path.join(out_dir, f"cost_savings_over_time_lines_{ts}.csv")
    pd.DataFrame(rows).to_csv(csv_path, index=False)
    print(f"Saved {csv_path}")

    # ---- 4-panel line figure (shared x and y axes) ----
    fig, axes = plt.subplots(1, len(PANELS), figsize=(4.6 * len(PANELS), 5.4),
                             sharey=True)
    for ax, (title, scs, spec) in zip(axes, PANELS):
        colors = panel_colors(spec, len(scs))
        for s, c in zip(scs, colors):
            mean, lo, hi = stats[s]
            ax.plot(years, mean / 1e6, color=c, marker="o", ms=4, linewidth=2,
                    label=LABELS[s])
            ax.fill_between(years, lo / 1e6, hi / 1e6, color=c, alpha=0.15,
                            linewidth=0)
        ax.axhline(0, color="#333", linewidth=0.9)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel("Year", fontsize=10)
        ax.grid(alpha=0.22)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(loc="upper left", frameon=False,
                  fontsize=7.5 if len(scs) > 4 else 9)
    axes[0].set_ylabel("Annual cost savings vs status quo ($M)", fontsize=11)

    fig.suptitle("Annual cost savings over time by intervention type, with 95% UI",
                 fontsize=14, y=0.99)
    fig.text(0.5, 0.935,
             "Savings vs status quo each year ($M); line = mean, band = 95% UI. "
             "Above 0 = cheaper than the status quo.",
             ha="center", fontsize=9.5, color="#444444")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    png = os.path.join(out_dir, f"cost_savings_over_time_lines_{ts}.png")
    fig.savefig(png, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {png}")


if __name__ == "__main__":
    main()
