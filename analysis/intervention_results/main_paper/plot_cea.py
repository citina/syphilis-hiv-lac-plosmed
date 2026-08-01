#!/usr/bin/env python3
"""
plot_cea.py  (previous-paper cost-effectiveness plane)

Cost-effectiveness plane for the previous-paper scenario set using the June
300-iter runs and the per-iteration paired-bootstrap method in analysis/py_cost.py
(the shared cost model, also used by the young-adults figures).

It ports the full R cost model to iteration level, so BOTH axes carry a 95% UI:
    x = cumulative early syphilis cases averted vs S0 (2027-2035)
    y = incremental total cost vs S0 (per-iteration; outreach evaluated on the
        iteration-mean tally to match the R definition / avoid Jensen inflation)

It reuses iteration_metrics / bootstrap_summary from py_cost (BASE_SCENARIO set to
Jun2026_S0_hi, our reference) and only supplies the previous-paper scenario list,
labels, and colours here.

Run:  python analysis/intervention_results/main_paper/plot_cea.py
Saves to results/processed/scenario_comparisons/.
"""

import os
import sys
from datetime import datetime

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

import py_cost as pc
from py_cost import iteration_metrics, bootstrap_summary, common_iterations
from path_config import SCENARIO_COMPARISON_RESULTS_DIR

# The imported cost/effect functions use this module global as the S0 baseline.
pc.BASE_SCENARIO = "Jun2026_S0_hi"

START_YEAR, END_YEAR = 2027, 2035
BOOTSTRAP_SAMPLES = 500
SEED = 666

# scenario number -> (category, short label)
SCEN = {
    4:  ("Diagnosis Expansion", "1.1x Dx"),
    29: ("Diagnosis Expansion", "1.2x Dx"),
    5:  ("Diagnosis Expansion", "1.3x Dx"),
    14: ("DoxyPEP Expansion", "6x DP"),
    32: ("DoxyPEP Expansion", "12x DP"),
    35: ("DoxyPEP Expansion", "18x DP"),
    36: ("Combined strategies", "S36"), 37: ("Combined strategies", "S37"), 38: ("Combined strategies", "S38"),
    39: ("Combined strategies", "S39"), 40: ("Combined strategies", "S40"), 41: ("Combined strategies", "S41"),
    42: ("Combined strategies", "S42"), 43: ("Combined strategies", "S43"), 44: ("Combined strategies", "S44"),
    7:  ("Targeting", "1.3Dx EIC"),
    27: ("Targeting", "1.3Dx nEIC"),
    20: ("Targeting", "18DP EIC"),
    28: ("Targeting", "18DP nEIC"),
}
ORDER = [4, 29, 5, 14, 32, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 7, 27, 20, 28]
CAT_COLORS = {
    "Diagnosis Expansion": "#4472C4",
    "DoxyPEP Expansion":   "#FFC000",
    "Combined strategies":            "#70AD47",
    "Targeting":           "#ED7D31",
}


def money_m(x, _):
    return f"${x / 1e6:.0f}M"


def main() -> None:
    scenarios = [f"Jun2026_S{n}_hi" for n in ORDER]
    iterations = common_iterations([pc.BASE_SCENARIO] + scenarios)
    print(f"Base: {pc.BASE_SCENARIO}; {len(iterations)} common iters "
          f"({iterations[0]}-{iterations[-1]})")

    rows = []
    for idx, (n, scen) in enumerate(zip(ORDER, scenarios)):
        cases, cost, _bc, _bk = iteration_metrics(scen, iterations, START_YEAR, END_YEAR)
        rng = np.random.default_rng(SEED + idx)
        s = bootstrap_summary(cases, cost, BOOTSTRAP_SAMPLES, rng)
        cat, lab = SCEN[n]
        rows.append({"n": n, "label": lab, "category": cat, **s})
        print(f"  S{n:<2} {lab:11s} averted={s['mean_cases_averted']:>7,.0f} "
              f"cost={s['mean_incremental_cost']/1e6:>7.1f}M")
    df = pd.DataFrame(rows)

    os.makedirs(str(SCENARIO_COMPARISON_RESULTS_DIR), exist_ok=True)
    ts = datetime.now().strftime("%b%d%Y%H%M")
    csv_path = os.path.join(str(SCENARIO_COMPARISON_RESULTS_DIR),
                            f"cea_python_jun_{ts}.csv")
    df.to_csv(csv_path, index=False)
    print(f"Saved table: {csv_path}")

    fig, ax = plt.subplots(figsize=(11.5, 7.5))
    for _, r in df.iterrows():
        color = CAT_COLORS[r.category]
        x, y = r.mean_cases_averted, r.mean_incremental_cost
        ax.errorbar(
            x, y,
            xerr=[[x - r.cases_lower], [r.cases_upper - x]],
            yerr=[[y - r.cost_lower], [r.cost_upper - y]],
            fmt="o", color=color, ecolor=color, ms=7, capsize=3, elinewidth=1,
            alpha=0.9, zorder=3,
        )
        ax.annotate(r.label, (x, y), textcoords="offset points", xytext=(7, 4),
                    fontsize=7.5, color="#333333")

    ax.axhline(0, color="#333333", lw=0.9)
    ax.axvline(0, color="#333333", lw=0.9)
    ax.set_xlabel("Cumulative early syphilis cases averted vs status quo, 2027-2035", fontsize=12)
    ax.set_ylabel("Incremental total cost vs status quo", fontsize=12)
    ax.yaxis.set_major_formatter(FuncFormatter(money_m))
    ax.set_title("CEA plane (per-iteration paired bootstrap, June 300-iter): "
                 "95% UI on both axes", fontsize=12)
    ax.grid(alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c,
                      markersize=10, label=k) for k, c in CAT_COLORS.items()]
    ax.legend(handles=handles, fontsize=9, loc="upper left", framealpha=0.9,
              title="error bars = 95% UI (both axes)")

    fig.tight_layout()
    png = os.path.join(str(SCENARIO_COMPARISON_RESULTS_DIR),
                       f"cea_python_jun_{ts}.png")
    fig.savefig(png, dpi=150, bbox_inches="tight")
    print(f"Saved figure: {png}")


if __name__ == "__main__":
    main()
