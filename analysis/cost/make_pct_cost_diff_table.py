#!/usr/bin/env python3
"""
make_pct_cost_diff_table.py

Reproduce the manuscript "% Difference in Uncompensated Care Costs (vs Status
Quo)" table as a paste-ready CSV, laid out exactly like the Word/Excel table:

    rows    : Year 2027..2035, then a Cumulative row
    columns : scenarios grouped by intervention type (diagnosis / DoxyPEP /
              combined / targeted-by-care-engagement)

Metric (matches the existing table):
    yearly %   = 100 * incremental_cost(scenario, year) / total_cost(Status Quo, year)
    Cumulative = SUM of the nine yearly percentages for that scenario

Inputs (R cost pipeline, process_intervention_scenarios.R):
    results/processed/results_<date>_<suffix>/incremental_cost_yearly.xlsx
    results/processed/results_<date>_<suffix>/total_annual_cost.xlsx
Pick the run with SYPHILIS_RESULT_SUFFIX (default _hi = base case, 0.086).

Run:  python analysis/cost/make_pct_cost_diff_table.py
Saves CSV to results/processed/scenario_comparisons/.
"""

import csv
import glob
import os
import sys
from datetime import datetime

import pandas as pd

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import PROCESSED_RESULTS_DIR, SCENARIO_COMPARISON_RESULTS_DIR

YEARS = list(range(2027, 2036))
SUFFIX = os.environ.get("SYPHILIS_RESULT_SUFFIX", "_hi").lstrip("_")

# (group header, [(column name in xlsx, display label), ...]) in table order.
GROUPS = [
    ("Diagnosis expansion", [
        ("1.1x Dx", "1.1x Dx"), ("1.2x Dx", "1.2x Dx"), ("1.3x Dx", "1.3x Dx")]),
    ("DoxyPEP expansion", [
        ("6x DP", "6x DP"), ("12x DP", "12x DP"), ("18x DP", "18x DP")]),
    ("Combined strategies", [
        ("1.1x Dx + 6x DP", "1.1x Dx + 6x DP"), ("1.1x Dx + 12x DP", "1.1x Dx + 12x DP"),
        ("1.1x Dx + 18x DP", "1.1x Dx + 18x DP"), ("1.2x Dx + 6x DP", "1.2x Dx + 6x DP"),
        ("1.2x Dx + 12x DP", "1.2x Dx + 12x DP"), ("1.2x Dx + 18x DP", "1.2x Dx + 18x DP"),
        ("1.3x Dx + 6x DP", "1.3x Dx + 6x DP"), ("1.3x Dx + 12x DP", "1.3x Dx + 12x DP"),
        ("1.3x Dx + 18x DP", "1.3x Dx + 18x DP")]),
    ("Targeted strategies by care engagement status", [
        ("1.3x Dx, engaged in care", "1.3x Dx, EIC"),
        ("1.3x Dx, not engaged in care", "1.3x Dx, not-EIC"),
        ("18x DP, engaged in care", "18x DP, EIC"),
        ("18x DP, not engaged in care", "18x DP, not-EIC")]),
]


def latest_run_dir(suffix):
    cands = sorted(glob.glob(os.path.join(str(PROCESSED_RESULTS_DIR),
                                          f"results_[0-9]*_{suffix}")))
    if not cands:
        raise FileNotFoundError(f"No results_<date>_{suffix} under {PROCESSED_RESULTS_DIR}")
    return cands[-1]


def main():
    run_dir = latest_run_dir(SUFFIX)
    print(f"Run: {run_dir}")
    incr = pd.read_excel(os.path.join(run_dir, "incremental_cost_yearly.xlsx")).drop(
        columns=["Unnamed: 0"], errors="ignore")
    total = pd.read_excel(os.path.join(run_dir, "total_annual_cost.xlsx")).drop(
        columns=["Unnamed: 0"], errors="ignore")
    incr = incr[incr["year"].isin(YEARS)].set_index("year").reindex(YEARS)
    total = total[total["year"].isin(YEARS)].set_index("year").reindex(YEARS)
    sq = total["Status Quo"]

    cols, labels, group_row = [], [], []
    for gname, members in GROUPS:
        for k, (col, label) in enumerate(members):
            cols.append(col)
            labels.append(label)
            group_row.append(gname if k == 0 else "")

    # yearly % (= incremental / Status-Quo total cost) and cumulative (= sum of the
    # nine yearly percentages), formatted as 2-decimal percents with a % sign so
    # the CSV pastes straight into the table. Uncompensated care cost is a fixed
    # 10% of total cost, so the % change vs status quo is identical to this.
    def cell(v):
        return f"{v:.2f}%"

    rows = []
    for y in YEARS:
        rows.append([str(y)] + [cell(100.0 * incr.loc[y, c] / sq.loc[y]) for c in cols])
    cum = ["Cumulative"] + [cell(sum(100.0 * incr.loc[y, c] / sq.loc[y] for y in YEARS))
                            for c in cols]

    os.makedirs(str(SCENARIO_COMPARISON_RESULTS_DIR), exist_ok=True)
    ts = datetime.now().strftime("%b%d%Y%H%M")
    tag = "" if SUFFIX == "hi" else f"{SUFFIX}_"
    out_path = os.path.join(str(SCENARIO_COMPARISON_RESULTS_DIR),
                            f"pct_uncompensated_care_cost_diff_{tag}{ts}.csv")
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([""] + group_row)      # group-header row (merge in Excel)
        w.writerow(["Year"] + labels)     # scenario labels
        for r in rows:
            w.writerow(r)
        w.writerow(cum)
    print(f"Saved {out_path}")
    # quick sanity print
    print("\nCumulative row:")
    for lab, v in zip(labels, cum[1:]):
        print(f"  {lab:22s} {v}")


if __name__ == "__main__":
    main()
