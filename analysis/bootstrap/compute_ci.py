#!/usr/bin/env python3
"""
compute_ci.py - Python drop-in replacement for bootstrap_sy_batch.m.

Writes the SAME per-scenario CI CSVs that the retired MATLAB bootstrap produced,
into each scenario's results/runs/<scenario>/ folder, using the identical file
names / column layout the downstream scripts already read:

    yearly flow  : <metric>_<scenario>_yr.csv   (Year, Mean, LowerBound, UpperBound)
                   + cumul_<metric>_<scenario>_yr.csv when cumulative is on
    yearly stock : <metric>_<scenario>_yr.csv   (yearly MEAN instead of sum)
    monthly      : <metric>_<scenario>.csv      (Month, Mean, LowerBound, UpperBound)

Because the file contract is unchanged, the consumers need no edits:
    main_paper/compare_yearly_infections.py, main_paper/plot_cumulative_bar.py (infection pass)
    generate_diagnosis_summary.py                                   (diagnosis pass)
    generate_dp_prep_summary.py                                     (dp_prep pass)
    calibration/plot_treatment_vs_simulation.py                     (com_trt pass)

Config mirrors the three committed bootstrap_sy_batch.m passes (see its header
comment) at iterations 1..300, 500 samples, seed 666.  The com_trt pass is
defined for completeness (it fully replaces the single-scenario bootstrap_sy.m)
but left disabled by default so this generator does not overwrite the
young-provenance com_trt CIs; enable it by flipping ``enabled`` when you want to
regenerate them.

Run:
    python analysis/bootstrap/compute_ci.py                 # all enabled passes
    python analysis/bootstrap/compute_ci.py infection       # one pass by name
"""
from __future__ import annotations

import os
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Sequence

import pandas as pd

_ANALYSIS_DIR = Path(__file__).resolve().parents[1]   # py_bootstrap.py lives in analysis/
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))

import py_bootstrap as pb

BS = pb.DEFAULT_BS
SEED = pb.DEFAULT_SEED
ITERATIONS = list(range(1, 301))          # previous-paper 300-iter set

# --- Scenario groups (folder short-numbers -> Jun2026_S<n>_hi) ---------------
INFECT_SCEN = [0, 4, 29, 5, 30, 31, 2, 6, 14, 15, 3, 32, 33, 34, 35, 16,
               36, 37, 38, 39, 40, 41, 42, 43, 44, 7, 27, 20, 28]
DIAG_SCEN = [0, 4, 29, 5, 30, 31]
DPPREP_SCEN = [0, 2, 6, 14, 15, 3, 32, 33, 34, 35, 16]
COMTRT_SCEN = [0]                         # calibration reads only S0

COMTRT_METRICS = [f"new_com_trt_{stage}_{strat}"
                  for stage in ("early", "late")
                  for strat in ("total", "pwh", "peh", "meth", "b", "h", "w")]


# Run-folder suffix (default _hi = base case, FOI 0.086). Set SYPHILIS_CI_SUFFIX
# to bootstrap a transmission-intensity variant, e.g. SYPHILIS_CI_SUFFIX=extrahi
# for the 0.088 runs (writes CI CSVs into the Jun2026_S<n>_extrahi folders).
_CI_SUFFIX = os.environ.get("SYPHILIS_CI_SUFFIX", "hi")


def _names(nums: Sequence[int]) -> List[str]:
    return [f"Jun2026_S{n}_{_CI_SUFFIX}" for n in nums]


# --- Passes (one dict per committed bootstrap_sy_batch.m configuration) ------
# metrics : tally columns to bootstrap
# yearly  : True -> monthly aggregated to yearly (_yr.csv); False -> monthly (.csv)
# stock   : metrics aggregated by yearly MEAN instead of SUM (yearly only)
# cumul   : also write cumul_<metric>_<scenario>_yr.csv (flow, yearly only)
PASSES: Dict[str, dict] = {
    "infection": dict(
        scenarios=_names(INFECT_SCEN),
        metrics=["new_early_infect_total", "new_late_infect_total"],
        yearly=True, stock=[], cumul=True, enabled=True,
    ),
    "diagnosis": dict(
        scenarios=_names(DIAG_SCEN),
        metrics=["new_aware_early_total", "sy_early_total"],
        yearly=False, stock=[], cumul=False, enabled=True,
    ),
    "dp_prep": dict(
        scenarios=_names(DPPREP_SCEN),
        metrics=["on_dp_total", "on_prep"],
        yearly=True, stock=["on_dp_total"], cumul=False, enabled=True,
    ),
    "com_trt": dict(
        scenarios=_names(COMTRT_SCEN),
        metrics=COMTRT_METRICS,
        yearly=True, stock=[], cumul=False, enabled=False,
    ),
}


def run_pass(name: str, cfg: dict, resample_idx) -> None:
    scenarios = cfg["scenarios"]
    metrics = cfg["metrics"]
    yearly = cfg["yearly"]
    stock = set(cfg["stock"])
    cumul = cfg["cumul"]
    print(f"\n=== pass '{name}': {len(scenarios)} scenarios x {len(metrics)} metrics "
          f"({'yearly' if yearly else 'monthly'}{', +cumul' if cumul else ''}) ===")

    for scenario in scenarios:
        folder = pb.scenario_dir(scenario)
        if not folder.is_dir():
            print(f"  [skip] {scenario}: folder not found")
            continue
        try:
            mats = pb.read_metric_matrix(scenario, metrics, ITERATIONS)
        except FileNotFoundError as exc:
            print(f"  [skip] {scenario}: {exc}")
            continue

        # memo (n_iterations | bs | timestamp), matching the MATLAB memo.txt
        pd.DataFrame([[len(ITERATIONS), BS, datetime.now()]]).to_csv(
            folder / "memo.txt", sep="|", header=False, index=False)

        written = 0
        for metric in metrics:
            agg = pb.aggregate(mats[metric], yearly=yearly, stock=metric in stock)
            shelf = pb.bootstrap_shelf(agg, resample_idx)
            mean, lb, ub = pb.summarize(shelf)
            if yearly:
                frame = pb.ci_frame(pb.year_labels(), mean, lb, ub, "Year")
                frame.to_csv(folder / f"{metric}_{scenario}_yr.csv", index=False)
            else:
                frame = pb.ci_frame(pb.month_labels(agg.shape[1]), mean, lb, ub, "Month")
                frame.to_csv(folder / f"{metric}_{scenario}.csv", index=False)
            written += 1

            if cumul and yearly and metric not in stock:
                cyears, cmean, clb, cub = pb.cumulative_from(shelf)
                cframe = pb.ci_frame(cyears, cmean, clb, cub, "Year")
                cframe.to_csv(folder / f"cumul_{metric}_{scenario}_yr.csv", index=False)
                written += 1
        print(f"  [ok]   {scenario}: {written} CSV(s)")


def main() -> None:
    wanted = sys.argv[1:]
    resample_idx = pb.resample_matrix(len(ITERATIONS), BS, SEED)
    ran = 0
    for name, cfg in PASSES.items():
        if wanted:
            if name not in wanted:
                continue
        elif not cfg["enabled"]:
            print(f"(pass '{name}' disabled by default; run "
                  f"`python compute_ci.py {name}` to force it)")
            continue
        run_pass(name, cfg, resample_idx)
        ran += 1
    print(f"\n=== done ({ran} pass(es), iterations 1..{ITERATIONS[-1]}, "
          f"{BS} samples, seed {SEED}) ===")


if __name__ == "__main__":
    main()
