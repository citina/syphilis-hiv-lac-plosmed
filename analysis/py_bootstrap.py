#!/usr/bin/env python3
"""
py_bootstrap.py - per-iteration bootstrap primitives shared by both papers (Python
port of the logic in the retired MATLAB bootstrap_sy.m / bootstrap_sy_batch.m).

Paper standard (both papers): one matrix of resampled iteration indices,
B = BOOTSTRAP_SAMPLES (2000) rows, seed SEED (666), drawn over a paper's sorted
common iterations and applied to every quantity in every script, so:
  - a quantity that appears in two figures has the same 95% UI in both;
  - differences, sums and ratios are formed within each resample, which pairs
    scenarios, groups, years, numerators and denominators;
  - percentages are ratios of means, 100 * mean(numerator) / mean(denominator),
    computed within each resample for the UI (ratio_pct).
Every script passes the same sorted list of common iterations, so row b of the
matrix resamples the same iterations everywhere. boot_indices / boot_means / ui /
ratio_pct are the young-paper helpers (formerly young_bootstrap.py), unchanged.

Given a scenario's per-iteration Tally CSVs, this module builds a metric matrix
(iterations x periods), aggregates it monthly->yearly the same way the MATLAB
code did (sum for flows, mean for stock metrics; the initial-state row is kept as
period 0 / year 2012), and produces bootstrap mean + 2.5/97.5 percentile CIs by
resampling iteration indices with replacement.

The resampling uses a single index matrix shared across every scenario and
metric in a run (mirroring the one `smpls` matrix in bootstrap_sy_batch.m built
once under rng(666)).  Cumulative CIs are formed from the same bootstrap
resample-means, so the yearly and cumulative bands are coherent.

Reproduction fidelity: on the June 300-iter runs the CIs match the MATLAB output
to Monte-Carlo noise only (means <0.1%, CI bounds <0.5% at meaningful periods).
The residual is the RNG stream (numpy default_rng vs MATLAB randsample), not a
systematic difference - these are linear count metrics.

Consumed by the young-paper scripts (analysis/intervention_results/young_process_runs/)
and by compute_ci.py, the old main-paper producer, which still uses DEFAULT_BS = 500
until the main paper moves to the shared 2000-resample matrix.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

_ANALYSIS_DIR = Path(__file__).resolve().parent
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))

from path_config import RUNS_DIR

# Simulation calendar: the Tally has 1 initial-state row (2012) + 12 months x
# NUM_YEARS.  Model starts 2013; the projection window opens at 2027.
NUM_YEARS = 23
MODEL_START_YEAR = 2012          # label for the initial-state row (period 0)
FIRST_SIM_YEAR = 2013
CUMUL_START_YEAR = 2027

# compute_ci.py (old main-paper producer) only; the paper standard is BOOTSTRAP_SAMPLES.
DEFAULT_BS = 500
DEFAULT_SEED = 666

# Paper standard: one shared (BOOTSTRAP_SAMPLES x n_iterations) resample matrix per paper.
BOOTSTRAP_SAMPLES = 2000
SEED = DEFAULT_SEED


def scenario_dir(scenario: str) -> Path:
    return RUNS_DIR / scenario


def tally_path(scenario: str, iteration: int) -> Path:
    return scenario_dir(scenario) / f"iter{iteration}" / "state_matrices" / f"Tally_{scenario}.csv"


def discover_iterations(scenario: str) -> List[int]:
    """Sorted iteration indices present as iter<N> folders for a scenario."""
    folder = scenario_dir(scenario)
    if not folder.is_dir():
        raise FileNotFoundError(f"Scenario folder not found: {folder}")
    iters = [int(c.name[4:]) for c in folder.iterdir()
             if c.is_dir() and c.name.startswith("iter") and c.name[4:].isdigit()]
    return sorted(iters)


def read_metric_matrix(
    scenario: str,
    metrics: Sequence[str],
    iterations: Sequence[int],
) -> Dict[str, np.ndarray]:
    """Return {metric -> (n_iterations x n_months) float array}.

    All requested metric columns are read from each iteration's Tally in a single
    pass so the (potentially large) CSVs are read once per iteration.
    """
    stacks: Dict[str, List[np.ndarray]] = {m: [] for m in metrics}
    for it in iterations:
        path = tally_path(scenario, it)
        if not path.is_file():
            raise FileNotFoundError(f"Tally file not found: {path}")
        df = pd.read_csv(path, usecols=list(metrics))
        for m in metrics:
            stacks[m].append(df[m].to_numpy(dtype=float))
    return {m: np.vstack(v) for m, v in stacks.items()}


def aggregate(matrix: np.ndarray, yearly: bool, stock: bool) -> np.ndarray:
    """Monthly (n x 277) -> yearly (n x 24) or pass through monthly.

    yearly: period 0 keeps the initial-state row; each subsequent year is the
    sum (flow) or mean (stock) of its 12 months, matching bootstrap_sy_batch.m.
    """
    if not yearly:
        return matrix
    first = matrix[:, :1]
    rest = matrix[:, 1:].reshape(matrix.shape[0], NUM_YEARS, 12)
    yearly_vals = rest.mean(axis=2) if stock else rest.sum(axis=2)
    return np.hstack([first, yearly_vals])


def resample_matrix(n_iterations: int, bs: int = DEFAULT_BS, seed: int = DEFAULT_SEED) -> np.ndarray:
    """(bs x n_iterations) integer index matrix, sampled with replacement.

    Built once per run and shared across every scenario/metric (the single
    `smpls` matrix in bootstrap_sy_batch.m).
    """
    rng = np.random.default_rng(seed)
    return rng.integers(0, n_iterations, size=(bs, n_iterations))


def boot_indices(n_iterations: int, bootstrap_samples: int = BOOTSTRAP_SAMPLES, seed: int = SEED) -> np.ndarray:
    """(bootstrap_samples, n_iterations) resampled iteration indices; identical for identical inputs."""
    return resample_matrix(n_iterations, bootstrap_samples, seed)


def boot_means(values: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Mean over iterations (axis 0 of values) within each resample -> shape (B, ...)."""
    return values[idx].mean(axis=1)


def ui(boot: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """2.5th and 97.5th percentiles over resamples (axis 0)."""
    return np.nanpercentile(boot, 2.5, axis=0), np.nanpercentile(boot, 97.5, axis=0)


def ratio_pct(num: np.ndarray, den: np.ndarray, idx: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Percentage as a ratio of means with its 95% UI: 100 * mean(num) / mean(den)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        point = 100.0 * num.mean(axis=0) / den.mean(axis=0)
        boot = 100.0 * boot_means(num, idx) / boot_means(den, idx)
    lo, hi = ui(boot)
    return point, lo, hi


def bootstrap_shelf(agg: np.ndarray, resample_idx: np.ndarray) -> np.ndarray:
    """(bs x n_periods) matrix of bootstrap resample-means."""
    return agg[resample_idx].mean(axis=1)


def summarize(shelf: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(mean, lower 2.5%, upper 97.5%) across bootstrap resamples, per period."""
    return shelf.mean(axis=0), np.percentile(shelf, 2.5, axis=0), np.percentile(shelf, 97.5, axis=0)


def year_labels() -> np.ndarray:
    return np.arange(MODEL_START_YEAR, MODEL_START_YEAR + NUM_YEARS + 1)   # 2012..2035


def month_labels(n_periods: int) -> np.ndarray:
    return np.arange(n_periods)                                            # 0..276


def cumulative_from(shelf_yearly: np.ndarray,
                    start_year: int = CUMUL_START_YEAR) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Cumulative CI from a yearly bootstrap shelf, accumulating from start_year.

    Returns (years, mean, lower, upper).  Mirrors the cumsum-of-resultShelf in
    bootstrap_sy_batch.m so the cumulative band reuses the yearly resamples.
    """
    years = year_labels()
    start_idx_arr = np.where(years == start_year)[0]
    if start_idx_arr.size == 0:
        raise ValueError(f"start_year {start_year} not in {years[0]}..{years[-1]}")
    start_idx = int(start_idx_arr[0])
    cshelf = np.cumsum(shelf_yearly[:, start_idx:], axis=1)
    mean, lb, ub = summarize(cshelf)
    return years[start_idx:], mean, lb, ub


def ci_frame(periods: np.ndarray, mean: np.ndarray, lb: np.ndarray, ub: np.ndarray,
             period_col: str) -> pd.DataFrame:
    return pd.DataFrame({period_col: periods, "Mean": mean, "LowerBound": lb, "UpperBound": ub})
