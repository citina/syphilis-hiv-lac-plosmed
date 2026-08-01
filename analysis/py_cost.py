#!/usr/bin/env python3
"""py_cost.py - shared syphilis cost model + per-iteration bootstrap primitives.

Ported from analysis/cost/process_intervention_scenarios.R to iteration level and
extracted from plot_young_cases_cost.py so the young-adults figures and the
previous-paper CEA (plot_cea) share one implementation. The two outreach terms
clamp the scenario-minus-S0 difference at zero, so they are evaluated on the
iteration-mean tally (matching R, avoiding Jensen inflation); see
cost_component_arrays / iteration_metrics.

BASE_SCENARIO is a module global used as the S0 reference by iteration_metrics;
override it (``py_cost.BASE_SCENARIO = ...``) before calling if needed.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

_ANALYSIS_DIR = Path(__file__).resolve().parent
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))

from path_config import RUNS_DIR

BASE_SCENARIO = "Jun2026_S0_hi"


DEFAULT_BOOTSTRAP_SAMPLES = 500


DEFAULT_SEED = 666


DEFAULT_START_YEAR = 2027


DEFAULT_END_YEAR = 2035


SY_POS_RATE = 0.242


NUM_SCREENINGS = round(100 / SY_POS_RATE)


COST = {
    "dp_new": 128.36,
    "dp_est": 110.72,
    "dp_medical": 32.57,
    "dp_outreach_new": 50.0,
    "dp_outreach_est": 15.0,
    "diagnosis_new": 73.21,
    "diagnosis_est": 55.47,
    "diagnosis_outreach_new": 6489.0,
    "diagnosis_outreach_est": 5163.0,
    "treatment_early": 80.09,
    "treatment_late": 240.27,
    "prep_annual": 2138.4 * 12,
    "hiv_treatment_reach_vls": 12988.4,
    "hiv_diag_prep": 477.92,
    "hiv_diag_age39": 151.56,
    "hiv_diag_age64": 172.47,
    "hiv_diag_age65plus": 184.21,
    "contact_hourly": 25.0,
    "contact_ppl_per_hour": 1.0,
    "contact_base": 1440.0,
}


READ_COLS = [
    "year",
    "new_early_infect_total",
    "new_on_dp_new",
    "new_on_dp_est",
    "on_dp_total",
    "new_aware_early_new",
    "new_aware_early_est",
    "s12_aware",
    "new_com_trt_early_total",
    "new_com_trt_late_total",
    "on_prep",
    "hiv_vls",
    "new_hiv_aware_prep",
    "new_hiv_aware_age39",
    "new_hiv_aware_age64",
    "new_hiv_aware_age65plus",
    "s12_traced",
]


def scenario_code(scenario: str) -> str:
    match = re.search(r"(S\d+)", scenario)
    return match.group(1) if match else scenario


def scenario_dir(scenario: str) -> Path:
    return RUNS_DIR / scenario


def tally_path(scenario: str, iteration: int) -> Path:
    return scenario_dir(scenario) / f"iter{iteration}" / "state_matrices" / f"Tally_{scenario}.csv"


def discover_iterations(scenario: str) -> List[int]:
    folder = scenario_dir(scenario)
    if not folder.is_dir():
        raise FileNotFoundError(f"Scenario folder not found: {folder}")
    iterations: List[int] = []
    for child in folder.iterdir():
        match = re.fullmatch(r"iter(\d+)", child.name)
        if child.is_dir() and match:
            iterations.append(int(match.group(1)))
    return sorted(iterations)


def common_iterations(scenarios: Sequence[str]) -> List[int]:
    sets = [set(discover_iterations(scenario)) for scenario in scenarios]
    common = sorted(set.intersection(*sets))
    if not common:
        raise RuntimeError("No common iterations found across selected scenarios.")
    return common


def read_tally(scenario: str, iteration: int) -> pd.DataFrame:
    path = tally_path(scenario, iteration)
    if not path.is_file():
        raise FileNotFoundError(f"Tally file not found: {path}")
    return pd.read_csv(path, usecols=READ_COLS)


OUTREACH_KEYS = ("dp_outreach_cost", "sy_diag_outreach_cost")


def cost_component_arrays(df: pd.DataFrame, base_df: pd.DataFrame) -> Dict[str, np.ndarray]:
    """Per-period cost component arrays, mirroring process_intervention_scenarios.R.

    The two outreach components clamp the scenario-minus-S0 difference at zero
    (the R ``pmax``). That clamp is convex, so the mean over iterations of the
    per-iteration clamp is NOT the iteration-mean tally fed through the clamp:
    Monte-Carlo noise pushes some iteration-months above S0, ``max`` keeps those,
    and the high outreach unit costs ($6,489 / $5,163 per extra diagnosis)
    inflate the average (Jensen's inequality). Callers that want the R-consistent
    expected outreach must evaluate ``outreach_per_period`` on the iteration-mean
    tally rather than averaging it per iteration (see ``iteration_metrics``)."""
    new_on_dp_new = df["new_on_dp_new"].to_numpy(dtype=float)
    new_on_dp_est = df["new_on_dp_est"].to_numpy(dtype=float)
    on_dp_total = df["on_dp_total"].to_numpy(dtype=float)

    base_new_on_dp_new = base_df["new_on_dp_new"].to_numpy(dtype=float)
    base_new_on_dp_est = base_df["new_on_dp_est"].to_numpy(dtype=float)
    base_new_aware_early_new = base_df["new_aware_early_new"].to_numpy(dtype=float)
    base_new_aware_early_est = base_df["new_aware_early_est"].to_numpy(dtype=float)

    dp_init_cost = new_on_dp_new * COST["dp_new"] + new_on_dp_est * COST["dp_est"]
    dp_ongoing_cost = np.maximum(on_dp_total - new_on_dp_new - new_on_dp_est, 0) * COST["dp_medical"]
    dp_outreach_cost = (
        np.maximum(new_on_dp_new - base_new_on_dp_new, 0) * COST["dp_outreach_new"]
        + np.maximum(new_on_dp_est - base_new_on_dp_est, 0) * COST["dp_outreach_est"]
    )

    aware_new = df["new_aware_early_new"].to_numpy(dtype=float)
    aware_est = df["new_aware_early_est"].to_numpy(dtype=float)
    s12_aware = df["s12_aware"].to_numpy(dtype=float)
    aware_total = aware_new + aware_est
    est_ratio = np.full_like(aware_total, 0.5, dtype=float)
    np.divide(aware_est, aware_total, out=est_ratio, where=aware_total > 0)
    diag_new_excl_s12 = np.maximum(aware_new - s12_aware * (1 - est_ratio), 0)
    diag_est_excl_s12 = np.maximum(aware_est - s12_aware * est_ratio, 0)

    sy_diag_test_cost = (
        diag_new_excl_s12 * NUM_SCREENINGS * COST["diagnosis_new"]
        + diag_est_excl_s12 * NUM_SCREENINGS * COST["diagnosis_est"]
    )
    sy_diag_outreach_cost = (
        np.maximum(diag_new_excl_s12 - base_new_aware_early_new, 0) * COST["diagnosis_outreach_new"]
        + np.maximum(diag_est_excl_s12 - base_new_aware_early_est, 0) * COST["diagnosis_outreach_est"]
    )

    trt_early_cost = df["new_com_trt_early_total"].to_numpy(dtype=float) * COST["treatment_early"]
    trt_late_cost = df["new_com_trt_late_total"].to_numpy(dtype=float) * COST["treatment_late"]

    prep_cost = df["on_prep"].to_numpy(dtype=float) * COST["prep_annual"]
    hiv_trt_cost = df["hiv_vls"].to_numpy(dtype=float) * COST["hiv_treatment_reach_vls"]
    hiv_diag_cost = (
        df["new_hiv_aware_prep"].to_numpy(dtype=float) * COST["hiv_diag_prep"]
        + df["new_hiv_aware_age39"].to_numpy(dtype=float) * COST["hiv_diag_age39"]
        + df["new_hiv_aware_age64"].to_numpy(dtype=float) * COST["hiv_diag_age64"]
        + df["new_hiv_aware_age65plus"].to_numpy(dtype=float) * COST["hiv_diag_age65plus"]
    )

    s12_traced = df["s12_traced"].to_numpy(dtype=float)
    active_tracing = s12_traced > 0
    first_active = np.cumsum(active_tracing) == 1
    s12_traced_cost = np.where(
        active_tracing,
        s12_traced * (COST["contact_hourly"] / COST["contact_ppl_per_hour"])
        + s12_traced * COST["diagnosis_est"]
        + first_active * COST["contact_base"],
        0,
    )

    return {
        "dp_init_cost": dp_init_cost,
        "dp_ongoing_cost": dp_ongoing_cost,
        "dp_outreach_cost": dp_outreach_cost,
        "sy_diag_test_cost": sy_diag_test_cost,
        "sy_diag_outreach_cost": sy_diag_outreach_cost,
        "trt_early_cost": trt_early_cost,
        "trt_late_cost": trt_late_cost,
        "prep_cost": prep_cost,
        "hiv_trt_cost": hiv_trt_cost,
        "hiv_diag_cost": hiv_diag_cost,
        "s12_traced_cost": s12_traced_cost,
    }


def nonoutreach_per_period(df: pd.DataFrame) -> np.ndarray:
    """Per-period cost excluding the two outreach terms (needs no S0 baseline).

    These components are linear in the tally (or use a clamp that does not bind),
    so averaging them per iteration equals evaluating them on the mean tally."""
    comps = cost_component_arrays(df, df)
    return sum(v for k, v in comps.items() if k not in OUTREACH_KEYS)


def outreach_per_period(df: pd.DataFrame, base_df: pd.DataFrame) -> np.ndarray:
    """Per-period DP + syphilis-diagnosis outreach above S0 (clamped at zero)."""
    comps = cost_component_arrays(df, base_df)
    return comps["dp_outreach_cost"] + comps["sy_diag_outreach_cost"]


def calculate_total_cost(df: pd.DataFrame, base_df: pd.DataFrame) -> np.ndarray:
    """Per-period total cost (all components).

    Outreach here is the per-period clamp; summing this per iteration overstates
    outreach (see ``cost_component_arrays``). For the R-consistent expected
    outreach evaluate ``outreach_per_period`` on the iteration-mean tally."""
    return nonoutreach_per_period(df) + outreach_per_period(df, base_df)


def iteration_metrics(
    scenario: str,
    iterations: Sequence[int],
    start_year: int,
    end_year: Optional[int],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = len(iterations)
    cases_averted = np.zeros(n, dtype=float)
    nonoutreach_incr = np.zeros(n, dtype=float)
    baseline_cases = np.zeros(n, dtype=float)
    baseline_cost = np.zeros(n, dtype=float)
    sum_base_tally: Optional[np.ndarray] = None
    sum_scenario_tally: Optional[np.ndarray] = None
    window_mask: Optional[np.ndarray] = None

    for idx, iteration in enumerate(iterations):
        base_df = read_tally(BASE_SCENARIO, iteration)
        scenario_df = read_tally(scenario, iteration)
        if window_mask is None:
            year = base_df["year"].to_numpy()
            window_mask = year >= start_year
            if end_year is not None:
                window_mask = window_mask & (year <= end_year)

        base_cases = base_df.loc[window_mask, "new_early_infect_total"].sum()
        scenario_cases = scenario_df.loc[window_mask, "new_early_infect_total"].sum()
        baseline_cases[idx] = base_cases
        cases_averted[idx] = base_cases - scenario_cases

        # Non-outreach components are evaluated per iteration; they are linear
        # (or use a non-binding clamp) and so already match the R AvgTally result.
        base_nonout = nonoutreach_per_period(base_df)[window_mask].sum()
        scenario_nonout = nonoutreach_per_period(scenario_df)[window_mask].sum()
        baseline_cost[idx] = base_nonout
        nonoutreach_incr[idx] = scenario_nonout - base_nonout

        base_arr = base_df[READ_COLS].to_numpy(dtype=float)
        scenario_arr = scenario_df[READ_COLS].to_numpy(dtype=float)
        if sum_base_tally is None:
            sum_base_tally = base_arr.copy()
            sum_scenario_tally = scenario_arr.copy()
        else:
            sum_base_tally += base_arr
            sum_scenario_tally += scenario_arr

    # Outreach above S0 is a budget quantity defined on expected volumes, so the
    # convex (clamped) outreach terms are evaluated on the iteration-mean tally
    # rather than averaged per iteration. This matches process_intervention_scenarios.R
    # and removes the Jensen-inequality inflation of the $6,489/$5,163 diagnosis
    # outreach. It enters as a deterministic offset shared by every iteration, so
    # the bootstrap UI reflects the stochastic (non-outreach) components.
    mean_base = pd.DataFrame(sum_base_tally / n, columns=READ_COLS)
    mean_scenario = pd.DataFrame(sum_scenario_tally / n, columns=READ_COLS)
    outreach_incr = outreach_per_period(mean_scenario, mean_base)[window_mask].sum()

    incremental_cost = nonoutreach_incr + outreach_incr
    return cases_averted, incremental_cost, baseline_cases, baseline_cost


def bootstrap_summary(
    cases: np.ndarray,
    cost: np.ndarray,
    bootstrap_samples: int,
    rng: np.random.Generator,
) -> Dict[str, float]:
    n_iterations = len(cases)
    sample_indices = rng.integers(0, n_iterations, size=(bootstrap_samples, n_iterations))
    case_boot = cases[sample_indices].mean(axis=1)
    cost_boot = cost[sample_indices].mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        cost_per_case_boot = np.where(case_boot != 0, cost_boot / case_boot, np.nan)
    mean_cases = cases.mean()
    mean_cost = cost.mean()
    mean_cost_per_case = mean_cost / mean_cases if mean_cases != 0 else np.nan
    return {
        "mean_cases_averted": mean_cases,
        "cases_lower": np.percentile(case_boot, 2.5),
        "cases_upper": np.percentile(case_boot, 97.5),
        "mean_incremental_cost": mean_cost,
        "cost_lower": np.percentile(cost_boot, 2.5),
        "cost_upper": np.percentile(cost_boot, 97.5),
        "mean_cost_per_case_averted": mean_cost_per_case,
        "cost_per_case_lower": np.nanpercentile(cost_per_case_boot, 2.5),
        "cost_per_case_upper": np.nanpercentile(cost_per_case_boot, 97.5),
    }


def bootstrap_one(values: np.ndarray, bootstrap_samples: int, rng: np.random.Generator) -> Tuple[float, float, float]:
    n_iterations = len(values)
    sample_indices = rng.integers(0, n_iterations, size=(bootstrap_samples, n_iterations))
    boot = values[sample_indices].mean(axis=1)
    return values.mean(), np.percentile(boot, 2.5), np.percentile(boot, 97.5)
