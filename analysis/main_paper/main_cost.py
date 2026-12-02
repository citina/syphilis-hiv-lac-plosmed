#!/usr/bin/env python3
"""
main_cost.py - costs, cases averted and cost-effectiveness by scenario, with 95% UIs (main paper).

Every cost comes from the shared cost model analysis/py_cost.py, run per iteration on
iterations 1-300 of each scenario and of the status quo, with the main paper's submitted
rule: DoxyPEP-detected diagnoses are charged screening tests (exclude_dp_detected=False)
and syphilis-diagnosis outreach is charged (diagnosis_outreach=True). The two outreach
terms clamp the scenario-minus-status-quo difference at zero, so, as in py_cost and the R
reference, they are evaluated once on the iteration-mean tallies and added to every
iteration (zero-width UI for those two components).

Writes to paper_main/data/ (all costs in full, 100% dollars; the notebook applies
main_config.COST_SHARE: 10% for the submitted paper, 100% for the revision):
  main_ce_plane.csv               Fig 3, Fig S13, Fig S14, Fig S15: for every intervention
                                  at both intensities, cumulative 2027-2035 early syphilis
                                  cases averted, incremental cost and cost per case averted.
  main_cost_by_year.csv           Table 4, Table S4 and cost over time: status quo cost,
                                  scenario cost, incremental cost, and % difference in cost
                                  vs the status quo (= incremental / status quo cost) for each
                                  year 2027-2035 and for "2027-2035" (the Overall row: total
                                  incremental / total status quo cost).
  main_cost_components_by_year.csv  Fig 4: incremental cost by cost component, each year
                                  and 2027-2035.
  main_cost_components_status_quo.csv  Status quo cost by component, each year and
                                  2027-2035, with each component's share of the total.

With MAIN_RUNSET=rev2026 (the revision runs) the costs follow the Rev2026 rule of py_cost (screens tallied by
the model x unit cost) and main_ce_plane_rev2026.csv also has the new HIV infections averted
(hiv_cases_averted, status_quo_hiv_cases, pct_hiv_cases_averted) and HIV plus early syphilis infections
averted (hiv_and_syphilis_cases_averted), each with its UI.

Point estimate = mean over iterations; UI = 2.5/97.5 percentiles over the shared resamples
(analysis/py_bootstrap.py: B = 2000, seed 666). Ratios (cost per case, % differences,
shares) are ratios of means, with the UI from the same ratio in each resample.

Run from the repo root:  python analysis/main_paper/main_cost.py
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

# Main paper's submitted cost rule.
EXCLUDE_DP_DETECTED = False
DIAGNOSIS_OUTREACH = True

# (py_cost component key, label) - same labels as the young paper.
COMPONENTS = [
    ("prep_cost", "HIV preexposure prophylaxis (PrEP)"),
    ("hiv_trt_cost", "HIV treatment (antiretroviral therapy)"),
    ("hiv_diag_cost", "HIV diagnosis"),
    ("sy_diag_test_cost", "Syphilis screening tests"),
    ("sy_diag_outreach_cost", "Syphilis screening outreach above status quo"),
    ("trt_early_cost", "Early syphilis treatment"),
    ("trt_late_cost", "Late syphilis treatment"),
    ("dp_init_cost", "DoxyPEP initiation visits"),
    ("dp_ongoing_cost", "DoxyPEP follow-up care"),
    ("dp_outreach_cost", "DoxyPEP outreach above status quo"),
]
# Revision runs (MAIN_RUNSET=rev2026): the Rev2026 cost rule of py_cost (screens tallied by the model x unit
# cost; no cost per diagnosis). DoxyPEP outreach only in scenarios that expand DoxyPEP (mc.DP_EXPANSION).
CHARGE_SYMPTOM_VISITS = True     # symptom-driven diagnoses are charged a visit + test (Citina, 2026-11-11)
if mc.RUNSET == "rev2026":
    COMPONENTS = [
        ("prep_cost", "HIV preexposure prophylaxis (PrEP)"),
        ("hiv_trt_cost", "HIV treatment (antiretroviral therapy)"),
        ("hiv_diag_cost", "HIV confirmatory tests"),
        # a screen is one check-in: visit, syphilis test and HIV test (py_cost, Rev2026 rule)
        ("sy_screen_cost", "Routine screening (visit, syphilis test, HIV test)"),
        ("sy_program_cost", "Outreach screening program"),
        ("sy_symptom_visit_cost", "Symptom-driven syphilis visits"),
        ("trt_early_cost", "Early syphilis treatment"),
        ("trt_late_cost", "Late syphilis treatment"),
        ("dp_init_cost", "DoxyPEP initiation visits"),
        ("dp_ongoing_cost", "DoxyPEP follow-up care"),
        ("dp_outreach_cost", "DoxyPEP outreach above status quo"),
    ]
OVERALL = f"{mc.START_YEAR}-{mc.END_YEAR}"
CASES_COL = "new_early_infect_total"
HIV_CASES_COL = "new_hiv_infect"


@dataclass
class ScenarioCost:
    """Per-iteration yearly arrays, shape (n_iterations, len(mc.YEARS))."""
    comps: Dict[str, np.ndarray]
    cases: np.ndarray
    hiv_cases: np.ndarray = None     # new HIV infections (revision runs only)

    @property
    def total(self) -> np.ndarray:
        return sum(self.comps.values())


def _mean_tally(t: Dict[str, np.ndarray]) -> Dict[str, np.ndarray]:
    return {c: (v if c == "year" else v.mean(axis=0)) for c, v in t.items()}


def scenario_costs_rev2026(suffix: str, nums: Sequence[int]) -> Dict[int, ScenarioCost]:
    """As scenario_costs, under the Rev2026 cost rule."""
    cols = pc.REV2026_READ_COLS + [HIV_CASES_COL]
    base = mc.read_tallies(mc.run_name(0, suffix), cols)
    base_mean = _mean_tally(base)
    out: Dict[int, ScenarioCost] = {}
    for num in dict.fromkeys([0, *nums]):
        t = base if num == 0 else mc.read_tallies(mc.run_name(num, suffix), cols)
        per_iter = pc.rev2026_cost_component_arrays(t, CHARGE_SYMPTOM_VISITS, mc.PROGRAM_TARGET.get(num, "all"))
        n = t[CASES_COL].shape[0]
        comps = {key: mc.yearly(per_iter[key], t["year"], mc.YEARS) for key, _ in COMPONENTS
                 if key != "dp_outreach_cost"}
        outreach = np.zeros(len(t["year"]))
        if num in mc.DP_EXPANSION:
            outreach = pc.rev2026_dp_outreach(_mean_tally(t), base_mean)
        comps["dp_outreach_cost"] = np.repeat(mc.yearly(outreach[None, :], t["year"], mc.YEARS), n, axis=0)
        out[num] = ScenarioCost(comps, mc.yearly(t[CASES_COL], t["year"], mc.YEARS),
                                mc.yearly(t[HIV_CASES_COL], t["year"], mc.YEARS))
        print(f"  {mc.run_name(num, suffix)}: costed")
    return out


def scenario_costs(suffix: str, nums: Sequence[int]) -> Dict[int, ScenarioCost]:
    """{num: ScenarioCost} for the status quo (num 0) and each scenario at one intensity."""
    if mc.RUNSET == "rev2026":
        return scenario_costs_rev2026(suffix, nums)
    cols = pc.read_cols(EXCLUDE_DP_DETECTED) + [CASES_COL]
    base = mc.read_tallies(mc.run_name(0, suffix), cols, optional=pc.DP_INIT_POS_COLS)
    base_mean = _mean_tally(base)
    out: Dict[int, ScenarioCost] = {}
    for num in dict.fromkeys([0, *nums]):
        t = base if num == 0 else mc.read_tallies(mc.run_name(num, suffix), cols, optional=pc.DP_INIT_POS_COLS)
        per_iter = pc.cost_component_arrays(t, t, EXCLUDE_DP_DETECTED, DIAGNOSIS_OUTREACH)  # outreach vs itself = 0
        on_mean = pc.cost_component_arrays(_mean_tally(t), base_mean, EXCLUDE_DP_DETECTED, DIAGNOSIS_OUTREACH)
        n = t[CASES_COL].shape[0]
        comps = {}
        for key, _ in COMPONENTS:
            if key in pc.OUTREACH_KEYS:
                offset = mc.yearly(on_mean[key][None, :], t["year"], mc.YEARS)
                comps[key] = np.repeat(offset, n, axis=0)
            else:
                comps[key] = mc.yearly(per_iter[key], t["year"], mc.YEARS)
        out[num] = ScenarioCost(comps, mc.yearly(t[CASES_COL], t["year"], mc.YEARS))
        print(f"  {mc.run_name(num, suffix)}: costed")
    return out


def _with_overall(a: np.ndarray) -> np.ndarray:
    """(n, years) -> (n, years + 1), last column = sum over 2027-2035."""
    return np.hstack([a, a.sum(axis=1, keepdims=True)])


def _stat(values: np.ndarray, idx: np.ndarray):
    lo, hi = pb.ui(pb.boot_means(values, idx))
    return values.mean(axis=0), lo, hi


def _ratio(num: np.ndarray, den: np.ndarray, idx: np.ndarray, scale: float = 1.0):
    """Ratio of means with its UI (scale 100 for a percentage)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        point = scale * num.mean(axis=0) / den.mean(axis=0)
        boot = scale * pb.boot_means(num, idx) / pb.boot_means(den, idx)
    lo, hi = pb.ui(np.where(np.isfinite(boot), boot, np.nan))
    return point, lo, hi


def _meta(intensity: float, num: int) -> dict:
    s = mc.BY_NUM[num]
    return dict(intensity=intensity, num=num, scenario=s.name, label=s.label, category=s.category)


def ce_rows(intensity: float, costs: Dict[int, ScenarioCost], idx: np.ndarray) -> List[dict]:
    sq = costs[0]
    sq_cases = sq.cases.sum(axis=1)
    rows = []
    for num, c in costs.items():
        if num == 0:
            continue
        averted = sq_cases - c.cases.sum(axis=1)
        incr = (c.total - sq.total).sum(axis=1)
        ca, inc, cpc = _stat(averted, idx), _stat(incr, idx), _ratio(incr, averted, idx)
        pct = _ratio(averted, sq_cases, idx, 100.0)
        rows.append({**_meta(intensity, num),
                     "status_quo_cases": sq_cases.mean(),
                     "cases_averted": ca[0], "cases_averted_lower_95ui": ca[1], "cases_averted_upper_95ui": ca[2],
                     "pct_cases_averted": pct[0], "pct_cases_averted_lower_95ui": pct[1],
                     "pct_cases_averted_upper_95ui": pct[2],
                     "incremental_cost": inc[0], "incremental_cost_lower_95ui": inc[1],
                     "incremental_cost_upper_95ui": inc[2],
                     "cost_per_case_averted": cpc[0], "cost_per_case_averted_lower_95ui": cpc[1],
                     "cost_per_case_averted_upper_95ui": cpc[2]})
        if c.hiv_cases is not None:     # revision runs: HIV infections averted, alone and with early syphilis
            sq_hiv = sq.hiv_cases.sum(axis=1)
            hiv = sq_hiv - c.hiv_cases.sum(axis=1)
            for key, v in (("hiv_cases_averted", hiv), ("hiv_and_syphilis_cases_averted", hiv + averted)):
                m, lo, hi = _stat(v, idx)
                rows[-1].update({key: m, f"{key}_lower_95ui": lo, f"{key}_upper_95ui": hi})
            pct_hiv = _ratio(hiv, sq_hiv, idx, 100.0)
            rows[-1].update({"status_quo_hiv_cases": sq_hiv.mean(), "pct_hiv_cases_averted": pct_hiv[0],
                             "pct_hiv_cases_averted_lower_95ui": pct_hiv[1],
                             "pct_hiv_cases_averted_upper_95ui": pct_hiv[2]})
    return rows


def cost_by_year_rows(intensity: float, costs: Dict[int, ScenarioCost], idx: np.ndarray) -> List[dict]:
    periods = [str(y) for y in mc.YEARS] + [OVERALL]
    sq_total = _with_overall(costs[0].total)
    sqs = _stat(sq_total, idx)
    rows = []
    for num, c in costs.items():
        total = _with_overall(c.total)
        incr = total - sq_total
        tot, inc, pct = _stat(total, idx), _stat(incr, idx), _ratio(incr, sq_total, idx, 100.0)
        for j, period in enumerate(periods):
            rows.append({**_meta(intensity, num), "year": period,
                         "status_quo_cost": sqs[0][j], "status_quo_cost_lower_95ui": sqs[1][j],
                         "status_quo_cost_upper_95ui": sqs[2][j],
                         "scenario_cost": tot[0][j], "scenario_cost_lower_95ui": tot[1][j],
                         "scenario_cost_upper_95ui": tot[2][j],
                         "incremental_cost": inc[0][j], "incremental_cost_lower_95ui": inc[1][j],
                         "incremental_cost_upper_95ui": inc[2][j],
                         "pct_cost_difference": pct[0][j], "pct_cost_difference_lower_95ui": pct[1][j],
                         "pct_cost_difference_upper_95ui": pct[2][j]})
    return rows


def component_rows(intensity: float, costs: Dict[int, ScenarioCost], idx: np.ndarray) -> List[dict]:
    periods = [str(y) for y in mc.YEARS] + [OVERALL]
    sq = costs[0]
    rows = []
    for num, c in costs.items():
        if num == 0:
            continue
        for key, label in COMPONENTS:
            incr = _with_overall(c.comps[key] - sq.comps[key])
            m, lo, hi = _stat(incr, idx)
            for j, period in enumerate(periods):
                rows.append({**_meta(intensity, num), "year": period, "component": key,
                             "component_label": label, "incremental_cost": m[j],
                             "incremental_cost_lower_95ui": lo[j], "incremental_cost_upper_95ui": hi[j]})
    return rows


def status_quo_component_rows(intensity: float, costs: Dict[int, ScenarioCost], idx: np.ndarray) -> List[dict]:
    periods = [str(y) for y in mc.YEARS] + [OVERALL]
    sq = costs[0]
    total = _with_overall(sq.total)
    rows = []
    for key, label in COMPONENTS:
        comp = _with_overall(sq.comps[key])
        m, lo, hi = _stat(comp, idx)
        share = _ratio(comp, total, idx, 100.0)
        for j, period in enumerate(periods):
            rows.append({"intensity": intensity, "year": period, "component": key, "component_label": label,
                         "cost": m[j], "cost_lower_95ui": lo[j], "cost_upper_95ui": hi[j],
                         "pct_of_total": share[0][j], "pct_of_total_lower_95ui": share[1][j],
                         "pct_of_total_upper_95ui": share[2][j]})
    return rows


def main() -> None:
    idx = pb.boot_indices(len(mc.ITERATIONS))
    nums = [s.num for s in mc.INTERVENTIONS]
    ce, by_year, comps, sq_comps = [], [], [], []
    for intensity, suffix in mc.INTENSITIES.items():
        print(f"Intensity {intensity} (_{suffix})")
        have = mc.available([0, *nums], suffix)
        if 0 not in have or len(have) < 2:      # revision runs: an intensity joins when its status quo is in
            continue
        costs = scenario_costs(suffix, [n for n in have if n != 0])
        ce += ce_rows(intensity, costs, idx)
        by_year += cost_by_year_rows(intensity, costs, idx)
        comps += component_rows(intensity, costs, idx)
        sq_comps += status_quo_component_rows(intensity, costs, idx)
    mc.write_csv(pd.DataFrame(ce), "main_ce_plane")
    mc.write_csv(pd.DataFrame(by_year), "main_cost_by_year")
    mc.write_csv(pd.DataFrame(comps), "main_cost_components_by_year")
    mc.write_csv(pd.DataFrame(sq_comps), "main_cost_components_status_quo")


if __name__ == "__main__":
    main()
