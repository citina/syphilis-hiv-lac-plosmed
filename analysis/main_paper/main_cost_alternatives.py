#!/usr/bin/env python3
"""
main_cost_alternatives.py - the main-text scenarios' incremental cost under the submitted cost rule,
the revised base-case rule, and the tests-per-diagnosis sensitivity analysis, for the
cost-calculation section of paper_main/figures_1st_submission/checks/compare_figures.html (make_compare_page.py).

Rules (2027-2035, base case 0.086, full 100% costs; the page applies COST_SHARE):
  submitted    as main_cost.py: syphilis screening tests = every early syphilis diagnosis made by
               routine screening or by the test in DoxyPEP care x 413 tests x cost per test ($73.21
               not-EIC, $55.47 EIC); diagnosis outreach = each month, max(diagnoses above the status
               quo, 0) x $6,489 not-EIC / $5,163 EIC; DoxyPEP outreach in every scenario.
  revised      the revised base case. Screening tests as submitted. Diagnosis outreach is charged on
               the diagnoses made only because of the expansion: routine-screening diagnoses x
               (m - 1)/m, where m is the scenario's diagnosis multiplier for the care group (the model
               diagnoses a person if u < m x p, so a share (m - 1)/m of the scenario's diagnoses fall
               in p <= u < m x p). Each such diagnosis needs 413 tests, and outreach costs $50 per test
               not-EIC and $15 per test EIC, the per-person values of DoxyPEP outreach. DoxyPEP outreach
               only in scenarios that expand DoxyPEP.
  sensitivity  revised, but test positivity falls with early syphilis prevalence: routine-screening
               tests per diagnosis in month t = 413 x (status quo prevalence(t) / scenario
               prevalence(t)) ** 0.5, for the screening tests and for the outreach tests. The status
               quo keeps 413; diagnoses at DoxyPEP visits keep 413. Prevalence = sy_early_total,
               iteration-mean by month.
Every other component (DoxyPEP initiation and follow-up, syphilis treatment, PrEP, ART, HIV
diagnosis) is the same under all rules and as in main_cost.py. Scenario minus status quo in each
iteration; the clamped outreach terms on the iteration-mean tallies (a fixed offset, as in
py_cost). Means over iterations 1-300; UIs from the shared resamples (analysis/py_bootstrap.py);
cost per case averted is a ratio of means.

Writes paper_main/data/main_cost_alternatives.csv (2027-2035) and main_cost_alternatives_by_year.csv (the same
components and net change for each year, e.g. 2027 for the first-year figure, Fig S19).
Run from the repo root:  python analysis/main_paper/main_cost_alternatives.py
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

INTENSITY = 0.086
CASES_COL = "new_early_infect_total"
PREV_COL = "sy_early_total"
OUTREACH_PER_TEST = {"new": 50.0, "est": 15.0}      # revised diagnosis outreach, $ per test (as DoxyPEP outreach)
PREVALENCE_EXPONENT = 0.5                           # sensitivity: tests per diagnosis ~ prevalence ratio ** 0.5
COMPONENTS = ["sy_diag_test_cost", "sy_diag_outreach_cost", "dp_init_cost", "dp_ongoing_cost",
              "dp_outreach_cost", "trt_early_cost", "trt_late_cost", "prep_cost", "hiv_trt_cost",
              "hiv_diag_cost"]
OTHER = ["dp_init_cost", "dp_ongoing_cost", "trt_early_cost", "trt_late_cost", "prep_cost",
         "hiv_trt_cost", "hiv_diag_cost"]
# num: (diagnosis multiplier in care, not in care, expands DoxyPEP)
SCENARIOS: Dict[int, tuple] = {
    4: (1.1, 1.1, False), 29: (1.2, 1.2, False), 5: (1.3, 1.3, False),
    14: (1, 1, True), 32: (1, 1, True), 35: (1, 1, True),
    36: (1.1, 1.1, True), 37: (1.1, 1.1, True), 38: (1.1, 1.1, True),
    39: (1.2, 1.2, True), 40: (1.2, 1.2, True), 41: (1.2, 1.2, True),
    42: (1.3, 1.3, True), 43: (1.3, 1.3, True), 44: (1.3, 1.3, True),
    7: (1.3, 1, False), 27: (1, 1.3, False), 20: (1, 1, True), 28: (1, 1, True),
}


def costed(num: int, suffix: str) -> dict:
    """Window (2027-2035) arrays of one run: per-iteration sums (n,), monthly routine diagnoses
    (n, months), iteration-mean prevalence (months,) and the iteration-mean tally."""
    cols = list(dict.fromkeys(pc.read_cols(False) + pc.read_cols(True))) + [CASES_COL, PREV_COL]
    t = mc.read_tallies(mc.run_name(num, suffix), cols, optional=pc.DP_INIT_POS_COLS)
    w = (t["year"] >= mc.START_YEAR) & (t["year"] <= mc.END_YEAR)
    comps = pc.cost_component_arrays(t, t, False, True)          # submitted rule; outreach vs itself = 0
    rn, re_ = pc.screened_diagnoses(t, True)                     # routine screening only
    rn, re_ = rn[:, w], re_[:, w]
    routine_cost = (rn * pc.COST["diagnosis_new"] + re_ * pc.COST["diagnosis_est"]) * pc.NUM_SCREENINGS
    return dict(
        window=w, years=np.asarray(t["year"])[w],
        comps={k: v[:, w] for k, v in comps.items()},              # monthly, (iterations, months)
        rn=rn, re=re_, routine_cost=routine_cost,
        prev=t[PREV_COL][:, w].mean(axis=0),
        cases=t[CASES_COL][:, w].sum(axis=1),
        mean={c: (v if c == "year" else v.mean(axis=0)) for c, v in t.items()},
    )


def stat(v: np.ndarray, idx: np.ndarray):
    lo, hi = pb.ui(pb.boot_means(v, idx))
    return float(v.mean()), float(lo), float(hi)


def ratio(num: np.ndarray, den: np.ndarray, idx: np.ndarray):
    lo, hi = pb.ui(pb.boot_means(num, idx) / pb.boot_means(den, idx))
    return float(num.mean() / den.mean()), float(lo), float(hi)


def main() -> None:
    suffix = mc.INTENSITIES[INTENSITY]
    idx = pb.boot_indices(len(mc.ITERATIONS))
    sq = costed(0, suffix)
    w = sq["window"]
    sq_dn, sq_de = pc.screened_diagnoses(sq["mean"], False)
    rows: List[dict] = []
    year_rows: List[dict] = []
    years = sq["years"]
    for num, (m_est, m_new, expands_dp) in SCENARIOS.items():
        s = mc.BY_NUM[num]
        c = costed(num, suffix)
        n = c["cases"].shape[0]
        on_mean = pc.cost_component_arrays(c["mean"], sq["mean"], False, True)
        # every part is monthly, (iterations, months); the clamped outreach terms are the same in every iteration
        dp_out = np.broadcast_to(on_mean["dp_outreach_cost"][w], c["rn"].shape)
        dx_out_submitted = np.broadcast_to(on_mean["sy_diag_outreach_cost"][w], c["rn"].shape)
        incr = {k: c["comps"][k] - sq["comps"][k] for k in OTHER + ["sy_diag_test_cost"]}

        # diagnoses made only because of the expansion, and the prevalence factor on tests per diagnosis
        out_new, out_est = c["rn"] * (m_new - 1) / m_new, c["re"] * (m_est - 1) / m_est
        outreach_tests = (out_new * OUTREACH_PER_TEST["new"] + out_est * OUTREACH_PER_TEST["est"]) * pc.NUM_SCREENINGS
        f = (sq["prev"] / c["prev"]) ** PREVALENCE_EXPONENT
        dp_visit_tests = c["comps"]["sy_diag_test_cost"] - c["routine_cost"]
        dx_mean = (c["rn"] + c["re"]).mean(axis=0)

        rules = {
            "submitted": dict(sy_diag_test_cost=incr["sy_diag_test_cost"], sy_diag_outreach_cost=dx_out_submitted,
                              dp_outreach_cost=dp_out, tests_per_diagnosis=pc.NUM_SCREENINGS),
            "revised": dict(sy_diag_test_cost=incr["sy_diag_test_cost"], sy_diag_outreach_cost=outreach_tests,
                            dp_outreach_cost=dp_out if expands_dp else np.zeros_like(dp_out),
                            tests_per_diagnosis=pc.NUM_SCREENINGS),
            "sensitivity": dict(sy_diag_test_cost=c["routine_cost"] * f + dp_visit_tests
                                - sq["comps"]["sy_diag_test_cost"],
                                sy_diag_outreach_cost=outreach_tests * f,
                                dp_outreach_cost=dp_out if expands_dp else np.zeros_like(dp_out),
                                tests_per_diagnosis=pc.NUM_SCREENINGS * float((dx_mean * f).sum() / dx_mean.sum())),
        }
        averted = sq["cases"] - c["cases"]
        keys = ("sy_diag_test_cost", "sy_diag_outreach_cost", "dp_outreach_cost")
        dn, de = (a - b for a, b in zip(pc.screened_diagnoses(c["mean"], False), (sq_dn, sq_de)))
        above = w & ((dn > 0) | (de > 0))
        for method, r in rules.items():
            monthly = {**{k: incr[k] for k in OTHER}, **{k: r[k] for k in keys}}
            for year in np.unique(years):
                parts = {k: v[:, years == year].sum(axis=1) for k, v in monthly.items()}
                N = stat(sum(parts.values()), idx)
                year_rows.append(dict(
                    intensity=INTENSITY, num=num, scenario=s.name, label=s.label, category=s.category,
                    method=method, year=int(year), **{k: float(v.mean()) for k, v in parts.items()},
                    incremental_cost=N[0], incremental_cost_lower_95ui=N[1], incremental_cost_upper_95ui=N[2]))
            parts = {k: v.sum(axis=1) for k, v in monthly.items()}
            net = sum(parts.values())
            N, P = stat(net, idx), ratio(net, averted, idx)
            rows.append(dict(
                intensity=INTENSITY, num=num, scenario=s.name, label=s.label, category=s.category,
                method=method, m_in_care=m_est, m_not_in_care=m_new, expands_doxypep=expands_dp,
                **{k: float(v.mean()) for k, v in parts.items()},
                incremental_cost=N[0], incremental_cost_lower_95ui=N[1], incremental_cost_upper_95ui=N[2],
                cases_averted=float(averted.mean()),
                cost_per_case_averted=P[0], cost_per_case_averted_lower_95ui=P[1],
                cost_per_case_averted_upper_95ui=P[2],
                routine_diagnoses=float(dx_mean.sum()),
                outreach_diagnoses=float((out_new + out_est).sum(axis=1).mean()) if method != "submitted" else np.nan,
                tests_per_diagnosis=r["tests_per_diagnosis"],
                submitted_outreach_months=int(above.sum()) if method == "submitted" else np.nan,
                submitted_outreach_extra_diagnoses=(float((np.maximum(dn, 0) + np.maximum(de, 0))[w].sum())
                                                    if method == "submitted" else np.nan)))
        net = {r["method"]: r["incremental_cost"] for r in rows[-3:]}
        print(f"  {s.label}: submitted {net['submitted'] / 1e6:,.1f}M, revised {net['revised'] / 1e6:,.1f}M, "
              f"sensitivity {net['sensitivity'] / 1e6:,.1f}M (full cost)")
    mc.write_csv(pd.DataFrame(rows), "main_cost_alternatives")
    mc.write_csv(pd.DataFrame(year_rows), "main_cost_alternatives_by_year")


if __name__ == "__main__":
    main()
