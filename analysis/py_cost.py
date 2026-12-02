#!/usr/bin/env python3
"""py_cost.py - shared syphilis cost model + per-iteration bootstrap primitives.

Ported from analysis/cost_r_reference/process_intervention_scenarios.R to iteration level and
extracted from plot_young_cases_cost.py so the young-adults figures and the
previous-paper CEA (plot_cea) share one implementation. The two outreach terms
clamp the scenario-minus-S0 difference at zero, so they are evaluated on the
iteration-mean tally (matching R, avoiding Jensen inflation); see
cost_component_arrays / iteration_metrics.

BASE_SCENARIO is a module global used as the S0 reference by iteration_metrics;
override it (``py_cost.BASE_SCENARIO = ...``) before calling if needed.

``exclude_dp_detected`` (default False, the original rule): when True, early syphilis
diagnoses made by the syphilis test in DoxyPEP care (tally ``new_early_sy_aware_byDP``;
everyone on DoxyPEP is tested every month, and the DoxyPEP visit costs include the
test) are not charged the NUM_SCREENINGS screening tests. The young-adults paper uses
True; the main paper keeps False until its revision (see paper_main/revision_notes/rev2026_plan.md).

Partner tracing (the old S12 contact-tracing scenario) is not costed: no partner-tracing
cost, and partner-traced diagnoses are not treated differently from other diagnoses.

``diagnosis_outreach`` (default True): when False, the syphilis-diagnosis outreach above S0
($6,489 / $5,163 per extra diagnosis) is not charged. It belongs to diagnosis-expansion
scenarios; the young-adults paper has none, and without the switch month-to-month noise in
the mean tally (a fraction of a diagnosis above S0) would still add a few thousand dollars.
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
    # initiation visit with a positive syphilis test: visit + syphilis/GC/CT tests, no doxycycline
    "dp_init_pos_new": 124.16,
    "dp_init_pos_est": 106.52,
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
}


READ_COLS = [
    "year",
    "new_early_infect_total",
    "new_on_dp_new",
    "new_on_dp_est",
    "on_dp_total",
    "new_aware_early_new",
    "new_aware_early_est",
    "new_com_trt_early_total",
    "new_com_trt_late_total",
    "on_prep",
    "hiv_vls",
    "new_hiv_aware_prep",
    "new_hiv_aware_age39",
    "new_hiv_aware_age64",
    "new_hiv_aware_age65plus",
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


DP_DETECTED_COL = "new_early_sy_aware_byDP"


# Initiators who test positive for syphilis at the DoxyPEP initiation visit (not started on DoxyPEP),
# by care status. Tallied from the Rev2026 runs on; earlier tallies lack them and are charged nothing.
DP_INIT_POS_COLS = ("new_dp_init_sy_pos_new", "new_dp_init_sy_pos_est")


def read_cols(exclude_dp_detected: bool = False) -> List[str]:
    """Tally columns the cost model needs (plus the DoxyPEP-detected diagnoses when excluded)."""
    return READ_COLS + [DP_DETECTED_COL] if exclude_dp_detected else list(READ_COLS)


def present_cols(path: Path, optional: Sequence[str] = DP_INIT_POS_COLS) -> List[str]:
    """The ``optional`` columns that the tally at ``path`` has (older runs lack the newer tallies)."""
    header = pd.read_csv(path, nrows=0).columns
    return [c for c in optional if c in header]


def read_tally(scenario: str, iteration: int, exclude_dp_detected: bool = False) -> pd.DataFrame:
    path = tally_path(scenario, iteration)
    if not path.is_file():
        raise FileNotFoundError(f"Tally file not found: {path}")
    return pd.read_csv(path, usecols=read_cols(exclude_dp_detected) + present_cols(path))


OUTREACH_KEYS = ("dp_outreach_cost", "sy_diag_outreach_cost")


def _col(tally, name: str) -> np.ndarray:
    """One tally column as a float array. ``tally`` is a DataFrame (one iteration: shape
    (periods,)) or a dict of arrays (many iterations at once: shape (iterations, periods));
    every cost formula below is elementwise, so both give the same per-period numbers."""
    return np.asarray(tally[name], dtype=float)


def screened_diagnoses(df: pd.DataFrame, exclude_dp_detected: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """Early diagnoses (new, established patients) charged NUM_SCREENINGS tests each. With
    ``exclude_dp_detected`` the DoxyPEP-detected diagnoses are removed; they are not split by
    patient type in the tally, so they are apportioned by that month's established-patient share
    of diagnoses."""
    aware_new = _col(df, "new_aware_early_new")
    aware_est = _col(df, "new_aware_early_est")
    if not exclude_dp_detected:
        return aware_new, aware_est
    removed = _col(df, DP_DETECTED_COL)
    aware_total = aware_new + aware_est
    est_ratio = np.full_like(aware_total, 0.5, dtype=float)
    np.divide(aware_est, aware_total, out=est_ratio, where=aware_total > 0)
    return (np.maximum(aware_new - removed * (1 - est_ratio), 0),
            np.maximum(aware_est - removed * est_ratio, 0))


def cost_component_arrays(
    df: pd.DataFrame,
    base_df: pd.DataFrame,
    exclude_dp_detected: bool = False,
    diagnosis_outreach: bool = True,
) -> Dict[str, np.ndarray]:
    """Per-period cost component arrays, mirroring process_intervention_scenarios.R.

    The two outreach components clamp the scenario-minus-S0 difference at zero
    (the R ``pmax``). That clamp is convex, so the mean over iterations of the
    per-iteration clamp is NOT the iteration-mean tally fed through the clamp:
    Monte-Carlo noise pushes some iteration-months above S0, ``max`` keeps those,
    and the high outreach unit costs ($6,489 / $5,163 per extra diagnosis)
    inflate the average (Jensen's inequality). Callers that want the R-consistent
    expected outreach must evaluate ``outreach_per_period`` on the iteration-mean
    tally rather than averaging it per iteration (see ``iteration_metrics``)."""
    new_on_dp_new = _col(df, "new_on_dp_new")
    new_on_dp_est = _col(df, "new_on_dp_est")
    on_dp_total = _col(df, "on_dp_total")

    base_new_on_dp_new = _col(base_df, "new_on_dp_new")
    base_new_on_dp_est = _col(base_df, "new_on_dp_est")
    if exclude_dp_detected:  # compare routine-screening diagnoses with routine-screening diagnoses
        base_new_aware_early_new, base_new_aware_early_est = screened_diagnoses(base_df, True)
    else:
        base_new_aware_early_new = _col(base_df, "new_aware_early_new")
        base_new_aware_early_est = _col(base_df, "new_aware_early_est")

    dp_init_cost = new_on_dp_new * COST["dp_new"] + new_on_dp_est * COST["dp_est"]
    # Initiation visits that found syphilis (Rev2026 runs on): charged the visit and tests, and counted
    # with initiations toward outreach (outreach reached them), when the scenario and base both tally them.
    visits_new, visits_est = new_on_dp_new, new_on_dp_est
    base_visits_new, base_visits_est = base_new_on_dp_new, base_new_on_dp_est
    if all(c in df for c in DP_INIT_POS_COLS):
        pos_new, pos_est = _col(df, DP_INIT_POS_COLS[0]), _col(df, DP_INIT_POS_COLS[1])
        dp_init_cost = dp_init_cost + pos_new * COST["dp_init_pos_new"] + pos_est * COST["dp_init_pos_est"]
        if all(c in base_df for c in DP_INIT_POS_COLS):
            visits_new, visits_est = new_on_dp_new + pos_new, new_on_dp_est + pos_est
            base_visits_new = base_new_on_dp_new + _col(base_df, DP_INIT_POS_COLS[0])
            base_visits_est = base_new_on_dp_est + _col(base_df, DP_INIT_POS_COLS[1])
    dp_ongoing_cost = np.maximum(on_dp_total - new_on_dp_new - new_on_dp_est, 0) * COST["dp_medical"]
    dp_outreach_cost = (
        np.maximum(visits_new - base_visits_new, 0) * COST["dp_outreach_new"]
        + np.maximum(visits_est - base_visits_est, 0) * COST["dp_outreach_est"]
    )

    diag_new, diag_est = screened_diagnoses(df, exclude_dp_detected)

    sy_diag_test_cost = (
        diag_new * NUM_SCREENINGS * COST["diagnosis_new"]
        + diag_est * NUM_SCREENINGS * COST["diagnosis_est"]
    )
    sy_diag_outreach_cost = (
        np.maximum(diag_new - base_new_aware_early_new, 0) * COST["diagnosis_outreach_new"]
        + np.maximum(diag_est - base_new_aware_early_est, 0) * COST["diagnosis_outreach_est"]
    )
    if not diagnosis_outreach:
        sy_diag_outreach_cost = np.zeros_like(sy_diag_outreach_cost)

    trt_early_cost = _col(df, "new_com_trt_early_total") * COST["treatment_early"]
    trt_late_cost = _col(df, "new_com_trt_late_total") * COST["treatment_late"]

    prep_cost = _col(df, "on_prep") * COST["prep_annual"]
    hiv_trt_cost = _col(df, "hiv_vls") * COST["hiv_treatment_reach_vls"]
    hiv_diag_cost = (
        _col(df, "new_hiv_aware_prep") * COST["hiv_diag_prep"]
        + _col(df, "new_hiv_aware_age39") * COST["hiv_diag_age39"]
        + _col(df, "new_hiv_aware_age64") * COST["hiv_diag_age64"]
        + _col(df, "new_hiv_aware_age65plus") * COST["hiv_diag_age65plus"]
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
    }


# ---- Rev2026 cost rule (main-paper revision; paper_main/revision_notes/rev2026_plan.md, Section 5) ----------------
# Screening is costed from the screens the model tallies (negatives included), not from diagnoses x 413.
# A screen is one routine check-in: a visit, a syphilis test (RPR) and an HIV test, costed as one component
# (Citina, 2026-11-11: a man does not come for syphilis or for HIV separately).
#   routine screening   routine screens outside DoxyPEP care x visit + RPR ($73.21 not-EIC, $55.57 EIC; DoxyPEP
#                       users' screens are inside DoxyPEP follow-up care), plus one HIV test ($20.26) at each
#                       routine screen of a man without diagnosed HIV, PrEP users included
#   outreach program    program screens x (outreach $50 not-EIC / $15 EIC + visit + RPR), plus the same HIV
#                       test at each program screen of a man without diagnosed HIV; no cost per diagnosis
#   symptom visits      symptom-driven early diagnoses x (visit + RPR + HIV test) (charged: Citina, 2026-11-11)
#   DoxyPEP initiation  as the submitted rule, plus one HIV test at each initiation visit
#   HIV diagnosis       one confirmatory test ($17.20) per new HIV diagnosis
# HIV testing (Citina, 2026-11-15: "Test at every visit"): the model tests for HIV at every contact with a
# syphilis test, so the HIV antigen/antibody test ($20.26; Medi-Cal 87389, cost workbook row 22) is charged at
# every routine screen and program screen of a man without diagnosed HIV, PrEP users included, and at every
# DoxyPEP initiation visit and symptom-driven visit (these two are not tallied by HIV status, so every such
# visit is charged). Each new HIV diagnosis is charged one confirmatory test ($17.20; Medi-Cal 86689). This
# replaces the HIV diagnosis cost of the submitted rule (COST["hiv_diag_*"]: a year of PrEP testing, or a test
# plus a preventive visit by age), three quarters of which repeated a visit or a test charged at the screen.
# Program screens of PrEP users are not tallied apart from those of men with diagnosed HIV (the tally is program
# screens of men without diagnosed HIV who are not on PrEP): they are estimated each year from the December
# numbers of PrEP users and of men with diagnosed HIV in the group the program draws from (_prep_share).
# PrEP (Citina, 2026-11-15: "Brand/generic mix"): REV2026_PREP, drug only, the Medi-Cal rates of generic
# emtricitabine/tenofovir disoproxil fumarate and brand emtricitabine/tenofovir alafenamide weighted by the US
# product mix of 2023; COST["prep_annual"] (all brand) stays for the submitted rule and the young-adults paper.
# DoxyPEP follow-up and outreach and syphilis treatment are as in the submitted rule; HIV treatment uses
# REV2026_ART (the drug cost in 2024 dollars; below). DoxyPEP outreach is the only clamped term
# (rev2026_dp_outreach, on iteration-mean tallies).
REV2026_HIV_SCREEN_TEST = 20.26
REV2026_HIV_CONFIRM_TEST = 17.20
# Price year (Citina, 2026-11-17: "all prices should be converted to 2024 $"). The Medi-Cal rates of the cost
# workbook are current as of 2024-12-15 and are used as they are. Prices observed in 2026 (the Medi-Cal rate of the
# generic PrEP tablet, viewed November 2026; the antiretroviral list prices of May 2026) are converted to 2024 dollars
# with the CPI-U, all items (BLS CUUR0000SA0), as the 2019 values below: the 2024 annual average over the average of
# the 2026 months published by November 2026 (January-October: 325.252, 326.785, 330.213, 333.020, 335.123, 333.952,
# 333.918, 334.980, 336.940, 337.511).
CPI_2024 = 313.689
CPI_2026_JAN_OCT = 332.7694
CPI_2026_TO_2024 = CPI_2024 / CPI_2026_JAN_OCT
# PrEP per user per year, drug only, 360 tablets: generic emtricitabine/tenofovir disoproxil fumarate $0.49 a tablet
# in 2026 (Medi-Cal J0750; $0.46 in 2024 dollars) and brand emtricitabine/tenofovir alafenamide $71.28 a tablet
# (Medi-Cal J0751; COST["prep_annual"]), weighted by the share of generic among people prescribed PrEP in the United
# States in 2023 (53.4%).
REV2026_PREP_GENERIC_SHARE = 0.534
REV2026_PREP_GENERIC = 0.49 * CPI_2026_TO_2024 * 360
REV2026_PREP_BRAND = COST["prep_annual"]
REV2026_PREP = REV2026_PREP_GENERIC_SHARE * REV2026_PREP_GENERIC + (1 - REV2026_PREP_GENERIC_SHARE) * REV2026_PREP_BRAND
# Visit + RPR by care status. Not-EIC (new patient): office visit 99202 $69.30 + RPR 86593 $3.91. EIC (established
# patient): office visit 99212 $51.66 + RPR $3.91 = $55.57, the value in manuscript Table 2 and the one the DoxyPEP
# visit costs are built on (128.36 - 110.72 = 73.21 - 55.57). COST["diagnosis_est"] (55.47, a slip in the
# workbook's summary line) stays for the submitted rule and the young-adults paper (Citina, 2026-11-11).
REV2026_VISIT_NEW = 73.21
REV2026_VISIT_EST = 55.57
# Syphilis treatment, Rev2026 rule (2026-11-28, Citina: "double check, if true, redraw"). HCPCS J0561 is "injection,
# penicillin G benzathine, 100,000 units", so one 2.4-million-unit dose of benzathine penicillin G is 24 billing units.
# The cost workbook (input_data/model/Modeling Cost Parameter Research.xlsx, rows 14-15) priced a whole dose at the
# Medi-Cal J0561 rate of $28.43 (current as of 12/15/24), which is the rate of one billing unit: $23.972 (Medicare
# Part B payment limit, July-September 2024) plus Medi-Cal's one-time injection administration fee of $4.46, which
# Medi-Cal pays once per administration and subtracts from every further unit. One dose: 28.43 + 23 x (28.43 - 4.46)
# = $579.74. Early syphilis: one established-patient visit (CPT 99212, $51.66) and one dose, $631.40; late latent:
# three weekly visits and doses, $1,894.20. COST["treatment_early"] / ["treatment_late"] ($80.09 / $240.27, one
# billing unit a dose) stay for the submitted rule and the young-adults and previous papers.
REV2026_BPG_UNIT = 28.43
REV2026_INJECTION_FEE = 4.46
REV2026_BPG_DOSE = REV2026_BPG_UNIT + 23 * (REV2026_BPG_UNIT - REV2026_INJECTION_FEE)
REV2026_TRT_VISIT = 51.66
REV2026_TRT_EARLY = REV2026_TRT_VISIT + REV2026_BPG_DOSE
REV2026_TRT_LATE = 3 * REV2026_TRT_EARLY
# HIV treatment per man on treatment per year, Rev2026 rule (Citina, 2026-11-12: "2024 $ + sensitivity"). The
# antiretroviral drug cost of the cost workbook is $12,681 in 2019 dollars (Gebo et al., AIDS 2010: 2006 prescribing
# data, average over all clinic patients, as carried to 2019 dollars by Dunlap et al., AIDS Behav 2022, Table 3).
# The submitted rule added it to 2024 Medi-Cal rates unconverted (COST["hiv_treatment_reach_vls"] = 12,988.40, kept
# for the submitted rule and the young-adults paper). Here it is brought to 2024 dollars with the CPI-U all items
# (CPI_2019_TO_2024, below; the index of the manuscript's reference 29), then one viral load test ($75.64) and two
# clinic visits (2 x $115.88) at Medi-Cal rates are added: REV2026_ART, set after CPI_2019_TO_2024.
REV2026_ART_DRUG_2019 = 12681.0
REV2026_ART_MONITORING = 75.64 + 2 * 115.88
# Sensitivity analysis on the HIV treatment price (analysis/main_paper/main_cost_art_price.py): the unconverted
# value, and two list prices (wholesale acquisition cost, May 2026; DHHS adult antiretroviral guidelines, cost
# considerations, Tables 22a and 22c, read 2026-11-12) with the same monitoring: dolutegravir + generic tenofovir
# disoproxil fumarate / emtricitabine ($2,409 per 30 days), the least expensive recommended initial regimen, and
# bictegravir / emtricitabine / tenofovir alafenamide ($4,216 per 30 days). List prices are before rebates; they are
# 2026 prices, converted to 2024 dollars with CPI_2026_TO_2024 ($2,270.87 and $3,974.26 per 30 days).
REV2026_ART_LIST_LOW = 2409.0 * CPI_2026_TO_2024 * 12 + REV2026_ART_MONITORING
REV2026_ART_LIST_HIGH = 4216.0 * CPI_2026_TO_2024 * 12 + REV2026_ART_MONITORING

# Lifetime direct medical cost per infection, used to count averted infections as savings
# (analysis/main_paper/main_cost_averted.py). Published values in 2019 US dollars, health care sector perspective:
#   syphilis  $1,190 per infection (Chesson and Peterman, Sex Transm Dis 2021;48(4):253-259). Published discounted at
#             3%, but 98% of it is the cost of treating the infection within about a year of acquisition ($26 is late
#             sequelae), so the undiscounted value is only about 5% higher; the published value is used.
#   HIV       $1,079,999 undiscounted, $420,285 discounted at 3% (Bingham et al., Sex Transm Dis 2021;48(4):299-304).
# Converted to 2024 dollars with the CPI-U, all items, annual averages (BLS): 255.657 in 2019, 313.689 in 2024.
CPI_2019_TO_2024 = CPI_2024 / 255.657
REV2026_ART = REV2026_ART_DRUG_2019 * CPI_2019_TO_2024 + REV2026_ART_MONITORING
LIFETIME_COST_2024 = {
    "syphilis": 1190.0 * CPI_2019_TO_2024,
    "hiv": 1079999.0 * CPI_2019_TO_2024,
    "hiv_discounted": 420285.0 * CPI_2019_TO_2024,
}

REV2026_READ_COLS = [
    "year", "new_early_infect_total",
    "new_on_dp_new", "new_on_dp_est", "on_dp_total", "new_dp_init_sy_pos_new", "new_dp_init_sy_pos_est",
    "new_routine_screen_new", "new_routine_screen_est", "new_routine_screen_dp_new", "new_routine_screen_dp_est",
    "new_routine_screen_prep",
    "new_prog_screen_new", "new_prog_screen_est", "new_hiv_test_routine", "new_hiv_test_prog",
    "new_sym_aware_early_new", "new_sym_aware_early_est",
    "new_com_trt_early_total", "new_com_trt_late_total",
    "on_prep", "hiv_vls", "plwh_aware",
    "new_hiv_aware_prep", "new_hiv_aware_age39", "new_hiv_aware_age64", "new_hiv_aware_age65plus",
]


def _december(df, name: str, shift: int = 0) -> np.ndarray:
    """A stock that the model writes in December rows only, spread over the months: for every row, the December
    value of the row's year (shift 0) or of the year before (shift -1). Same shape as the tally column."""
    stock = _col(df, name)
    year = np.asarray(df["year"])
    year = year[0] if year.ndim == 2 else year
    out = np.zeros_like(stock)
    for y in np.unique(year):
        out[..., year == y] = stock[..., year == y + shift].sum(axis=-1, keepdims=True)
    return out


def _prep_share(df, prog_target: str) -> np.ndarray:
    """Estimated share of PrEP users among the program screens of men who are PrEP users or have diagnosed HIV
    (the two are tallied together). The program draws at random from its target group, so the share is taken
    from the stocks of that group: all MSM: PrEP users / (PrEP users + men with diagnosed HIV); EIC only:
    PrEP users / (PrEP users + men on HIV treatment), since a man with HIV who is not on treatment is not-EIC;
    not-EIC only: 0, since PrEP users are EIC. PrEP use and HIV treatment change at the yearly step, so the
    December value of the year before holds through the year; diagnosed HIV changes every month, so the mean of
    the two Decembers is used."""
    prep = _december(df, "on_prep", -1)
    if prog_target == "new":
        return np.zeros_like(prep)
    other = (_december(df, "hiv_vls", -1) if prog_target == "est"
             else 0.5 * (_december(df, "plwh_aware", -1) + _december(df, "plwh_aware")))
    return np.divide(prep, prep + other, out=np.zeros_like(prep), where=(prep + other) > 0)


def rev2026_cost_component_arrays(df, charge_symptom_visits: bool = True, prog_target: str = "all") -> Dict[str, np.ndarray]:
    """Per-period cost components of one run under the Rev2026 rule; every term is linear in the tallies except
    the estimated HIV tests at program screens of PrEP users, a product of a flow and a ratio of stocks
    (DoxyPEP outreach above the status quo is separate: rev2026_dp_outreach). prog_target: the group the outreach
    screening program draws from ("all", "est" = EIC only, "new" = not-EIC only); it matters only for the
    estimated number of program screens of PrEP users (_prep_share)."""
    new_on_dp_new, new_on_dp_est = _col(df, "new_on_dp_new"), _col(df, "new_on_dp_est")
    dp_pos_new, dp_pos_est = _col(df, "new_dp_init_sy_pos_new"), _col(df, "new_dp_init_sy_pos_est")
    screens_new = _col(df, "new_routine_screen_new") - _col(df, "new_routine_screen_dp_new")
    screens_est = _col(df, "new_routine_screen_est") - _col(df, "new_routine_screen_dp_est")
    sym_new, sym_est = _col(df, "new_sym_aware_early_new"), _col(df, "new_sym_aware_early_est")
    sym = (sym_new * (REV2026_VISIT_NEW + REV2026_HIV_SCREEN_TEST)
           + sym_est * (REV2026_VISIT_EST + REV2026_HIV_SCREEN_TEST))
    prog_new, prog_est = _col(df, "new_prog_screen_new"), _col(df, "new_prog_screen_est")
    # program screens with no HIV test in the tally = PrEP users + men with diagnosed HIV; the PrEP users' part
    prog_prep = np.maximum(prog_new + prog_est - _col(df, "new_hiv_test_prog"), 0) * _prep_share(df, prog_target)
    hiv_dx = (_col(df, "new_hiv_aware_prep") + _col(df, "new_hiv_aware_age39") + _col(df, "new_hiv_aware_age64")
              + _col(df, "new_hiv_aware_age65plus"))
    return {
        "dp_init_cost": (new_on_dp_new * COST["dp_new"] + new_on_dp_est * COST["dp_est"]
                         + dp_pos_new * COST["dp_init_pos_new"] + dp_pos_est * COST["dp_init_pos_est"]
                         + (new_on_dp_new + new_on_dp_est + dp_pos_new + dp_pos_est) * REV2026_HIV_SCREEN_TEST),
        "dp_ongoing_cost": np.maximum(_col(df, "on_dp_total") - new_on_dp_new - new_on_dp_est, 0) * COST["dp_medical"],
        "sy_screen_cost": (screens_new * REV2026_VISIT_NEW + screens_est * REV2026_VISIT_EST
                           + (_col(df, "new_hiv_test_routine") + _col(df, "new_routine_screen_prep"))
                           * REV2026_HIV_SCREEN_TEST),
        "sy_program_cost": (prog_new * (COST["dp_outreach_new"] + REV2026_VISIT_NEW)
                            + prog_est * (COST["dp_outreach_est"] + REV2026_VISIT_EST)
                            + (_col(df, "new_hiv_test_prog") + prog_prep) * REV2026_HIV_SCREEN_TEST),
        "sy_symptom_visit_cost": sym if charge_symptom_visits else np.zeros_like(sym),
        "trt_early_cost": _col(df, "new_com_trt_early_total") * REV2026_TRT_EARLY,
        "trt_late_cost": _col(df, "new_com_trt_late_total") * REV2026_TRT_LATE,
        "prep_cost": _col(df, "on_prep") * REV2026_PREP,
        "hiv_trt_cost": _col(df, "hiv_vls") * REV2026_ART,
        "hiv_diag_cost": hiv_dx * REV2026_HIV_CONFIRM_TEST,
    }


def rev2026_dp_outreach(mean_df, mean_base_df) -> np.ndarray:
    """Per-period DoxyPEP outreach above the status quo: initiation visits (starts + initiators who tested
    positive) above the status quo's, clamped at zero, x $50 not-EIC / $15 EIC. Evaluate on iteration-mean
    tallies (the clamp is convex; see cost_component_arrays), for scenarios that expand DoxyPEP only."""
    def visits(d, kind):
        return _col(d, f"new_on_dp_{kind}") + _col(d, f"new_dp_init_sy_pos_{kind}")
    return (np.maximum(visits(mean_df, "new") - visits(mean_base_df, "new"), 0) * COST["dp_outreach_new"]
            + np.maximum(visits(mean_df, "est") - visits(mean_base_df, "est"), 0) * COST["dp_outreach_est"])


def nonoutreach_per_period(df: pd.DataFrame, exclude_dp_detected: bool = False) -> np.ndarray:
    """Per-period cost excluding the two outreach terms (needs no S0 baseline).

    These components are linear in the tally (or use a clamp that does not bind),
    so averaging them per iteration equals evaluating them on the mean tally."""
    comps = cost_component_arrays(df, df, exclude_dp_detected)
    return sum(v for k, v in comps.items() if k not in OUTREACH_KEYS)


def outreach_per_period(
    df: pd.DataFrame, base_df: pd.DataFrame, exclude_dp_detected: bool = False, diagnosis_outreach: bool = True
) -> np.ndarray:
    """Per-period DP + syphilis-diagnosis outreach above S0 (clamped at zero)."""
    comps = cost_component_arrays(df, base_df, exclude_dp_detected, diagnosis_outreach)
    return comps["dp_outreach_cost"] + comps["sy_diag_outreach_cost"]


def calculate_total_cost(
    df: pd.DataFrame, base_df: pd.DataFrame, exclude_dp_detected: bool = False, diagnosis_outreach: bool = True
) -> np.ndarray:
    """Per-period total cost (all components).

    Outreach here is the per-period clamp; summing this per iteration overstates
    outreach (see ``cost_component_arrays``). For the R-consistent expected
    outreach evaluate ``outreach_per_period`` on the iteration-mean tally."""
    return (nonoutreach_per_period(df, exclude_dp_detected)
            + outreach_per_period(df, base_df, exclude_dp_detected, diagnosis_outreach))


def iteration_metrics(
    scenario: str,
    iterations: Sequence[int],
    start_year: int,
    end_year: Optional[int],
    exclude_dp_detected: bool = False,
    diagnosis_outreach: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    n = len(iterations)
    cols = read_cols(exclude_dp_detected)
    cases_averted = np.zeros(n, dtype=float)
    nonoutreach_incr = np.zeros(n, dtype=float)
    baseline_cases = np.zeros(n, dtype=float)
    baseline_cost = np.zeros(n, dtype=float)
    sum_base_tally: Optional[np.ndarray] = None
    sum_scenario_tally: Optional[np.ndarray] = None
    window_mask: Optional[np.ndarray] = None

    for idx, iteration in enumerate(iterations):
        base_df = read_tally(BASE_SCENARIO, iteration, exclude_dp_detected)
        scenario_df = read_tally(scenario, iteration, exclude_dp_detected)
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
        base_nonout = nonoutreach_per_period(base_df, exclude_dp_detected)[window_mask].sum()
        scenario_nonout = nonoutreach_per_period(scenario_df, exclude_dp_detected)[window_mask].sum()
        baseline_cost[idx] = base_nonout
        nonoutreach_incr[idx] = scenario_nonout - base_nonout

        base_arr = base_df[cols].to_numpy(dtype=float)
        scenario_arr = scenario_df[cols].to_numpy(dtype=float)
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
    mean_base = pd.DataFrame(sum_base_tally / n, columns=cols)
    mean_scenario = pd.DataFrame(sum_scenario_tally / n, columns=cols)
    outreach_incr = outreach_per_period(mean_scenario, mean_base, exclude_dp_detected,
                                        diagnosis_outreach)[window_mask].sum()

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
