#!/usr/bin/env python3
"""
main_doxypep_sensitivity.py - DoxyPEP expansion under lower protection and a lower cure probability
(revision runs only: MAIN_RUNSET=rev2026; base transmission intensity).

Cases (run prefix; pipeline/simulation/run_rev2026.sbatch.example):
  base         Rev2026_             protection as in the base case (87% on PrEP / 77% otherwise)
  adh08        Rev2026adh08_        a user is protected in 80% of his months (SYPHILIS_DP_ADH=0.8)
  eff50        Rev2026eff50_        protected in 50% of his months (SYPHILIS_DP_ADH=0.5)
  eff50cure90  Rev2026eff50cure90_  as eff50, and every completed syphilis treatment cures with 0.9 x the base
                                    probability from January 2027 (SYPHILIS_CURE_MULT=0.9)
The adherence switch has no year condition: it applies whenever DoxyPEP is used (from April 2023), so a case's
runs differ from the base runs from 2023. Each DoxyPEP expansion scenario (6x, 12x, 18x) is therefore compared with
the status quo run under the same adherence value; eff50cure90 with the eff50 status quo (the cure multiplier is
applied in the expansion scenarios only, and its runs equal the eff50 status quo through 2026).

Costs: the Rev2026 rule of analysis/py_cost.py, exactly as main_cost.py (same functions, per iteration; DoxyPEP
outreach on the iteration-mean tallies). UIs: analysis/py_bootstrap.py, paired with the case's status quo.

Writes paper_main/data/ (cases whose runs are complete):
  main_doxypep_sensitivity_rev2026.csv          one row per case and scenario, 2027-2035: early syphilis infections
      (status quo and scenario), cases averted, percent averted, incremental cost, cost per case averted, HIV
      infections averted, each with its UI; cases averted as a share of the base case's; person-years on DoxyPEP
      and extra person-years per case averted; completed early treatments and cures. The two ratios with cases
      averted as the denominator (cost and extra DoxyPEP person-years per case averted) are left empty where the
      95% UI of cases averted includes zero: the ratio then has no interval (its bootstrap values fall in two
      separate branches, one for each sign of the denominator). eff50cure90 rows also give the infections added
      by the lower cure probability (the run minus the eff50 run at the same DoxyPEP level, paired by iteration),
      in number and percent, and that number as a percent of the infections averted by the eff50 expansion.
  main_doxypep_sensitivity_by_year_rev2026.csv  early syphilis infections by year 2027-2035, every case and
      scenario including each case's status quo; for the scenarios, cases averted in the year. eff50cure90 rows
      also give, by year, the infections added by the lower cure probability and that number as a percent of the
      infections averted by the eff50 expansion, in the year and cumulatively from 2027 through the year (empty
      where the UI of the denominator includes zero).

Run from the repo root:  MAIN_RUNSET=rev2026 python analysis/main_paper/main_doxypep_sensitivity.py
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
import main_cost as mcost  # noqa: E402
import py_bootstrap as pb  # noqa: E402
import py_cost as pc  # noqa: E402

# key, label, protection as a percent of the base case, cure multiplier, run prefix, status quo prefix
CASES = [
    ("base", "Base case", 100, 1.0, "Rev2026_", "Rev2026_"),
    ("adh08", "Protection 80% of base", 80, 1.0, "Rev2026adh08_", "Rev2026adh08_"),
    ("eff50", "Protection 50% of base", 50, 1.0, "Rev2026eff50_", "Rev2026eff50_"),
    ("eff50cure90", "Protection 50% of base, cure probability x 0.9", 50, 0.9, "Rev2026eff50cure90_", "Rev2026eff50_"),
]
LAYERED_ON = {"eff50cure90": "eff50"}   # a case that adds one change to another case: compared with it level by level
SCENARIOS = [14, 32, 35]          # DoxyPEP expansion 6x, 12x, 18x
SUFFIX = "hi"                     # base transmission intensity
EXTRA_COLS = ["new_com_trt_early_total", "new_recovered_early_total"]


def run_costs(run: str, base_mean: Dict[str, np.ndarray] = None):
    """(ScenarioCost, tallies) of one run under the Rev2026 rule, as main_cost.scenario_costs_rev2026. base_mean:
    the status quo's iteration-mean tallies for the DoxyPEP outreach term (None for a status quo run: no outreach)."""
    t = mc.read_tallies(run, pc.REV2026_READ_COLS + [mcost.HIV_CASES_COL] + EXTRA_COLS)
    per_iter = pc.rev2026_cost_component_arrays(t, mcost.CHARGE_SYMPTOM_VISITS)
    n = t[mcost.CASES_COL].shape[0]
    comps = {key: mc.yearly(per_iter[key], t["year"], mc.YEARS) for key, _ in mcost.COMPONENTS
             if key != "dp_outreach_cost"}
    outreach = np.zeros(len(t["year"]))
    if base_mean is not None:
        outreach = pc.rev2026_dp_outreach(mcost._mean_tally(t), base_mean)
    comps["dp_outreach_cost"] = np.repeat(mc.yearly(outreach[None, :], t["year"], mc.YEARS), n, axis=0)
    cost = mcost.ScenarioCost(comps, mc.yearly(t[mcost.CASES_COL], t["year"], mc.YEARS),
                              mc.yearly(t[mcost.HIV_CASES_COL], t["year"], mc.YEARS))
    print(f"  {run}: costed")
    return cost, t


def window_sum(t: Dict[str, np.ndarray], col: str) -> np.ndarray:
    """Per-iteration sum of a monthly column over 2027-2035."""
    return mc.yearly(t[col], t["year"], mc.YEARS).sum(axis=1)


def main() -> None:
    if mc.RUNSET != "rev2026":
        raise SystemExit("main_doxypep_sensitivity.py is for the revision runs: set MAIN_RUNSET=rev2026")
    idx = pb.boot_indices(len(mc.ITERATIONS))
    rows: List[dict] = []
    by_year: List[dict] = []
    sq_cache: Dict[str, tuple] = {}
    base_averted: Dict[int, float] = {}
    case_cases: Dict[tuple, np.ndarray] = {}      # (case, scenario) -> early infections 2027-2035 by iteration
    case_year: Dict[tuple, np.ndarray] = {}       # (case, scenario) -> early infections, iterations x years
    for key, label, protection, cure_mult, prefix, sq_prefix in CASES:
        sq_run = f"{sq_prefix}S0_{SUFFIX}"
        runs = {n: f"{prefix}S{n}_{SUFFIX}" for n in SCENARIOS}
        missing = [r for r in [sq_run, *runs.values()] if not mc.run_complete(r)]
        if missing:
            print(f"{key}: no complete run yet for " + ", ".join(missing))
            continue
        print(f"{key} ({label})")
        if sq_run not in sq_cache:
            sq_cache[sq_run] = run_costs(sq_run)
        sq, sq_t = sq_cache[sq_run]
        sq_mean = mcost._mean_tally(sq_t)
        sq_cases = sq.cases.sum(axis=1)
        sq_dp_py = window_sum(sq_t, "on_dp_total") / 12
        meta = dict(case=key, case_label=label, protection_pct_of_base=protection, cure_multiplier=cure_mult,
                    intensity=mc.BASE_INTENSITY)

        def yearly_rows(num, lab, cases, sq_year=None, under=None):
            """cases, sq_year, under: iterations x years (the scenario, its status quo, and the run it is layered
            on at the same DoxyPEP level)."""
            nan = np.full(len(mc.YEARS), np.nan)
            cols = {"early_infections": mcost._stat(cases, idx), "cases_averted": (nan, nan, nan),
                    "infections_added_by_lower_cure": (nan, nan, nan),
                    "pct_expansion_benefit_offset_by_lower_cure": (nan, nan, nan),
                    "pct_expansion_benefit_offset_by_lower_cure_cumulative": (nan, nan, nan)}
            if sq_year is not None:
                cols["cases_averted"] = mcost._stat(sq_year - cases, idx)
            if under is not None:
                added, gain = cases - under, sq_year - under
                cols["infections_added_by_lower_cure"] = mcost._stat(added, idx)
                for k, (a, g) in (("pct_expansion_benefit_offset_by_lower_cure", (added, gain)),
                                  ("pct_expansion_benefit_offset_by_lower_cure_cumulative",
                                   (added.cumsum(axis=1), gain.cumsum(axis=1)))):
                    ok = mcost._stat(g, idx)[1] > 0      # no ratio where the UI of the denominator includes zero
                    cols[k] = tuple(np.where(ok, v, np.nan) for v in mcost._ratio(a, g, idx, 100.0))
            for j, y in enumerate(mc.YEARS):
                row = {**meta, "num": num, "label": lab, "year": y}
                for k, (m, lo, hi) in cols.items():
                    row.update({k: m[j], f"{k}_lower_95ui": lo[j], f"{k}_upper_95ui": hi[j]})
                by_year.append(row)

        if key != "eff50cure90":      # its status quo is the eff50 one, already written
            yearly_rows(0, mc.BY_NUM[0].label, sq.cases)
        for num, run in runs.items():
            c, t = run_costs(run, sq_mean)
            cases = c.cases.sum(axis=1)
            averted = sq_cases - cases
            incr = (c.total - sq.total).sum(axis=1)
            hiv = sq.hiv_cases.sum(axis=1) - c.hiv_cases.sum(axis=1)
            dp_py = window_sum(t, "on_dp_total") / 12
            st = {k: mcost._stat(v, idx) for k, v in (("scenario_cases", cases), ("cases_averted", averted),
                                                      ("incremental_cost", incr), ("hiv_cases_averted", hiv))}
            pct = mcost._ratio(averted, sq_cases, idx, 100.0)
            cpc = mcost._ratio(incr, averted, idx)
            py_per_case = mcost._ratio(dp_py - sq_dp_py, averted, idx)
            if st["cases_averted"][1] <= 0:      # the UI of cases averted includes zero: no ratio is reported
                cpc = py_per_case = (np.nan, np.nan, np.nan)
            case_cases[(key, num)] = cases
            case_year[(key, num)] = c.cases
            added = pct_added = offset = (np.nan, np.nan, np.nan)
            under = case_cases.get((LAYERED_ON.get(key), num))
            if under is not None:
                added = mcost._stat(cases - under, idx)
                pct_added = mcost._ratio(cases - under, under, idx, 100.0)
                offset = mcost._ratio(cases - under, sq_cases - under, idx, 100.0)
            if key == "base":
                base_averted[num] = averted.mean()
            row = {**meta, "num": num, "label": mc.BY_NUM[num].label, "status_quo_run": sq_run, "run": run,
                   "status_quo_cases": sq_cases.mean()}
            for k, (m, lo, hi) in st.items():
                row.update({k: m, f"{k}_lower_95ui": lo, f"{k}_upper_95ui": hi})
            row.update({"pct_cases_averted": pct[0], "pct_cases_averted_lower_95ui": pct[1],
                        "pct_cases_averted_upper_95ui": pct[2],
                        "cost_per_case_averted": cpc[0], "cost_per_case_averted_lower_95ui": cpc[1],
                        "cost_per_case_averted_upper_95ui": cpc[2],
                        "cases_averted_pct_of_base_case": (100 * averted.mean() / base_averted[num]
                                                           if num in base_averted else np.nan),
                        "doxypep_person_years": dp_py.mean(),
                        "status_quo_doxypep_person_years": sq_dp_py.mean(),
                        "extra_doxypep_person_years_per_case_averted": py_per_case[0],
                        "completed_early_treatments": window_sum(t, "new_com_trt_early_total").mean(),
                        "early_cures": window_sum(t, "new_recovered_early_total").mean()})
            for k, v in (("infections_added_by_lower_cure", added), ("pct_infections_added_by_lower_cure", pct_added),
                         ("pct_expansion_benefit_offset_by_lower_cure", offset)):
                row.update({k: v[0], f"{k}_lower_95ui": v[1], f"{k}_upper_95ui": v[2]})
            rows.append(row)
            yearly_rows(num, mc.BY_NUM[num].label, c.cases, sq.cases, case_year.get((LAYERED_ON.get(key), num)))
    mc.write_csv(pd.DataFrame(rows), "main_doxypep_sensitivity")
    mc.write_csv(pd.DataFrame(by_year), "main_doxypep_sensitivity_by_year")


if __name__ == "__main__":
    main()
