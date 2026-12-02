#!/usr/bin/env python3
"""
main_consistency_check.py - run after the main-paper compute scripts.

Reads only the CSVs in paper_main/data/ and checks that every number shared between
figures and tables agrees: cumulative infections vs cases averted, yearly vs overall
costs, components vs totals, and percentages vs their numerator and denominator.
Point estimates are means over the same iterations, so these identities hold to floating-
point precision. Also checks that every UI brackets its point estimate. Exits 1 on a mismatch.

Run from the repo root:  python analysis/main_paper/main_consistency_check.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import main_config as mc  # noqa: E402

failures = []


def load(name: str) -> pd.DataFrame:
    return pd.read_csv(mc.DATA_DIR / f"{name}.csv")


def check(label: str, a, b, tol: float = 1e-6) -> None:
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    d = np.nanmax(np.abs(a - b) / np.maximum(np.abs(b), 1.0)) if a.size else 0.0
    ok = d <= tol
    print(f"{'OK  ' if ok else 'FAIL'} {label}  (max rel diff {d:.2e}, n={a.size})")
    if not ok:
        failures.append(label)


def brackets(label: str, df: pd.DataFrame, col: str) -> None:
    lo, hi = df[f"{col}_lower_95ui"], df[f"{col}_upper_95ui"]
    m = df[col]
    tol = 1e-9 * np.maximum(np.abs(m), 1.0)
    bad = ((m < lo - tol) | (m > hi + tol)) & lo.notna()
    ok = not bad.any()
    print(f"{'OK  ' if ok else 'FAIL'} {label}: every UI brackets its mean ({int(bad.sum())} outside, n={len(df)})")
    if not ok:
        failures.append(label)


def main() -> None:
    inf = load("main_infections_by_year")
    ce = load("main_ce_plane")
    by_year = load("main_cost_by_year")
    comps = load("main_cost_components_by_year")
    sq_comps = load("main_cost_components_status_quo")
    dx = load("main_diagnosis_rate_monthly")
    dp = load("main_doxypep_prep_yearly")
    overall = f"{mc.START_YEAR}-{mc.END_YEAR}"

    # infections: cumulative 2035 = sum of yearly 2027-2035; CE cases averted = status quo - scenario
    early = inf[inf.measure == "early"]
    cum35 = early[(early.kind == "cumulative") & (early.year == mc.END_YEAR)].set_index(["intensity", "num"])["mean"]
    yr = early[(early.kind == "yearly") & early.year.between(mc.START_YEAR, mc.END_YEAR)]
    check("cumulative 2035 infections = sum of yearly 2027-2035", cum35.sort_index(),
          yr.groupby(["intensity", "num"])["mean"].sum().sort_index())
    ce_i = ce.set_index(["intensity", "num"])
    sq35 = cum35.xs(0, level="num")
    check("CE status quo cases = status quo cumulative 2035 infections",
          ce_i["status_quo_cases"], sq35.reindex(ce_i.index.get_level_values("intensity")).to_numpy())
    check("CE cases averted = status quo - scenario cumulative infections", ce_i["cases_averted"],
          (sq35.reindex(ce_i.index.get_level_values("intensity")).to_numpy() - cum35.reindex(ce_i.index).to_numpy()))
    check("CE % cases averted = 100 x averted / status quo cases", ce_i["pct_cases_averted"],
          100 * ce_i["cases_averted"] / ce_i["status_quo_cases"])

    # costs: overall row = sum of years; CE incremental = overall incremental; % = 100 x incr / status quo
    by = by_year[by_year.num != 0]
    yrs = by[by.year != overall].groupby(["intensity", "num"])[["incremental_cost", "status_quo_cost"]].sum()
    ov = by[by.year == overall].set_index(["intensity", "num"])
    check("overall incremental cost = sum of yearly", ov["incremental_cost"].sort_index(), yrs["incremental_cost"].sort_index())
    check("overall status quo cost = sum of yearly", ov["status_quo_cost"].sort_index(), yrs["status_quo_cost"].sort_index())
    check("CE incremental cost = overall incremental cost", ce_i["incremental_cost"].sort_index(),
          ov["incremental_cost"].reindex(ce_i.index).sort_index())
    check("CE cost per case = incremental cost / cases averted", ce_i["cost_per_case_averted"],
          ce_i["incremental_cost"] / ce_i["cases_averted"])
    check("% cost difference = 100 x incremental / status quo cost", by_year["pct_cost_difference"],
          100 * by_year["incremental_cost"] / by_year["status_quo_cost"])
    check("scenario cost = status quo + incremental", by_year["scenario_cost"],
          by_year["status_quo_cost"] + by_year["incremental_cost"])

    # components add up to totals
    csum = comps.groupby(["intensity", "num", "year"])["incremental_cost"].sum()
    tot = by_year[by_year.num != 0].set_index(["intensity", "num", "year"])["incremental_cost"]
    check("incremental cost components sum to the incremental cost", csum.sort_index(),
          tot.reindex(csum.index).sort_index())
    sq_sum = sq_comps.groupby(["intensity", "year"])["cost"].sum()
    sq_tot = by_year[by_year.num == 0].set_index(["intensity", "year"])["scenario_cost"]
    check("status quo components sum to the status quo cost", sq_sum.sort_index(), sq_tot.reindex(sq_sum.index).sort_index())
    check("status quo component shares sum to 100%", sq_comps.groupby(["intensity", "year"])["pct_of_total"].sum(),
          np.full(sq_sum.size, 100.0))

    # mechanism percentages
    with np.errstate(divide="ignore", invalid="ignore"):
        check("detection rate = 100 x diagnoses / prevalence", dx["pct_diagnosed"], 100 * dx["diagnoses"] / dx["prevalence"])
        m = dp["prep_users"] > 0
        check("DoxyPEP % of PrEP = 100 x DoxyPEP / PrEP users", dp.loc[m, "pct_doxypep_of_prep"],
              100 * dp.loc[m, "doxypep_users"] / dp.loc[m, "prep_users"])

    # diagnoses: cumulative = sum of yearly; total = routine + DoxyPEP care + HIV diagnosis/PrEP start;
    # status quo = Fig S1 model line
    dg = load("main_diagnoses_by_year")
    tl = load("main_timeline_diagnoses")
    piv = dg.pivot_table(index=["intensity", "num", "kind", "year"], columns="measure", values="mean")
    check("diagnoses total = routine + DoxyPEP care + HIV diagnosis/PrEP start", piv["total"],
          piv["routine"] + piv["doxypep"] + piv["hiv_prep"])
    check("diagnoses routine_and_doxypep = routine + DoxyPEP care", piv["routine_and_doxypep"],
          piv["routine"] + piv["doxypep"])
    dg35 = dg[(dg.kind == "cumulative") & (dg.year == mc.END_YEAR)].set_index(["intensity", "num", "measure"])["mean"]
    check("cumulative 2035 diagnoses = sum of yearly", dg35.sort_index(),
          dg[dg.kind == "yearly"].groupby(["intensity", "num", "measure"])["mean"].sum().sort_index())
    tl_model = tl[tl.source == "model"]
    for intensity in mc.INTENSITIES:
        sq = dg[(dg.intensity == intensity) & (dg.num == 0) & (dg.measure == "total") & (dg.kind == "yearly")]
        line = tl_model[np.isclose(tl_model.intensity, intensity)].set_index("year").diagnoses
        check(f"status quo diagnoses = Fig S1 model line ({intensity})", sq["mean"], line.reindex(sq.year).to_numpy())

    # calibration fit: same observed diagnoses as Fig S1 (the model lines differ: 50 vs 300 iterations)
    cal = load("main_calibration_fit")
    tot = cal[(cal.outcome == "diagnoses") & (cal.stage == "early") & (cal.group == "total")].set_index("year")
    obs = tl[tl.source == "observed"].set_index("year").diagnoses
    check("calibration observed early diagnoses = Fig S1 observed", tot["observed"], obs.reindex(tot.index).to_numpy())

    # UIs bracket means
    inf_ui = inf.rename(columns={"lower_95ui": "mean_lower_95ui", "upper_95ui": "mean_upper_95ui"})
    brackets("infections", inf_ui, "mean")
    brackets("diagnoses", dg.rename(columns={"lower_95ui": "mean_lower_95ui", "upper_95ui": "mean_upper_95ui"}), "mean")
    brackets("calibration fit", cal.rename(columns={"model_mean": "model"}), "model")
    for col in ("cases_averted", "incremental_cost", "cost_per_case_averted", "pct_cases_averted"):
        brackets(f"CE plane {col}", ce, col)
    for col in ("status_quo_cost", "incremental_cost", "pct_cost_difference"):
        brackets(f"cost by year {col}", by_year, col)
    brackets("cost components", comps, "incremental_cost")

    if failures:
        print(f"\n{len(failures)} check(s) failed: {failures}")
        sys.exit(1)
    print("\nAll shared numbers agree.")


if __name__ == "__main__":
    main()
