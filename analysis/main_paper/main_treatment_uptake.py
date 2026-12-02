#!/usr/bin/env python3
"""
main_treatment_uptake.py - adequate syphilis treatment after diagnosis, LAC MSM 2013-2022
(response to reviewers: Editor comment 1, "diagnosis equated with treatment uptake").

Reads the record-level sheet ASOF060124 of the LAC DPH surveillance extract
input_data/raw/PLWHSyHIV_2013to2022_surv_nolbp_08-13-24 copy.xlsx (identical to the same
sheet in the file without " copy"): one row per diagnosis month x stage x race/ethnicity x age
group x homelessness x methamphetamine use x treatment flags, with a COUNT of MSM diagnoses.

Stage: early = primary, secondary and early latent; late = late latent (the model's two
stages). Treatment: ADQTX_P11 = adequate treatment (the flag behind the model's
treatment-completion inputs); ANYTX_P11 = any treatment, kept for context.

Writes to paper_main/data/:
  rr_treatment_uptake_by_year.csv  stage x housing (not PEH, PEH, all) x year: diagnoses,
                                   adequately treated, any treatment, proportions with
                                   Wilson 95% CIs.
  rr_treatment_uptake_by_race.csv  stage x housing x race/ethnicity, 2013-2022 pooled.
  rr_treatment_uptake_summary.csv  stage x housing: model input
                                   (input_data/transitions/sy_trt_complete.csv), unweighted
                                   mean of the 10 yearly proportions (how the input was
                                   derived), pooled proportion, lowest and highest year,
                                   logistic trend (odds ratio per year, p), chi-square test
                                   that the 10 yearly proportions are equal, and the
                                   correlation between yearly diagnoses and the yearly
                                   proportion.

Run from the repo root:  python analysis/main_paper/main_treatment_uptake.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import chi2_contingency
from statsmodels.stats.proportion import proportion_confint

_HERE = Path(__file__).resolve().parent
if str(_HERE.parent) not in sys.path:
    sys.path.insert(0, str(_HERE.parent))

from path_config import DATA_DIR as INPUT_DATA_DIR, MAIN_PAPER_DATA_DIR  # noqa: E402

SURVEILLANCE_FILE = INPUT_DATA_DIR / "raw" / "PLWHSyHIV_2013to2022_surv_nolbp_08-13-24 copy.xlsx"
SHEET = "ASOF060124"
MODEL_INPUT_FILE = INPUT_DATA_DIR / "transitions" / "sy_trt_complete.csv"

STAGES = {"early": "Early syphilis", "late": "Late latent syphilis"}
HOUSING = {0: "Not experiencing homelessness", 1: "Experiencing homelessness"}
ALL_HOUSING = "All"
RACES = {"A:Black/African American": "Black", "B:Latinx": "Latinx", "C:White": "White",
         "D:Others": "Other"}
ALL_RACES = "All"


def load_records() -> pd.DataFrame:
    d = pd.read_excel(SURVEILLANCE_FILE, sheet_name=SHEET)
    d["year"] = pd.to_datetime(d["mdate"]).dt.year
    d["stage"] = np.where(d["STAGE_P11"] == "D:Late Latent", "late", "early")
    d["housing"] = d["HOMELESS_ALL"].map(HOUSING)
    d["race"] = d["RACE_P11"].map(RACES)
    d["adequate"] = d["ADQTX_P11"] * d["COUNT"]
    d["any_treatment"] = d["ANYTX_P11"] * d["COUNT"]
    return d.rename(columns={"COUNT": "diagnosed"})


def with_proportions(g: pd.DataFrame) -> pd.DataFrame:
    """Add proportions and Wilson 95% CIs for adequate and any treatment."""
    for col, short in (("adequate", "adequate"), ("any_treatment", "any")):
        g[f"p_{short}"] = g[col] / g["diagnosed"]
        lo, hi = proportion_confint(g[col], g["diagnosed"], alpha=0.05, method="wilson")
        g[f"p_{short}_lower95"], g[f"p_{short}_upper95"] = lo, hi
    return g


def counts(d: pd.DataFrame, keys: list) -> pd.DataFrame:
    return d.groupby(keys, as_index=False)[["diagnosed", "adequate", "any_treatment"]].sum()


def by_year(d: pd.DataFrame) -> pd.DataFrame:
    split = counts(d, ["stage", "housing", "year"])
    pooled = counts(d, ["stage", "year"]).assign(housing=ALL_HOUSING)
    out = with_proportions(pd.concat([split, pooled], ignore_index=True))
    out["stage_label"] = out["stage"].map(STAGES)
    return out.sort_values(["stage", "housing", "year"]).reset_index(drop=True)


def by_race(d: pd.DataFrame) -> pd.DataFrame:
    parts = [counts(d, ["stage", "housing", "race"]),
             counts(d, ["stage", "race"]).assign(housing=ALL_HOUSING),
             counts(d, ["stage", "housing"]).assign(race=ALL_RACES),
             counts(d, ["stage"]).assign(housing=ALL_HOUSING, race=ALL_RACES)]
    out = with_proportions(pd.concat(parts, ignore_index=True))
    out["stage_label"] = out["stage"].map(STAGES)
    out["years"] = "2013-2022"
    return out.sort_values(["stage", "housing", "race"]).reset_index(drop=True)


def model_inputs() -> pd.DataFrame:
    """sy_trt_complete.csv: sy_status 1 = early, 2 = late; peh 0/1."""
    m = pd.read_csv(MODEL_INPUT_FILE)
    m = m[(m.sy_trt == 0) & (m.alive == 1) & (m.sy_aware == 1)]
    return pd.DataFrame({"stage": m.sy_status.map({1: "early", 2: "late"}),
                         "housing": m.peh.map(HOUSING), "model_input": m.prob.values})


def summary(yearly: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (stage, housing), g in yearly.groupby(["stage", "housing"]):
        g = g.sort_values("year")
        x = sm.add_constant((g["year"] - g["year"].min()).astype(float).to_numpy())
        y = np.column_stack([g["adequate"], g["diagnosed"] - g["adequate"]]).astype(float)
        fit = sm.GLM(y, x, family=sm.families.Binomial()).fit()
        chi2, p_equal, _, _ = chi2_contingency(y)
        lo_year = g.loc[g["p_adequate"].idxmin()]
        hi_year = g.loc[g["p_adequate"].idxmax()]
        rows.append({
            "stage": stage, "stage_label": STAGES[stage], "housing": housing,
            "years": f"{g.year.min()}-{g.year.max()}",
            "diagnosed_total": int(g["diagnosed"].sum()),
            "diagnosed_first_year": int(g["diagnosed"].iloc[0]),
            "diagnosed_peak_year": int(g.loc[g["diagnosed"].idxmax(), "year"]),
            "diagnosed_peak": int(g["diagnosed"].max()),
            "diagnosed_last_year": int(g["diagnosed"].iloc[-1]),
            "p_adequate_mean_of_years": g["p_adequate"].mean(),
            "p_adequate_pooled": g["adequate"].sum() / g["diagnosed"].sum(),
            "p_adequate_min": lo_year["p_adequate"], "year_min": int(lo_year["year"]),
            "p_adequate_max": hi_year["p_adequate"], "year_max": int(hi_year["year"]),
            "odds_ratio_per_year": float(np.exp(fit.params[1])),
            "odds_ratio_per_year_lower95": float(np.exp(fit.conf_int()[1, 0])),
            "odds_ratio_per_year_upper95": float(np.exp(fit.conf_int()[1, 1])),
            "p_trend": float(fit.pvalues[1]),
            "p_equal_across_years": float(p_equal),
            "corr_diagnosed_vs_p_adequate": float(np.corrcoef(g["diagnosed"], g["p_adequate"])[0, 1]),
        })
    out = pd.DataFrame(rows).merge(model_inputs(), on=["stage", "housing"], how="left")
    return out.sort_values(["stage", "housing"]).reset_index(drop=True)


def main() -> None:
    d = load_records()
    yearly = by_year(d)
    race = by_race(d)
    summ = summary(yearly)
    MAIN_PAPER_DATA_DIR.mkdir(parents=True, exist_ok=True)
    for name, df in (("rr_treatment_uptake_by_year", yearly), ("rr_treatment_uptake_by_race", race),
                     ("rr_treatment_uptake_summary", summ)):
        df.to_csv(MAIN_PAPER_DATA_DIR / f"{name}.csv", index=False)
        print(f"wrote paper_main/data/{name}.csv ({len(df)} rows)")
    # The model inputs must equal the mean of the yearly adequate-treatment proportions.
    s = summ.dropna(subset=["model_input"])
    gap = (s["model_input"] - s["p_adequate_mean_of_years"]).abs().max()
    print(f"model input vs mean of yearly proportions: max |gap| = {gap:.5f}")
    if gap > 5e-4:
        sys.exit("model inputs do not match the surveillance data")


if __name__ == "__main__":
    main()
