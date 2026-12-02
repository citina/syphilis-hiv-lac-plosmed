#!/usr/bin/env python3
"""
main_calibration_rev2026.py - Rev2026 calibration fit 2013-2023 as counts, with 95% UIs
(paper_main/appendix_figures.ipynb).

Writes paper_main/data/main_calibration_fit_rev2026.csv: the recalibrated model against its targets, by year:
  diagnoses   new early and late latent syphilis diagnoses, tally new_aware_<stage>_<group>; observed from
              input_data/calibration_targets/calibration_sy_aware.csv, 2013-2023. Groups as main_calibration.py:
              total, pwh, b/h/w, age1-age5 (15-24, 25-29, 30-34, 35-44, 45+), peh.
  prep_users  men using PrEP at any time in the year, tally prep_users_yr_* (December row); observed: AIDSVu
              male users (input_data/calibration_targets/aidsvu_lac_prep_users.csv), 2015-2023, the target
              years. Groups: total, age1524, age2534, age3544, age45. The total is the column the calibration
              scored (calibration_targets_scored.csv of its 50-iteration check): prep_users_male in rev2026b,
              prep_users_msm (male users x 0.96, the MSM share) from rev2026c; the age groups stay male users.
  hiv         (chains with an HIV stage, rev2026b) new HIV diagnoses, new HIV infections (observed: LAC estimate x
              0.818, MSM), share of men with HIV diagnosed (plwh_aware / hiv_s1-s3, December), MSM living with
              diagnosed HIV, stage 3 at diagnosis, diagnoses by race (HIV diagnoses by age are not validated:
              the model's age bands, <=39, 40-64 and 65+, among men not on PrEP, meet the surveillance bands only
              at 39/40; dropped 2026-11-07); observed from input_data/calibration_targets/lac_msm_hiv_targets.csv.
              stage3_share_cd4: the same model share against the 2013-2016 DHSP MSM extract of the earlier LAC model
              (first CD4 count <=200 cells/uL among new diagnoses; lac_msm_hiv_stage3_legacy.csv, from
              jid_long_acting_arv); stage3_share has the report values (known stage; 2019, 2022, 2023).
              Shares are computed in each run, then averaged.
Sources (calibration runs, results/calibration/<name>/chain/; default rev2026c, the accepted calibration):
  best_set    the joint run's best set: for rev2026c (accepted), the 300 iterations of the base-case status quo run
              results/runs/Rev2026_S0_hi, which uses that set (Citina, 2026-11-18: "use 300 iteration for figures
              here"; 2013-2023 means within 2.3% of the 50-iteration check); otherwise the set's 50-iteration check
              (joint_check50, seeds of iterations 1-50); with a second joint round (rev2026b: joint_r2), the round
              whose 50-iteration check (<round>_check50) scores best
  ensemble    that joint round's best 10% of sets (best_10pct in <round>/fit_scores.csv), all iterations pooled
Columns: source, n_runs, outcome, stage, group, group_label, role, year, model_mean, model_lower_95ui,
model_upper_95ui, model_p2_5, model_p97_5, observed. Model = sum of the 12 monthly counts (December value for the
December-only tallies); point estimate = mean
over runs; UI = 2.5/97.5 percentiles over 2000 resamples of the runs (analysis/py_bootstrap.py boot_indices,
seed 666, as main_calibration.py); p2_5 / p97_5 = percentiles of single runs. role: calibration (fitted: early
diagnoses overall and, as shares, by group; late latent diagnoses overall; PrEP users overall) or validation
(late latent diagnoses by group, PrEP users by age).

Also writes paper_main/data/main_calibration_stages_rev2026.csv (Fig S2, fit by stage; stages from the chain's
stage<k>_r<j> folders): for each target a stage
scored, the observed values with the tolerance (observed 3-year moving average +- the per-year tolerance, as
analysis/calibration/calibration_fit.py) and, for the stage's sets (both rounds pooled, ranked by the stage's
score), the yearly model values (mean of the iterations; shares as shares of the mean counts) of the sets used to
narrow ranges (within tolerance on all the stage's targets, or the best 10% and at least 5 when fewer were) and of
the stage's best set. Columns: stage, target_id, kind, group, group_label, series (observed / set), step, set_id,
rank, best, year, value, tolerance_lower, tolerance_upper.

Also writes paper_main/data/main_calibration_sets_rev2026.csv (Fig S2, parameter values and scores by stage): for
every set of every stage round (stage<k>_r<j>), each of the stage's calibrated parameters (calibrate = 1 in
calibration_parameters.csv) with the set's value and its score against the stage's targets (fit_scores.csv). Set 0
of a later round, a rerun of the starting values or of the previous round's best set, is left out. Columns: stage,
step, round, set_id, score, stage_best (the stage's best-scoring set over all its rounds, as Fig S2 of the stage fit),
parameter, value, range_min, range_max (the sampling range of the stage), scale, calibrated_value (the selected set,
the best set's values).

Output names carry the calibration's name (the chain folder's parent): main_calibration_fit_<name>.csv and
main_calibration_stages_<name>.csv and main_calibration_sets_<name>.csv (rev2026c: the calibration accepted 2026-11-08;
rev2026b: accepted 2026-11-06, superseded; rev2026b and rev2026, the superseded 2026-10-31 run, are on Discovery
only, the local rev2026b copy was removed 2026-11-09).

Run from the repo root:  python analysis/main_paper/main_calibration_rev2026.py [--chain DIR]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
for _p in (str(_HERE.parent), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

sys.path.insert(0, str(_HERE.parent / "calibration"))
import main_config as mc  # noqa: E402
import py_bootstrap as pb  # noqa: E402
from calibration_fit import annual, load_target, smooth, tolerances  # noqa: E402
from main_calibration import DIAGNOSIS_GROUPS, STAGES, YEARS  # noqa: E402
from path_config import CALIBRATION_RESULTS_DIR, CALIBRATION_TARGETS_DIR, RUNS_DIR  # noqa: E402

CHAIN = CALIBRATION_RESULTS_DIR / "rev2026c" / "chain"   # the accepted calibration (2026-11-08)
TALLY = "Tally_calib.csv"
# production status quo run of the calibration's best set, used for the best-set fit (300 iterations)
BEST_RUN = {"rev2026c": RUNS_DIR / "Rev2026_S0_hi"}
PREP_YEARS = range(2015, 2024)   # AIDSVu target years
# (tally suffix, label, column in aidsvu_lac_prep_users.csv)
PREP_GROUPS = [
    ("total", "Total", "prep_users_male"),
    ("age1524", "Age 15–24", "prep_users_male_age_15_24"), ("age2534", "Age 25–34", "prep_users_male_age_25_34"),
    ("age3544", "Age 35–44", "prep_users_male_age_35_44"), ("age45", "Age 45+", "prep_users_male_age_45_plus"),
]


def tally_files(step: Path, set_ids: List[int]) -> List[Path]:
    files = []
    for set_dir in sorted(step.glob("set*")):
        if int(set_dir.name[3:]) in set_ids:
            files += sorted(set_dir.glob(f"iter*/{TALLY}"))
    return files


def yearly(files: List[Path], columns: List[str]) -> dict:
    """{column or a+b-c expression: (runs, years) array of calendar-year sums, 2013-2023}."""
    frames = [annual(f, columns).reindex(YEARS) for f in files]
    return {c: np.stack([fr[c].to_numpy(float) for fr in frames]) for c in columns}


def series(with_hiv: bool = False, prep_total: str = "prep_users_male") -> list:
    """(outcome, stage, group, label, role, tally column or expression, {year: observed}, denominator or None).

    prep_total: the aidsvu_lac_prep_users.csv column of the PrEP calibration target (the total)."""
    aware = pd.read_csv(CALIBRATION_TARGETS_DIR / "calibration_sy_aware.csv", encoding="utf-8-sig").set_index("year")
    aidsvu = pd.read_csv(CALIBRATION_TARGETS_DIR / "aidsvu_lac_prep_users.csv").set_index("year")
    out = []
    for stage in STAGES:
        for group, label, col in DIAGNOSIS_GROUPS:
            role = "calibration" if stage == "early" or group == "total" else "validation"
            out.append(("diagnoses", stage, group, label, role, f"new_aware_{stage}_{group}",
                        aware[f"new_aware_{stage}_{col}"].to_dict(), None))
    for group, label, col in PREP_GROUPS:
        role = "calibration" if group == "total" else "validation"
        if group == "total":
            col = prep_total
        out.append(("prep_users", "all", group, label, role, f"prep_users_yr_{group}",
                    aidsvu.loc[aidsvu.index.isin(PREP_YEARS), col].to_dict(), None))
    if with_hiv:
        h = pd.read_csv(CALIBRATION_TARGETS_DIR / "lac_msm_hiv_targets.csv").set_index("year")
        cd4 = pd.read_csv(CALIBRATION_TARGETS_DIR / "lac_msm_hiv_stage3_legacy.csv").set_index("year").stage3_share
        obs = lambda x: x.dropna().to_dict()
        out += [
            ("hiv", "all", "dx", "New HIV diagnoses", "calibration", "new_hiv_aware", obs(h.hiv_dx), None),
            ("hiv", "all", "infections", "New HIV infections", "calibration", "new_hiv_infect",
             obs(h.est_infections_msm), None),
            ("hiv", "all", "aware_share", "Share of MSM with HIV diagnosed", "calibration", "plwh_aware",
             obs(h.aware_share), "hiv_s1+hiv_s2+hiv_s3"),
            ("hiv", "all", "plwdh", "MSM living with diagnosed HIV", "validation", "plwh_aware", obs(h.plwdh), None),
            ("hiv", "all", "stage3_share", "Stage 3 at diagnosis", "validation", "new_hiv_aware_stage3",
             obs(h.hiv_dx_stage3 / (h.hiv_dx_stage3 + h.hiv_dx_stage_known_not3)), "new_hiv_aware"),
            ("hiv", "all", "stage3_share_cd4", "First CD4 count <=200 at diagnosis", "validation",
             "new_hiv_aware_stage3", obs(cd4[cd4.index.isin(YEARS)]), "new_hiv_aware"),
            ("hiv", "all", "dx_b", "Black", "validation", "new_hiv_aware_b", obs(h.hiv_dx_black), None),
            ("hiv", "all", "dx_h", "Hispanic", "validation", "new_hiv_aware_h", obs(h.hiv_dx_hispanic), None),
            ("hiv", "all", "dx_w", "White", "validation", "new_hiv_aware_w", obs(h.hiv_dx_white), None),
        ]
    return out


def summarize(source: str, files: List[Path], specs: list) -> List[dict]:
    values = yearly(files, list(dict.fromkeys(c for s in specs for c in (s[5], s[7]) if c)))
    idx = pb.boot_indices(len(files))
    rows = []
    for outcome, stage, group, label, role, col, obs, den in specs:
        v = values[col] / values[den] if den else values[col]
        lo, hi = pb.ui(pb.boot_means(v, idx))
        p_lo, p_hi = np.percentile(v, [2.5, 97.5], axis=0)
        mean = v.mean(axis=0)
        for j, y in enumerate(YEARS):
            rows.append(dict(source=source, n_runs=len(files), outcome=outcome, stage=stage, group=group,
                             group_label=label, role=role, year=y, model_mean=mean[j], model_lower_95ui=lo[j],
                             model_upper_95ui=hi[j], model_p2_5=p_lo[j], model_p97_5=p_hi[j],
                             observed=obs.get(y, np.nan)))
    print(f"  {source}: {len(files)} runs")
    return rows


def stage_steps(chain: Path) -> dict:
    """{stage: (its scored rounds)} from the chain's stage<k>_r<j> folders."""
    steps = {}
    for d in sorted(chain.glob("stage*_r*")):
        m = re.fullmatch(r"stage(\d+)_r(\d+)", d.name)
        if m and (d / "fit_scores.csv").exists():
            steps.setdefault(int(m.group(1)), []).append(d.name)
    return {k: tuple(v) for k, v in sorted(steps.items())}


STAGE_LABELS = {
    "new_hiv_aware": "New HIV diagnoses", "new_hiv_infect": "New HIV infections", "plwh_aware": "Share diagnosed",
    "prep_users_yr_total": "Men using PrEP", "new_aware_early_total": "Early diagnoses",
    "new_aware_late_total": "Late latent diagnoses", "new_aware_early_pwh": "Share, PWH",
    "new_aware_early_peh": "Share, PEH", "new_aware_early_b": "Share, Black", "new_aware_early_h": "Share, Hispanic",
    "new_aware_early_w": "Share, White",
    **{f"new_aware_early_age{i + 1}": f"Share, age {a}" for i, a in enumerate(["15–24", "25–29", "30–34", "35–44", "45+"])},
}


def stage_fit(chain: Path) -> pd.DataFrame:
    """Fig S2 data: each stage's scored targets, observed with tolerance, and the stage's narrowing sets and best set."""
    stages = stage_steps(chain)
    specs = pd.read_csv(chain / stages[1][0] / "calibration_targets_scored.csv")
    cache, rows = {}, []
    for stage, steps in stages.items():
        st = [s for s in specs.itertuples() if s.stage == stage and s.weight > 0]
        exprs = list(dict.fromkeys(c for s in st for c in s.model_columns.split(";")))
        scores = pd.concat([pd.read_csv(chain / step / "fit_scores.csv").assign(step=step) for step in steps])
        scores = scores.sort_values(["score", "step", "set_id"]).reset_index(drop=True)
        scores["rank"] = range(1, len(scores) + 1)
        accepted = scores[scores.accepted.astype(bool)]
        keep = accepted if len(accepted) >= 5 else scores.head(max(5, round(0.1 * len(scores))))
        keep = pd.concat([keep, scores.head(1)]).drop_duplicates(["step", "set_id"])
        targets = {s.target_id: load_target(s, cache) for s in st}
        for r in keep.itertuples():
            files = sorted((chain / r.step / f"set{r.set_id:04d}").glob(f"iter*/{TALLY}"))
            model = pd.concat([annual(f, exprs) for f in files]).groupby(level=0).mean()
            for s in st:
                cols = s.model_columns.split(";")
                m = model[cols]
                if s.kind == "distribution":
                    m = m.div(m.sum(axis=1), axis=0)
                for c in (cols[:1] if len(cols) == 2 else cols):
                    for y in targets[s.target_id].index.intersection(m.index):
                        rows.append(dict(stage=stage, target_id=s.target_id, kind=s.kind, group=c,
                                         group_label=STAGE_LABELS.get(c, c), series="set", step=r.step,
                                         set_id=r.set_id, rank=r.rank, best=r.rank == 1, year=y, value=m.at[y, c]))
        for s in st:
            t = targets[s.target_id]
            cols = list(t.columns)
            obs = t.div(t.sum(axis=1), axis=0) if s.kind == "distribution" else t
            ma = smooth(obs)
            tol = tolerances(s.tolerance, len(cols))
            for j, c in enumerate(cols[:1] if len(cols) == 2 else cols):
                for y in obs.index:
                    lo, hi = ((ma.at[y, c] * (1 - tol[j]), ma.at[y, c] * (1 + tol[j])) if s.kind == "level"
                              else (ma.at[y, c] - tol[j], ma.at[y, c] + tol[j]))
                    rows.append(dict(stage=stage, target_id=s.target_id, kind=s.kind, group=c,
                                     group_label=STAGE_LABELS.get(c, c), series="observed", year=y,
                                     value=obs.at[y, c], tolerance_lower=lo, tolerance_upper=hi))
        print(f"  stage {stage}: {len(keep)} sets drawn (best {scores.score.iloc[0]:.4f}, {scores.step.iloc[0]} set "
              f"{scores.set_id.iloc[0]})")
    return pd.DataFrame(rows)


def stage_sets(chain: Path, best: Path, best_id: int) -> pd.DataFrame:
    """Fig S2 data: each stage round's sets, the stage's parameter values and the set's score for the stage."""
    stages = stage_steps(chain)
    params = pd.read_csv(chain / stages[1][0] / "calibration_parameters.csv")
    params = params[params.calibrate == 1]
    chosen = pd.read_csv(best / "param_sets.csv").set_index("set_id").loc[best_id]
    rows = []
    for stage, steps in stages.items():
        names = params.loc[params.stage == stage, "name"].tolist()
        frames = []
        for step in steps:
            sc = pd.read_csv(chain / step / "fit_scores.csv")[["set_id", "score"]]
            ps = pd.read_csv(chain / step / "param_sets.csv")[["set_id"] + names]
            d = ps.merge(sc, on="set_id").assign(step=step, round=int(step.rsplit("_r", 1)[1]))
            frames.append(d if d["round"].iloc[0] == 1 else d[d.set_id != 0])
        d = pd.concat(frames).dropna(subset=["score"])
        top = d.sort_values(["score", "step", "set_id"]).iloc[0]
        d["stage_best"] = (d.step == top.step) & (d.set_id == top.set_id)
        for name in names:
            meta = params.set_index("name").loc[name]
            rows.append(d.assign(stage=stage, parameter=name, value=d[name], range_min=meta["min"],
                                 range_max=meta["max"], scale=meta["scale"], calibrated_value=chosen[name]))
        print(f"  stage {stage}: {len(d)} sets in {len(steps)} rounds, parameters {', '.join(names)}")
    cols = ["stage", "step", "round", "set_id", "score", "stage_best", "parameter", "value", "range_min", "range_max",
            "scale", "calibrated_value"]
    return pd.concat(rows)[cols].sort_values(["stage", "parameter", "round", "set_id"])


def main(argv: list) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("--chain", type=Path, default=CHAIN, help="calibration chain folder")
    args = parser.parse_args(argv)
    name = args.chain.resolve().parent.name
    # the joint round whose 50-iteration check of its best set scores best (joint_check50, joint_r2_check50, ...)
    checks = {d: pd.read_csv(d / "fit_scores.csv").sort_values("rank").iloc[0]
              for d in sorted(args.chain.glob("joint*_check50")) if (d / "fit_scores.csv").exists()}
    best = min(checks, key=lambda d: checks[d].score)
    joint = args.chain / best.name[: -len("_check50")]
    print(f"  best set: {best.name} (score {checks[best].score:.4f}); ensemble: {joint.name}")
    best_id = int(checks[best].set_id)
    best_files = tally_files(best, [best_id])
    run = BEST_RUN.get(name)
    run_files = sorted(run.glob(f"iter*/state_matrices/Tally_{run.name}.csv")) if run is not None else []
    if run_files:
        best_files = run_files
        print(f"  best-set fit from {run.name}: {len(run_files)} iterations")
    scored = best / "calibration_targets_scored.csv"   # the targets the calibration was scored against
    prep_total = "prep_users_male"
    if scored.exists():
        prep_total = pd.read_csv(scored).set_index("target_id").loc["prep_users", "columns"]
    print(f"  PrEP target: {prep_total}")
    specs = series(with_hiv="new_hiv_aware" in pd.read_csv(best_files[0], nrows=0).columns, prep_total=prep_total)
    rows = summarize("best_set", best_files, specs)
    scores = pd.read_csv(joint / "fit_scores.csv")
    ids = scores.loc[scores.best_10pct.astype(bool), "set_id"].astype(int).tolist()
    rows += summarize("ensemble", tally_files(joint, ids), specs)
    mc.write_csv(pd.DataFrame(rows), f"main_calibration_fit_{name}")
    mc.write_csv(stage_fit(args.chain), f"main_calibration_stages_{name}")
    mc.write_csv(stage_sets(args.chain, best, best_id), f"main_calibration_sets_{name}")


if __name__ == "__main__":
    main(sys.argv[1:])
