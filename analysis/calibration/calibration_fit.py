#!/usr/bin/env python3
"""Score calibration runs against the targets (ported from jid_long_acting_arv).

    python3 analysis/calibration/calibration_fit.py <calibration output>/<run> [--stage N]

The run folder is written by pipeline/calibration/calibration_driver.m: param_sets.csv plus
set<id>/iter<k>/Tally_calib.csv (monthly rows; the target columns only). For each parameter set the
monthly tallies are summed by calendar year (2013 on; yearly tallies such as prep_users_yr_* are
recorded in the December row only), averaged over iterations, and compared with each target in
input_data/calibration_targets/calibration_param/calibration_targets.csv (`columns` in the target file,
`model_columns` in the tally; ';' separates groups and 'a+b-c' sums and subtracts columns, e.g. diagnoses
among people without HIV = total - pwh):

  level         squared log ratio ln(model / target)^2, averaged over years (close to the squared
                relative error near the target, but a large miss in one year does not swamp the rest)
  distribution  chi-square distance between model and target shares, sum over groups of
                (model - target)^2 / target, averaged over years

A set's score is the weighted mean of its target errors (weights from the targets file; weight 0 =
reported only). With --stage N (calibration_driver.m passes it), only targets of stage N are scored and
the others are reported only, so a stage's parameters are judged by their own targets; stage 0 (the
joint run) scores them all. Lower is better. Writes to the run folder:

  fit_by_target.csv            one row per set x target: error, mean and largest difference (relative
                               for levels, share points for distributions), largest difference between
                               3-year moving averages, and whether it is within tolerance (the 3-year
                               moving averages within `tolerance` in every year and the mean difference
                               within `mean_tolerance`)
  fit_scores.csv               one row per set, best first: score, accepted (within tolerance on every
                               scored target), error per weighted target, the set's parameter values;
                               for the joint run (stage 0) also best_10pct (the best 10% of sets by
                               score, the ensemble if the ensemble option is chosen)
  calibration_targets_scored.csv  the targets file this scoring used
"""
from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from path_config import CALIBRATION_TARGETS_DIR  # noqa: E402

TARGET_SPEC = CALIBRATION_TARGETS_DIR / "calibration_param" / "calibration_targets.csv"
TALLY_NAME = "Tally_calib.csv"
FIRST_YEAR = 2013
TOP_SHARE = 0.10


def parse_years(text: str) -> list:
    first, _, last = str(text).partition("-")
    return list(range(int(first), int(last or first) + 1))


def evaluate(frame: pd.DataFrame, expressions: list) -> pd.DataFrame:
    """One column per expression: a column name or columns added and subtracted ('a+b-c')."""
    out = {}
    for expr in expressions:
        value = 0.0
        for sign, name in re.findall(r"([+-]?)([^+-]+)", expr):
            column = frame[name].astype(float)
            value = value - column if sign == "-" else value + column
        out[expr] = value
    return pd.DataFrame(out, index=frame.index)


def load_target(spec, cache: dict) -> pd.DataFrame:
    """Target values indexed by year, one column per group; only spec years with data."""
    if spec.target_file not in cache:
        frame = pd.read_csv(CALIBRATION_TARGETS_DIR / spec.target_file, encoding="utf-8-sig")
        cache[spec.target_file] = frame.set_index("year")
    target = evaluate(cache[spec.target_file], spec.columns.split(";"))
    target.columns = spec.model_columns.split(";")
    target = target[target.index.isin(parse_years(spec.years))]
    return target.dropna(how="all")


def tolerances(text, n_columns: int):
    """One tolerance per group from a single value or a ';' list (blank: none)."""
    if pd.isna(text) or str(text).strip() == "":
        return None
    values = [float(v) for v in str(text).split(";")]
    return np.array(values if len(values) == n_columns else values * n_columns)


def smooth(frame: pd.DataFrame) -> pd.DataFrame:
    """Centered 3-year moving average over calendar years, at the years in `frame`; a window averages
    the years it has data for (two at the ends or next to a gap)."""
    if frame.empty:
        return frame
    full = frame.reindex(range(frame.index.min(), frame.index.max() + 1))
    return full.rolling(3, center=True, min_periods=1).mean().loc[frame.index]


def score_target(spec, target: pd.DataFrame, model: pd.DataFrame) -> dict:
    """Error and tolerance check for one target. Levels are compared on the relative scale and shares in
    absolute share points. Within tolerance: the model's 3-year moving average is within `tolerance` of
    the data's in every year and the mean difference over years is within `mean_tolerance`, so the trend
    and level must match but a one-year blip (the 2020 dip in diagnoses) does not decide acceptance."""
    columns = list(target.columns)
    years = target.index.intersection(model.index)
    if len(years) == 0:
        return {"error": np.nan, "mean_diff": np.nan, "max_abs_diff": np.nan, "max_abs_diff_3yr": np.nan,
                "within_tolerance": np.nan, "n_years": 0}
    t = target.loc[years, columns].astype(float)
    m = model.loc[years, columns].astype(float)
    if spec.kind == "distribution":
        t = t.div(t.sum(axis=1), axis=0)
        m = m.div(m.sum(axis=1), axis=0)
        per_year = ((m - t) ** 2 / t).sum(axis=1)
        diff = m - t
        diff_3yr = smooth(m) - smooth(t)
    elif spec.kind == "level":
        per_year = (np.log(m.clip(lower=1e-9) / t) ** 2).sum(axis=1)
        diff = (m - t) / t
        diff_3yr = (smooth(m) - smooth(t)) / smooth(t)
    else:
        raise ValueError(f"target {spec.target_id}: unknown kind {spec.kind}")
    within = np.nan
    yearly = tolerances(spec.tolerance, len(columns))
    mean_tol = tolerances(spec.mean_tolerance, len(columns))
    if yearly is not None:
        within = bool((diff_3yr.abs() <= yearly).all().all())
        if mean_tol is not None:
            within = within and bool((diff.mean().abs() <= mean_tol).all())
    return {"error": per_year.mean(), "mean_diff": diff.stack().mean(),
            "max_abs_diff": diff.abs().stack().max(),
            "max_abs_diff_3yr": diff_3yr.abs().stack().max(), "within_tolerance": within,
            "n_years": len(years)}


def annual(tally_file: Path, expressions: list) -> pd.DataFrame:
    """Calendar-year sums of one run's monthly tally (December 2012, the initial row, dropped)."""
    tally = pd.read_csv(tally_file)
    yearly = tally[tally.year >= FIRST_YEAR].groupby("year").sum(numeric_only=True)
    return evaluate(yearly, expressions)


def main(argv: list) -> int:
    parser = argparse.ArgumentParser(description="Score calibration runs against the targets.")
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--stage", type=int, help="score only this stage's targets (0: all)")
    parser.add_argument("--targets", type=Path, default=TARGET_SPEC, help="targets file (default: the repository's)")
    args = parser.parse_args(argv)
    run_dir = args.run_dir
    specs = pd.read_csv(args.targets)
    if args.stage:
        specs.loc[specs.stage != args.stage, "weight"] = 0
    cache = {}
    targets = {s.target_id: load_target(s, cache) for s in specs.itertuples()}
    expressions = list(dict.fromkeys(c for s in specs.itertuples() for c in s.model_columns.split(";")))

    rows = []
    n_iters, n_failed = {}, {}
    for set_dir in sorted(run_dir.glob("set*")):
        set_id = int(set_dir.name[3:])
        n_failed[set_id] = len(list(set_dir.glob("iter*/error.txt")))
        files = sorted(set_dir.glob(f"iter*/{TALLY_NAME}"))
        n_iters[set_id] = len(files)
        if not files:
            continue
        model = pd.concat([annual(f, expressions) for f in files]).groupby(level=0).mean()
        for spec in specs.itertuples():
            target = targets[spec.target_id]
            rows.append({"set_id": set_id, "target_id": spec.target_id, "stage": spec.stage,
                         "priority": spec.priority, "weight": spec.weight,
                         **score_target(spec, target, model[list(target.columns)])})
    if not rows:
        print(f"no set*/iter*/{TALLY_NAME} under {run_dir}")
        return 1
    by_target = pd.DataFrame(rows)
    by_target.to_csv(run_dir / "fit_by_target.csv", index=False)
    shutil.copyfile(args.targets, run_dir / "calibration_targets_scored.csv")

    weighted = by_target[(by_target.weight > 0) & (by_target.n_years > 0)]
    if weighted.empty:
        # Only a test run shorter than the targets' years gets here: rank by set id so the chain goes on.
        print("WARNING: no scored target has model years to compare (run shorter than the targets' years?); "
              "scores are NaN and sets are ranked by set id")
        scores = pd.DataFrame(index=sorted(n_iters))
        scores["score"] = np.nan
        scores["accepted"] = False
        errors = pd.DataFrame(index=scores.index)
    else:
        sums = weighted.assign(werr=weighted.weight * weighted.error).groupby("set_id")[["werr", "weight"]].sum()
        score = (sums.werr / sums.weight).rename("score")
        errors = weighted.pivot(index="set_id", columns="target_id", values="error").add_prefix("err_")
        accepted = weighted.groupby("set_id").within_tolerance.apply(
            lambda w: bool((w == True).all())).rename("accepted")  # noqa: E712 (NaN = no tolerance)
        scores = pd.concat([score, accepted, errors], axis=1)
    scores.insert(2, "n_iterations", pd.Series(n_iters))
    scores.insert(3, "n_failed", pd.Series(n_failed))
    params_file = run_dir / "param_sets.csv"
    if params_file.exists():
        scores = scores.join(pd.read_csv(params_file).set_index("set_id"))
    scores = scores[scores.n_iterations > 0]
    scores.index.name = "set_id"
    scores = scores.reset_index().sort_values(["score", "set_id"], na_position="last").set_index("set_id")
    scores.insert(0, "rank", range(1, len(scores) + 1))
    if args.stage == 0:
        n_top = max(1, round(TOP_SHARE * len(scores)))
        scores.insert(4, "best_10pct", scores["rank"] <= n_top)
    scores.to_csv(run_dir / "fit_scores.csv")

    failed = [s for s, n in n_failed.items() if n and not n_iters.get(s)]
    incomplete = scores.n_iterations.lt(scores.n_iterations.max()).sum()
    print(f"scored {len(scores)} sets; {int(scores.accepted.sum())} within tolerance on every scored target; "
          f"{len(failed)} sets failed every iteration (see set*/iter*/error.txt); "
          f"{incomplete} sets with fewer iterations than the others")
    cols = ["rank", "score", "accepted", "n_iterations"] + list(errors.columns)
    print("best 10 (lower is better):")
    print(scores[cols].head(10).round(4).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
