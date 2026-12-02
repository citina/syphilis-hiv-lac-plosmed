#!/usr/bin/env python3
"""Summarize one scored calibration step, to check it before the next step.

    python3 analysis/calibration/calibration_step_summary.py <calibration output>/<step> [--top 5]

Prints the sampled ranges with the best set's values (flagging values within 5% of a range edge, on the log
scale for log parameters), the best sets' scores, and for the best set every target of the step's stage year by
year: model vs observed (counts, or shares in percent) and the 3-year moving-average difference against the
per-year tolerance. Reads param_sets.csv, fit_scores.csv, calibration_config.txt and set*/iter*/Tally_calib.csv.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from calibration_fit import TALLY_NAME, TARGET_SPEC, annual, load_target, smooth, tolerances  # noqa: E402


def sampled_ranges(run_dir: Path) -> dict:
    text = (run_dir / "calibration_config.txt").read_text()
    stage = int(re.search(r"Stage\s+:\s+(-?\d+)", text).group(1))
    ranges = {m.group(1): (float(m.group(2)), float(m.group(3)))
              for m in re.finditer(r"^\s+(\w+)\s+in \[([-\d.eE+]+), ([-\d.eE+]+)\]", text, re.M)}
    return stage, ranges


def main(argv: list) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--top", type=int, default=5)
    args = parser.parse_args(argv)
    run_dir = args.run_dir
    stage, ranges = sampled_ranges(run_dir)
    scores = pd.read_csv(run_dir / "fit_scores.csv").sort_values("rank")
    params = pd.read_csv(TARGET_SPEC.parent / "calibration_parameters.csv")
    scale = dict(zip(params.name, params.scale))
    best = scores.iloc[0]
    print(f"== {run_dir.name} (stage {stage}): {len(scores)} sets scored, {int(scores.accepted.sum())} within "
          f"tolerance on every scored target; best set {int(best.set_id)}, score {best.score:.4g}")
    print("\nsampled parameter: range -> best value")
    for name, (lo, hi) in ranges.items():
        v = best[name]
        if scale.get(name) == "log":
            pos = (np.log(v) - np.log(lo)) / (np.log(hi) - np.log(lo))
        else:
            pos = (v - lo) / (hi - lo)
        flag = "  <-- near the lower edge" if pos < 0.05 else "  <-- near the upper edge" if pos > 0.95 else ""
        print(f"  {name:16s} [{lo:.4g}, {hi:.4g}] -> {v:.4g} (at {100 * pos:.0f}% of the range){flag}")
    err_cols = [c for c in scores.columns if c.startswith("err_")]
    shown = ["set_id", "rank", "score", "accepted"] + err_cols + list(ranges)
    print(f"\nbest {args.top} sets:")
    print(scores[shown].head(args.top).round(4).to_string(index=False))

    specs = pd.read_csv(run_dir / "calibration_targets_scored.csv")
    specs = specs[(specs.stage == stage) | (stage == 0)]
    cache = {}
    expressions = list(dict.fromkeys(c for s in specs.itertuples() for c in s.model_columns.split(";")))
    files = sorted((run_dir / f"set{int(best.set_id):04d}").glob(f"iter*/{TALLY_NAME}"))
    model_all = pd.concat([annual(f, expressions) for f in files]).groupby(level=0).mean()
    for spec in specs.itertuples():
        target = load_target(spec, cache)
        cols = list(target.columns)
        years = target.index.intersection(model_all.index)
        if not len(years):
            continue
        t = target.loc[years, cols].astype(float)
        m = model_all.loc[years, cols].astype(float)
        if spec.kind == "distribution":
            t = 100 * t.div(t.sum(axis=1), axis=0)
            m = 100 * m.div(m.sum(axis=1), axis=0)
            d3 = smooth(m) - smooth(t)
            unit, factor = "share %, 3-yr MA diff in points", 100
        else:
            d3 = 100 * (smooth(m) - smooth(t)) / smooth(t)
            unit, factor = "count, 3-yr MA diff in %", 100
        tol = tolerances(spec.tolerance, len(cols))
        tol_txt = "" if tol is None else " tolerance " + "/".join(f"{factor * x:g}" for x in tol)
        print(f"\n{spec.target_id} (weight {spec.weight}; {unit};{tol_txt})")
        table = pd.concat({"model": m, "obs": t, "ma_diff": d3}, axis=1)
        table.columns = [f"{a}:{b.split('_')[-1] if len(cols) > 1 else ''}".rstrip(":") for a, b in table.columns]
        print(table.round(1).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
