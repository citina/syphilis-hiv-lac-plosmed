#!/usr/bin/env python3
"""
regen_avgtally_capped.py - regenerate an AvgTally averaged over only the first
`cap` Monte-Carlo iterations of a run.

Motivation: four previous-paper scenarios (S0/S2/S6/S14 at `_hi`) were reused
from the young-adults paper and physically have 600 iterations on disk, whereas
every other previous-paper scenario has 300.  The MATLAB-generated
`AvgTally_<run>.csv` averages *all* iterations present, so those four carry a
600-iter mean while the rest carry a 300-iter mean.  The R cost pipeline
(`process_intervention_scenarios.R`) reads AvgTally and does average-then-cost,
so its S0 base (and the S2/S6/S14 arms) sit on a 600-iter mean - the sole reason
the R cost points differ ~1% from the 300-iter Python CEA.

This script rebuilds a 300-iter (or any `cap`) AvgTally the same way
`pipeline/src/utilities/gen_avg_metric.m` does - element-wise mean over the
per-iteration Tally matrices, rounded to 4 decimals (MATLAB round-half-away) -
writing it to a NON-destructive sibling file:

    results/runs/<run>/AvgTally_<run>_it<cap>.csv

The canonical `AvgTally_<run>.csv` (read by MATLAB calibration) is left
untouched.  The R script prefers the `_it<cap>` file when present.

Validation: for a run that already has exactly `cap` iterations, the rebuilt
mean must reproduce the committed AvgTally to the 4th decimal - `--validate`
checks that and reports max |delta| on the cost-relevant columns.

Usage:
    # validate the method against a run whose full iter count == cap
    python analysis/cost/regen_avgtally_capped.py --validate Jun2026_S4_hi --cap 300

    # write capped AvgTally sidecars for the four 600-iter _hi scenarios
    python analysis/cost/regen_avgtally_capped.py --cap 300 \
        Jun2026_S0_hi Jun2026_S2_hi Jun2026_S6_hi Jun2026_S14_hi
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_ANALYSIS_DIR = Path(__file__).resolve().parents[1]
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))

from path_config import RUNS_DIR

# Cost columns the R pipeline actually reads from AvgTally - validation focuses
# here (r_t and other stochastic-but-cost-irrelevant columns are ignored).
COST_COLS = [
    "new_on_dp_new", "new_on_dp_est", "new_on_dp_total", "on_dp_total",
    "new_aware_early_new", "new_aware_early_est", "new_aware_early_total",
    "new_early_infect_total", "s12_aware", "s12_traced",
    "new_com_trt_early_total", "new_com_trt_late_total",
    "on_prep", "hiv_vls", "new_hiv_aware_prep", "new_hiv_aware_age39",
    "new_hiv_aware_age64", "new_hiv_aware_age65plus", "est_patients", "alive_msm",
]


def _matlab_round(a: np.ndarray, decimals: int = 4) -> np.ndarray:
    """Round half away from zero (MATLAB `round`), not banker's rounding."""
    factor = 10.0 ** decimals
    return np.sign(a) * np.floor(np.abs(a) * factor + 0.5) / factor


def tally_path(run: str, iteration: int) -> Path:
    return RUNS_DIR / run / f"iter{iteration}" / "state_matrices" / f"Tally_{run}.csv"


def mean_tally(run: str, cap: int) -> pd.DataFrame:
    """Element-wise mean of Tally over iterations 1..cap, MATLAB-rounded."""
    acc: np.ndarray | None = None
    columns: list[str] | None = None
    n = 0
    for it in range(1, cap + 1):
        p = tally_path(run, it)
        if not p.is_file():
            raise FileNotFoundError(f"missing iteration: {p}")
        df = pd.read_csv(p)
        if columns is None:
            columns = df.columns.tolist()
            acc = np.zeros(df.shape, dtype=float)
        acc += df.to_numpy(dtype=float)
        n += 1
    if n != cap:
        raise RuntimeError(f"{run}: expected {cap} iters, summed {n}")
    mean = _matlab_round(acc / cap, 4)
    return pd.DataFrame(mean, columns=columns)


def validate(run: str, cap: int) -> None:
    committed = pd.read_csv(RUNS_DIR / run / f"AvgTally_{run}.csv")
    rebuilt = mean_tally(run, cap)
    cols = [c for c in COST_COLS if c in committed.columns and c in rebuilt.columns]
    max_abs = 0.0
    worst = None
    for c in cols:
        d = float(np.max(np.abs(committed[c].to_numpy() - rebuilt[c].to_numpy())))
        if d > max_abs:
            max_abs, worst = d, c
    print(f"[validate] {run}: cap={cap}, {len(cols)} cost cols checked, "
          f"max|delta|={max_abs:.6g}" + (f" (col {worst})" if worst else ""))
    if max_abs > 1e-4:
        raise SystemExit(f"VALIDATION FAILED: {run} max|delta| {max_abs} > 1e-4")
    print("[validate] PASS (reproduces committed AvgTally to 4 decimals)")


def write_capped(run: str, cap: int) -> Path:
    out = RUNS_DIR / run / f"AvgTally_{run}_it{cap}.csv"
    mean_tally(run, cap).to_csv(out, index=False)
    print(f"[write]    {run}: -> {out.name}")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runs", nargs="*", help="run folder names under results/runs/")
    ap.add_argument("--cap", type=int, default=300, help="iterations to average (default 300)")
    ap.add_argument("--validate", metavar="RUN",
                    help="validate the method against RUN (whose iter count must equal --cap)")
    args = ap.parse_args()

    if args.validate:
        validate(args.validate, args.cap)
    for run in args.runs:
        write_capped(run, args.cap)
    if not args.validate and not args.runs:
        ap.error("nothing to do: pass run folders and/or --validate RUN")


if __name__ == "__main__":
    main()
