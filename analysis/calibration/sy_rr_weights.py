#!/usr/bin/env python3
"""Infection weights for the syphilis risk-ratio normalization, from a status quo run.

    python3 analysis/calibration/sy_rr_weights.py <run folder or name> [--write]

Reads AvgTally_<run>.csv of a run folder (a name is looked up in results/runs/, or in
$SYPHILIS_RESULTS_ROOT/runs/), sums the 2013-2023 new early syphilis infections of each group, divides
them by the risk ratio the run used, and rescales within each characteristic so the weights sum to 1:
each group's share of infections if that characteristic's ratios were all 1 (appendix Section 3). Age
15-24 / 25-34 / 35-44 / 45+ (tally age1, age2 + age3, age4, age5), race Black / Hispanic / White, men
with HIV and PEH (against the rest). The HIV weight uses infections among men with diagnosed HIV
(new_early_infect_pwh); the ratio applies to all men with HIV, so the weight is slightly low, and the
normalization holds the total number of infections only approximately in any case.

Prints the weights and the normalization factor 1 / (product of the weighted means) at the run's ratios;
with --write, replaces input_data/model/sy_rr_infection_weights.csv (sy_rr_normalizer.m reads it).
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from path_config import MODEL_INPUTS_DIR, RUNS_DIR  # noqa: E402

WEIGHTS_FILE = MODEL_INPUTS_DIR / "sy_rr_infection_weights.csv"
# Risk ratios of the run (load_parameters.m starting values); override with --rr if the run used others
DEFAULT_RR = {"age1524": 1.0, "age2534": 1.40, "age3544": 1.22, "age45": 0.50,
              "black": 1.10, "hispanic": 1.13, "white": 1.0, "pwh": 3.9, "peh": 6.0}


def main(argv: list) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("run", help="run folder, or a run name under the runs folder")
    parser.add_argument("--years", default="2013-2023")
    parser.add_argument("--rr", nargs="*", default=[], metavar="GROUP=VALUE",
                        help="risk ratios of the run if not the starting values, e.g. pwh=3.5")
    parser.add_argument("--write", action="store_true", help="replace sy_rr_infection_weights.csv")
    args = parser.parse_args(argv)
    run_dir = Path(args.run)
    if not run_dir.is_dir():
        run_dir = RUNS_DIR / args.run
    avg_file = run_dir / f"AvgTally_{run_dir.name}.csv"
    rr = dict(DEFAULT_RR)
    for item in args.rr:
        group, value = item.split("=")
        rr[group] = float(value)

    first, last = (int(y) for y in args.years.split("-"))
    tally = pd.read_csv(avg_file)
    inf = tally[tally.year.between(first, last)].sum(numeric_only=True)
    col = "new_early_infect_"
    total = inf[col + "total"]
    groups = {
        "age": {"age1524": inf[col + "age1"], "age2534": inf[col + "age2"] + inf[col + "age3"],
                "age3544": inf[col + "age4"], "age45": inf[col + "age5"]},
        "race": {"black": inf[col + "b"], "hispanic": inf[col + "h"], "white": inf[col + "w"]},
        "hiv": {"pwh": inf[col + "pwh"], "rest": total - inf[col + "pwh"]},
        "peh": {"peh": inf[col + "peh"], "rest": total - inf[col + "peh"]},
    }
    rows, means = [], {}
    for factor, counts in groups.items():
        at_one = {g: n / rr.get(g, 1.0) for g, n in counts.items()}
        s = sum(at_one.values())
        weights = {g: v / s for g, v in at_one.items()}
        means[factor] = sum(w * rr.get(g, 1.0) for g, w in weights.items())
        for g, w in weights.items():
            if g != "rest":
                rows.append({"factor": factor, "group": g, "weight": round(w, 4)})
    norm = 1 / (means["age"] * means["race"] * means["hiv"] * means["peh"])
    print(f"{avg_file}: {total:,.0f} new early infections {first}-{last}")
    print(pd.DataFrame(rows).to_string(index=False))
    print("weighted means: " + ", ".join(f"{k} {v:.3f}" for k, v in means.items()) + f"; factor {norm:.4f}")

    if args.write:
        note = (f"Share of early syphilis infections at multiplier 1: {first}-{last} infections in {run_dir.name} "
                f"(sy_rr_weights.py, {date.today().isoformat()}) divided by the multiplier in use, renormalized; "
                "HIV = infections among men with diagnosed HIV")
        out = pd.DataFrame(rows)
        out["note"] = [note] + ["see the first row"] * (len(out) - 1)
        out.to_csv(WEIGHTS_FILE, index=False, float_format="%.4f")
        print(f"wrote {WEIGHTS_FILE}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
