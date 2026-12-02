"""
Shared settings for the main (PLOS Medicine) paper compute scripts.

Every script in analysis/main_paper/ imports this module for the scenario table,
the iteration set, the analysis window, the output folder, and the tally reader,
so all CSVs in paper_main/data/ describe the same scenarios on the same iterations.

Scenarios are the 28 previous-paper interventions plus the status quo, run at two
projection-period transmission intensities: the base case 0.086 (run suffix _hi)
and the higher-intensity sensitivity analysis 0.088 (_extrahi). The status quo
also has 0.081 (_low) and 0.090 (_extrahi2) runs, used only by the timeline (Fig S1).

Iterations: 1-300. S0/S2/S6/S14 at _hi carry 600 iterations (shared with the
young-adults paper); every script uses only the first 300, like every other scenario.
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np
import pandas as pd

_ANALYSIS_DIR = Path(__file__).resolve().parents[1]
if str(_ANALYSIS_DIR) not in sys.path:
    sys.path.insert(0, str(_ANALYSIS_DIR))

from path_config import MAIN_PAPER_DATA_DIR, RUNS_DIR  # noqa: E402

DATA_DIR = MAIN_PAPER_DATA_DIR
# Run set: "submitted" (the Jun2026 runs behind the submitted paper; the default) or "rev2026" (the revision runs,
# paper_main/revision_notes/rev2026_plan.md Sections 4-6). Chosen with the environment variable MAIN_RUNSET. The revision
# CSVs carry the suffix _rev2026 (CSV_SUFFIX), so the submitted CSVs are never overwritten. The rev2026 settings
# replace the submitted ones at the end of the scenario table below.
RUNSET = os.environ.get("MAIN_RUNSET", "submitted")
if RUNSET not in ("submitted", "rev2026"):
    raise ValueError(f"MAIN_RUNSET must be 'submitted' or 'rev2026', not {RUNSET!r}")
CSV_SUFFIX = "" if RUNSET == "submitted" else "_rev2026"
RUN_PREFIX = "Jun2026_"

# Projection-period transmission intensity -> run-folder suffix.
INTENSITIES: Dict[float, str] = {0.086: "hi", 0.088: "extrahi"}
BASE_INTENSITY = 0.086
# Status quo only (timeline, Fig S1).
TIMELINE_INTENSITIES: Dict[float, str] = {0.086: "hi", 0.081: "low", 0.088: "extrahi", 0.090: "extrahi2"}

ITERATIONS: List[int] = list(range(1, 301))
START_YEAR, END_YEAR = 2027, 2035
YEARS: List[int] = list(range(START_YEAR, END_YEAR + 1))

# Cost perspective. CSVs store full (100%) costs; figures and tables multiply by COST_SHARE.
# Submitted paper: the public-health department's share, 10% of all costs (uncompensated-care share).
# Revision (Citina 2026-11-10): all medical costs, the health care sector perspective.
COST_SHARE = 1.0 if RUNSET == "rev2026" else 0.10

STATUS_QUO = "Status quo"
DX, DP, COMBINED, TARGETED = ("Diagnosis expansion", "DoxyPEP expansion",
                              "Combined strategies", "Targeted strategies")


@dataclass(frozen=True)
class Scenario:
    num: int
    name: str        # unique key used in every CSV (the R script's scenario name)
    label: str       # manuscript label
    category: str
    main: bool       # one of the 19 main-text interventions (or the status quo)


# Order = manuscript order (status quo, Dx, DP, combined, targeted), then appendix-only.
SCENARIOS: List[Scenario] = [
    Scenario(0, "Status Quo", "Status quo", STATUS_QUO, True),
    Scenario(4, "1.1x Dx", "1.1x Dx", DX, True),
    Scenario(29, "1.2x Dx", "1.2x Dx", DX, True),
    Scenario(5, "1.3x Dx", "1.3x Dx", DX, True),
    Scenario(14, "6x DP", "6x DP", DP, True),
    Scenario(32, "12x DP", "12x DP", DP, True),
    Scenario(35, "18x DP", "18x DP", DP, True),
    Scenario(36, "1.1x Dx + 6x DP", "1.1x Dx + 6x DP", COMBINED, True),
    Scenario(37, "1.1x Dx + 12x DP", "1.1x Dx + 12x DP", COMBINED, True),
    Scenario(38, "1.1x Dx + 18x DP", "1.1x Dx + 18x DP", COMBINED, True),
    Scenario(39, "1.2x Dx + 6x DP", "1.2x Dx + 6x DP", COMBINED, True),
    Scenario(40, "1.2x Dx + 12x DP", "1.2x Dx + 12x DP", COMBINED, True),
    Scenario(41, "1.2x Dx + 18x DP", "1.2x Dx + 18x DP", COMBINED, True),
    Scenario(42, "1.3x Dx + 6x DP", "1.3x Dx + 6x DP", COMBINED, True),
    Scenario(43, "1.3x Dx + 12x DP", "1.3x Dx + 12x DP", COMBINED, True),
    Scenario(44, "1.3x Dx + 18x DP", "1.3x Dx + 18x DP", COMBINED, True),
    Scenario(7, "1.3x Dx, engaged in care", "1.3x Dx, EIC", TARGETED, True),
    Scenario(27, "1.3x Dx, not engaged in care", "1.3x Dx, not-EIC", TARGETED, True),
    Scenario(20, "18x DP, engaged in care", "18x DP, EIC", TARGETED, True),
    Scenario(28, "18x DP, not engaged in care", "18x DP, not-EIC", TARGETED, True),
    # Appendix only: wider diagnosis and DoxyPEP sweeps.
    Scenario(30, "1.4x Dx", "1.4x Dx", DX, False),
    Scenario(31, "1.5x Dx", "1.5x Dx", DX, False),
    Scenario(2, "2x DP", "2x DP", DP, False),
    Scenario(6, "4x DP", "4x DP", DP, False),
    Scenario(15, "8x DP", "8x DP", DP, False),
    Scenario(3, "10x DP", "10x DP", DP, False),
    Scenario(33, "14x DP", "14x DP", DP, False),
    Scenario(34, "16x DP", "16x DP", DP, False),
    Scenario(16, "20x DP", "20x DP", DP, False),
]
# Scenarios whose DoxyPEP outreach (above the status quo) is charged. Submitted rule: every scenario (None).
DP_EXPANSION = None
# Group the outreach screening program draws from, where it is not all MSM (revision runs only).
PROGRAM_TARGET: Dict[int, str] = {}

if RUNSET == "rev2026":
    # Revision runs: rev2026c calibration; intensity from 2027 base 0.097 (_hi), sensitivity 0.088 (_low),
    # 0.095 (_mid), 0.100 (_extrahi) (labels; raw 0.0967 / 0.0877 / 0.0949 / 0.1004). Diagnosis expansion is an
    # outreach screening program of a fixed size. Labels as in the revised Table 3. Scripts use the runs that
    # exist (run_complete), so scenarios of later batches join when their runs are in.
    RUN_PREFIX = "Rev2026_"
    INTENSITIES = {0.097: "hi", 0.088: "low", 0.095: "mid", 0.100: "extrahi"}
    BASE_INTENSITY = 0.097
    TIMELINE_INTENSITIES = dict(INTENSITIES)
    # Labels as in Table 3 of the manuscript as Citina renamed it on 2026-11-15 ("4k Screening", "12x DoxyPEP,
    # EIC", category "Screening expansion"); the name column keeps the earlier keys.
    DX = "Screening expansion"
    _dp = {6: 14, 12: 32, 18: 35}
    SCENARIOS = (
        [Scenario(0, "Status Quo", "Status quo", STATUS_QUO, True)]
        + [Scenario(n, f"Screening {k:,}/month", f"{k // 1000}k Screening", DX, True)
           for n, k in ((50, 4000), (51, 8000), (52, 12000))]
        + [Scenario(n, f"{m}x DP", f"{m}x DP", DP, True) for m, n in _dp.items()]
        + [Scenario(55 + 3 * i + j, f"Screening {k:,}/month + {m}x DP", f"{k // 1000}k Screening + {m}x DP",
                    COMBINED, True) for i, k in enumerate((4000, 8000, 12000)) for j, m in enumerate(_dp)]
        # Targeted program, the 4,000 program's number of people (Citina 2026-11-10: main text)
        + [Scenario(66, "Screening 4,000/month, engaged in care", "4k Screening, EIC", TARGETED, True),
           Scenario(67, "Screening 4,000/month, not engaged in care", "4k Screening, not-EIC", TARGETED, True),
           Scenario(48, "DoxyPEP, engaged in care (12x DP budget)", "12x DoxyPEP, EIC", TARGETED, True),
           Scenario(49, "DoxyPEP, not engaged in care (12x DP budget)", "12x DoxyPEP, not-EIC", TARGETED, True)]
        # Appendix only: targeted program with the 4,000 program's program spending (6,374 EIC / 3,646 not-EIC a
        # month; same money, not the same screens or total cost), DoxyPEP sweep and larger programs. Named
        # "4k-budget Screening, EIC / not-EIC" since 2026-11-22 (Citina; earlier that day "6.4k Screening, EIC (same
        # spending as 4k Screening)" / "3.6k Screening, not-EIC (...)", before that "Screening, EIC (4k Screening budget)").
        + [Scenario(64, "Screening 6,374/month, engaged in care (4,000/month program spending)",
                    "4k-budget Screening, EIC", TARGETED, False),
           Scenario(65, "Screening 3,646/month, not engaged in care (4,000/month program spending)",
                    "4k-budget Screening, not-EIC", TARGETED, False)]
        # (Citina 2026-11-17: DoxyPEP 2x / 4x / 8x / 20x and 1k / 2k / 16k Screening, 20k Screening dropped;
        # 2026-11-19: 10x / 14x / 16x DP added back, batch 8)
        + [Scenario(n, f"{m}x DP", f"{m}x DP", DP, False)
           for m, n in ((2, 2), (4, 6), (8, 15), (10, 3), (14, 33), (16, 34), (20, 16))]
        + [Scenario(n, f"Screening {k:,}/month", f"{k // 1000}k Screening", DX, False)
           for n, k in ((68, 1000), (69, 2000), (53, 16000))]
        # Reviewer 2 targeted grid (Citina 2026-11-17; appendix only, decided 2026-11-19): 8k / 12k Screening from one
        # group (same number of people), 6x / 18x DoxyPEP extra start visits to one group, and every combination of
        # 4k / 8k / 12k Screening with 6x / 18x DP, both parts in the same group; the combinations with 12x DP
        # (S90-S95) added on 2026-11-23 (Citina: "run the rest three"), so all 15 main strategies have both versions.
        + [Scenario(n, f"Screening {k:,}/month, {g}", f"{k // 1000}k Screening, {lab}", TARGETED, False)
           for k, pair in ((8000, (70, 71)), (12000, (72, 73)))
           for n, (g, lab) in zip(pair, (("engaged in care", "EIC"), ("not engaged in care", "not-EIC")))]
        + [Scenario(n, f"DoxyPEP, {g} ({m}x DP budget)", f"{m}x DoxyPEP, {lab}", TARGETED, False)
           for m, pair in ((6, (74, 75)), (18, (76, 77)))
           for n, (g, lab) in zip(pair, (("engaged in care", "EIC"), ("not engaged in care", "not-EIC")))]
        + [Scenario(n, f"Screening {k:,}/month + {m}x DP, {g}", f"{k // 1000}k Screening + {m}x DP, {lab}",
                    TARGETED, False)
           for k, m, pair in ((4000, 6, (78, 79)), (4000, 18, (82, 83)), (8000, 6, (84, 85)), (8000, 18, (86, 87)),
                              (12000, 6, (88, 89)), (12000, 18, (80, 81)),
                              (4000, 12, (90, 91)), (8000, 12, (92, 93)), (12000, 12, (94, 95)))
           for n, (g, lab) in zip(pair, (("engaged in care", "EIC"), ("not engaged in care", "not-EIC")))]
    )
    DP_EXPANSION = {14, 32, 35, *range(55, 64), 48, 49, 2, 6, 15, 3, 33, 34, 16, *range(74, 96)}
    # Group the outreach screening program draws from, where it is not all MSM ("est" = EIC, "new" = not-EIC);
    # used by the cost rule to estimate the program screens of PrEP users (py_cost._prep_share).
    PROGRAM_TARGET = {64: "est", 65: "new", 66: "est", 67: "new", 70: "est", 71: "new", 72: "est", 73: "new",
                      **{n: ("est" if n % 2 == 0 else "new") for n in range(78, 96)}}

BY_NUM: Dict[int, Scenario] = {s.num: s for s in SCENARIOS}
STATUS_QUO_SCENARIO = BY_NUM[0]
INTERVENTIONS: List[Scenario] = [s for s in SCENARIOS if s.num != 0]

# Scenario sets used by the appendix mechanism figures (S3-S5, Tables S2-S3).
DX_SWEEP = [0, 4, 29, 5, 30, 31]                          # status quo + 1.1x..1.5x Dx
DX_MAIN = [0, 4, 29, 5]                                   # Fig S3 / Table S2
DP_SWEEP = [0, 2, 6, 14, 15, 3, 32, 33, 34, 35, 16]       # status quo + 2x..20x DP
if RUNSET == "rev2026":       # the outreach screening programs replace the diagnosis multipliers
    DX_SWEEP = [0, 68, 69, 50, 51, 52, 53]                # status quo + 1,000 ... 16,000 a month
    DX_MAIN = [0, 50, 51, 52]
    DP_SWEEP = [0, 2, 6, 14, 15, 3, 32, 33, 34, 35, 16]   # status quo + 2x ... 20x DP (10x / 14x / 16x: batch 8)


def run_name(num: int, suffix: str) -> str:
    return f"{RUN_PREFIX}S{num}_{suffix}"


def tally_path(run: str, iteration: int) -> Path:
    return RUNS_DIR / run / f"iter{iteration}" / "state_matrices" / f"Tally_{run}.csv"


def run_complete(run: str) -> bool:
    """True when the run has a tally for every iteration of ITERATIONS."""
    return all(tally_path(run, it).is_file() for it in ITERATIONS)


def available(nums: Sequence[int], suffix: str) -> List[int]:
    """The scenarios of ``nums`` whose run at this intensity is complete (all of them for the submitted runs)."""
    have = [n for n in nums if run_complete(run_name(n, suffix))]
    missing = [n for n in nums if n not in have]
    if missing:
        print(f"  _{suffix}: no complete run yet for S" + ", S".join(str(n) for n in missing))
    return have


def read_tallies(run: str, columns: Sequence[str], iterations: Sequence[int] = ITERATIONS,
                 optional: Sequence[str] = ()) -> Dict[str, np.ndarray]:
    """{column: (n_iterations, 277) float array} from each iteration's Tally (row 0 = initial state, 2012).

    The 'year' column is returned as a 1-D array (identical in every iteration). ``optional`` columns
    are read only if the run's first tally has them (older runs lack the newer tallies)."""
    cols = list(dict.fromkeys(["year", *columns]))
    if optional:
        header = pd.read_csv(tally_path(run, iterations[0]), nrows=0).columns
        cols += [c for c in optional if c in header and c not in cols]
    stacks: Dict[str, List[np.ndarray]] = {c: [] for c in cols if c != "year"}
    year = None
    for it in iterations:
        path = tally_path(run, it)
        if not path.is_file():
            raise FileNotFoundError(f"Tally file not found: {path}")
        df = pd.read_csv(path, usecols=cols)
        if year is None:
            year = df["year"].to_numpy()
        for c in stacks:
            stacks[c].append(df[c].to_numpy(dtype=float))
    out = {c: np.vstack(v) for c, v in stacks.items()}
    out["year"] = year
    return out


def yearly(matrix: np.ndarray, year: np.ndarray, years: Sequence[int], stock: bool = False) -> np.ndarray:
    """(n, 277) monthly -> (n, len(years)): sum of each year's 12 months (flows) or their mean (stocks)."""
    out = np.empty((matrix.shape[0], len(years)))
    for j, y in enumerate(years):
        cols = matrix[:, year == y]
        out[:, j] = cols.mean(axis=1) if stock else cols.sum(axis=1)
    return out


def write_csv(df: pd.DataFrame, name: str) -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    path = DATA_DIR / f"{name}{CSV_SUFFIX}.csv"
    df.to_csv(path, index=False)
    print(f"  wrote {path.relative_to(DATA_DIR.parent.parent)} ({len(df)} rows)")
    return path
