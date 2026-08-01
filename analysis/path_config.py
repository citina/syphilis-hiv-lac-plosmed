"""Shared absolute paths for analysis scripts."""

from pathlib import Path
import os

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
INPUTS_DIR = DATA_DIR / "inputs"
MODEL_INPUTS_DIR = INPUTS_DIR / "model"
CALIBRATION_TARGETS_DIR = INPUTS_DIR / "calibration_targets"
CALIBRATION_INPUTS_DIR = CALIBRATION_TARGETS_DIR

RESULTS_ROOT = Path(
    os.environ.get("SYPHILIS_RESULTS_ROOT", PROJECT_ROOT / "results")
).expanduser().resolve()
RUNS_DIR = RESULTS_ROOT / "runs"
PROCESSED_RESULTS_DIR = RESULTS_ROOT / "processed"
ANALYSIS_RESULTS_DIR = PROCESSED_RESULTS_DIR
CALIBRATION_RESULTS_DIR = RESULTS_ROOT / "calibration"
CALIBRATION_PLOTS_DIR = CALIBRATION_RESULTS_DIR / "plots"
SCENARIO_REASONS_RESULTS_DIR = PROCESSED_RESULTS_DIR / "scenario_reasons"
SCENARIO_COMPARISON_RESULTS_DIR = PROCESSED_RESULTS_DIR / "scenario_comparisons"
# Young-adults DoxyPEP paper: keep its figures/CSVs out of the general
# scenario_comparisons/ folder so they are not mixed with the other paper's results.
YOUNG_DOXYPEP_RESULTS_DIR = PROCESSED_RESULTS_DIR / "young_doxypep"

# Compatibility alias for older plotting scripts.
FIGURES_DIR = SCENARIO_COMPARISON_RESULTS_DIR
