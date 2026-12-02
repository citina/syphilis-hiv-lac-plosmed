"""Shared absolute paths for analysis scripts."""

from pathlib import Path
import os

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "input_data"
INPUTS_DIR = DATA_DIR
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
# Young-adults DoxyPEP paper: everything paper-facing lives in paper_young/.
# The intervention_results/young_process_runs/ scripts write plot-ready CSVs to
# data/; figures go to figures/. Lives under PROJECT_ROOT, so it does not follow
# SYPHILIS_RESULTS_ROOT.
PAPER_YOUNG_DIR = PROJECT_ROOT / "paper_young"
YOUNG_DOXYPEP_RESULTS_DIR = PAPER_YOUNG_DIR / "data"
YOUNG_DOXYPEP_FIGURES_DIR = PAPER_YOUNG_DIR / "figures"
# Main (PLOS Medicine) paper: same layout as paper_young/. The analysis/main_paper/
# scripts write plot-ready CSVs to data/; manuscript_figures.ipynb, appendix_figures.ipynb and
# reviewers_response.ipynb draw the revision figures into figures_revision/{main,appendix,response_letter}/
# and, with MAIN_RUNSET=submitted, the submitted runs into figures_1st_submission/redrawn/.
PAPER_MAIN_DIR = PROJECT_ROOT / "paper_main"
MAIN_PAPER_DATA_DIR = PAPER_MAIN_DIR / "data"
MAIN_PAPER_SUBMISSION1_DIR = PAPER_MAIN_DIR / "figures_1st_submission"   # as_submitted/, redrawn/, checks/
MAIN_PAPER_AS_SUBMITTED_DIR = MAIN_PAPER_SUBMISSION1_DIR / "as_submitted"  # the images in the submitted Word files
MAIN_PAPER_FIGURES_DIR = MAIN_PAPER_SUBMISSION1_DIR / "redrawn"           # notebooks, submitted runs
MAIN_PAPER_CHECKS_DIR = MAIN_PAPER_SUBMISSION1_DIR / "checks"
MAIN_PAPER_REVISION_DIR = PAPER_MAIN_DIR / "figures_revision"             # main/, appendix/, response_letter/
MAIN_PAPER_NOTES_DIR = PAPER_MAIN_DIR / "revision_notes"

# Compatibility alias for older plotting scripts.
FIGURES_DIR = SCENARIO_COMPARISON_RESULTS_DIR
