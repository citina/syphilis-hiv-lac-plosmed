"""
Configuration file for plot_calibration_vs_simulation.py

Edit this file to change default settings without modifying the main script.

Paths come from analysis/path_config.py and are independent of the caller's cwd.
"""

import os as _os
from path_config import (
    CALIBRATION_INPUTS_DIR,
    CALIBRATION_PLOTS_DIR,
    RUNS_DIR,
    SCENARIO_COMPARISON_RESULTS_DIR,
)

# ==================== PATH ANCHORS ====================

_CONFIG_DIR = _os.path.dirname(_os.path.abspath(__file__))

# ==================== INPUT CONFIGURATION ====================

# Simulation scenario name (folder name inside results/runs/)
# Examples: 'Jun2026_S0_hi', 'Feb2026_S0', etc.
SIMULATION_VERSION = 'Jun2026_S0_hi'

# ==================== FILE PATHS ====================

# Yearly calibration data (totals, age, race, PWH, PEH breakdowns)
CALIBRATION_FILE_AWARE = _os.path.join(
    CALIBRATION_INPUTS_DIR, 'calibration_sy_aware.csv'
)

# Yearly empirical successfully-treated counts (multi-sheet xlsx, one file per stage).
# Sheets: ALL, PLWH, Race, Age, Homeless, MethUse.
TREATMENT_FILE_EARLY = _os.path.join(
    CALIBRATION_INPUTS_DIR, 'Early_Yearly_AdeTre.xlsx'
)
TREATMENT_FILE_LATE = _os.path.join(
    CALIBRATION_INPUTS_DIR, 'Late_Yearly_AdeTre.xlsx'
)

# Base directory containing simulation scenario subfolders
SIMULATION_BASE_DIR = str(RUNS_DIR)

# Output directories for saved plots.
CALIBRATION_OUTPUT_DIR = str(CALIBRATION_PLOTS_DIR)
SCENARIO_COMPARISON_OUTPUT_DIR = str(SCENARIO_COMPARISON_RESULTS_DIR)

# Legacy name used by calibration plotting scripts.
OUTPUT_DIR = CALIBRATION_OUTPUT_DIR

# ==================== YEAR RANGE ====================

YEAR_START = 2013
YEAR_END = 2023

# ==================== PLOT CUSTOMIZATION ====================

# Figure dimensions (inches)
FIGURE_WIDTH = 14
FIGURE_HEIGHT = 6

# Resolution (dots per inch)
DPI = 150

# Save format: 'png', 'pdf', or 'svg'
SAVE_FORMAT = 'png'

# ==================== COLOR SCHEME ====================

# Early syphilis colors
COLOR_EMPIRICAL_EARLY = '#C0392B'   # Dark red  (empirical/calibration)
COLOR_SIMULATED_EARLY = '#2980B9'   # Blue      (simulated)

# Late syphilis colors
COLOR_EMPIRICAL_LATE = '#7D3C98'    # Purple    (empirical/calibration)
COLOR_SIMULATED_LATE = '#D35400'    # Orange    (simulated)

# ==================== LINE STYLES ====================

LINE_WIDTH = 2
MARKER_SIZE = 6

# CI shading transparency
CI_ALPHA = 0.20

# ==================== FONT SIZES ====================

FONT_SIZE_TITLE = 14
FONT_SIZE_SUBTITLE = 12
FONT_SIZE_AXIS_LABEL = 10
FONT_SIZE_LEGEND = 8

# ==================== Y-AXIS LIMITS ====================

# Set to None for auto-scaling, or a (min, max) tuple to fix the range.
# Plot 1: total early + late on the same axes
YLIM_TOTAL = (0, 4000)

# Plot 2: age-group subplots (same limit applied to all panels)
YLIM_AGE   = (0, 1000)

# Plot 3: race/ethnicity subplots (same limit applied to all panels)
YLIM_RACE  = (0, 2000)

# Plot 4: PWH (people with HIV) subplot
YLIM_PWH   = (0, 1600)

# Plot 5: PEH (people experiencing homelessness) subplot
YLIM_PEH   = (0, 100)

# ---- Treatment (Successfully Treated) plots ----
# Set to None for auto-scaling, or a (min, max) tuple to fix the range.
# Tighten after a first run once empirical/sim ranges are known.
YLIM_TREAT_TOTAL = None
YLIM_TREAT_AGE   = None
YLIM_TREAT_RACE  = None
YLIM_TREAT_PWH   = None
YLIM_TREAT_PEH   = None
YLIM_TREAT_METH  = None
