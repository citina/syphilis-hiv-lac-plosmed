#!/usr/bin/env python3
"""
Visualization script: simulated (95% CI) vs empirical successfully-treated
syphilis counts, 2013-2023.

Empirical data: Early_Yearly_AdeTre.xlsx and Late_Yearly_AdeTre.xlsx
(multi-sheet xlsx, one file per stage).  Sheets:
  ALL       -> column 'Total'
  PLWH      -> column 'HIVCoin'         (people with HIV)
  Race      -> columns 'Black', 'Hispanic', 'White'
  Age       -> columns '15-24', '25-29', '30-34', '35-44', '45+'  (age sim
              columns are not tallied yet — plot enabled as a placeholder)
  Homeless  -> column 'Homeless'        (sim suffix: peh)
  MethUse   -> column 'meth'            (sim suffix: meth)

Simulation CI CSVs: new_com_trt_<stage>_<stratum>_<scenario>_yr.csv with
columns Year, Mean, LowerBound, UpperBound (produced by compute_ci.py).

Five plots are produced per scenario:
  1. Total early + late
  2. By race/ethnicity (Black, Hispanic, White)
  3. PWH (people with HIV)
  4. PEH (people experiencing homelessness)
  5. MethUse (meth users)

A sixth (age) plot is included as a commented placeholder.  Uncomment the
function and the call in main() once new_com_trt_*_age1..age5 are tallied
and bootstrapped.
"""

import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
from datetime import datetime

_ANALYSIS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _ANALYSIS_DIR not in sys.path:
    sys.path.insert(0, _ANALYSIS_DIR)

from path_config import CALIBRATION_INPUTS_DIR, CALIBRATION_PLOTS_DIR, PROJECT_ROOT, RUNS_DIR

# Reuse drawing helpers and the simulation CI loader from the diagnoses script.
from plot_calibration_vs_simulation import (
    _draw_sim_ci,
    _draw_empirical,
    _style_ax,
    _filter_years,
    load_sim_ci,
)

# ==================== CONFIGURATION ====================

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

try:
    import plot_config as pc
    CONFIG = {
        'simulation_version':    pc.SIMULATION_VERSION,
        'simulation_base_dir':   pc.SIMULATION_BASE_DIR,
        'treatment_file_early':  pc.TREATMENT_FILE_EARLY,
        'treatment_file_late':   pc.TREATMENT_FILE_LATE,
        'output_dir':            pc.OUTPUT_DIR,
        'figure_width':          pc.FIGURE_WIDTH,
        'figure_height':         pc.FIGURE_HEIGHT,
        'dpi':                   pc.DPI,
        'save_format':           pc.SAVE_FORMAT,
        'color_empirical_early': pc.COLOR_EMPIRICAL_EARLY,
        'color_simulated_early': pc.COLOR_SIMULATED_EARLY,
        'color_empirical_late':  pc.COLOR_EMPIRICAL_LATE,
        'color_simulated_late':  pc.COLOR_SIMULATED_LATE,
        'line_width':            pc.LINE_WIDTH,
        'marker_size':           pc.MARKER_SIZE,
        'ci_alpha':              pc.CI_ALPHA,
        'year_start':            pc.YEAR_START,
        'year_end':              pc.YEAR_END,
        'ylim_total':            pc.YLIM_TREAT_TOTAL,
        'ylim_age':              pc.YLIM_TREAT_AGE,
        'ylim_race':             pc.YLIM_TREAT_RACE,
        'ylim_pwh':              pc.YLIM_TREAT_PWH,
        'ylim_peh':              pc.YLIM_TREAT_PEH,
        'ylim_meth':             pc.YLIM_TREAT_METH,
    }
    print("Loaded configuration from plot_config.py")
except ImportError:
    CONFIG = {
        'simulation_version':    'Jun2026_S0_hi',
        'simulation_base_dir':   str(RUNS_DIR),
        'treatment_file_early':  str(CALIBRATION_INPUTS_DIR / 'Early_Yearly_AdeTre.xlsx'),
        'treatment_file_late':   str(CALIBRATION_INPUTS_DIR / 'Late_Yearly_AdeTre.xlsx'),
        'output_dir':            str(CALIBRATION_PLOTS_DIR),
        'figure_width':          14,
        'figure_height':         6,
        'dpi':                   150,
        'save_format':           'png',
        'color_empirical_early': '#C0392B',
        'color_simulated_early': '#2980B9',
        'color_empirical_late':  '#7D3C98',
        'color_simulated_late':  '#D35400',
        'line_width':            2,
        'marker_size':           6,
        'ci_alpha':              0.20,
        'year_start':            2013,
        'year_end':              2023,
        'ylim_total':            None,
        'ylim_age':              None,
        'ylim_race':             None,
        'ylim_pwh':              None,
        'ylim_peh':              None,
        'ylim_meth':             None,
    }
    print("Using default configuration (plot_config.py not found)")

# If any path slipped through as relative, anchor it to the project root.
for _k in ('simulation_base_dir', 'treatment_file_early', 'treatment_file_late', 'output_dir'):
    if not os.path.isabs(CONFIG[_k]):
        CONFIG[_k] = os.path.join(PROJECT_ROOT, CONFIG[_k])


# ==================== DATA LOADING ====================

def load_treatment_xlsx(filepath):
    """
    Load a multi-sheet treatment xlsx.  Returns {sheet_name: DataFrame} with
    stripped column names, or None if the file is missing.
    """
    if not os.path.exists(filepath):
        print(f"  Warning: treatment file not found – {filepath}")
        return None
    sheets = pd.read_excel(filepath, sheet_name=None)
    for name, df in sheets.items():
        df.columns = df.columns.str.strip()
    print(f"  Loaded {filepath}  sheets={list(sheets.keys())}")
    return sheets


# ==================== PLOT 1: TOTAL EARLY + LATE ====================

def plot_total(emp_early, emp_late, sim_early_total, sim_late_total,
               config, output_dir, timestamp):
    years  = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms = config['line_width'], config['marker_size']
    alpha  = config['ci_alpha']

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle("Successfully Treated Syphilis Cases: Simulated vs Empirical",
                 fontsize=14, fontweight='bold')

    _draw_sim_ci(ax, years, sim_early_total,
                 config['color_simulated_early'], 'Simulated Early (95% UI)', lw, ms, alpha)
    if emp_early is not None:
        _draw_empirical(ax, years, emp_early.get('ALL'), 'year', 'Total',
                        config['color_empirical_early'], 'Empirical Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late_total,
                 config['color_simulated_late'], 'Simulated Late (95% UI)', lw, ms, alpha)
    if emp_late is not None:
        _draw_empirical(ax, years, emp_late.get('ALL'), 'year', 'Total',
                        config['color_empirical_late'], 'Empirical Late', lw, ms)

    _style_ax(ax, '', years, ylim=config.get('ylim_total'),
              fs_title=12, fs_label=12, fs_legend=10)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"treatment_total_{config['simulation_version']}_{timestamp}"
                        f".{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 2: BY RACE/ETHNICITY ====================

def plot_race(emp_early, emp_late, config, output_dir, timestamp):
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'] - 0.5, config['marker_size'] - 1
    alpha    = config['ci_alpha']

    # (sim_suffix, display_label, column name on the 'Race' sheet)
    race_groups = [
        ('b', 'Black',    'Black'),
        ('h', 'Hispanic', 'Hispanic'),
        ('w', 'White',    'White'),
    ]

    fig, axes = plt.subplots(1, len(race_groups),
                             figsize=(config['figure_width'], config['figure_height']),
                             sharey=False)
    fig.suptitle("Successfully Treated Syphilis Cases by Race/Ethnicity: Simulated vs Empirical",
                 fontsize=14, fontweight='bold')

    for ax, (code, label, col) in zip(axes, race_groups):
        sim_early = load_sim_ci(scenario, f'new_com_trt_early_{code}', sim_base)
        sim_late  = load_sim_ci(scenario, f'new_com_trt_late_{code}',  sim_base)

        _draw_sim_ci(ax, years, sim_early,
                     config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
        if emp_early is not None:
            _draw_empirical(ax, years, emp_early.get('Race'), 'year', col,
                            config['color_empirical_early'], 'Emp Early', lw, ms)

        _draw_sim_ci(ax, years, sim_late,
                     config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
        if emp_late is not None:
            _draw_empirical(ax, years, emp_late.get('Race'), 'year', col,
                            config['color_empirical_late'], 'Emp Late', lw, ms)

        _style_ax(ax, label, years, ylim=config.get('ylim_race'),
                  fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"treatment_race_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 3: PWH ====================

def plot_pwh(emp_early, emp_late, config, output_dir, timestamp):
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'], config['marker_size']
    alpha    = config['ci_alpha']

    sim_early = load_sim_ci(scenario, 'new_com_trt_early_pwh', sim_base)
    sim_late  = load_sim_ci(scenario, 'new_com_trt_late_pwh',  sim_base)

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle("Successfully Treated Syphilis Cases Among PWH: Simulated vs Empirical",
                 fontsize=14, fontweight='bold')

    _draw_sim_ci(ax, years, sim_early,
                 config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
    if emp_early is not None:
        _draw_empirical(ax, years, emp_early.get('PLWH'), 'year', 'HIVCoin',
                        config['color_empirical_early'], 'Emp Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late,
                 config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
    if emp_late is not None:
        _draw_empirical(ax, years, emp_late.get('PLWH'), 'year', 'HIVCoin',
                        config['color_empirical_late'], 'Emp Late', lw, ms)

    _style_ax(ax, 'People with HIV (PWH)', years, ylim=config.get('ylim_pwh'),
              fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"treatment_pwh_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 4: PEH ====================

def plot_peh(emp_early, emp_late, config, output_dir, timestamp):
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'], config['marker_size']
    alpha    = config['ci_alpha']

    sim_early = load_sim_ci(scenario, 'new_com_trt_early_peh', sim_base)
    sim_late  = load_sim_ci(scenario, 'new_com_trt_late_peh',  sim_base)

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle("Successfully Treated Syphilis Cases Among PEH: Simulated vs Empirical",
                 fontsize=14, fontweight='bold')

    _draw_sim_ci(ax, years, sim_early,
                 config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
    if emp_early is not None:
        _draw_empirical(ax, years, emp_early.get('Homeless'), 'year', 'Homeless',
                        config['color_empirical_early'], 'Emp Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late,
                 config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
    if emp_late is not None:
        _draw_empirical(ax, years, emp_late.get('Homeless'), 'year', 'Homeless',
                        config['color_empirical_late'], 'Emp Late', lw, ms)

    _style_ax(ax, 'People Experiencing Homelessness (PEH)', years,
              ylim=config.get('ylim_peh'), fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"treatment_peh_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 5: METH USE ====================

def plot_meth(emp_early, emp_late, config, output_dir, timestamp):
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'], config['marker_size']
    alpha    = config['ci_alpha']

    sim_early = load_sim_ci(scenario, 'new_com_trt_early_meth', sim_base)
    sim_late  = load_sim_ci(scenario, 'new_com_trt_late_meth',  sim_base)

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle("Successfully Treated Syphilis Cases Among Meth Users: Simulated vs Empirical",
                 fontsize=14, fontweight='bold')

    _draw_sim_ci(ax, years, sim_early,
                 config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
    if emp_early is not None:
        _draw_empirical(ax, years, emp_early.get('MethUse'), 'year', 'meth',
                        config['color_empirical_early'], 'Emp Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late,
                 config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
    if emp_late is not None:
        _draw_empirical(ax, years, emp_late.get('MethUse'), 'year', 'meth',
                        config['color_empirical_late'], 'Emp Late', lw, ms)

    _style_ax(ax, 'Meth Users', years, ylim=config.get('ylim_meth'),
              fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"treatment_meth_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 6 (PLACEHOLDER): BY AGE GROUP ====================
# Empirical data already exists on the 'Age' sheet of both xlsx files.
# Enable this plot once new_com_trt_*_age1..age5 are added to the simulation
# tally and bootstrapped (compute_ci.py -> metrics).
#
# def plot_age(emp_early, emp_late, config, output_dir, timestamp):
#     scenario = config['simulation_version']
#     sim_base = config['simulation_base_dir']
#     years    = list(range(config['year_start'], config['year_end'] + 1))
#     lw, ms   = config['line_width'] - 0.5, config['marker_size'] - 1
#     alpha    = config['ci_alpha']
#
#     # (sim_suffix, display_label, column name on the 'Age' sheet)
#     age_groups = [
#         ('age1', '15–24', '15-24'),
#         ('age2', '25–29', '25-29'),
#         ('age3', '30–34', '30-34'),
#         ('age4', '35–44', '35-44'),
#         ('age5', '45+',   '45+'),
#     ]
#
#     fig, axes = plt.subplots(1, len(age_groups),
#                              figsize=(config['figure_width'] * len(age_groups) / 3,
#                                       config['figure_height']),
#                              sharey=False)
#     fig.suptitle("Successfully Treated Syphilis Cases by Age Group: Simulated vs Empirical",
#                  fontsize=14, fontweight='bold')
#
#     for ax, (code, label, col) in zip(axes, age_groups):
#         sim_early = load_sim_ci(scenario, f'new_com_trt_early_{code}', sim_base)
#         sim_late  = load_sim_ci(scenario, f'new_com_trt_late_{code}',  sim_base)
#
#         _draw_sim_ci(ax, years, sim_early,
#                      config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
#         if emp_early is not None:
#             _draw_empirical(ax, years, emp_early.get('Age'), 'year', col,
#                             config['color_empirical_early'], 'Emp Early', lw, ms)
#
#         _draw_sim_ci(ax, years, sim_late,
#                      config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
#         if emp_late is not None:
#             _draw_empirical(ax, years, emp_late.get('Age'), 'year', col,
#                             config['color_empirical_late'], 'Emp Late', lw, ms)
#
#         _style_ax(ax, f'Age {label}', years, ylim=config.get('ylim_age'),
#                   fs_title=11, fs_label=9, fs_legend=7)
#
#     plt.tight_layout()
#     outf = os.path.join(output_dir,
#                         f"treatment_age_{scenario}_{timestamp}.{config['save_format']}")
#     plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
#     print(f"  Saved: {outf}")
#     plt.close()


# ==================== MAIN ====================

def main():
    print("=" * 70)
    print("TREATMENT vs SIMULATION VISUALIZATION")
    print("=" * 70)

    scenario   = CONFIG['simulation_version']
    sim_base   = CONFIG['simulation_base_dir']
    year_start = CONFIG['year_start']
    year_end   = CONFIG['year_end']

    output_dir = os.path.join(CONFIG['output_dir'], scenario)
    os.makedirs(output_dir, exist_ok=True)
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')

    print(f"  Scenario : {scenario}")
    print(f"  Years    : {year_start}–{year_end}")
    print(f"  Output   : {output_dir}")
    print("=" * 70)

    # ── Load empirical treatment data (multi-sheet xlsx) ──────────────────
    print("\nLoading empirical treatment data...")
    emp_early = load_treatment_xlsx(CONFIG['treatment_file_early'])
    emp_late  = load_treatment_xlsx(CONFIG['treatment_file_late'])
    if emp_early is not None:
        for sh in emp_early:
            emp_early[sh] = _filter_years(emp_early[sh], 'year', year_start, year_end)
    if emp_late is not None:
        for sh in emp_late:
            emp_late[sh] = _filter_years(emp_late[sh], 'year', year_start, year_end)

    # ── Load simulation CI data (totals) ──────────────────────────────────
    print("\nLoading simulation CI data (totals)...")
    sim_early_total = load_sim_ci(scenario, 'new_com_trt_early_total', sim_base)
    sim_late_total  = load_sim_ci(scenario, 'new_com_trt_late_total',  sim_base)
    if sim_early_total is not None:
        sim_early_total = _filter_years(sim_early_total, 'Year', year_start, year_end)
    if sim_late_total is not None:
        sim_late_total  = _filter_years(sim_late_total,  'Year', year_start, year_end)

    print("\nPlot 1: total early and late...")
    plot_total(emp_early, emp_late, sim_early_total, sim_late_total,
               CONFIG, output_dir, timestamp)

    print("\nPlot 2: by race/ethnicity...")
    plot_race(emp_early, emp_late, CONFIG, output_dir, timestamp)

    print("\nPlot 3: PWH (people with HIV)...")
    plot_pwh(emp_early, emp_late, CONFIG, output_dir, timestamp)

    print("\nPlot 4: PEH (people experiencing homelessness)...")
    plot_peh(emp_early, emp_late, CONFIG, output_dir, timestamp)

    print("\nPlot 5: meth users...")
    plot_meth(emp_early, emp_late, CONFIG, output_dir, timestamp)

    # plot_age(emp_early, emp_late, CONFIG, output_dir, timestamp)  # see placeholder above

    print(f"\n{'=' * 70}")
    print(f"All plots saved to: {output_dir}")
    print("=" * 70)


if __name__ == "__main__":
    # Optional: pass scenario name as first CLI argument
    #   python plot_treatment_vs_simulation.py Jun2026_S0_hi
    if len(sys.argv) > 1:
        CONFIG['simulation_version'] = sys.argv[1]
    main()
