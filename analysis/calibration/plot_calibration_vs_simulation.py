#!/usr/bin/env python3
"""
Visualization script: simulated (95% CI) vs empirical syphilis counts, 2013-2023.

All empirical data comes from calibration_sy_aware.csv, which has yearly columns:
  year
  new_aware_early_total,  new_aware_late_total
  new_aware_early_pwh,    new_aware_late_pwh
  new_aware_early_b,      new_aware_late_b
  new_aware_early_h,      new_aware_late_h
  new_aware_early_w,      new_aware_late_w
  new_aware_early_peh,    new_aware_late_peh
  new_aware_early_15_24,  new_aware_late_15_24
  new_aware_early_25_29,  new_aware_late_25_29
  new_aware_early_30_34,  new_aware_late_30_34
  new_aware_early_35_44,  new_aware_late_35_44
  new_aware_early_45_plus, new_aware_late_45_plus

Five plots are produced per scenario:
  1. Total early + late
  2. By age group  (15-24, 25-29, 30-34, 35-44, 45+)
  3. By race/ethnicity  (Black, Hispanic, White)
  4. By PWH  (people with HIV)
  5. By PEH  (people experiencing homelessness)

Each simulation CI CSV must have columns: Year, Mean, LowerBound, UpperBound.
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

# ==================== CONFIGURATION ====================

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

try:
    import plot_config as pc
    CONFIG = {
        'simulation_version':    pc.SIMULATION_VERSION,
        'simulation_base_dir':   pc.SIMULATION_BASE_DIR,
        'calibration_file_aware': pc.CALIBRATION_FILE_AWARE,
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
        'ylim_total':            pc.YLIM_TOTAL,
        'ylim_age':              pc.YLIM_AGE,
        'ylim_race':             pc.YLIM_RACE,
        'ylim_pwh':              pc.YLIM_PWH,
        'ylim_peh':              pc.YLIM_PEH,
    }
    print("Loaded configuration from plot_config.py")
except ImportError:
    CONFIG = {
        'simulation_version':    'Jun2026_S0_hi',
        'simulation_base_dir':   str(RUNS_DIR),
        'calibration_file_aware': str(CALIBRATION_INPUTS_DIR / 'calibration_sy_aware.csv'),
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
    }
    print("Using default configuration (plot_config.py not found)")

# If any path slipped through as relative, anchor it to the project root.
for _k in ('simulation_base_dir', 'calibration_file_aware', 'output_dir'):
    if not os.path.isabs(CONFIG[_k]):
        CONFIG[_k] = os.path.join(PROJECT_ROOT, CONFIG[_k])


# ==================== DATA LOADING ====================

def load_sim_ci(scenario, metric_prefix, sim_base_dir):
    """
    Load one simulation CI CSV.
    File: <sim_base_dir>/<scenario>/<metric_prefix>_<scenario>_yr.csv
    Required columns: Year, Mean, LowerBound, UpperBound
    Returns a filtered DataFrame or None if the file is missing.
    """
    fname = f"{metric_prefix}_{scenario}_yr.csv"
    fpath = os.path.join(sim_base_dir, scenario, fname)
    if not os.path.exists(fpath):
        print(f"  Warning: not found – {fpath}")
        return None
    df = pd.read_csv(fpath)
    df.columns = df.columns.str.strip()
    return df


def load_calibration_aware(filepath):
    """
    Load yearly empirical calibration data from calibration_sy_aware.csv.
    """
    if not os.path.exists(filepath):
        print(f"  Warning: calibration file not found – {filepath}")
        return None
    df = pd.read_csv(filepath)
    df.columns = df.columns.str.strip()
    print(f"  Loaded calibration: {filepath}  shape={df.shape}")
    print(f"  Columns: {list(df.columns)}")
    return df


def _filter_years(df, year_col, y0, y1):
    return df[(df[year_col] >= y0) & (df[year_col] <= y1)].copy()


# ==================== PLOTTING HELPERS ====================

def _draw_sim_ci(ax, years, sim_df, color, label, lw, ms, alpha):
    """Solid mean line + shaded 95% CI band for simulated data."""
    if sim_df is None:
        return
    sub = sim_df[sim_df['Year'].isin(years)].sort_values('Year')
    if sub.empty:
        return
    x  = sub['Year'].values
    m  = sub['Mean'].values
    lb = sub['LowerBound'].values
    ub = sub['UpperBound'].values
    ax.plot(x, m, '-o', color=color, linewidth=lw, markersize=ms, label=label, zorder=3)
    ax.fill_between(x, lb, ub, color=color, alpha=alpha, zorder=2)


def _draw_empirical(ax, years, emp_df, year_col, val_col, color, label, lw, ms):
    """Dashed square-marker line for empirical/calibration data."""
    if emp_df is None:
        return
    if val_col not in emp_df.columns:
        print(f"  Warning: column '{val_col}' not found in calibration data")
        return
    sub = emp_df[emp_df[year_col].isin(years)].sort_values(year_col)
    if sub.empty:
        return
    ax.plot(sub[year_col].values, sub[val_col].values,
            '--s', color=color, linewidth=lw, markersize=ms, label=label, zorder=4)


def _style_ax(ax, title, years, ylim=None, fs_title=12, fs_label=10, fs_legend=8):
    ax.set_title(title, fontsize=fs_title, fontweight='bold')
    ax.set_xlabel('Year', fontsize=fs_label)
    ax.set_ylabel('Count', fontsize=fs_label)
    ax.set_xticks(years[::2])
    ax.tick_params(axis='x', rotation=0)
    ax.legend(fontsize=fs_legend, loc='upper left')
    ax.grid(True, alpha=0.3)
    if ylim:
        ax.set_ylim(ylim)


# ==================== PLOT 1: TOTAL EARLY + LATE ====================

def plot_total_early_late(cal_aware, sim_early_total, sim_late_total,
                          config, output_dir, timestamp):
    years  = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms = config['line_width'], config['marker_size']
    alpha  = config['ci_alpha']

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle(
        f"New Syphilis Diagnoses: Simulated vs Empirical",
        fontsize=14, fontweight='bold'
    )

    _draw_sim_ci(ax, years, sim_early_total,
                 config['color_simulated_early'], 'Simulated Early (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_early_total',
                    config['color_empirical_early'], 'Empirical Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late_total,
                 config['color_simulated_late'], 'Simulated Late (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_late_total',
                    config['color_empirical_late'], 'Empirical Late', lw, ms)

    _style_ax(ax, '', years, ylim=config.get('ylim_total'), fs_title=12, fs_label=12, fs_legend=10)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"total_early_late_{config['simulation_version']}_{timestamp}"
                        f".{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 2: BY AGE GROUP ====================

def plot_age_groups(cal_aware, config, output_dir, timestamp):
    """
    One subplot per age group (5 groups × 1 row).
    Empirical columns come from calibration_sy_aware.csv.
    """
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'] - 0.5, config['marker_size'] - 1
    alpha    = config['ci_alpha']

    # (sim_suffix, age_label, cal_early_col, cal_late_col)
    age_groups = [
        ('age1', '15–24',  'new_aware_early_15_24',   'new_aware_late_15_24'),
        ('age2', '25–29',  'new_aware_early_25_29',   'new_aware_late_25_29'),
        ('age3', '30–34',  'new_aware_early_30_34',   'new_aware_late_30_34'),
        ('age4', '35–44',  'new_aware_early_35_44',   'new_aware_late_35_44'),
        ('age5', '45+',    'new_aware_early_45_plus',  'new_aware_late_45_plus'),
    ]

    n = len(age_groups)
    fig, axes = plt.subplots(1, n,
                             figsize=(config['figure_width'] * n / 3, config['figure_height']),
                             sharey=False)
    fig.suptitle(
        f"New Syphilis Diagnoses by Age Group: Simulated vs Empirical",
        fontsize=14, fontweight='bold'
    )

    for ax, (age_code, age_label, cal_early_col, cal_late_col) in zip(axes, age_groups):
        sim_early = load_sim_ci(scenario, f'new_aware_early_{age_code}', sim_base)
        sim_late  = load_sim_ci(scenario, f'new_aware_late_{age_code}',  sim_base)

        _draw_sim_ci(ax, years, sim_early,
                     config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
        _draw_empirical(ax, years, cal_aware, 'year', cal_early_col,
                        config['color_empirical_early'], 'Emp Early', lw, ms)

        _draw_sim_ci(ax, years, sim_late,
                     config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
        _draw_empirical(ax, years, cal_aware, 'year', cal_late_col,
                        config['color_empirical_late'], 'Emp Late', lw, ms)

        _style_ax(ax, f'Age {age_label}', years,
                  ylim=config.get('ylim_age'), fs_title=11, fs_label=9, fs_legend=7)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"age_groups_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 3: BY RACE/ETHNICITY ====================

def plot_race_groups(cal_aware, config, output_dir, timestamp):
    """
    One subplot per race/ethnicity group (Black, Hispanic, White).
    """
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'] - 0.5, config['marker_size'] - 1
    alpha    = config['ci_alpha']

    # (sim_suffix, display_label, cal_early_col, cal_late_col)
    race_groups = [
        ('b', 'Black',    'new_aware_early_b', 'new_aware_late_b'),
        ('h', 'Hispanic', 'new_aware_early_h', 'new_aware_late_h'),
        ('w', 'White',    'new_aware_early_w', 'new_aware_late_w'),
    ]

    n = len(race_groups)
    fig, axes = plt.subplots(1, n,
                             figsize=(config['figure_width'], config['figure_height']),
                             sharey=False)
    fig.suptitle(
        f"New Syphilis Diagnoses by Race/Ethnicity: Simulated vs Empirical",
        fontsize=14, fontweight='bold'
    )

    for ax, (race_code, race_label, cal_early_col, cal_late_col) in zip(axes, race_groups):
        sim_early = load_sim_ci(scenario, f'new_aware_early_{race_code}', sim_base)
        sim_late  = load_sim_ci(scenario, f'new_aware_late_{race_code}',  sim_base)

        _draw_sim_ci(ax, years, sim_early,
                     config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
        _draw_empirical(ax, years, cal_aware, 'year', cal_early_col,
                        config['color_empirical_early'], 'Emp Early', lw, ms)

        _draw_sim_ci(ax, years, sim_late,
                     config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
        _draw_empirical(ax, years, cal_aware, 'year', cal_late_col,
                        config['color_empirical_late'], 'Emp Late', lw, ms)

        _style_ax(ax, race_label, years,
                  ylim=config.get('ylim_race'), fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"race_groups_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 4: BY PWH ====================

def plot_pwh(cal_aware, config, output_dir, timestamp):
    """
    Single-panel figure for people with HIV (PWH): early and late together.
    """
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'], config['marker_size']
    alpha    = config['ci_alpha']

    sim_early = load_sim_ci(scenario, 'new_aware_early_pwh', sim_base)
    sim_late  = load_sim_ci(scenario, 'new_aware_late_pwh',  sim_base)

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle(
        f"New Syphilis Diagnoses Among PWH: Simulated vs Empirical",
        fontsize=14, fontweight='bold'
    )

    _draw_sim_ci(ax, years, sim_early,
                 config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_early_pwh',
                    config['color_empirical_early'], 'Emp Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late,
                 config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_late_pwh',
                    config['color_empirical_late'], 'Emp Late', lw, ms)

    _style_ax(ax, 'People with HIV (PWH)', years,
              ylim=config.get('ylim_pwh'), fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"pwh_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== PLOT 5: BY PEH ====================

def plot_peh(cal_aware, config, output_dir, timestamp):
    """
    Single-panel figure for people experiencing homelessness (PEH): early and late together.
    """
    scenario = config['simulation_version']
    sim_base = config['simulation_base_dir']
    years    = list(range(config['year_start'], config['year_end'] + 1))
    lw, ms   = config['line_width'], config['marker_size']
    alpha    = config['ci_alpha']

    sim_early = load_sim_ci(scenario, 'new_aware_early_peh', sim_base)
    sim_late  = load_sim_ci(scenario, 'new_aware_late_peh',  sim_base)

    fig, ax = plt.subplots(figsize=(config['figure_width'], config['figure_height']))
    fig.suptitle(
        f"New Syphilis Diagnoses Among PEH: Simulated vs Empirical",
        fontsize=14, fontweight='bold'
    )

    _draw_sim_ci(ax, years, sim_early,
                 config['color_simulated_early'], 'Sim Early (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_early_peh',
                    config['color_empirical_early'], 'Emp Early', lw, ms)

    _draw_sim_ci(ax, years, sim_late,
                 config['color_simulated_late'], 'Sim Late (95% UI)', lw, ms, alpha)
    _draw_empirical(ax, years, cal_aware, 'year', 'new_aware_late_peh',
                    config['color_empirical_late'], 'Emp Late', lw, ms)

    _style_ax(ax, 'People Experiencing Homelessness (PEH)', years,
              ylim=config.get('ylim_peh'), fs_title=12, fs_label=10, fs_legend=8)

    plt.tight_layout()
    outf = os.path.join(output_dir,
                        f"peh_{scenario}_{timestamp}.{config['save_format']}")
    plt.savefig(outf, dpi=config['dpi'], bbox_inches='tight')
    print(f"  Saved: {outf}")
    plt.close()


# ==================== MAIN ====================

def main():
    print("=" * 70)
    print("CALIBRATION vs SIMULATION VISUALIZATION")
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

    # ── Load calibration data ──────────────────────────────────────────────
    print("\nLoading calibration data...")
    cal_aware = load_calibration_aware(CONFIG['calibration_file_aware'])

    if cal_aware is not None:
        cal_aware = _filter_years(cal_aware, 'year', year_start, year_end)

    # ── Load total simulation CI data ──────────────────────────────────────
    print("\nLoading simulation CI data (totals)...")
    sim_early_total = load_sim_ci(scenario, 'new_early_infect_total', sim_base)
    sim_late_total  = load_sim_ci(scenario, 'new_late_infect_total',  sim_base)

    if sim_early_total is not None:
        sim_early_total = _filter_years(sim_early_total, 'Year', year_start, year_end)
    if sim_late_total is not None:
        sim_late_total  = _filter_years(sim_late_total,  'Year', year_start, year_end)

    # ── Plot 1: total early + late ─────────────────────────────────────────
    print("\nPlot 1: total early and late syphilis...")
    plot_total_early_late(cal_aware, sim_early_total, sim_late_total,
                          CONFIG, output_dir, timestamp)

    # ── Plot 2: by age group ───────────────────────────────────────────────
    print("\nPlot 2: by age group...")
    plot_age_groups(cal_aware, CONFIG, output_dir, timestamp)

    # ── Plot 3: by race/ethnicity ──────────────────────────────────────────
    print("\nPlot 3: by race/ethnicity...")
    plot_race_groups(cal_aware, CONFIG, output_dir, timestamp)

    # ── Plot 4: by PWH ─────────────────────────────────────────────────────
    print("\nPlot 4: by PWH (people with HIV)...")
    plot_pwh(cal_aware, CONFIG, output_dir, timestamp)

    # ── Plot 5: by PEH ─────────────────────────────────────────────────────
    print("\nPlot 5: by PEH (people experiencing homelessness)...")
    plot_peh(cal_aware, CONFIG, output_dir, timestamp)

    print(f"\n{'=' * 70}")
    print(f"All plots saved to: {output_dir}")
    print("=" * 70)


if __name__ == "__main__":
    # Optional: pass scenario name as first CLI argument
    #   python plot_calibration_vs_simulation.py Jun2026_S0_hi
    if len(sys.argv) > 1:
        CONFIG['simulation_version'] = sys.argv[1]
    main()
