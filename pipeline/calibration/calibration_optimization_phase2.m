%% calibration_optimization_phase2.m
% Purpose: Phase 2 calibration — for each (foi_phase1, unaware) combination
%          selected from phase 1, sweep a range of foi_phase2 values for
%          the later period (years 7-11, i.e. 2019-2023).
%
% Background:
%   hiv_shellMod uses sy_foi_phase1 for simulation years < 2019 and
%   sy_foi_phase2 for 2019-2026.  With T=11 the model runs 2013-2023,
%   so phase-1 FOI governs 2013-2018 and phase-2 FOI governs 2019-2023.
%
% Inputs (edit USER INPUTS section below):
%   phase1_combos : Nx2 matrix  [foi_phase1, unaware]  — scenarios to carry forward
%   foi2_min/max  : FOI search range for the phase-2 period
%   foi2_nsteps   : number of evenly-spaced values to try
%
% Output (one file only):
%   <output_dir>/cal_yearly.csv — same format as phase-1 cal_yearly.csv
%       columns: year, calibration_early, calibration_late,
%                <scenario>_early, <scenario>_late, ...
%       One row per year (2013-2023).  Each scenario column name encodes
%       foi_phase1, unaware, and foi_phase2.
%
% Version naming convention:
%   S0_foi_{foi1}_unaware_{unaware}_foi2_{foi2}_phase2

%% Initialize Environment
workflow_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(workflow_dir));
addpath(fullfile(project_root, 'pipeline'));
clear all
close all
clc

paths = setup_project();

is_calibration = true;

%% ========================================================================
%% USER INPUTS — edit this section before running
%% ========================================================================

% Phase-1 scenarios to carry forward: each row is [foi_phase1, unaware].
% Paste the top rows from mse_ranked.csv (or choose manually).
phase1_combos = [
    0.087, 850;
    0.087, 900;
    0.086, 950;
];

% FOI search range for phase 2 (years 2019-2023)
foi2_min    = 0.079;
foi2_max    = 0.085;
foi2_nsteps = 7;    % evenly-spaced values across [foi2_min, foi2_max]

% Number of stochastic iterations per run (1 = fast deterministic pass)
num_iterations = 15;

%% ========================================================================
%% Derived settings — do not edit below unless you know what you are doing
%% ========================================================================
foi2_values = round(linspace(foi2_min, foi2_max, foi2_nsteps), 3);

config = struct(...
    'workingDir',           paths.root, ...
    'dataDirHeader',        paths.runs, ...
    'inputWorkbook',        paths.inputWorkbook, ...
    'paths',                paths, ...
    'base_seed',            12345, ...
    'num_iterations',       num_iterations, ...
    'T',                    11, ...   % 6 years phase1 (2013-2018) + 5 years phase2 (2019-2023)
    'sy_foi_phase1',        0, ...    % overwritten per scenario
    'sy_foi_phase2',        0, ...    % overwritten per scenario
    'scenarios',            0, ...
    'is_calibration',       true, ...
    'interventionStart_yr', 2027, ...
    'flags', struct(...
        'hivOn',    1, ...
        'hivPrEPOn', 1, ...
        'agingOn',  1, ...
        'pehOn',    1, ...
        'methOn',   1, ...
        'dpOn',     1 ...
    ));

%% ========================================================================
%% Load initial population proportions (once)
%% ========================================================================
init_pop_file = paths.baseInitialPopulation;
data           = readtable(init_pop_file);
data.row_idx   = (1:height(data))';
data_aware     = data(data.sy_status == 1 | data.sy_status == 2, :);
data_aware     = data_aware(data_aware.sy_aware == 1, :);
aware_indices  = data_aware.row_idx;
data_remaining = data(~ismember(data.row_idx, aware_indices), :);
data_aware.row_idx     = [];
data_remaining.row_idx = [];
[prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW] = ...
    init_pop_utils.calculate_unaware_proportions(data_aware);

get_init_pop = @(unaw) get_or_create_init_pop(config.workingDir, data_aware, data_remaining, ...
    unaw, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW);

%% Cache tally_info so hiv_shellMod does not re-read it every iteration
tally_info_table         = readtable(paths.tallyInfoFile);
config.tally_info        = tally_info_table;
config.cal_tally_headers = {'year', 'month', 'new_aware_early_total', 'new_aware_late_total'};
clear tally_info_table;

%% ========================================================================
%% Create timestamped output directory
%% ========================================================================
timestamp  = char(datetime('now', 'Format', 'MMdd_HHmm'));
output_dir = fullfile(paths.calibrationResults, ['phase2_cali_' timestamp]);
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end
fprintf('Output directory: %s\n', output_dir);

%% ========================================================================
%% Main loop — run all (foi1, unaware, foi2) combinations
%% ========================================================================
n_p1    = size(phase1_combos, 1);
n_foi2  = length(foi2_values);
n_total = n_p1 * n_foi2;

fprintf('\nPhase 2 calibration:\n');
fprintf('  %d phase-1 scenario(s) × %d phase-2 FOI values = %d total runs\n', ...
    n_p1, n_foi2, n_total);
fprintf('  Phase-1 combos:\n');
for k = 1:n_p1
    fprintf('    foi1=%.3f  unaware=%.0f\n', phase1_combos(k,1), phase1_combos(k,2));
end
fprintf('  Phase-2 FOI: [%.3f ... %.3f]  (%d steps)\n\n', foi2_min, foi2_max, foi2_nsteps);

all_versions = {};
run_count    = 0;

for p1 = 1:n_p1
    foi1      = phase1_combos(p1, 1);
    unaw      = phase1_combos(p1, 2);
    init_file = get_init_pop(unaw);

    for p2 = 1:n_foi2
        foi2      = foi2_values(p2);
        run_count = run_count + 1;

        ver_name = sprintf('S0_foi_%.3f_unaware_%.0f_foi2_%.3f_phase2', foi1, unaw, foi2);
        fprintf('[%d/%d] %s\n', run_count, n_total, ver_name);

        ver_name             = run_one_simulation(config, foi1, unaw, foi2, init_file, ver_name);
        all_versions{end+1}  = ver_name; %#ok<AGROW>
    end
end

fprintf('\nAll %d simulation(s) complete.\n', run_count);

%% ========================================================================
%% Generate output CSV via calibration_analysis (phase=2)
%% calibration_analysis writes cal_yearly.csv and cal_monthly.csv to output_dir.
%% Only cal_yearly.csv is the required deliverable.
%% ========================================================================
fprintf('\nBuilding cal_yearly.csv via calibration_analysis (phase=2) ...\n');
calibration_analysis(all_versions, output_dir, 2);

fprintf('\nDone.  Output:\n  %s/cal_yearly.csv\n', output_dir);

%% ========================================================================
%% Cleanup
%% ========================================================================
pool_obj = gcp('nocreate');
if ~isempty(pool_obj)
    delete(pool_obj);
    fprintf('[pool] Parallel pool shut down.\n');
end

%% ========================================================================
%% Helper Functions
%% ========================================================================

function fpath = get_or_create_init_pop(workingDir, data_aware, data_remaining, ...
        current_unaware, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW)
    % Return path to init-pop CSV for current_unaware; create it if absent.
    paths = project_paths();
    file_name = sprintf('init_pop_%d.csv', current_unaware);
    fpath = fullfile(paths.derivedInitialPopulations, file_name);
    canonical_path = fullfile(paths.initialPopulationInputs, file_name);
    if ~exist(fpath, 'file') && exist(canonical_path, 'file')
        fpath = canonical_path;
    elseif ~exist(fpath, 'file')
        fpath = init_pop_utils.modify_initial_population_corrected(workingDir, data_aware, ...
            data_remaining, current_unaware, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW);
    end
end

function ver_name = run_one_simulation(config, foi1, unaware, foi2, initialPopFile, ver_name)
    % Run one full simulation (T=11 years) for the given (foi1, unaware, foi2).
    % Skips silently if results already exist (cached run).
    %
    % SY_ShellScript is a *script*, not a function.  It runs in this function's
    % local workspace, so all variables it reads (is_calibration, current_version,
    % config, initialPopFile) must be set as plain local variables here.
    results_dir = fullfile(config.dataDirHeader, ver_name);
    avg_files   = dir(fullfile(results_dir, 'AvgTally_*'));
    if exist(results_dir, 'dir') && ~isempty(avg_files)
        fprintf('  [cached] %s\n', ver_name);
        return;
    end

    config.sy_foi_phase1 = foi1;
    config.sy_foi_phase2 = foi2;

    is_calibration  = true;      % tells SY_ShellScript to preserve workspace
    current_version = ver_name;  % version label used by SY_ShellScript / gen_avg_metric
    % initialPopFile is already a local variable (passed as argument)
    SY_ShellScript;
end
