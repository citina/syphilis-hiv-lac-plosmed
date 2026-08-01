%% create_initial_populations_corrected.m
% Purpose: Create initial population files for different population sizes without running simulations
% CORRECTED VERSION: Properly handles both early and late syphilis cases with correct proportions
% Usage: Run script to generate init_pop_1000.csv, init_pop_1500.csv, init_pop_2000.csv
% Input: 
%   - init_pop_April_updated.csv (base population file)
% Output: 
%   - init_pop_1000.csv
%   - init_pop_1500.csv  
%   - init_pop_2000.csv

%% Initialize Environment
workflow_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(workflow_dir));
addpath(fullfile(project_root, 'pipeline'));
clear all
close all
clear
clc

paths = setup_project();

fprintf('Creating initial population files (CORRECTED VERSION)...\n');

%% Configuration
config = struct(...
    'workingDir', paths.root, ...
    'inputWorkbook', paths.inputWorkbook, ...
    'paths', paths);

% Population sizes to create (number of unaware early syphilis cases)
population_sizes = [850];

% Override for initial late unaware pool size (set [] to derive from proportions as before).
% With new higher late dx rate (0.0800/month), the pool depletes ~57% per year.
% Year2 pool contribution is ~42% of Year1 pool contribution regardless of distribution.
% Increasing pool from 700 to 1200 proportionally boosts Years 1-4 equally;
% reducing early pool (950->750) partially offsets the Year 1 increase from the larger late pool.
num_unaware_late_override = 800;

%% Syphilis awareness paths from Excel (same as load_parameters.m); optional for proportion calculation
sy_aware_early_path = [];
sy_aware_late_path = [];
if isfile(config.inputWorkbook)
    try
        filePaths = readcell(config.inputWorkbook, 'Sheet', 'FilePaths', 'Range', 'B31:B32');
        if numel(filePaths) >= 2 && ~isempty(filePaths{1}) && ~isempty(filePaths{2})
            p1 = char(filePaths{1});
            p2 = char(filePaths{2});
            p1 = resolve_input_path(p1, paths);
            p2 = resolve_input_path(p2, paths);
            sy_aware_early_path = p1;
            sy_aware_late_path = p2;
            fprintf('Using diagnosis probabilities from: %s\n  and %s\n', sy_aware_early_path, sy_aware_late_path);
        end
    catch
        fprintf('Could not read FilePaths B31:B32; using built-in diagnosis probabilities.\n');
    end
end

%% Read base population file and prepare data
init_pop_file = paths.baseInitialPopulation;
if ~exist(init_pop_file, 'file')
    error('Base population file not found: %s', init_pop_file);
end

data = readtable(init_pop_file);
data.row_idx = (1:height(data))'; % Add a temporary row index column

% Separate aware and remaining data
data_aware = data(data.sy_status == 1 | data.sy_status == 2, :);
data_aware = data_aware(data_aware.sy_aware == 1, :); %only keep syphilis infected and aware people
aware_indices = data_aware.row_idx; % Get row indices of data_aware
data_remaining = data(~ismember(data.row_idx, aware_indices), :);
data_aware.row_idx = [];
data_remaining.row_idx = [];

% Calculate unaware proportions from the aware data (paths optional; from Excel when available)
[prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW] = init_pop_utils.calculate_unaware_proportions(data_aware, sy_aware_early_path, sy_aware_late_path);

fprintf('Base population: %d people\n', height(data));
fprintf('Aware syphilis cases: %d people\n', height(data_aware));
fprintf('Remaining population: %d people\n', height(data_remaining));
fprintf('Unaware proportions: E_EST=%.3f, E_NEW=%.3f, L_EST=%.3f, L_NEW=%.3f\n', ...
    prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW);

%% Create population files for each size
for i = 1:length(population_sizes)
    current_size = population_sizes(i);
    
    fprintf('\nCreating population file for %d unaware early syphilis cases...\n', current_size);
    
    % Check if file already exists
    output_file = fullfile(paths.derivedInitialPopulations, sprintf('init_pop_%d.csv', current_size));
    if exist(output_file, 'file')
        fprintf('  File already exists: %s\n', output_file);
        continue;
    end
    
    % Create the population file
    try
        init_pop_utils.modify_initial_population_corrected(config.workingDir, data_aware, data_remaining, current_size, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW, num_unaware_late_override);
        fprintf('  Successfully created: %s\n', output_file);
    catch ME
        fprintf('  Error creating file for size %d: %s\n', current_size, ME.message);
    end
end

fprintf('\nPopulation file creation completed!\n');

%% Helper functions are now in init_pop_utils.m
% See: calculate_unaware_proportions(), modify_initial_population_corrected(), assign_syphilis_by_group_corrected()
