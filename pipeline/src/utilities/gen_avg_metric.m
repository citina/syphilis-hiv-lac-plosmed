%% gen_avg_metric.m
% Purpose: Calculate and save average metrics from Monte Carlo simulation results
% Usage: Called from SY_ShellScript.m or run independently with required variables set
% Input: Tally CSV files from Monte Carlo iterations
% Output: Average metrics saved as CSV file

% %% Initialize Environment
% % Uncomment these lines if running independently
% format long
% clear all
% close all
% clc
% testVersion = 'Feb2026_S2';
% config = struct(...
%     'num_iterations', 5);

%% Set File Paths
% Define input path for tally CSV files
InPath = string(fullfile(config.dataDirHeader, char(testVersion))) + filesep;

% Define output path for average metrics
OutPath = InPath;

%% Load Tally Data
% Initialize 3D array to store tally data from all iterations
% First read one file to get dimensions
dataPath = strcat(InPath, "iter1/state_matrices/Tally_", testVersion, ".csv");
dataStruct = readtable(dataPath, 'PreserveVariableNames', true);
talllyShelf = zeros(size(dataStruct.Variables,1), size(dataStruct.Variables,2), config.num_iterations);
talllyShelf(:,:,1) = dataStruct.Variables;

% Import remaining tally.csv files
for i = 2:config.num_iterations
    % Construct path to iteration-specific tally file
    dataPath = strcat(InPath, "iter", num2str(i), "/state_matrices/Tally_", testVersion, ".csv");
    dataStruct = readtable(dataPath, 'PreserveVariableNames', true);
    talllyShelf(:,:,i) = dataStruct.Variables;
end

%% Calculate Average Metrics
% Get dimensions and metric names from the data structure
n_months = size(dataStruct,1);
n_metrics = size(dataStruct,2);
metric_names = dataStruct.Properties.VariableNames;

% Calculate mean across all iterations, rounded to 4 decimal places
AvgTally = round(mean(talllyShelf,3), 4);

% Special handling for average probability of infection metric
avg_P_infect_idx = find(strcmp('avg_P_infect', metric_names));
AvgTally(:, avg_P_infect_idx) = round(mean(talllyShelf(:, avg_P_infect_idx, :), 3), 4);

% Convert array to table and save results
avgtally_tbl = array2table(AvgTally);
avgtally_tbl.Properties.VariableNames = metric_names;
writetable(avgtally_tbl, fullfile(OutPath, ['AvgTally_', char(testVersion), '.csv']))

%% Calculate Yearly Metrics
if exist('is_calibration', 'var') && is_calibration
    % Calibration mode: write a minimal YearlyMetrics with just early + late annual totals.
    % calibration_analysis needs YearlyMetrics for create_comparison_table; all other
    % yearly columns and AvgDP are skipped.
    year_col_idx  = find(strcmp('year',                   metric_names), 1);
    early_col_idx = find(strcmp('new_aware_early_total',  metric_names), 1);
    late_col_idx  = find(strcmp('new_aware_late_total',   metric_names), 1);
    cal_years_u   = unique(AvgTally(:, year_col_idx));
    cal_years_u   = cal_years_u(cal_years_u >= 2013);
    ny = length(cal_years_u);
    yr_early = zeros(ny, 1);
    yr_late  = zeros(ny, 1);
    for yi = 1:ny
        mask = AvgTally(:, year_col_idx) == cal_years_u(yi);
        if ~isempty(early_col_idx), yr_early(yi) = sum(AvgTally(mask, early_col_idx)); end
        if ~isempty(late_col_idx),  yr_late(yi)  = sum(AvgTally(mask, late_col_idx));  end
    end
    ym_cal = table(cal_years_u, yr_early, yr_late, ...
        'VariableNames', {'year', 'new_aware_early_total', 'new_aware_late_total'});
    writetable(ym_cal, fullfile(OutPath, ['YearlyMetrics_', char(testVersion), '.csv']));
    fprintf('Calibration mode: minimal YearlyMetrics written, AvgDP skipped.\n');
    return;
end

% Create comprehensive yearly metrics by aggregating all summable columns from AvgTally
% This includes all subcategory metrics needed for by-group plots (HIV status, race, substance use, etc.)

% Get the year and month column indices
year_idx = find(strcmp('year', metric_names));
month_idx = find(strcmp('month', metric_names));

% Get unique years from the data
years = unique(AvgTally(:, year_idx));
years = years(years >= 2013); % Filter years starting from 2013
num_years = length(years);

% Identify columns to aggregate (all numeric columns except year, month, and avg_P_infect)
% avg_P_infect should be averaged, not summed
exclude_cols = {'year', 'month', 'avg_P_infect'};
summable_cols = setdiff(metric_names, exclude_cols);

% Get indices for summable columns
summable_indices = zeros(1, length(summable_cols));
for i = 1:length(summable_cols)
    idx = find(strcmp(summable_cols{i}, metric_names));
    if ~isempty(idx)
        summable_indices(i) = idx;
    end
end
summable_indices = summable_indices(summable_indices > 0); % Remove zeros
summable_cols = metric_names(summable_indices);

% Initialize yearly totals matrix
yearly_totals = zeros(num_years, length(summable_cols));

% Calculate yearly totals by summing monthly values
for y = 1:num_years
    year = years(y);
    year_mask = AvgTally(:, year_idx) == year;
    
    % Sum all summable metrics for each year
    for i = 1:length(summable_cols)
        col_idx = summable_indices(i);
        yearly_totals(y, i) = sum(AvgTally(year_mask, col_idx));
    end
end

% Handle avg_P_infect separately (average instead of sum)
avg_P_infect_idx = find(strcmp('avg_P_infect', metric_names));
if ~isempty(avg_P_infect_idx)
    yearly_avg_P_infect = zeros(num_years, 1);
    for y = 1:num_years
        year = years(y);
        year_mask = AvgTally(:, year_idx) == year;
        yearly_avg_P_infect(y) = mean(AvgTally(year_mask, avg_P_infect_idx));
    end
    % Add avg_P_infect to the table
    yearly_totals = [yearly_totals, yearly_avg_P_infect];
    summable_cols = [summable_cols, {'avg_P_infect'}];
end

% Create and save comprehensive yearly metrics table
yearly_tbl = array2table(yearly_totals);
yearly_tbl.Properties.VariableNames = summable_cols;
yearly_tbl.year = years;
yearly_tbl = yearly_tbl(:, [{'year'}, summable_cols]); % Reorder columns to put year first
writetable(yearly_tbl, fullfile(OutPath, ['YearlyMetrics_', char(testVersion), '.csv']))

fprintf('Created comprehensive yearly metrics file with %d columns\n', length(summable_cols));

%% Build combined DP output: AvgDP_{testVersion}.csv
% Contains all DP-related metrics in one yearly file:
%   1. Existing flow metrics (new_on_dp_*, new_off_dp, sy_aware_byDP) — summed across months
%   2. Existing stock metrics (on_dp_*)                               — averaged across months (/12)
%   3. New: unique people ever on DP per year  (dp_unique_yr_*)
%   4. New: average months on DP per year       (dp_avg_months_*)

dp_tally_path1 = strcat(InPath, "iter1/state_matrices/DPTally_", testVersion, ".csv");
if exist(dp_tally_path1, 'file')
    % --- Load and average DPTally files across iterations ---
    dp_struct1  = readtable(dp_tally_path1, 'PreserveVariableNames', true);
    dp_shelf    = zeros(size(dp_struct1, 1), size(dp_struct1, 2), config.num_iterations);
    dp_shelf(:,:,1) = table2array(dp_struct1);
    for i = 2:config.num_iterations
        dp_path_i = strcat(InPath, "iter", num2str(i), "/state_matrices/DPTally_", testVersion, ".csv");
        if exist(dp_path_i, 'file')
            dp_si = readtable(dp_path_i, 'PreserveVariableNames', true);
            dp_shelf(:,:,i) = table2array(dp_si);
        end
    end
    AvgDPTally     = round(mean(dp_shelf, 3), 4);
    avg_dp_new_tbl = array2table(AvgDPTally, 'VariableNames', dp_struct1.Properties.VariableNames);
    % Drop the duplicate 'year' column from the new-metrics table (will come from existing tbl)
    avg_dp_new_tbl = removevars(avg_dp_new_tbl, 'year');

    % --- Extract DP-related columns from YearlyMetrics ---
    all_ym_cols   = yearly_tbl.Properties.VariableNames;
    dp_prefix_list = {'new_on_dp', 'new_off_dp', 'on_dp', ...
                      'new_early_sy_aware_byDP', 'new_late_sy_aware_byDP'};
    dp_existing_cols = {};
    for ci = 1:length(all_ym_cols)
        col = all_ym_cols{ci};
        for p = 1:length(dp_prefix_list)
            if startsWith(col, dp_prefix_list{p})
                dp_existing_cols{end+1} = col; %#ok<AGROW>
                break;
            end
        end
    end

    % Build existing-DP sub-table
    dp_existing_tbl = yearly_tbl(:, [{'year'}, dp_existing_cols]);

    % on_dp_* are stock tallies: YearlyMetrics sums them over 12 months;
    % divide by 12 to convert back to average monthly stock.
    for ci = 1:length(dp_existing_cols)
        col = dp_existing_cols{ci};
        if startsWith(col, 'on_dp')
            dp_existing_tbl.(col) = round(dp_existing_tbl.(col) / 12, 4);
        end
    end

    % --- Combine and save ---
    AvgDP_full = [dp_existing_tbl, avg_dp_new_tbl];
    writetable(AvgDP_full, fullfile(OutPath, ['AvgDP_', char(testVersion), '.csv']));
    fprintf('Created DP metrics file AvgDP_%s.csv with %d columns\n', ...
            char(testVersion), width(AvgDP_full));
else
    fprintf('DPTally files not found; skipping AvgDP output.\n');
end

% save AvgTally.mat resultShelf
% bootstrap;
% calibration_graph;











