%% calibration_analysis.m
% Purpose: Compare simulation results with calibration data for early and late awareness
% Usage: Set testVersions in config and run script
% Input: 
%   - calibration_sy_aware_monthly.csv (monthly calibration data for metrics)
%   - calibration_sy_aware.csv (yearly calibration data for comparison)
%   - AvgTally_[testVersion].csv files for each test version (monthly data for metrics)
%   - YearlyMetrics_[testVersion].csv files for each test version (yearly data for comparison)
%   - test_version - String or cell array of strings specifying which version(s) to analyze
%                  If empty, analyzes multiple default versions
%   - output_dir - Directory to save output files
%   - phase - Integer specifying the phase of the analysis (1 or 2)
%            For phase 2, years after 1-7 are weighted more heavily in the score calculation
% Output: 
%   - metrics - Structure containing calibration metrics for each version
%   - sorted_versions - Cell array of sorted version names
%   - CSV files with sorted versions compared to calibration data
%   - Grid search plots showing calibration scores
% 
% Calibration Metrics (all normalized to ~[0,1]):
% - Trend correlation   (w=0.30): Pearson correlation of monthly series
% - Magnitude score     (w=0.15): 1/(1+|ratio-1|) where ratio=mean(sim)/mean(cal)
% - RMSE score          (w=0.25): 1 - RMSE/range(cal); range-normalized for robustness
% - Direction match     (w=0.10): Proportion of consecutive months where sim and cal
%                                 move in the same direction (replaces autocorrelation)
% - Peak alignment      (w=0.10): How well peak months align
% - Trend stability     (w=0.10): Detrended Pearson correlation
%
% Eligibility filter (applied before scoring):
% - magnitude ratio (raw mean(sim)/mean(cal)) must be in [0.8, 1.2] for BOTH
%   early and late syphilis series
% - early syphilis trend correlation must be > 0.7
% - Ineligible combinations receive overall_score = -1 and are ranked last
%
% For phase 2, 30/70 period weighting is applied to ALL metrics consistently:
% - Early period (months 1-72, i.e. 2013-2018, Phase 1 calibration window): 30% weight
% - Late period  (months 73+,  i.e. 2019-2023, Phase 2 calibration target): 70% weight

function [metrics] = calibration_analysis(test_version, output_dir, phase)
    calibration_dir = fileparts(mfilename('fullpath'));
    addpath(fileparts(calibration_dir));

    %% Configuration
    % Add test versions to compare
    if nargin < 1 || isempty(test_version) % if no test version is provided, manually add test versions
        % Initialize Environment
        clear all
        close all
        clc
        
        % manually add test versions to compare
        config.testVersions = {
            'S0_foi_0.100_unaware_1689',...
            'S0_foi_0.100_unaware_2017',...
            'S0_foi_0.100_unaware_2344',...
            'S0_foi_0.100_unaware_2672',...
            'S0_foi_0.100_unaware_1361',...
            'S0_foi_0.100_unaware_3000'
        }';

        % Create timestamp for filenames
        timestamp = char(datetime('now', 'Format', 'MMdd_HHmm'));
        
        % Create output directory
        paths = project_paths();
        output_dir = fullfile(paths.calibrationResults, ['cali_' timestamp]);
        if ~exist(output_dir, 'dir')
            mkdir(output_dir);
        end
        
        phase = 2; % Default to phase 2 if not specified
    else
        % Convert single version string to cell array if needed
        if ischar(test_version)
            config.testVersions = {test_version};
        else
            config.testVersions = test_version;
        end
    end

    paths = project_paths();

    %% Load Monthly Calibration Data for Metrics
    calibration_data_monthly = readtable(paths.calibrationMonthly);
    calibration_years = calibration_data_monthly.year;
    calibration_early = calibration_data_monthly.new_aware_early_total;
    calibration_late = calibration_data_monthly.new_aware_late_total;

    %% Initialize Results Storage
    num_versions = length(config.testVersions);
    metrics = struct();

    % Create cell array for version names
    metrics.version = config.testVersions(:);   % force N×1 column to match numeric fields

    % Initialize numeric arrays for metrics
    % Pearson correlation of monthly series [-1 to 1]
    metrics.trend_correlation_early = zeros(num_versions, 1);
    metrics.trend_correlation_late = zeros(num_versions, 1);
    % Raw magnitude ratio: mean(sim)/mean(cal) — used for eligibility check and CSV reporting
    % 1.0 = perfect match; >1 = over-estimate; <1 = under-estimate
    metrics.magnitude_ratio_early = zeros(num_versions, 1);
    metrics.magnitude_ratio_late = zeros(num_versions, 1);
    % Normalized magnitude score [0 to 1] — used in composite score
    metrics.magnitude_score_early = zeros(num_versions, 1);
    metrics.magnitude_score_late = zeros(num_versions, 1);
    % Range-normalized RMSE score [0 to 1]: 1=perfect, 0=poor
    metrics.rmse_early = zeros(num_versions, 1);
    metrics.rmse_late = zeros(num_versions, 1);
    % Direction match: proportion of consecutive months where sim and cal move
    % in the same direction [0 to 1]. Replaces autocorrelation similarity.
    metrics.direction_match_early = zeros(num_versions, 1);
    metrics.direction_match_late = zeros(num_versions, 1);
    % Peak-month alignment score [0 to 1]
    metrics.peak_alignment_early = zeros(num_versions, 1);
    metrics.peak_alignment_late = zeros(num_versions, 1);
    % Detrended Pearson correlation (trend stability) [-1 to 1]
    metrics.trend_stability_early = zeros(num_versions, 1);
    metrics.trend_stability_late = zeros(num_versions, 1);
    % Eligibility flag: 1 = passes magnitude and trend plausibility thresholds
    metrics.eligible = zeros(num_versions, 1);
    % Overall combined score; ineligible combinations are set to -1
    metrics.overall_score = zeros(num_versions, 1);

    %% Load and Compare Each Test Version
    for i = 1:num_versions
        version = config.testVersions{i};
        
        % Load monthly simulation results for metrics
        sim_data_monthly = readtable(fullfile(paths.runs, version, ['AvgTally_' version '.csv']));
        
        % Align years between calibration and simulation
        common_years = intersect(unique(calibration_years), unique(sim_data_monthly.year));
        
        % Calculate overall metrics
        cal_idx = ismember(calibration_years, common_years);
        sim_idx = ismember(sim_data_monthly.year, common_years);
        
        % Extract aligned data for early awareness
        cal_early_aligned = calibration_early(cal_idx);
        sim_early_aligned = sim_data_monthly.new_aware_early_total(sim_idx);
        
        % Extract aligned data for late awareness (may be absent in calibration-mode tallies)
        has_late = ismember('new_aware_late_total', sim_data_monthly.Properties.VariableNames);
        if has_late
            cal_late_aligned = calibration_late(cal_idx);
            sim_late_aligned = sim_data_monthly.new_aware_late_total(sim_idx);
        else
            cal_late_aligned = zeros(sum(cal_idx), 1);
            sim_late_aligned = zeros(sum(cal_idx), 1);
        end

        % Calculate metrics for early awareness
        [metrics_early, score_early] = calculate_metrics(cal_early_aligned, sim_early_aligned, phase);
        
        % Calculate metrics for late awareness
        [metrics_late, score_late] = calculate_metrics(cal_late_aligned, sim_late_aligned, phase);
        
        % Store metrics for early awareness
        metrics.trend_correlation_early(i) = metrics_early.trend;
        metrics.magnitude_ratio_early(i)   = metrics_early.raw_ratio;   % raw ratio
        metrics.magnitude_score_early(i)   = metrics_early.magnitude;   % normalized score
        metrics.rmse_early(i)              = metrics_early.rmse;
        metrics.direction_match_early(i)   = metrics_early.direction_match;
        metrics.peak_alignment_early(i)    = metrics_early.peak;
        metrics.trend_stability_early(i)   = metrics_early.stability;
        
        % Store metrics for late awareness
        metrics.trend_correlation_late(i)  = metrics_late.trend;
        metrics.magnitude_ratio_late(i)    = metrics_late.raw_ratio;    % raw ratio
        metrics.magnitude_score_late(i)    = metrics_late.magnitude;    % normalized score
        metrics.rmse_late(i)               = metrics_late.rmse;
        metrics.direction_match_late(i)    = metrics_late.direction_match;
        metrics.peak_alignment_late(i)     = metrics_late.peak;
        metrics.trend_stability_late(i)    = metrics_late.stability;
        
        % Eligibility check: flag combinations failing basic plausibility thresholds.
        % Criteria applied BEFORE composite score — prevents a model with perfect trend
        % but 2x the true case count from being ranked above a plausible model.
        %   - Magnitude ratio within 20% of data for early (always) and late (if available)
        %   - Early syphilis trend correlation > 0.7 (primary calibration target)
        mag_ok_early = metrics.magnitude_ratio_early(i) >= 0.8 && ...
                       metrics.magnitude_ratio_early(i) <= 1.2;
        mag_ok_late  = ~has_late || ...   % skip late check if column absent
                       (metrics.magnitude_ratio_late(i) >= 0.8 && ...
                        metrics.magnitude_ratio_late(i) <= 1.2);
        trend_ok     = metrics.trend_correlation_early(i) > 0.7;
        metrics.eligible(i) = double(mag_ok_early && mag_ok_late && trend_ok);

        % Score: 100% early when late column is absent; 90/10 split otherwise.
        if has_late
            base_score = 0.9 * score_early + 0.1 * score_late;
        else
            base_score = score_early;
        end
        if metrics.eligible(i)
            metrics.overall_score(i) = base_score;
        else
            metrics.overall_score(i) = -1;
        end
    end

    %% Sort versions by overall score
    [~, sort_idx] = sort(metrics.overall_score, 'descend');
    sorted_versions = metrics.version(sort_idx);

    %% Save Results and Generate Plots
    % Create and save comparison tables
    yearly_comparison_table = create_comparison_table(sorted_versions);
    monthly_comparison_table = create_monthly_comparison_table(sorted_versions, calibration_data_monthly);
    
    writetable(yearly_comparison_table, fullfile(output_dir, 'cal_yearly.csv'));
    writetable(monthly_comparison_table, fullfile(output_dir, 'cal_monthly.csv'));

    % Save metrics table
    metrics_table = struct2table(metrics);
    % Sort metrics by overall score in descending order
    metrics_table = sortrows(metrics_table, 'overall_score', 'descend');
    writetable(metrics_table, fullfile(output_dir, sprintf('phase%d_metrics.csv', phase)));

    % Generate grid plots if phase is 1
    if phase == 1
        % Extract scores for grid plot
        foi_values = zeros(length(config.testVersions), 1);
        unaware_values = zeros(length(config.testVersions), 1);
        scores = zeros(length(config.testVersions), 1);
        
        for i = 1:length(config.testVersions)
            version = config.testVersions{i};
            % Extract FOI and unaware values from version name
            parts = strsplit(version, '_');
            foi_values(i) = str2double(parts{3});
            unaware_values(i) = str2double(parts{5});
            scores(i) = metrics.overall_score(i);
        end
        
        % Get unique values and create meshgrid
        unique_foi = unique(foi_values);
        unique_unaware = unique(unaware_values);

        figure;
        if length(unique_foi) >= 2 && length(unique_unaware) >= 2
            % Full 2-D grid available — use surface plot
            [foi_grid, unaware_grid] = meshgrid(unique_foi, unique_unaware);

            % Reshape scores into a matrix matching the grid dimensions
            scores_matrix = zeros(length(unique_unaware), length(unique_foi));
            for i = 1:length(foi_values)
                foi_idx    = find(unique_foi    == foi_values(i),    1);
                unaware_idx = find(unique_unaware == unaware_values(i), 1);
                scores_matrix(unaware_idx, foi_idx) = scores(i);
            end

            surf(foi_grid, unaware_grid, scores_matrix);
            xlabel('FOI Value');
            ylabel('Unaware Value');
            zlabel('Calibration Score');
            colorbar;

            % Add data cursor mode for better interactivity
            dcm = datacursormode(gcf);
            set(dcm, 'UpdateFcn', @(obj, event_obj) customDataCursor(obj, event_obj, foi_grid, unaware_grid, scores_matrix));
        else
            % Only 1 unique value in at least one dimension — fall back to scatter
            scatter(foi_values, scores, 80, unaware_values, 'filled');
            xlabel('FOI Value');
            ylabel('Calibration Score');
            cb = colorbar;
            cb.Label.String = 'Initial Unaware';
        end
        title(sprintf('Phase %d Grid Search Results', phase));

        % Save plots
        saveas(gcf, fullfile(output_dir, sprintf('phase%d_cali_progress.fig', phase)));
        saveas(gcf, fullfile(output_dir, sprintf('phase%d_cali_progress.png', phase)));
    end

    % Display Results if running as script
    if nargout == 0
        fprintf('\nCalibration Analysis Results:\n');
        fprintf('Best versions (in order):\n');
        for i = 1:length(sorted_versions)
            fprintf('%d. %s (Score: %.4f)\n', i, sorted_versions{i}, metrics.overall_score(i));
        end

        fprintf('\nResults saved in folder: %s\n', output_dir);
        fprintf('- Yearly comparison data: cal_yearly.csv\n');
        fprintf('- Monthly comparison data: cal_monthly.csv\n');
    end
end

%% Helper functions
function comparison_table = create_comparison_table(sorted_versions)
    paths = project_paths();
    % Load yearly calibration data
    calibration_data = readtable(paths.calibrationYearly);
    
    % Filter to versions that have a YearlyMetrics file
    valid_versions = {};
    for i = 1:length(sorted_versions)
        ym_path = fullfile(paths.runs, sorted_versions{i}, ...
            ['YearlyMetrics_' sorted_versions{i} '.csv']);
        if exist(ym_path, 'file')
            valid_versions{end+1} = sorted_versions{i}; %#ok<AGROW>
        end
    end
    if isempty(valid_versions)
        comparison_table = table();
        return;
    end

    % Get common years across all valid versions
    all_years = calibration_data.year;
    for i = 1:length(valid_versions)
        sim_data = readtable(fullfile(paths.runs, valid_versions{i}, ...
            ['YearlyMetrics_' valid_versions{i} '.csv']));
        all_years = intersect(all_years, sim_data.year);
    end
    
    % Create table with common years
    comparison_table = table();
    comparison_table.year = all_years;
    
    % Get calibration data for common years
    [~, cal_idx] = ismember(all_years, calibration_data.year);
    comparison_table.calibration_early = calibration_data.new_aware_early_total(cal_idx);
    if ismember('new_aware_late_total', calibration_data.Properties.VariableNames)
        comparison_table.calibration_late = calibration_data.new_aware_late_total(cal_idx);
    end

    % Add each valid version's data
    for i = 1:length(valid_versions)
        version = valid_versions{i};
        sim_data = readtable(fullfile(paths.runs, version, ...
            ['YearlyMetrics_' version '.csv']));
        [~, sim_idx] = ismember(all_years, sim_data.year);
        comparison_table.([version '_early']) = sim_data.new_aware_early_total(sim_idx);
        if ismember('new_aware_late_total', sim_data.Properties.VariableNames)
            comparison_table.([version '_late']) = sim_data.new_aware_late_total(sim_idx);
        end
    end
end

function comparison_table = create_monthly_comparison_table(sorted_versions, calibration_data)
    paths = project_paths();
    % Get common years across all data
    all_years = calibration_data.year;
    for i = 1:length(sorted_versions)
        version = sorted_versions{i};
        sim_data = readtable(fullfile(paths.runs, version, ['AvgTally_' version '.csv']));
        all_years = intersect(all_years, sim_data.year);
    end
    
    % Create table with common years and months
    num_years = length(all_years);
    num_months = 12;
    total_rows = num_years * num_months;
    
    % Create year column by repeating each year 12 times
    year_col = zeros(total_rows, 1);
    for i = 1:num_years
        year_col((i-1)*12 + 1 : i*12) = all_years(i);
    end
    
    comparison_table = table();
    comparison_table.year = year_col;
    comparison_table.month = repmat((1:num_months)', num_years, 1);
    
    % Get calibration data for common years
    cal_data = zeros(total_rows, 1);
    for i = 1:num_years
        year_idx = calibration_data.year == all_years(i);
        year_data = calibration_data.new_aware_early_total(year_idx);
        if length(year_data) == 12
            cal_data((i-1)*12 + 1 : i*12) = year_data;
        else
            error('Calibration data for year %d does not have 12 months', all_years(i));
        end
    end
    comparison_table.calibration_early = cal_data;
    
    % Get late awareness data
    cal_data_late = zeros(total_rows, 1);
    for i = 1:num_years
        year_idx = calibration_data.year == all_years(i);
        year_data = calibration_data.new_aware_late_total(year_idx);
        if length(year_data) == 12
            cal_data_late((i-1)*12 + 1 : i*12) = year_data;
        else
            error('Calibration data for year %d does not have 12 months', all_years(i));
        end
    end
    comparison_table.calibration_late = cal_data_late;

    % Add sorted versions with their names
    for i = 1:length(sorted_versions)
        version = sorted_versions{i};
        sim_data = readtable(fullfile(paths.runs, version, ['AvgTally_' version '.csv']));
        
        % Get simulation data for common years
        sim_data_early = zeros(total_rows, 1);
        sim_data_late = zeros(total_rows, 1);
        for j = 1:num_years
            year_idx = sim_data.year == all_years(j);
            year_data_early = sim_data.new_aware_early_total(year_idx);
            has_late_monthly = ismember('new_aware_late_total', sim_data.Properties.VariableNames);
            if has_late_monthly
                year_data_late = sim_data.new_aware_late_total(year_idx);
            else
                year_data_late = zeros(size(year_data_early));
            end
            if length(year_data_early) == 12
                sim_data_early((j-1)*12 + 1 : j*12) = year_data_early;
                sim_data_late((j-1)*12 + 1 : j*12) = year_data_late;
            else
                error('Simulation data for year %d does not have 12 months', all_years(j));
            end
        end
        
        % Create column names with version names
        early_col_name = [version '_early'];
        late_col_name = [version '_late'];
        
        % Add data with version-specific column names
        comparison_table.(early_col_name) = sim_data_early;
        comparison_table.(late_col_name) = sim_data_late;
    end
end

function output_txt = customDataCursor(obj, event_obj, foi_grid, unaware_grid, scores)
    try
        % Get the position from the data cursor
        pos = get(event_obj, 'Position');
        
        % Find the closest FOI and unaware values using minimum distance
        [~, foi_idx] = min(abs(foi_grid(1,:) - pos(1)));
        [~, unaware_idx] = min(abs(unaware_grid(:,1) - pos(2)));
        
        % Get the score at the closest point
        score = scores(unaware_idx, foi_idx);
        
        % Format the output text
        output_txt = {['FOI: ', num2str(foi_grid(1,foi_idx), '%.3f')], ...
                     ['Unaware: ', num2str(unaware_grid(unaware_idx,1), '%.0f')], ...
                     ['Score: ', num2str(score, '%.4f')]};
    catch
        % If any error occurs, return a default message
        output_txt = {'Unable to display data', 'Please try another point'};
    end
end

function [metrics_struct, overall_score] = calculate_metrics(cal_data, sim_data, phase)
    % Compute all calibration fit metrics for a (cal_data, sim_data) pair.
    %
    % Metrics (all in the struct, normalized to ~[0,1] unless noted):
    %   raw_ratio       : mean(sim)/mean(cal)  — for eligibility check, not scored
    %   trend           : Pearson correlation [-1 to 1]
    %   magnitude       : 1/(1+|ratio-1|) [0 to 1]
    %   rmse            : 1 - RMSE/range(cal) [0 to 1, range-normalized]
    %   direction_match : prop. of consecutive months with matching direction [0 to 1]
    %   peak            : peak-month alignment [0 to 1]
    %   stability       : detrended Pearson correlation [-1 to 1]
    %
    % Scoring weights (sum to 1.0):
    %   trend=0.30, magnitude=0.15, rmse=0.25, direction=0.10, peak=0.10, stability=0.10
    
    % Compute full-series metrics (used for Phase 1 scoring and stored in struct)
    metrics_struct = compute_period_scores(cal_data, sim_data);
    
    % Scoring weights — adjust here if you want to change relative importance
    w_trend = 0.30; w_magnitude = 0.15; w_rmse = 0.25;
    w_direction = 0.10; w_peak = 0.10; w_stability = 0.10;
    % Sanity check: weights must sum to 1.0
    assert(abs(w_trend+w_magnitude+w_rmse+w_direction+w_peak+w_stability - 1.0) < 1e-9, ...
           'Scoring weights must sum to 1.0');
    
    if phase == 2
        % Phase 2: apply 30/70 period weighting to ALL metrics consistently.
        % Phase 1 window (2013-2018) = 72 months → 30% weight.
        % Phase 2 window (2019-2023) = remaining months → 70% weight.
        % This prevents a model that fits only 2013-2018 from being top-ranked.
        split = min(6 * 12, length(cal_data));  % 6 years × 12 months = 72
        
        m_e = compute_period_scores(cal_data(1:split),       sim_data(1:split));
        m_l = compute_period_scores(cal_data(split+1:end),   sim_data(split+1:end));
        
        w_p1 = 0.30; w_p2 = 0.70;  % Period weights
        
        trend_w     = w_p1 * m_e.trend           + w_p2 * m_l.trend;
        magnitude_w = w_p1 * m_e.magnitude        + w_p2 * m_l.magnitude;
        rmse_w      = w_p1 * m_e.rmse             + w_p2 * m_l.rmse;
        direction_w = w_p1 * m_e.direction_match  + w_p2 * m_l.direction_match;
        peak_w      = w_p1 * m_e.peak             + w_p2 * m_l.peak;
        stability_w = w_p1 * m_e.stability        + w_p2 * m_l.stability;
        
        overall_score = w_trend     * trend_w     + ...
                        w_magnitude * magnitude_w  + ...
                        w_rmse      * rmse_w       + ...
                        w_direction * direction_w  + ...
                        w_peak      * peak_w       + ...
                        w_stability * stability_w;
    else
        % Phase 1: uniform weighting over full time series
        overall_score = w_trend     * metrics_struct.trend           + ...
                        w_magnitude * metrics_struct.magnitude        + ...
                        w_rmse      * metrics_struct.rmse             + ...
                        w_direction * metrics_struct.direction_match  + ...
                        w_peak      * metrics_struct.peak             + ...
                        w_stability * metrics_struct.stability;
    end
end

function s = compute_period_scores(cal_sub, sim_sub)
    % Compute individual metric scores for a (sub-)period of the time series.
    % Called by calculate_metrics for both full-series and period-specific scoring.
    %
    % Returns struct s with fields:
    %   raw_ratio, trend, magnitude, rmse, direction_match, peak, stability
    
    if isempty(cal_sub) || length(cal_sub) < 2
        % Degenerate sub-period: return neutral/zero scores
        s.raw_ratio      = 1;
        s.trend          = 0;
        s.magnitude      = 0;
        s.rmse           = 0;
        s.direction_match = 0.5;
        s.peak           = 1;
        s.stability      = 0;
        return;
    end
    
    % 1. Raw magnitude ratio (not a score; stored for eligibility check)
    s.raw_ratio = mean(sim_sub) / mean(cal_sub);
    
    % 2. Trend correlation [-1 to 1]
    s.trend = corr(cal_sub, sim_sub);
    
    % 3. Magnitude score [0 to 1]: symmetric penalty around ratio=1
    s.magnitude = 1 / (1 + abs(1 - s.raw_ratio));
    
    % 4. Range-normalized RMSE score [0 to 1]
    % Using range instead of max: robust to a single spike in the calibration series.
    % A model that fits a constant series of 100 is not penalized for being off by
    % 5 counts; a model that misses a 200-count peak by 50 is appropriately penalized.
    cal_range = max(cal_sub) - min(cal_sub);
    if cal_range < eps
        cal_range = max(abs(cal_sub));  % Fallback for near-constant series
    end
    raw_rmse = sqrt(mean((sim_sub - cal_sub).^2));
    s.rmse = max(0, 1 - (raw_rmse / cal_range));
    
    % 5. Direction match [0 to 1]
    % Proportion of consecutive month-pairs where sim and cal change in the same
    % direction (both up, both down, or both flat). More interpretable than
    % autocorrelation similarity: directly answers "does the model track rises
    % and falls in the data?"
    cal_diff = diff(cal_sub);
    sim_diff = diff(sim_sub);
    s.direction_match = mean(sign(cal_diff) == sign(sim_diff));
    
    % 6. Peak-month alignment [0 to 1]
    [~, cal_peak] = max(cal_sub);
    [~, sim_peak] = max(sim_sub);
    s.peak = 1 - abs(cal_peak - sim_peak) / length(cal_sub);
    
    % 7. Trend stability: detrended Pearson correlation [-1 to 1]
    % Measures whether cyclical patterns around the trend match, independent of
    % overall slope. Good for catching models that drift but have correct seasonality.
    if length(cal_sub) > 2
        s.stability = corr(detrend(cal_sub), detrend(sim_sub));
    else
        d_cal = cal_sub(end) - cal_sub(1);
        d_sim = sim_sub(end) - sim_sub(1);
        if d_cal * d_sim > 0;      s.stability =  1;
        elseif d_cal * d_sim < 0;  s.stability = -1;
        else;                      s.stability =  0;
        end
    end
end
