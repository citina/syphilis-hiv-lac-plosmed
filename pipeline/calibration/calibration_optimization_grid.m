%% calibration_optimization_grid.m
% Purpose: Calibrate FOI and initial unaware population via diagonal sweep search.
% Usage: Run script to find optimal combination of FOI and initial unaware values.
% Input:
%   - pipeline/simulation/SY_ShellScript.m configuration
%   - data/inputs/calibration_targets/calibration_sy_aware_monthly.csv
%   - data/inputs/initial_population/init_pop_April_updated.csv
%
% Example run — concrete walkthrough
%   Settings: min_foi=0.080, max_foi=0.090, coarse_num_foi=11, coarse_num_unaware=5,
%             min_unaware=600, max_unaware=1000
%   Derived:  coarse_foi=[0.080,0.081,...,0.090],  coarse_unaware=[600,700,800,900,1000]
%
%   Diagonal Sweep (full runs, num_iterations each, checkpoint_phase0.mat)
%     FOIs processed alternating from both ends: [0.090, 0.080, 0.089, 0.081, 0.088, ...]
%     Upper-half FOI → sweep unaware low→high (expect in-range at low unaware)
%     Lower-half FOI → sweep unaware high→low (expect in-range at high unaware)
%     Rule: continue while BOTH criteria pass; stop on first failure.
%       mag_ratio  = mean(sim annual) / mean(emp annual)  ∈ [0.6, 1.4]
%       trend_corr = Pearson r of annual series           >= 0.0
%     If the very first unaware step fails → FOI is pruned (no pairs collected).
%
%     FOI=0.090  [unaware low→high]  (upper half)
%       step 1: unaware=600,  mag_ratio=0.42  → [SKIP: mag < 0.6]  (not in range yet, continue)
%       step 2: unaware=700,  mag_ratio=0.92  trend_corr= 0.85  [IN ] → collect
%       step 3: unaware=800,  mag_ratio=1.10  trend_corr= 0.82  [IN ] → collect
%       step 4: unaware=900,  mag_ratio=1.48  → [STOP: mag > 1.4]  (past range, stop)
%       Collected: (0.090, 700), (0.090, 800)
%
%     FOI=0.080  [unaware high→low]  (lower half)
%       step 1: unaware=1000, mag_ratio=1.55  → [SKIP: mag > 1.4]  (not in range yet, continue)
%       step 2: unaware=900,  mag_ratio=0.88  trend_corr= 0.71  [IN ] → collect
%       step 3: unaware=800,  mag_ratio=0.75  trend_corr= 0.65  [IN ] → collect
%       step 4: unaware=700,  mag_ratio=0.55  → [STOP: mag < 0.6]  (past range, stop)
%       Collected: (0.080, 900), (0.080, 800)
%
%     FOI=0.089  [unaware low→high]  (upper half; trend failure example)
%       step 1: unaware=600,  mag_ratio=0.85  trend_corr=-0.10  [OUT: trend < 0]  (continue)
%       step 2: unaware=700,  mag_ratio=1.05  trend_corr= 0.76  [IN ] → collect
%       step 3: unaware=800,  mag_ratio=1.48  → [STOP: mag > 1.4]
%       Collected: (0.089, 700)
%
%     FOI=0.085  [unaware low→high]  (upper half; pruned example)
%       step 1: unaware=600,  mag_ratio=1.60  → [STOP: mag > 1.4]  (overshoots at first step)
%       Collected: nothing → pruned
%
%     (remaining FOIs follow the same pattern → diagonal band of in-range pairs)
%
%   Final output files (in <output_dir>/):
%     Final_score_grid.csv/.png/.fig — full coarse FOI×unaware heatmap
%                                      (tested cells colored by score, untested grey)
%     calibration_scatter.png/.fig   — in-range vs out-of-range runs colored by score
%     run_log.csv                    — all sweep steps with mag_ratio, trend_corr, in_rng
%     top_combinations.mat           — top 30% combinations {foi, unaware, score}
%     checkpoint_phase0.mat          — all_versions, run_log, n_full_runs
%
%   Example Final_score_grid.csv — diagonal pattern  (rows = FOI, cols = unaware):
%     Coarse grid: 11 FOI × 5 unaware = 55 cells total.
%     Only the diagonal in-range pairs from the sweep are evaluated.
%     High FOI pairs with low unaware; low FOI pairs with high unaware.
%
%     FOI \ Unaware |  600  |  700  |  800  |  900  | 1000
%     --------------|-------|-------|-------|-------|------
%           0.080   |       |       |       | 0.298 | 0.241   ← low FOI, high unaware
%           0.081   |       |       | 0.401 | 0.388 | 0.312
%           0.082   |       |       | 0.571 | 0.498 |
%           0.083   |       |       | 0.634 | 0.578 |
%           0.084   |       |       | 0.712 |       |
%           0.085   |       |       |       |       |         ← pruned (first step out)
%           0.086   |       | 0.801 | 0.768 |       |
%           0.087   |       | 0.843 | 0.799 |       |         ← best
%           0.088   | 0.698 | 0.734 | 0.751 |       |
%           0.089   | 0.645 | 0.714 |       |       |
%           0.090   | 0.712 | 0.768 |       |       |         ← high FOI, low unaware
%
%     Grey cells = never tested (out-of-range stopped the sweep before reaching them).
%     (Exact scores are illustrative; values depend on simulation output.)
%
% Search modes:
%   'adaptive'    - Diagonal sweep: each FOI tested until first out-of-range unaware.
%                   Produces a diagonal band of calibrated pairs. Default.
%   'coarse_fine' - Run all coarse grid combinations, then refine around top-K.
%   'full'        - Exhaustive rectangular grid search.
%
% Adaptive mode algorithm:
%   FOI values are processed alternating from both ends toward the middle.
%   Upper-half FOI sweep unaware from min_unaware upward; lower-half FOI sweep
%   from max_unaware downward — starting from the corner most likely to be in-range.
%
%   Two metrics are computed from every full simulation run:
%     mag_ratio  = mean(sim annual) / mean(emp annual)
%                  Within ±40% of 1.0 → [screen_mag_min, screen_mag_max].
%                  Higher unaware → higher sim counts (monotone).
%     trend_corr = Pearson correlation of sim vs emp annual series.
%                  Must be >= screen_trend_min (0.0 = same direction).
%
%   Per-step decision (mag_ratio is monotone with unaware, trend_corr is not):
%     SKIP  — mag_ratio hasn't entered the feasible range yet (too low for upper-half
%             FOI, too high for lower-half FOI). Run collected but not kept; continue.
%     IN    — mag_ratio ∈ [min, max] AND trend_corr ≥ screen_trend_min. Pair collected.
%             (trend failure alone gives OUT but does NOT stop; next unaware may recover.)
%     STOP  — mag_ratio has exited the feasible range on the far side (too high for
%             upper-half FOI, too low for lower-half FOI). Sweep stops immediately.
%   A FOI is "pruned" if it collects 0 in-range pairs after exhausting the sweep
%   (e.g. STOP triggered before any IN was seen).

%% Initialize Environment
workflow_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(workflow_dir));
addpath(fullfile(project_root, 'pipeline'));
clear all
close all
clear
clc

paths = setup_project();

% Set calibration flags
is_calibration = true;
is_phase1 = true;  % Flag to indicate if this is phase 1 (6-year) or phase 2 (full period)

%% Configuration
config = struct(...
    'workingDir', paths.root, ...
    'dataDirHeader', paths.runs, ...
    'inputWorkbook', paths.inputWorkbook, ...
    'paths', paths, ...
    'base_seed', 12345, ...
    'num_iterations', 1, ...
    'T', 6, ...
    'sy_foi_phase1', 0, ...      % Updated during optimization
    'sy_foi_phase2', 0, ...      % Updated during optimization
    'scenarios', 0, ...
    'is_calibration', true, ...
    'interventionStart_yr', 2027, ...
    'flags', struct(...
        'hivOn', 1, ...
        'hivPrEPOn', 1, ...
        'agingOn', 1, ...
        'pehOn', 1, ...
        'methOn', 1, ...
        'dpOn', 1 ...
    ));

% top % of combinations to save for phase 2
top_percent = 30;

% Search strategy
search_mode = 'adaptive';  % 'adaptive' (default), 'coarse_fine', or 'full'

% Used only by 'coarse_fine' and 'full' corner-skip logic
skip_extreme_corners = true;

%% Grid Parameters
% Feasible ranges centered around the known base-case: foi=0.087, unaware=850.
%
% coarse_num_foi:    number of FOI values in the diagonal sweep.
% coarse_num_unaware: number of unaware values on the sweep axis (per FOI, at most this
%                    many steps are tested — stops earlier on first out-of-range result).
% num_points / num_unaware_points: used by 'full' mode only.
% screen_mag_min/max: mag_ratio bounds — [0.6, 1.4] = within ±40% of empirical level.
% screen_trend_min:   minimum Pearson correlation of annual series (0.0 = same direction).
% ---------------------------------------------------------------------------
% Wall-time budget guide (adaptive mode):
%   Benchmark (observed): ~2 min per run (num_iterations=15, T=6 yrs).
%
%   Typical run (11 FOI, 5 unaware steps, diagonal band):
%     Best case (each FOI finds in-range at step 1 then exits at step 2):
%       11 FOI × ~2 steps = ~22 runs @ 2 min = ~44 min
%     Typical (each FOI finds 2-3 in-range then 1 exit):
%       11 FOI × ~4 steps = ~44 runs @ 2 min = ~88 min ≈ 1.5 hrs
%     Worst (no FOI pruned, all 5 unaware steps per FOI tried):
%       11 FOI × 5 steps  = 55 runs @ 2 min = ~110 min ≈ 2 hrs
%
%   To reduce runtime: lower coarse_num_unaware (e.g. 3 → max 33 runs ≈ 1 hr)
%                   or lower num_iterations.
% ---------------------------------------------------------------------------
grid_params = struct(...
    'min_foi', 0.082, ...              % (base case: 0.087)
    'max_foi', 0.092, ...              % (base case: 0.087)
    'num_points', 11, ...             % FOI grid points for 'full' mode only
    'min_unaware', 700, ...           % (base case: 850)
    'max_unaware', 1200, ...          % (base case: 850)
    'num_unaware_points', 11, ...      % Unaware grid points for 'full' mode only
    'coarse_num_foi', 11, ...         % FOI diagonal sweep grid: [0.080, 0.081, ..., 0.090]
    'coarse_num_unaware', 5, ...      % Max unaware steps per FOI in diagonal sweep
    'screen_mag_min',   0.6, ...      % Stop sweep if mag_ratio < this (too few cases)
    'screen_mag_max',   1.4, ...      % Stop sweep if mag_ratio > this (too many cases)
    'screen_trend_min', 0.0, ...      % Stop sweep if trend_corr < this (wrong direction)
    'num_best_for_fine', 3, ...       % coarse_fine mode: top-K coarse results to refine
    'fine_points_around_best', 3);    % coarse_fine mode: points per axis in fine grid

%% Test mode — set to true for a quick end-to-end smoke test before HPC submission.
% Overrides iterations and grid to the absolute minimum so a full pass completes
% in a few minutes locally.  Results are not meaningful; purpose is to confirm
% the code runs without errors.
test_mode = false;
if test_mode
    fprintf('\n[TEST MODE] Overriding to 1-iteration, 2-point grid.\n\n');
    config.num_iterations          = 1;
    config.T                       = 6;
    grid_params.coarse_num_foi     = 5;   % 5 FOI values: [0.080, 0.082, 0.085, 0.087, 0.090]
    grid_params.coarse_num_unaware = 5;   % 3 unaware steps max per FOI: [600, 800, 1000]
    % Disable screening to avoid noisy pruning with just 1 iteration
    grid_params.screen_mag_min   = 0.6;
    grid_params.screen_mag_max   = 1.4;
    grid_params.screen_trend_min = 0;
end

%% Helper: corner-skip for 'full' and 'coarse_fine' modes (not used by adaptive)
should_skip_corner = @(foi, unaware, foi_vals, unaw_vals) ...
    (skip_extreme_corners && ...
     ((foi <= foi_vals(1) && unaware <= unaw_vals(1)) || ...   % low-low: under-predict
      (foi >= foi_vals(end) && unaware >= unaw_vals(end))));   % high-high: over-predict

%% Pre-compute grid arrays (used as reference by all modes)
% All FOI arrays are rounded to 3 decimal places so that version names
% (built with %.3f) are always a lossless representation of the FOI value.
grid_foi_values  = round(linspace(grid_params.min_foi, grid_params.max_foi, grid_params.num_points), 3);
unaware_values   = linspace(grid_params.min_unaware, grid_params.max_unaware, grid_params.num_unaware_points);
coarse_foi       = round(linspace(grid_params.min_foi, grid_params.max_foi, grid_params.coarse_num_foi), 3);
coarse_unaware   = linspace(grid_params.min_unaware, grid_params.max_unaware, grid_params.coarse_num_unaware);

% Fine step sizes: used by 'coarse_fine' mode for the fine refinement grid.
% Not used by 'adaptive' or 'full' modes.
fine_step_foi  = (grid_params.max_foi  - grid_params.min_foi)  / max(1, grid_params.coarse_num_foi  - 1);
fine_step_unaw = (grid_params.max_unaware - grid_params.min_unaware) / max(1, grid_params.coarse_num_unaware - 1);

fprintf('Starting 2D calibration search...\n');
fprintf('Search mode: %s\n', search_mode);

%% Load initial population and compute proportions
init_pop_file = paths.baseInitialPopulation;
data = readtable(init_pop_file);
data.row_idx = (1:height(data))';
data_aware     = data(data.sy_status == 1 | data.sy_status == 2, :);
data_aware     = data_aware(data_aware.sy_aware == 1, :);
aware_indices  = data_aware.row_idx;
data_remaining = data(~ismember(data.row_idx, aware_indices), :);
data_aware.row_idx    = [];
data_remaining.row_idx = [];
[prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW] = ...
    init_pop_utils.calculate_unaware_proportions(data_aware);

%% Load empirical calibration data and pre-compute screen references — ONCE
% emp_refs is passed into every Phase 0 screen call; the CSV is NOT re-read
% inside the sweep loop. Only new_aware_early_total is used for screening.
emp_monthly = readtable(paths.calibrationMonthly);
emp_refs = compute_empirical_refs(emp_monthly);
clear emp_monthly;   % release memory; all needed stats are in emp_refs
fprintf('Empirical refs: mean_annual = %.2f cases/month over %d calibration years\n', ...
    emp_refs.mean_annual, emp_refs.n_cal_years);

%% Cache tally_info.csv in config so hiv_shellMod does not re-read it every iteration
% Without caching: 220 readtable calls for 44 screen runs × 5 iters (expensive on HPC NFS).
tally_info_table = readtable(paths.tallyInfoFile);
config.tally_info        = tally_info_table;
% Minimal columns kept in calibration-mode Tally files.
% new_aware_late_total is needed by calibration_analysis even though screening
% uses only early syphilis; month is needed for monthly comparison tables.
config.cal_tally_headers = {'year', 'month', 'new_aware_early_total', 'new_aware_late_total'};
clear tally_info_table;

%% Create timestamped output directory
timestamp  = char(datetime('now', 'Format', 'MMdd_HHmm'));
% Use an absolute path so callers can launch the workflow from any directory.
output_dir = fullfile(paths.calibrationResults, ['phase1_cali_' timestamp]);
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

%% Helper: get or create initial population file (closure over data_aware etc.)
get_init_pop = @(unaw) get_or_create_init_pop(config.workingDir, data_aware, data_remaining, ...
    unaw, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW);

%% Counters and run log (used by adaptive mode; harmless for other modes)
run_log = struct('foi', {}, 'unaware', {}, 'mag_ratio', {}, 'trend_corr', {}, 'in_rng', {});
n_full_runs = 0;

%% ========================================================================
% Main search
% ========================================================================

if strcmp(search_mode, 'adaptive')
    % --------------------------------------------------------------------
    % Phase 0: Corner Sweep — joint FOI + Unaware screen
    % Process FOI values alternating from both ends toward the middle:
    %   [highest, lowest, 2nd-highest, 2nd-lowest, ...]
    % Upper-half FOI: sweep unaware from min_unaware upward.
    % Lower-half FOI: sweep unaware from max_unaware downward.
    % At each step two metrics are checked:
    %   mag_ratio  = mean(sim annual) / mean(emp annual)  → within [screen_mag_min, screen_mag_max]
    %   trend_corr = Pearson r of annual series           → >= screen_trend_min
    % Both must pass for a (FOI, unaware) point to be "in range".
    % Fatal pruning uses mag_ratio only (monotone with unaware).
    % --------------------------------------------------------------------
    n_foi      = grid_params.coarse_num_foi;
    foi_sorted = sort(coarse_foi);   % ascending

    % Build alternating sweep order: [highest, lowest, 2nd-highest, 2nd-lowest, ...]
    foi_sweep_order = zeros(1, n_foi);
    lo_ptr = 1; hi_ptr = n_foi;
    for k = 1:n_foi
        if mod(k, 2) == 1
            foi_sweep_order(k) = foi_sorted(hi_ptr); hi_ptr = hi_ptr - 1;
        else
            foi_sweep_order(k) = foi_sorted(lo_ptr); lo_ptr = lo_ptr + 1;
        end
    end

    % Coarse unaware pool for the sweep (ascending and descending)
    sweep_unaw_asc  = round(linspace(grid_params.min_unaware, grid_params.max_unaware, ...
                                      grid_params.coarse_num_unaware));
    sweep_unaw_desc = fliplr(sweep_unaw_asc);

    % Upper-half FOI (rank > n_foi/2 in sorted list) → sweep ascending (start low unaware)
    % Lower-half FOI (rank <= n_foi/2)                → sweep descending (start high unaware)
    foi_rank_in_sorted = zeros(1, n_foi);
    for k = 1:n_foi
        foi_rank_in_sorted(k) = find(abs(foi_sorted - foi_sweep_order(k)) < 1e-9, 1);
    end
    foi_is_upper = foi_rank_in_sorted > n_foi / 2;

    % Collect all in-range (foi, unaware) runs from the sweep.
    % These feed directly into final calibration_analysis.
    all_versions  = {};
    all_foi_list  = [];
    all_unaw_list = [];
    pruned_foi    = [];   % FOIs whose very first unaware step was out-of-range
    % SKIP runs: mag_ratio not yet in range — still a full run, score reported separately.
    skip_versions  = {};
    skip_foi_list  = [];
    skip_unaw_list = [];

    fprintf('\n--- Phase 0: Diagonal Sweep (%d FOI, up to %d unaware steps each) ---\n', ...
        n_foi, grid_params.coarse_num_unaware);
    fprintf('Sweep order: [%s]\n', ...
        strjoin(arrayfun(@(x) sprintf('%.3f', x), foi_sweep_order, 'UniformOutput', false), ', '));

    for k = 1:n_foi
        current_foi = foi_sweep_order(k);
        is_upper    = foi_is_upper(k);

        if is_upper
            unaw_seq  = sweep_unaw_asc;
            dir_label = 'unaware low->high';
        else
            unaw_seq  = sweep_unaw_desc;
            dir_label = 'unaware high->low';
        end

        fprintf('\n  FOI=%.3f [%s]:\n', current_foi, dir_label);

        n_foi_collected = 0;   % count of in-range runs added for this FOI

        for s = 1:length(unaw_seq)
            unaw = unaw_seq(s);
            initialPopFile = get_init_pop(unaw);
            ver_name = run_one_simulation(config, current_foi, unaw, initialPopFile);
            sm = compute_screen_metrics(ver_name, emp_refs, config.dataDirHeader);
            n_full_runs = n_full_runs + 1;

            mr = sm.mag_ratio;
            tc = sm.trend_corr;

            % Directional stop: mag_ratio is monotone with unaware, so once it
            % overshoots the far bound it will only get worse. Stop immediately.
            %   Upper-half FOI (sweep low→high unaware): stop when mag > max
            %   Lower-half FOI (sweep high→low unaware): stop when mag < min
            if is_upper && ~isnan(mr) && mr > grid_params.screen_mag_max
                in_rng = false;
                run_log(end+1) = struct('foi', current_foi, 'unaware', unaw, ...
                    'mag_ratio', mr, 'trend_corr', tc, 'in_rng', false);
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [STOP: mag > %.2f]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'), grid_params.screen_mag_max);
                break;
            elseif ~is_upper && ~isnan(mr) && mr < grid_params.screen_mag_min
                in_rng = false;
                run_log(end+1) = struct('foi', current_foi, 'unaware', unaw, ...
                    'mag_ratio', mr, 'trend_corr', tc, 'in_rng', false);
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [STOP: mag < %.2f]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'), grid_params.screen_mag_min);
                break;
            end

            % Directional skip: mag_ratio hasn't entered the range yet.
            % Continue sweeping — next step will have a higher (or lower) unaware.
            %   Upper-half FOI: mag < min → not there yet, keep going up
            %   Lower-half FOI: mag > max → not there yet, keep going down
            if is_upper && ~isnan(mr) && mr < grid_params.screen_mag_min
                in_rng = false;
                run_log(end+1) = struct('foi', current_foi, 'unaware', unaw, ...
                    'mag_ratio', mr, 'trend_corr', tc, 'in_rng', false);
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [SKIP: mag < %.2f]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'), grid_params.screen_mag_min);
                if ~ismember(ver_name, skip_versions)
                    skip_versions{end+1}  = ver_name;
                    skip_foi_list(end+1)  = current_foi;
                    skip_unaw_list(end+1) = unaw;
                end
                continue;
            elseif ~is_upper && ~isnan(mr) && mr > grid_params.screen_mag_max
                in_rng = false;
                run_log(end+1) = struct('foi', current_foi, 'unaware', unaw, ...
                    'mag_ratio', mr, 'trend_corr', tc, 'in_rng', false);
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [SKIP: mag > %.2f]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'), grid_params.screen_mag_max);
                if ~ismember(ver_name, skip_versions)
                    skip_versions{end+1}  = ver_name;
                    skip_foi_list(end+1)  = current_foi;
                    skip_unaw_list(end+1) = unaw;
                end
                continue;
            end

            % mag_ratio is within [screen_mag_min, screen_mag_max].
            % Also require trend_corr to confirm the simulation direction is correct.
            trend_ok = ~isnan(tc) && tc >= grid_params.screen_trend_min;
            in_rng   = trend_ok;

            run_log(end+1) = struct('foi', current_foi, 'unaware', unaw, ...
                'mag_ratio', mr, 'trend_corr', tc, 'in_rng', in_rng);

            if in_rng
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [IN ]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'));
                if ~ismember(ver_name, all_versions)
                    all_versions{end+1}  = ver_name;
                    all_foi_list(end+1)  = current_foi;
                    all_unaw_list(end+1) = unaw;
                end
                n_foi_collected = n_foi_collected + 1;
            else
                fprintf('    step %d: unaware=%4d  mag_ratio=%-6s  trend_corr=%-6s  [OUT: trend < %.2f]\n', ...
                    s, unaw, num2str(mr, '%.3f'), num2str(tc, '%.3f'), grid_params.screen_trend_min);
                % trend_corr failure alone does not stop the sweep —
                % a neighbouring unaware value may recover the correct trend.
            end
        end

        if n_foi_collected == 0
            pruned_foi(end+1) = current_foi;
            fprintf('    -> Pruned: no in-range pairs collected\n');
        else
            fprintf('    -> Done: %d in-range pair(s) collected\n', n_foi_collected);
        end
    end

    fprintf('\nPhase 0 complete: %d full runs, %d in-range pairs, %d FOIs pruned\n', ...
        n_full_runs, length(all_versions), length(pruned_foi));

    % ---- Checkpoint ----
    save(fullfile(output_dir, 'checkpoint_phase0.mat'), ...
        'all_versions', 'all_foi_list', 'all_unaw_list', ...
        'skip_versions', 'skip_foi_list', 'skip_unaw_list', ...
        'pruned_foi', 'run_log', 'n_full_runs');
    fprintf('[checkpoint] Saved -> %s/checkpoint_phase0.mat\n', output_dir);

    if isempty(all_versions)
        error(['No in-range (foi, unaware) pairs found. ' ...
               'All FOI values were pruned on the first step. Try relaxing screen thresholds.']);
    end

    use_irregular_grid = true;

elseif strcmp(search_mode, 'coarse_fine')
    %% --------------------------------------------------------------------
    %% Coarse-to-fine: Pass 1 — coarse grid
    %% --------------------------------------------------------------------
    coarse_versions  = {};
    coarse_foi_list  = [];
    coarse_unaw_list = [];
    fprintf('\n--- Pass 1 (coarse): %d x %d combinations ---\n', ...
        grid_params.coarse_num_foi, grid_params.coarse_num_unaware);

    for unaware_idx = 1:grid_params.coarse_num_unaware
        current_unaware = round(coarse_unaware(unaware_idx));
        initialPopFile  = get_init_pop(current_unaware);
        for foi_idx = 1:grid_params.coarse_num_foi
            current_foi = coarse_foi(foi_idx);
            if should_skip_corner(current_foi, current_unaware, coarse_foi, coarse_unaware)
                continue;
            end
            ver_name = run_one_simulation(config, current_foi, current_unaware, initialPopFile);
            coarse_versions{end+1}  = ver_name;
            coarse_foi_list(end+1)  = current_foi;
            coarse_unaw_list(end+1) = current_unaware;
            n_full_runs = n_full_runs + 1;
        end
    end
    if isempty(coarse_versions)
        error('No coarse runs. Try search_mode=''full'' or disable skip_extreme_corners.');
    end
    coarse_dir = [output_dir '_coarse'];
    if ~exist(coarse_dir, 'dir'), mkdir(coarse_dir); end
    [coarse_metrics] = calibration_analysis(coarse_versions, coarse_dir, 1);

    %% Pass 2 — fine refinement around top-K coarse results
    num_best   = min(grid_params.num_best_for_fine, length(coarse_versions));
    [~, score_order] = sort(coarse_metrics.overall_score, 'descend');
    best_indices = score_order(1:num_best);

    fine_pairs = [];
    for k = 1:num_best
        best_foi  = coarse_foi_list(best_indices(k));
        best_unaw = coarse_unaw_list(best_indices(k));
        f_foi = linspace(max(grid_params.min_foi, best_foi - fine_step_foi), ...
                         min(grid_params.max_foi, best_foi + fine_step_foi), ...
                         grid_params.fine_points_around_best);
        f_unw = linspace(max(grid_params.min_unaware, best_unaw - fine_step_unaw), ...
                         min(grid_params.max_unaware, best_unaw + fine_step_unaw), ...
                         grid_params.fine_points_around_best);
        for u = 1:length(f_unw)
            for f = 1:length(f_foi)
                fine_pairs(end+1, 1) = f_foi(f);
                fine_pairs(end,   2) = f_unw(u);
            end
        end
    end
    if ~isempty(fine_pairs)
        fine_pairs = round(fine_pairs, 3);
        [~, uq] = unique(fine_pairs, 'rows');
        fine_pairs = fine_pairs(sort(uq), :);
    end
    fprintf('\n--- Pass 2 (fine): %d unique points around top-%d coarse results ---\n', ...
        size(fine_pairs, 1), num_best);

    all_versions = coarse_versions;
    for i = 1:size(fine_pairs, 1)
        current_foi     = fine_pairs(i, 1);
        current_unaware = round(fine_pairs(i, 2));
        if any(abs(coarse_foi_list - current_foi) < 1e-4 & abs(coarse_unaw_list - current_unaware) < 1)
            continue;
        end
        initialPopFile = get_init_pop(current_unaware);
        ver_name = run_one_simulation(config, current_foi, current_unaware, initialPopFile);
        if ~ismember(ver_name, all_versions)
            all_versions{end+1} = ver_name;
            n_full_runs = n_full_runs + 1;
        end
    end
    use_irregular_grid = true;

else
    %% --------------------------------------------------------------------
    %% Full grid search
    %% --------------------------------------------------------------------
    all_versions = {};
    fprintf('\n--- Full grid: %d x %d combinations ---\n', ...
        grid_params.num_points, grid_params.num_unaware_points);
    for unaware_idx = 1:grid_params.num_unaware_points
        current_unaware = round(unaware_values(unaware_idx));
        initialPopFile  = get_init_pop(current_unaware);
        fprintf('\nTesting Unaware = %.0f (%d/%d)\n', ...
            current_unaware, unaware_idx, grid_params.num_unaware_points);
        for foi_idx = 1:grid_params.num_points
            current_foi = grid_foi_values(foi_idx);
            if should_skip_corner(current_foi, current_unaware, grid_foi_values, unaware_values)
                continue;
            end
            ver_name = run_one_simulation(config, current_foi, current_unaware, initialPopFile);
            all_versions{end+1} = ver_name;
            n_full_runs = n_full_runs + 1;
        end
    end
    use_irregular_grid = false;
end

%% ========================================================================
%% Final Scoring: calibration_analysis on all evaluated versions (in-range + SKIP)
%% ========================================================================
all_scored_versions = [all_versions, skip_versions];
all_scored_foi      = [all_foi_list,  skip_foi_list];
all_scored_unaw     = [all_unaw_list, skip_unaw_list];

fprintf('\nCalculating final metrics for all %d versions (%d in-range + %d SKIP)...\n', ...
    length(all_scored_versions), length(all_versions), length(skip_versions));
[metrics] = calibration_analysis(all_scored_versions, output_dir, 1);

%% Build all_combinations struct (foi, unaware, score per version)
all_combinations = struct();
for i = 1:length(all_scored_versions)
    [parsed_foi, parsed_unaw] = parse_version_foi_unaware(all_scored_versions{i});
    all_combinations(i).foi      = parsed_foi;
    all_combinations(i).unaware  = parsed_unaw;
    all_combinations(i).score    = metrics.overall_score(i);
    all_combinations(i).in_range = i <= length(all_versions);  % true = in-range, false = SKIP
end

%% Final score grid — full coarse grid axes so untested cells show as grey
save_score_grid([all_combinations.foi], [all_combinations.unaware], ...
    [all_combinations.score], output_dir, 'Final', coarse_foi, coarse_unaware);

%% Find best combination (from in-range pairs only; SKIP runs excluded)
if use_irregular_grid
    inrange_mask = [all_combinations.in_range];
    if ~any(inrange_mask)
        inrange_mask = true(1, length(all_combinations));  % fallback: use all
    end
    inrange_combos = all_combinations(inrange_mask);
    [best_score, best_idx] = max([inrange_combos.score]);
    best_foi     = inrange_combos(best_idx).foi;
    best_unaware = inrange_combos(best_idx).unaware;
else
    % Rectangular grid: rebuild scores matrix for heatmap
    scores = zeros(grid_params.num_unaware_points, grid_params.num_points);
    run_idx = 0;
    for unaware_idx = 1:grid_params.num_unaware_points
        for foi_idx = 1:grid_params.num_points
            if should_skip_corner(grid_foi_values(foi_idx), unaware_values(unaware_idx), ...
                    grid_foi_values, unaware_values)
                continue;
            end
            run_idx = run_idx + 1;
            scores(unaware_idx, foi_idx) = metrics.overall_score(run_idx);
        end
    end
    [best_score, best_idx] = max(scores(:));
    [best_unaware_idx, best_foi_idx] = ind2sub(size(scores), best_idx);
    best_foi     = grid_foi_values(best_foi_idx);
    best_unaware = unaware_values(best_unaware_idx);
end

%% ========================================================================
%% Scatter Plot (works for all modes)
%% ========================================================================
figure('Position', [100 100 820 600]);
hold on;

% SKIP runs — squares colored by score
skip_mask  = ~[all_combinations.in_range];
skip_valid = skip_mask & ~isnan([all_combinations.score]) & [all_combinations.score] >= 0;
if any(skip_valid)
    scatter([all_combinations(skip_valid).foi], [all_combinations(skip_valid).unaware], ...
        55, [all_combinations(skip_valid).score], 's', 'filled', ...
        'DisplayName', 'SKIP (mag out-of-range)');
end

% In-range evaluated points — circles colored by score
inrange_valid = [all_combinations.in_range] & ~isnan([all_combinations.score]) & ...
    [all_combinations.score] >= 0;
if any(inrange_valid)
    scatter([all_combinations(inrange_valid).foi], [all_combinations(inrange_valid).unaware], ...
        110, [all_combinations(inrange_valid).score], 'o', 'filled', ...
        'DisplayName', 'In-range (scored)');
end
colormap(parula);
cb = colorbar;
cb.Label.String = 'Calibration Score';

% Best combination marker
scatter(best_foi, best_unaware, 220, 'r', 'pentagram', 'filled', 'DisplayName', 'Best');

xlabel('Force of Infection (FOI)');
ylabel('Initial Unaware Early Syphilis Cases');
title(sprintf('Calibration Search — %s mode\nBest: FOI=%.3f, Unaware=%.0f, Score=%.4f', ...
    search_mode, best_foi, best_unaware, best_score));

legend('show', 'Location', 'northeast');
grid on;
saveas(gcf, fullfile(output_dir, 'calibration_scatter.png'));
saveas(gcf, fullfile(output_dir, 'calibration_scatter.fig'));

%% ========================================================================
%% Run log CSV (adaptive mode only)
%% ========================================================================
if strcmp(search_mode, 'adaptive') && ~isempty(run_log)
    run_table = struct2table(run_log);
    writetable(run_table, fullfile(output_dir, 'run_log.csv'));
    fprintf('\nRun log saved to %s/run_log.csv\n', output_dir);
end

%% ========================================================================
%% Save top combinations
%% ========================================================================
[~, sort_idx]       = sort([all_combinations.score], 'descend');
sorted_combinations = all_combinations(sort_idx);
num_to_keep         = min(length(sorted_combinations), ...
    max(3, ceil(length(sorted_combinations) * top_percent / 100)));
top_combinations    = sorted_combinations(1:num_to_keep);
save(fullfile(output_dir, 'top_combinations.mat'), 'top_combinations');

%% ========================================================================
%% Display final results
%% ========================================================================
if strcmp(search_mode, 'adaptive')
    fprintf('\n--- Adaptive Sweep Summary ---\n');
    naive_full_runs = grid_params.coarse_num_foi * grid_params.coarse_num_unaware;
    fprintf('Full runs: %d | In-range pairs: %d | FOIs pruned: %d\n', ...
        n_full_runs, length(all_versions), length(pruned_foi));
    fprintf('Estimated compute savings vs naive grid: %.0f%%\n', ...
        100 * max(0, 1 - n_full_runs / naive_full_runs));
end

fprintf('\n2D Calibration Search Results:\n');
fprintf('Best FOI value:           %.3f\n', best_foi);
fprintf('Best unaware value:       %.0f\n', best_unaware);
fprintf('Best calibration score:   %.4f\n', best_score);
fprintf('\nTop %d combinations:\n', num_to_keep);
for i = 1:length(top_combinations)
    fprintf('  %d: FOI=%.3f, Unaware=%.0f, Score=%.4f\n', i, ...
        top_combinations(i).foi, top_combinations(i).unaware, top_combinations(i).score);
end

%% ========================================================================
%% Cleanup: shut down parallel pool that was shared across all calibration runs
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

function ver_name = run_one_simulation(config, current_foi, current_unaware, initialPopFile)
    % Run a full simulation (config.num_iterations iterations). Skips if results exist.
    %
    % IMPORTANT – workspace scoping:
    %   SY_ShellScript is a *script*. When called from inside a function it runs
    %   in the function's LOCAL workspace, NOT the base workspace.
    %   Therefore we must set the variables SY_ShellScript expects (is_calibration,
    %   current_version, config, initialPopFile) as plain local variables here —
    %   NOT via assignin('base', ...) which would write to the wrong workspace.
    ver_name    = sprintf('S0_foi_%.3f_unaware_%.0f_phase1', current_foi, current_unaware);
    results_dir = fullfile(config.dataDirHeader, ver_name);
    avg_files   = dir(fullfile(results_dir, 'AvgTally_*'));
    if exist(results_dir, 'dir') && ~isempty(avg_files)
        fprintf('    [cached] %s\n', ver_name);
        return;
    end
    config.sy_foi_phase1 = current_foi;
    % Local variables visible to SY_ShellScript (script runs in this workspace)
    is_calibration  = true;           % prevents SY_ShellScript from doing clear all
    current_version = ver_name;       % version name used by SY_ShellScript
    % config and initialPopFile are already local variables from function signature
    SY_ShellScript;
    % config is a local copy (passed by value); caller's config is unaffected.
end


function sm = compute_screen_metrics(ver_name, emp_refs, dataDirHeader)
    % Compute cheap screening metrics from an AvgTally file.
    % Phase 0 uses ONLY new_aware_early_total (early syphilis diagnoses).
    % Late syphilis columns are intentionally excluded from screening.
    %
    % sm.mag_ratio   : mean(sim_annual) / mean(emp_annual)
    %                  Screening criterion: must be within ±40% of 1 → [0.6, 1.4].
    %                  Monotone with unaware: higher unaware → higher sim counts.
    %                  Used for directional pruning:
    %                    upper-half FOI: fatal if > screen_mag_max (too high even at min_unaware)
    %                    lower-half FOI: fatal if < screen_mag_min (too low  even at max_unaware)
    %
    % sm.trend_corr  : Pearson correlation of sim vs emp annual series (aligned by year index).
    %                  Screening criterion: must be >= screen_trend_min (e.g. 0.0).
    %                  Measures whether simulation and empirical move in the same direction
    %                  year-over-year, regardless of scale.
    %
    % dataDirHeader  : absolute path to results/runs (avoids relying on cwd)
    sm = struct('mag_ratio', NaN, 'trend_corr', NaN);

    avg_file = fullfile(dataDirHeader, ver_name, ['AvgTally_' ver_name '.csv']);
    if ~exist(avg_file, 'file'), return; end
    try
        sim_data = readtable(avg_file);
    catch
        return;
    end
    if ~ismember('year', sim_data.Properties.VariableNames) || ...
       ~ismember('new_aware_early_total', sim_data.Properties.VariableNames)
        warning('compute_screen_metrics: missing required columns in %s', ver_name);
        return;
    end
    sim_data = sim_data(:, {'year', 'new_aware_early_total'});

    sim_years = sort(unique(sim_data.year));
    n_sim = length(sim_years);
    if n_sim < 2, return; end

    % Annual means for sim
    sim_annual = zeros(n_sim, 1);
    for yi = 1:n_sim
        sim_annual(yi) = mean(sim_data.new_aware_early_total(sim_data.year == sim_years(yi)));
    end

    % Align to the shorter of sim/emp series
    n_common = min(n_sim, emp_refs.n_cal_years);
    sim_vec  = sim_annual(1:n_common);
    emp_vec  = emp_refs.annual_early(1:n_common);

    % Magnitude ratio: overall level match
    sm.mag_ratio = mean(sim_vec) / max(eps, emp_refs.mean_annual);

    % Trend correlation: Pearson r of annual series
    if n_common < 2
        sm.trend_corr = NaN;
        return;
    end
    sv = sim_vec - mean(sim_vec);
    ev = emp_vec - mean(emp_vec);
    denom = sqrt(sum(sv.^2) * sum(ev.^2));
    if denom < eps
        sm.trend_corr = 0;   % flat sim or flat emp → neutral
    else
        sm.trend_corr = sum(sv .* ev) / denom;
    end
end


function emp_refs = compute_empirical_refs(emp_monthly)
    % Pre-compute empirical reference statistics for Phase 0 cheap screen metrics.
    % Uses ONLY new_aware_early_total (early-stage syphilis diagnoses).
    % Late syphilis columns are intentionally not used here.
    %
    % annual_early : vector of mean monthly cases per calibration year (primary series)
    % mean_annual  : grand mean across all calibration years (magnitude reference)
    emp_years = sort(unique(emp_monthly.year));
    n_yrs     = length(emp_years);

    % Annual means (one value per calibration year)
    annual_emp_early = zeros(n_yrs, 1);
    for yi = 1:n_yrs
        annual_emp_early(yi) = mean( ...
            emp_monthly.new_aware_early_total(emp_monthly.year == emp_years(yi)));
    end

    emp_refs = struct(...
        'annual_early', annual_emp_early, ...     % yearly series for Pearson correlation
        'mean_annual',  mean(annual_emp_early), ...  % grand mean for magnitude ratio
        'n_cal_years',  n_yrs, ...
        'cal_years',    emp_years);
end

function [foi, unaware] = parse_version_foi_unaware(ver_name)
    % Parse 'S0_foi_0.090_unaware_1000_phase1' -> foi=0.09, unaware=1000
    % Also handles 'SC_foi_0.090_unaware_1000_phase1' screen versions.
    tok = regexp(ver_name, 'foi_([\d.]+)_unaware_([\d.]+)', 'tokens');
    if ~isempty(tok)
        foi     = str2double(tok{1}{1});
        unaware = str2double(tok{1}{2});
    else
        foi     = NaN;
        unaware = NaN;
    end
end

function save_score_grid(foi_list, unaw_list, score_list, out_dir, label, all_foi_vals, all_unaw_vals)
% SAVE_SCORE_GRID  Write a FOI × unaware score grid as a CSV table and heatmap PNG.
%
%   foi_list, unaw_list, score_list — equal-length row/column vectors of TESTED points.
%   out_dir    — output folder (created if absent).
%   label      — string prefix for filenames and plot title.
%   all_foi_vals  (optional) — full set of FOI axis values (including untested).
%   all_unaw_vals (optional) — full set of unaware axis values (including untested).
%
%   When all_foi_vals/all_unaw_vals are supplied the grid spans the full coarse
%   parameter space; untested cells appear grey in the heatmap and NaN in the CSV.
%
%   Outputs:
%     <out_dir>/<label>_score_grid.csv  — rows=FOI, cols=unaware, NaN=untested
%     <out_dir>/<label>_score_grid.png  — heatmap: tested cells colored by score,
%                                         untested cells grey
%     <out_dir>/<label>_score_grid.fig

    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    % Use supplied full-grid axes when available; otherwise derive from tested points.
    if nargin >= 6 && ~isempty(all_foi_vals)
        foi_vals = unique(round(all_foi_vals(:)', 3));
    else
        foi_vals = unique(round(foi_list(:)', 3));
    end
    if nargin >= 7 && ~isempty(all_unaw_vals)
        unaw_vals = unique(round(all_unaw_vals(:)'));
    else
        unaw_vals = unique(round(unaw_list(:)'));
    end
    nf = length(foi_vals);
    nu = length(unaw_vals);

    % Sparse score matrix: rows = FOI ascending, cols = unaware ascending
    score_mat = nan(nf, nu);
    for i = 1:length(foi_list)
        fi = find(abs(foi_vals - round(foi_list(i), 3)) < 1e-5, 1);
        ui = find(abs(unaw_vals - round(unaw_list(i)))   < 0.5,  1);
        if ~isempty(fi) && ~isempty(ui)
            score_mat(fi, ui) = score_list(i);
        end
    end

    % ---- CSV ----
    col_names = [{'FOI'}, arrayfun(@(x) sprintf('unaw_%d', x), unaw_vals, 'UniformOutput', false)];
    T = cell2table([num2cell(foi_vals'), num2cell(score_mat)], 'VariableNames', col_names);
    writetable(T, fullfile(out_dir, [label '_score_grid.csv']));

    % ---- Heatmap ----
    valid_scores = score_list(~isnan(score_list));
    if isempty(valid_scores), return; end
    [best_score, best_i] = max(score_list(:));

    fig = figure('Visible', 'off', 'Position', [50 50 max(700, nu*90+200) max(400, nf*38+180)]);
    ax  = axes(fig);

    tested = ~isnan(score_mat);
    imagesc(ax, unaw_vals, foi_vals, score_mat, 'AlphaData', double(tested));
    set(ax, 'Color', [0.88 0.88 0.88], 'YDir', 'normal');
    colormap(ax, parula);
    if max(valid_scores) > min(valid_scores)
        clim(ax, [min(valid_scores), max(valid_scores)]);
    end
    cb = colorbar(ax);
    cb.Label.String = 'Calibration Score';

    hold(ax, 'on');
    % Score annotation inside each tested cell
    for fi2 = 1:nf
        for ui2 = 1:nu
            if ~isnan(score_mat(fi2, ui2))
                text(ax, unaw_vals(ui2), foi_vals(fi2), ...
                    sprintf('%.3f', score_mat(fi2, ui2)), ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                    'FontSize', 7.5, 'FontWeight', 'normal', 'Color', 'k');
            end
        end
    end
    % Best combination marker
    scatter(ax, unaw_list(best_i), foi_list(best_i), 300, 'r', 'pentagram', 'filled', ...
        'DisplayName', sprintf('Best  FOI=%.3f  Unaw=%.0f  Score=%.4f', ...
        foi_list(best_i), unaw_list(best_i), best_score));
    hold(ax, 'off');

    xlabel(ax, 'Initial Unaware');
    ylabel(ax, 'FOI');
    set(ax, 'YDir', 'normal');
    xticks(ax, unaw_vals);
    yticks(ax, foi_vals);
    title(ax, sprintf('%s — Score Grid   Best: FOI=%.3f, Unaware=%.0f, Score=%.4f', ...
        strrep(label, '_', ' '), foi_list(best_i), unaw_list(best_i), best_score), ...
        'Interpreter', 'none');
    legend(ax, 'Location', 'southeast');
    grid(ax, 'on');
    box(ax, 'on');

    saveas(fig, fullfile(out_dir, [label '_score_grid.png']));
    saveas(fig, fullfile(out_dir, [label '_score_grid.fig']));
    close(fig);
    fprintf('[grid output] %s score grid saved to %s/\n', label, out_dir);
end
