% Calibration driver: staged Latin hypercube search over the parameters with calibrate = 1 in
% input_data/calibration_targets/calibration_param/calibration_parameters.csv (ported from jid_long_acting_arv;
% design in appendix Section 3 and Table S2).
%
% Stages 1-6 fit one parameter group at a time against that group's own targets (calibration_targets.csv, column
% stage), sampling only that stage's parameters:
%   1  PrEP initiation multiplier prep_init_mult, against AIDSVu PrEP users (men) 2015-2023
%   2  HIV transmission multiplier hiv_infect_mult, against LAC MSM HIV diagnoses and estimated infections (Rev2026)
%   3  intensity 2013-2018 sy_foi_phase1 and the December 2012 pool sy_early_pool, against early diagnoses 2013-2018
%   4  intensity 2019-2026 sy_foi_phase2, against early diagnoses 2019-2023
%   5  late latent screening decay sy_late_decay, against late latent diagnoses 2013-2023
%   6  risk ratios (HIV, PEH, age, race), against the shares of early diagnoses by HIV, PEH, age and race
% (The accepted 2026-10-31 calibration had no HIV stage: its stages 2-5 are stages 3-6 here.)
% Earlier stages' parameters are fixed at the best set of the previous stage's run (calib_fixed_from); later stages'
% parameters stay at their starting values (column base). param_sets.csv lists every calibrated parameter for every
% set. Targets with weight 0 are reported only.
%
% Stage 0 is the joint run: every calibrated parameter varies at once and every weighted target is scored. With
% calib_center_from (the last stage's run folder), set 0 is the best values. With calib_joint_ranges_from (each
% stage's last run folder, indexed by stage), each parameter is sampled over the span of its values in the sets of
% its own stage that are within tolerance (its best calib_keep share, at least 5 sets, when fewer than 5 are),
% widened as for a second round; otherwise over its best value divided and multiplied by (1 + calib_center_span).
% With calib_recenter_from (an earlier joint round's folder; a second joint round), each parameter keeps the width
% of that round's range on its sampling scale, moved to be centred on that round's best set (set 0 here). All stay
% inside the file's min and max.
%
% A stage can run in rounds: a later round (calib_ranges_from = an earlier round's run folder) samples each
% parameter over the span of its values in that round's sets within tolerance (its best calib_keep share when fewer
% than 5 are), widened by a quarter of the span on each side (on the log scale for log parameters) and kept inside
% the file's min and max.
%
% Parameter set 0 is the starting values (stage 0: the best values); sets 1..calib_num_sets are the sample. Each set
% runs calib_iterations iterations, and iteration k uses the stream base_seed + 1000 k in every set (common random
% numbers; run_calibration_job.m). Parallel workers take (set, iteration) jobs; a failed run writes error.txt and
% does not stop the others. Runs write only Tally_calib.csv (the target columns), and finished runs are skipped, so
% a stopped job resumes where it left off; once written, a run folder's param_sets.csv is the sample it uses. When
% every set has run, the driver calls analysis/calibration/calibration_fit.py to score and rank the sets.
%
% The model runs with the Rev2026 settings (the SY_ShellScript.m defaults) plus the risk-ratio normalization on
% (config.flags.syRRNormalize = 1, so the intensities are on the normalized scale), status quo (S0), 2013-2023.
%
% Usage (MATLAB from the repository root). The output folder is required (calibration runs go in
% results/calibration/<name>/, e.g. results/calibration/rev2026/chain):
%   addpath('pipeline'); setup_project;
%   calib_config = struct('calib_stage', 1, 'calib_run_name', 'stage1_r1', 'calib_num_sets', 30, ...
%                         'outputDir', '/path/to/calibration');
%   calibration_driver
%   calib_config = struct('calib_stage', 2, 'calib_run_name', 'stage2_r1', 'calib_num_sets', 100, ...
%                         'outputDir', '/path/to/calibration', 'calib_fixed_from', '/path/to/calibration/stage1_r2');
%   calibration_driver
% run_calibration_chain.m runs the steps of calibration_steps.csv in one session. On a SLURM array every task draws
% the same sample (calib_sample_seed), so give each task a slice (calib_config.calib_set_ids = 51:100); sliced tasks
% do not score, so run calibration_fit.py once they have all finished:
%   python3 analysis/calibration/calibration_fit.py <outputDir>/<calib_run_name> --stage <stage>

paths = setup_project();   % parallel workers inherit the client path when the pool starts

%%%%%%%%%%%%%%%%%%%%%%%%%% Default configuration %%%%%%%%%%%%%%%%%%%%%%%%
% T = 11 runs 2013-2023, the target years. Overrides go in calib_config (not config), so a config left in the
% workspace by SY_ShellScript.m cannot leak into a calibration run.
default_config = struct( ...
    'workingDir',           paths.root, ...
    'inputWorkbook',        paths.inputWorkbook, ...
    'paths',                paths, ...
    'outputDir',            '', ...
    'base_seed',            12345, ...
    'T',                    11, ...
    'sy_foi_phase1',        0.129, ...   % every set sets both intensities (calibration_parameters.csv)
    'sy_foi_phase2',        0.121, ...
    'sy_foi_phase3',        [], ...
    'scenario',             0, ...
    'is_calibration',       true, ...
    'interventionStart_yr', 2027, ...
    'calib_stage',          1, ...
    'calib_fixed_from',     '', ...
    'calib_ranges_from',    '', ...
    'calib_center_from',    '', ...
    'calib_center_span',    0.25, ...
    'calib_joint_ranges_from', {{}}, ...
    'calib_recenter_from',  '', ...   % a second joint round: the earlier joint round's ranges, re-centred
    'calib_keep',           0.1, ...
    'calib_run_name',       'stage1_r1', ...
    'calib_num_sets',       100, ...
    'calib_iterations',     5, ...   % replicates per parameter set, averaged when scoring
    'calib_sample_seed',    20261031, ...
    'calib_set_ids',        [], ...
    'calib_iter_ids',       [], ...   % a slice of the iterations (run_calibration_check.m); [] = 1..calib_iterations
    'calib_python',         'python3', ...
    'num_workers',          max(1, feature('numcores') - 2), ...
    'flags', struct( ...   % Rev2026 defaults of SY_ShellScript.m, plus the risk-ratio normalization
        'hivOn',         1, ...
        'hivPrEPOn',     1, ...
        'agingOn',       1, ...
        'pehOn',         1, ...
        'methOn',        1, ...
        'dpOn',          1, ...
        'dpMonthlyTest', 0, ...
        'aidsDeathAll',  1, ...
        'eicKeep',       0, ...
        'dxScreen',      1, ...
        'hivDxMonthly',  1, ...
        'trtOnce',       1, ...
        'natDeathStage3', 0, ... % no natural death for stage 3 HIV (HIV-related step only; adopted 2026-11-07; rev2026b had 1)
        'syRRNormalize', 1));

if exist('calib_config', 'var') && ~isempty(calib_config)
    config = merge_config(default_config, calib_config);
else
    config = default_config;
end
if isempty(config.outputDir)
    error('calibration_driver:outputDir', 'Set calib_config.outputDir: the folder the calibration runs go to.');
end

%%%%%%%%%%%%%%%%%%%%%%%%%% Parameters: sampled and fixed %%%%%%%%%%%%%%%%
paramDir = fullfile(paths.calibrationTargets, 'calibration_param');
paramFile = fullfile(paramDir, 'calibration_parameters.csv');
targetFile = fullfile(paramDir, 'calibration_targets.csv');
paramOpts = detectImportOptions(paramFile, 'Delimiter', ',');
paramOpts = setvartype(paramOpts, {'name', 'scale'}, 'char');
paramTable = readtable(paramFile, paramOpts);
paramTable = paramTable(paramTable.calibrate == 1, :);
names = paramTable.name';
if config.calib_stage == 0
    is_sampled = true(1, numel(names));   % joint run: every calibrated parameter varies at once
else
    is_sampled = (paramTable.stage == config.calib_stage)';
end
is_fixed = (paramTable.stage < config.calib_stage)' & config.calib_stage > 0;
sampled = paramTable(is_sampled, :);
if isempty(sampled)
    error('calibration_driver:noParams', 'No parameters with calibrate = 1 in stage %d.', config.calib_stage);
end

runDir = fullfile(config.outputDir, config.calib_run_name);
if ~exist(runDir, 'dir'); mkdir(runDir); end
setsFile = fullfile(runDir, 'param_sets.csv');
n = config.calib_num_sets;
lo = sampled.min';
hi = sampled.max';
is_log = strcmp(sampled.scale, 'log')';
if exist(setsFile, 'file')
    % Resume: the sample written when this run started (calibration_parameters.csv may have changed since)
    sets = readtable(setsFile, 'Delimiter', ',');
    if ~isequal(sets.Properties.VariableNames, [{'set_id'}, names])
        error('calibration_driver:setsFile', '%s has other parameters than calibration_parameters.csv.', setsFile);
    end
    values = sets{:, names};
    all_set_ids = sets.set_id;
    fprintf('Resuming %s: %d parameter sets from param_sets.csv\n', config.calib_run_name, numel(all_set_ids));
else
    % Later stages' parameters: their starting values.
    values = repmat(paramTable.base', n + 1, 1);
    % Earlier stages' parameters: the best-scoring set of the previous stage (over its rounds; calibration_best_set).
    if any(is_fixed)
        if isempty(config.calib_fixed_from)
            error('calibration_driver:fixedFrom', ...
                  'Stage %d needs calib_fixed_from: the run folder(s) of the previous stage.', config.calib_stage);
        end
        [best, best_folder] = calibration_best_set(config.calib_fixed_from);
        config.calib_fixed_best = sprintf('set %d of %s (score %.4g)', best.set_id(1), best_folder, best.score(1));
        for j = find(is_fixed)
            values(:, j) = best.(names{j});
        end
    end

    % Latin hypercube: one draw in each of n equal-probability strata per parameter, strata shuffled independently
    % across parameters; log-scale parameters are sampled on the log scale.
    rng(config.calib_sample_seed, 'twister');
    u = zeros(n, height(sampled));
    for j = 1:height(sampled)
        u(:, j) = (randperm(n)' - rand(n, 1)) / n;
    end
    if ~isempty(config.calib_ranges_from)
        [lo, hi] = narrow_ranges(config.calib_ranges_from, config.calib_keep, sampled.name', lo, hi, is_log);
    end
    set0 = sampled.base';
    if ~isempty(config.calib_center_from)
        [best, best_folder] = calibration_best_set(config.calib_center_from);
        config.calib_center_best = sprintf('set %d of %s (score %.4g)', best.set_id(1), best_folder, best.score(1));
        set0 = cellfun(@(nm) best.(nm), sampled.name');
        if ~isempty(config.calib_joint_ranges_from)
            for j = 1:height(sampled)
                [lo(j), hi(j)] = narrow_ranges(config.calib_joint_ranges_from{sampled.stage(j)}, config.calib_keep, ...
                                               sampled.name(j), lo(j), hi(j), is_log(j));
            end
            lo = min(lo, set0);
            hi = max(hi, set0);
        elseif ~isempty(config.calib_recenter_from)
            [prev_lo, prev_hi] = previous_ranges(config.calib_recenter_from, sampled.name');
            half = (prev_hi - prev_lo) / 2;
            half(is_log) = (log(prev_hi(is_log)) - log(prev_lo(is_log))) / 2;
            new_lo = set0 - half;
            new_hi = set0 + half;
            new_lo(is_log) = set0(is_log) .* exp(-half(is_log));
            new_hi(is_log) = set0(is_log) .* exp(half(is_log));
            lo = max(lo, new_lo);
            hi = min(hi, new_hi);
        else
            lo = max(lo, set0 / (1 + config.calib_center_span));
            hi = min(hi, set0 * (1 + config.calib_center_span));
        end
    end
    draws = lo + u .* (hi - lo);
    if any(is_log)   % guard: a lone linear parameter makes lo(is_log) 0x0, not 1x0
        draws(:, is_log) = exp(log(lo(is_log)) + u(:, is_log) .* (log(hi(is_log)) - log(lo(is_log))));
    end
    values(:, is_sampled) = [set0; draws];
    all_set_ids = (0:n)';

    % Write to a temporary name and rename, so SLURM array tasks starting together never see a half-written file.
    tmpFile = [tempname(runDir) '.csv'];
    writetable(array2table([all_set_ids, values], 'VariableNames', [{'set_id'}, names]), tmpFile);
    movefile(tmpFile, setsFile);
    copyfile(paramFile, fullfile(runDir, 'calibration_parameters.csv'));
    copyfile(targetFile, fullfile(runDir, 'calibration_targets.csv'));
    writeCalibrationConfig(config, runDir, names(is_fixed), values(1, is_fixed), sampled.name', lo, hi);
end

%%%%%%%%%%%%%%%%%%%%%%%%%% Model output columns %%%%%%%%%%%%%%%%%%%%%%%%
% year, month and every tally column the targets use (model_columns, ';' between groups, '+' and '-' in a sum)
targetOpts = detectImportOptions(targetFile, 'Delimiter', ',');
targetOpts = setvartype(targetOpts, 'model_columns', 'char');
targets = readtable(targetFile, targetOpts);
target_cols = cellfun(@(c) strsplit(c, {';', '-', '+'}), targets.model_columns, 'UniformOutput', false);
target_cols = unique([target_cols{:}], 'stable');
config.cal_tally_headers = [{'year', 'month'}, setdiff(target_cols, {'year', 'month'}, 'stable')];
config.tally_info = readtable(paths.tallyInfoFile);

%%%%%%%%%%%%%%%%%%%%%%%%%% Run (set, iteration) jobs %%%%%%%%%%%%%%%%%%%%
set_ids = config.calib_set_ids;
if isempty(set_ids)
    set_ids = all_set_ids';
end
iter_ids = config.calib_iter_ids;
if isempty(iter_ids)
    iter_ids = 1:config.calib_iterations;
end
[job_set, job_iter] = ndgrid(set_ids, iter_ids);
job_set = job_set(:);
job_iter = job_iter(:);
n_jobs = numel(job_set);
fprintf('*** Calibration stage %d, %s: %d sets x %d iterations = %d runs (T=%d years) ***\n', ...
        config.calib_stage, config.calib_run_name, numel(set_ids), numel(iter_ids), n_jobs, config.T);

pool_was_created = false;
if n_jobs > 1 && config.num_workers > 1
    [pool_was_created, ~] = ensure_parallel_pool(n_jobs, config.num_workers, config.workingDir);
end

tStart = tic;
[~, job_rows] = ismember(job_set, all_set_ids);   % row of each job's set in values
if ~isempty(gcp('nocreate'))
    parfor j = 1:n_jobs
        run_calibration_job(job_set(j), job_iter(j), names, values(job_rows(j), :), config, runDir);
    end
else
    for j = 1:n_jobs
        run_calibration_job(job_set(j), job_iter(j), names, values(job_rows(j), :), config, runDir);
    end
end
tEnd = toc(tStart);
fprintf('Done in %d h %d m.\n', floor(tEnd/3600), floor(rem(tEnd, 3600)/60));

if pool_was_created
    delete(gcp('nocreate'));
end

%%%%%%%%%%%%%%%%%%%%%%%%%% Score (after every set has run) %%%%%%%%%%%%%%
% Python runs after MATLAB finishes, never alongside it; array tasks that ran only a slice leave scoring to one
% final call. MATLAB's library path is dropped so Python loads its own libraries on Linux.
if isempty(config.calib_set_ids) && isempty(config.calib_iter_ids)
    fitScript = fullfile(paths.analysis, 'calibration', 'calibration_fit.py');
    cmd = sprintf('"%s" "%s" "%s" --stage %d', config.calib_python, fitScript, runDir, config.calib_stage);
    if isunix && ~ismac
        cmd = ['env -u LD_LIBRARY_PATH ' cmd];
    end
    if system(cmd) ~= 0
        fprintf('Scoring failed; run it by hand:\n  %s\n', cmd);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%% Local functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Only the client calls these; the parallel job body is run_calibration_job.m.
function [lo, hi] = narrow_ranges(prevDir, keep, names, lo, hi, is_log)
    % Ranges spanning each parameter's values in the sets of an earlier round that are within tolerance (its best
    % share keep, at least 5 sets, when fewer than 5 are), widened by a quarter of the span on each side and kept
    % inside the original [lo, hi]; log parameters on the log scale.
    prev = readtable(fullfile(prevDir, 'fit_scores.csv'), 'Delimiter', ',');
    accepted = ismember(lower(string(prev.accepted)), ["true", "1"]);   % True/False text, logical or 1/0
    if nnz(accepted) >= 5
        prev = prev(accepted, :);
    else
        prev = prev(prev.rank <= max(5, ceil(keep * height(prev))), :);
    end
    for j = 1:numel(names)
        v = prev.(names{j});
        a = lo(j); b = hi(j);
        if is_log(j)
            v = log(v); a = log(a); b = log(b);
        end
        pad = 0.25 * (max(v) - min(v));
        new_lo = max(a, min(v) - pad);
        new_hi = min(b, max(v) + pad);
        if is_log(j)
            new_lo = exp(new_lo); new_hi = exp(new_hi);
        end
        lo(j) = new_lo; hi(j) = new_hi;
    end
end

function [lo, hi] = previous_ranges(prevDir, names)
    % Sampled ranges of an earlier run, from its calibration_config.txt ("  name in [lo, hi]").
    text = fileread(fullfile(prevDir, 'calibration_config.txt'));
    lo = nan(size(names));
    hi = nan(size(names));
    for j = 1:numel(names)
        tok = regexp(text, ['\n\s+' names{j} '\s+in \[([-\d.eE+]+), ([-\d.eE+]+)\]'], 'tokens', 'once');
        if isempty(tok)
            error('calibration_driver:recenter', 'No range for %s in %s.', names{j}, prevDir);
        end
        lo(j) = str2double(tok{1});
        hi(j) = str2double(tok{2});
    end
end

function writeCalibrationConfig(config, runDir, fixed_names, fixed_values, sampled_names, lo, hi)
    fid = fopen(fullfile(runDir, 'calibration_config.txt'), 'w');
    fprintf(fid, 'Calibration run    : %s\n', config.calib_run_name);
    fprintf(fid, 'Stage              : %d\n', config.calib_stage);
    fprintf(fid, 'Parameter sets     : %d (+ set 0 = starting or best values)\n', config.calib_num_sets);
    fprintf(fid, 'Iterations per set : %d (seed base_seed + 1000 x iteration, base seed %d)\n', ...
            config.calib_iterations, config.base_seed);
    fprintf(fid, 'Sample seed        : %d\n', config.calib_sample_seed);
    fprintf(fid, 'Time horizon (yrs) : %d from 2013\n', config.T);
    nat3 = 1;
    if isfield(config.flags, 'natDeathStage3'), nat3 = config.flags.natDeathStage3; end
    fprintf(fid, ['Model settings     : Rev2026, S0, risk-ratio normalization %d, EIC keep %d, screening dx %d, ' ...
                  'monthly HIV dx %d, treatment once %d, natural death stage 3 %d\n'], config.flags.syRRNormalize, ...
            config.flags.eicKeep, config.flags.dxScreen, config.flags.hivDxMonthly, config.flags.trtOnce, nat3);
    fprintf(fid, 'Fixed from         : %s\n', strjoin(cellstr(config.calib_fixed_from), ', '));
    if isfield(config, 'calib_fixed_best')
        fprintf(fid, '  best-scoring     : %s\n', config.calib_fixed_best);
    end
    if isfield(config, 'calib_center_best')
        fprintf(fid, 'Centred on         : %s\n', config.calib_center_best);
    end
    for k = 1:numel(fixed_names)
        fprintf(fid, '  %-18s = %.6g\n', fixed_names{k}, fixed_values(k));
    end
    if ~isempty(config.calib_ranges_from)
        fprintf(fid, 'Ranges from        : %s (sets within tolerance, or best %.0f%%)\n', ...
                config.calib_ranges_from, 100 * config.calib_keep);
    end
    if config.calib_stage == 0 && ~isempty(config.calib_joint_ranges_from)
        fprintf(fid, 'Ranges from        : sets within tolerance (or best %.0f%%) of each stage''s last run\n', ...
                100 * config.calib_keep);
        fprintf(fid, '  %s\n', config.calib_joint_ranges_from{:});
    end
    if ~isempty(config.calib_recenter_from)
        fprintf(fid, 'Ranges from        : the ranges of %s, re-centred on its best set (same widths)\n', ...
                config.calib_recenter_from);
    end
    fprintf(fid, 'Sampled ranges     :\n');
    for k = 1:numel(sampled_names)
        fprintf(fid, '  %-18s in [%.6g, %.6g]\n', sampled_names{k}, lo(k), hi(k));
    end
    fprintf(fid, 'Input Workbook     : %s\n', config.inputWorkbook);
    [status, commit] = system(sprintf('git -C "%s" rev-parse HEAD 2>/dev/null', config.workingDir));
    if status == 0
        fprintf(fid, 'Git commit         : %s (working tree may have uncommitted changes)\n', strtrim(commit));
    end
    fclose(fid);
end
