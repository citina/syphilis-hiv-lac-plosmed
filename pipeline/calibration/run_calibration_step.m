function run_calibration_step(outputDir, stepName, task, nTasks, pythonBin, overrides)
    % Run one step of calibration_steps.csv, or one slice of it: task (1..nTasks) runs the sets
    % task, task + nTasks, ... (a SLURM array task; calibration_step.sbatch.example). With nTasks = 1 the step is
    % scored at the end; slices are not, so score once every task has finished:
    %   python3 analysis/calibration/calibration_fit.py <outputDir>/<step> --stage <stage>
    % The earlier steps the step depends on (calibration_step_config.m) must have their fit_scores.csv.
    %
    %   run_calibration_step('/path/to/calibration/chain', 'stage1_r1', 1, 1, 'python3')
    %   run_calibration_step(dir, 'stage1_r1', 2, 4, 'python3', struct('workers', 10))
    %
    % overrides.workers sets the pool size (default cores - 2; under SLURM at most the allocated cores - 2);
    % overrides.sets / .iterations / .T replace the step's values (tests only); overrides.steps_file another table.
    if nargin < 6
        overrides = struct();
    end
    paths = setup_project();
    stepsFile = fullfile(paths.calibrationTargets, 'calibration_param', 'calibration_steps.csv');
    if isfield(overrides, 'steps_file'); stepsFile = overrides.steps_file; end
    steps = read_calibration_steps(stepsFile);
    k = find(strcmp(steps.name, stepName));
    if isempty(k)
        error('run_calibration_step:step', 'No step %s in %s.', stepName, stepsFile);
    end
    if ~exist(outputDir, 'dir'); mkdir(outputDir); end
    outputDir = char(java.io.File(outputDir).getCanonicalPath());

    calib_config = calibration_step_config(steps, k, outputDir, pythonBin, overrides);
    ids = 0:calib_config.calib_num_sets;
    if nTasks > 1
        ids = ids(task:nTasks:end);
        calib_config.calib_set_ids = ids;
    end
    iterations = 5;
    if isfield(calib_config, 'calib_iterations'); iterations = calib_config.calib_iterations; end
    numWorkers = max(1, feature('numcores') - 2);
    if isfield(overrides, 'workers'); numWorkers = overrides.workers; end
    calib_config.num_workers = numWorkers;
    fprintf('Step %s (stage %d), task %d of %d\n', stepName, steps.stage(k), task, nTasks);
    % The pool is started here, not by the driver, so the driver leaves it open: shutting a pool down hung once on
    % Discovery (2026-10-31), and calibration_step.sbatch.example stops MATLAB if it has not exited 2 minutes after
    % this function returns.
    ensure_parallel_pool(numel(ids) * iterations, numWorkers, paths.root);
    calibration_driver;
end
