function run_calibration_check(outputDir, fromStep, iterations, task, nTasks, pythonBin, overrides)
    % Rerun the best-scoring set of a scored step (e.g. the joint run) with more iterations (seeds 1..iterations,
    % the calibration's rule), to check that its fit holds beyond the few seeds it was chosen with; scored against
    % every target (stage 0). Writes <outputDir>/<fromStep>_check<iterations>/ (set 0 only). Task (1..nTasks) runs
    % iterations task, task + nTasks, ... (a SLURM array task); with nTasks = 1 it is scored at the end, otherwise
    % score once every task has finished:
    %   python3 analysis/calibration/calibration_fit.py <outputDir>/<fromStep>_check<iterations> --stage 0
    %
    %   run_calibration_check('/path/to/calibration/chain', 'joint', 50, 1, 5, 'python3')
    %
    % overrides.workers sets the pool size (default cores - 2); overrides.T the years simulated (tests only).
    if nargin < 7
        overrides = struct();
    end
    paths = setup_project();
    outputDir = char(java.io.File(outputDir).getCanonicalPath());
    calib_config = struct('calib_stage', 0, 'calib_run_name', sprintf('%s_check%d', fromStep, iterations), ...
                          'calib_num_sets', 0, 'calib_iterations', iterations, 'outputDir', outputDir, ...
                          'calib_python', pythonBin, 'calib_center_from', {{fullfile(outputDir, fromStep)}});
    if isfield(overrides, 'T'); calib_config.T = overrides.T; end
    iter_ids = 1:iterations;
    if nTasks > 1
        iter_ids = iter_ids(task:nTasks:end);
        calib_config.calib_iter_ids = iter_ids;
    end
    numWorkers = max(1, feature('numcores') - 2);
    if isfield(overrides, 'workers'); numWorkers = overrides.workers; end
    calib_config.num_workers = numWorkers;
    fprintf('Check of the best set of %s with %d iterations, task %d of %d\n', fromStep, iterations, task, nTasks);
    ensure_parallel_pool(numel(iter_ids), numWorkers, paths.root);   % the driver then leaves it open
    calibration_driver;
end
