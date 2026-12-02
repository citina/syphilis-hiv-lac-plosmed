function run_calibration_chain(outputDir, pythonBin, overrides)
    % Run the calibration steps of input_data/calibration_targets/calibration_param/calibration_steps.csv in one MATLAB
    % session (e.g. one SLURM job; calibration_chain.sbatch.example): stages 1-6 in order, each round of a stage
    % narrowing the ranges of the round before it, each stage fixed at the previous stage's best set, then the joint
    % run (stage 0) around the best values (calibration_step_config.m). Finished runs are skipped, so calling it again
    % resumes where it stopped (finished steps are rescored). run_calibration_step.m runs one step, or a slice of one.
    %
    %   run_calibration_chain('/path/to/calibration/chain', 'python3')
    %   run_calibration_chain(dir, 'python3', struct('until', 'stage1_r1'))       % one step at a time
    %   run_calibration_chain(dir, 'python3', struct('sets', 1, 'iterations', 1, 'T', 2, 'workers', 2))  % plumbing test
    %
    % overrides.until stops after that step (later calls continue with the next one), overrides.sets replaces every
    % step's number of parameter sets, overrides.iterations the iterations per set, overrides.T the years simulated,
    % overrides.workers the pool size (default cores - 2; under SLURM at most the allocated cores - 2),
    % overrides.steps_file another steps table. Use sets, iterations and T only to test.
    if nargin < 3
        overrides = struct();
    end
    paths = setup_project();
    stepsFile = fullfile(paths.calibrationTargets, 'calibration_param', 'calibration_steps.csv');
    if isfield(overrides, 'steps_file'); stepsFile = overrides.steps_file; end
    steps = read_calibration_steps(stepsFile);
    if isfield(overrides, 'until') && ~any(strcmp(steps.name, overrides.until))
        error('run_calibration_chain:until', 'No step %s in %s.', overrides.until, stepsFile);
    end

    if ~exist(outputDir, 'dir'); mkdir(outputDir); end
    outputDir = char(java.io.File(outputDir).getCanonicalPath());

    % One pool for every step; calibration_driver.m reuses it and leaves it open.
    numWorkers = max(1, feature('numcores') - 2);
    if isfield(overrides, 'workers'); numWorkers = overrides.workers; end
    ensure_parallel_pool(1000, numWorkers, paths.root);

    tChain = tic;
    for k = 1:height(steps)
        name = steps.name{k};
        calib_config = calibration_step_config(steps, k, outputDir, pythonBin, overrides);
        calib_config.num_workers = numWorkers;
        fprintf('\n===== Step %d of %d: %s (stage %d, %d sets) =====\n', k, height(steps), name, ...
                steps.stage(k), calib_config.calib_num_sets);
        % A worker that dies (e.g. out of memory) shuts the pool down and stops the step; retry on a fresh pool,
        % skipping the runs already finished.
        for attempt = 1:3
            try
                calibration_driver;
                break
            catch ME
                if attempt == 3; rethrow(ME); end
                fprintf('Step %s stopped (%s); retrying on a fresh pool.\n', name, ME.message);
                delete(gcp('nocreate'));
                ensure_parallel_pool(1000, numWorkers, paths.root);
            end
        end
        if ~exist(fullfile(outputDir, name, 'fit_scores.csv'), 'file')
            error('run_calibration_chain:noScores', ...
                  'Step %s produced no fit_scores.csv (scoring failed?); the next stage needs it.', name);
        end
        if isfield(overrides, 'until') && strcmp(name, overrides.until)
            fprintf('\nStopped after %s as asked (%.1f hours).\n', name, toc(tChain) / 3600);
            return
        end
    end
    fprintf('\nCalibration chain finished in %.1f hours. Best set: rank 1 in %s\n', ...
            toc(tChain) / 3600, fullfile(outputDir, 'joint', 'fit_scores.csv'));
end
