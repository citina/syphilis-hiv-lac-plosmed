function run_calibration_job(set_id, iter, names, values, config, runDir)
    % One (parameter set, iteration) run for calibration_driver.m. A function file so parfor workers can always find
    % it; hiv_shellMod runs in this function's workspace with config.calib set to the parameter values, and writes
    % set<id>/iter<k>/Tally_calib.csv (the calibration columns only; config.is_calibration).
    %
    % A run that errors writes error.txt instead of the tally and returns, so one bad set cannot stop the parfor
    % loop; calibration_fit.py reports such sets as failed. A run whose tally exists is skipped (resume).
    sim_dataDir = fullfile(runDir, sprintf('set%04d', set_id), sprintf('iter%d', iter));
    if exist(fullfile(sim_dataDir, 'Tally_calib.csv'), 'file')
        return   % finished in an earlier run
    end
    if ~exist(sim_dataDir, 'dir'); mkdir(sim_dataDir); end
    if exist(fullfile(sim_dataDir, 'error.txt'), 'file'); delete(fullfile(sim_dataDir, 'error.txt')); end

    config.calib = cell2struct(num2cell(values(:)), names(:), 1);
    % Seed independent of the parameter values: iteration k uses the same stream in every set (common random
    % numbers), so differences between sets come from the parameters. SY_ShellScript.m keeps its own rule
    % (base_seed + 1000 x iteration + round(intensity x 1e6)), so Jun2026 / Rev2026 runs reproduce.
    config.calib_seed = config.base_seed + 1000 * iter;
    rng(config.calib_seed, 'twister');

    % Workspace variables hiv_shellMod.m and load_parameters.m expect
    testVersion = 'calib';
    testVersionPath = sim_dataDir; %#ok<NASGU> used by load_parameters.m
    initialPopFile = config.paths.defaultInitialPopulation; %#ok<NASGU>
    iters = iter; %#ok<NASGU> shown in hiv_shellMod's progress lines

    try
        hiv_shellMod;
    catch ME
        fid = fopen(fullfile(sim_dataDir, 'error.txt'), 'w');
        fprintf(fid, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
        fclose(fid);
        fprintf('  set %d iteration %d failed: %s\n', set_id, iter, ME.message);
    end
end
