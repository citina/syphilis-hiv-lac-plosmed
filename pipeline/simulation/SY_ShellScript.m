% Syphilis in LAC simulation shell script
% Configuration and parameters
format long

workflow_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(fileparts(workflow_dir));
addpath(fullfile(project_root, 'pipeline'));

% Check if config exists before clearing workspace
if ~exist("is_calibration", "var") || ~is_calibration
    clear all
    close all
    clc
    fprintf('No external config found, using configuration in the current script\n');
else
    close all
    fprintf('External config found, preserving workspace\n');
end

paths = setup_project();

% Check system capabilities
numCores = feature('numcores');
slurmCores = str2double(getenv('SLURM_CPUS_PER_TASK'));
if ~isnan(slurmCores) && slurmCores > 0
    numCores = min(numCores, slurmCores);
end
fprintf('Number of CPU cores: %d\n', numCores);

% Default configuration structure (only used if no external config is provided)
default_config = struct(...
    'workingDir', paths.root, ...
    'dataDirHeader', paths.runs, ...
    'inputWorkbook', paths.inputWorkbook, ...
    'paths', paths, ...
    'base_seed', 12345, ...
    'num_iterations', 150, ... % TOTAL iterations to compute and aggregate
    'iter_start', 1, ...       % first iteration to compute; full 1-150 regen (April runs used an older tally schema, so they cannot be reused). Set >1 (or SYPHILIS_ITER_START) only to APPEND when the schema is unchanged.
    'T', 23, ... %23
    'sy_foi_phase1', 0.086, ...
    'sy_foi_phase2', 0.081, ...
    'sy_foi_phase3', [], ...
    'scenarios', [0], ... % S0 only for now (timing test). Full study set: [0 2 6 14 18 45 46 47]. Per-scenario HPC jobs override this via SYPHILIS_SCENARIO.
    'is_calibration', false, ...
    'interventionStart_yr', 2027, ...
    'testVersionPrefix', 'Jun2026', ...
    'flags', struct(...
        'hivOn', 1, ...
        'hivPrEPOn', 1, ...
        'agingOn', 1, ...
        'pehOn', 1, ...
        'methOn', 1, ...
        'dpOn', 1 ...
    ));

% Use external config if provided, otherwise use default
if ~exist('config', 'var') || isempty(config)
    config = default_config;
    fprintf('Using default configuration\n');
end
if ~isfield(config, 'paths') || isempty(config.paths)
    config.paths = paths;
end

% --- Optional environment-variable overrides (used by per-scenario HPC jobs) ---
% Let one job script run a single scenario without editing this file, e.g.
%   sbatch --export=ALL,SYPHILIS_SCENARIO=6 run_scenario.sbatch
if ~config.is_calibration
    env_scenario = getenv('SYPHILIS_SCENARIO');
    if ~isempty(env_scenario)
        config.scenarios = str2num(env_scenario); %#ok<ST2NM> % "6" or "0 2 6"
        fprintf('Override: scenarios = [%s] (from SYPHILIS_SCENARIO)\n', num2str(config.scenarios));
    end
    env_iter_start = getenv('SYPHILIS_ITER_START');
    if ~isempty(env_iter_start)
        config.iter_start = str2double(env_iter_start);
        fprintf('Override: iter_start = %d (from SYPHILIS_ITER_START)\n', config.iter_start);
    end
    env_num_iter = getenv('SYPHILIS_NUM_ITERATIONS');
    if ~isempty(env_num_iter)
        config.num_iterations = str2double(env_num_iter);
        fprintf('Override: num_iterations = %d (from SYPHILIS_NUM_ITERATIONS)\n', config.num_iterations);
    end
    % Projection-period (year >= 2027) syphilis FOI for the sensitivity variants.
    % Base (_hi) leaves phase 3 unset, so projection uses phase 1 (0.086). Set
    % SYPHILIS_FOI3 with a matching SYPHILIS_SUFFIX, e.g. FOI3=0.081/SUFFIX=low,
    % FOI3=0.088/SUFFIX=extrahi, FOI3=0.090/SUFFIX=extrahi2.
    env_foi3 = getenv('SYPHILIS_FOI3');
    if ~isempty(env_foi3)
        config.sy_foi_phase3 = str2double(env_foi3);
        fprintf('Override: sy_foi_phase3 = %.5f (from SYPHILIS_FOI3)\n', config.sy_foi_phase3);
    end
    env_suffix = getenv('SYPHILIS_SUFFIX');
    if ~isempty(env_suffix)
        config.suffix = env_suffix;
        fprintf('Override: output suffix = _%s (from SYPHILIS_SUFFIX)\n', config.suffix);
    end
end

% Create output directory if it doesn't exist
if ~exist(config.dataDirHeader, 'dir')
    mkdir(config.dataDirHeader);
end

% Scenario descriptions
scenario_descriptions = {
    'S0: base case'
    'S1: 2x diagnosis'
    'S2: 2x DP'
    'S3: 10x DP'
    'S4: 1.1x diagnosis'
    'S5: 1.3x diagnosis'
    'S6: 4x DP'
    'S7: 1.3x diagnosis for est'
    'S8: 4x DP for est'
    'S9: 1.3x diagnosis rate + 4x DP for est'
    'S10: 1.3x diagnosis rate + 2x DP for est'
    'S11: 2x DP for est'
    'S12: contact tracing (20% of 1st contacts infected/undiagnosed)'
    'S13: 20x DP for people 18-24'
    'S14: 6x DP'
    'S15: 8x DP'
    'S16: 20x DP'
    'S17: 15x DP'
    'S18: DP allowed for people 15-18'
    'S19: 20x DP for people 15-24'
    'S20: 18x DP for est'
    'S21: DP for all people 15-24'
    'S22: DP for all people 18-24'
    'S23: DP for all people 15-18'
    'S24: 13x DP'
    'S25: 20x DP for people 15-18'
    'S26: no DP for anyone'
    'S27: 1.3x diagnosis for new'
    'S28: 18x DP for new'
    'S29: 1.2x diagnosis'
    'S30: 1.4x diagnosis'
    'S31: 1.5x diagnosis'
    'S32: 12x DP'
    'S33: 14x DP'
    'S34: 16x DP'
    'S35: 18x DP'
    'S36: 1.1x diagnosis + 6x DP'
    'S37: 1.1x diagnosis + 12x DP'
    'S38: 1.1x diagnosis + 18x DP'
    'S39: 1.2x diagnosis + 6x DP'
    'S40: 1.2x diagnosis + 12x DP'
    'S41: 1.2x diagnosis + 18x DP'
    'S42: 1.3x diagnosis + 6x DP'
    'S43: 1.3x diagnosis + 12x DP'
    'S44: 1.3x diagnosis + 18x DP'
    'S45: exact S2 budget (2x DP for all) redirected to people 18-24 only'
    'S46: exact S6 budget (4x DP for all) redirected to people 18-24 only'
    'S47: exact S14 budget (6x DP for all) redirected to people 18-24 only'
    'S48: exact S32 budget (12x DP for all) redirected to EIC only'
    'S49: exact S32 budget (12x DP for all) redirected to non-EIC only'
};

% Main simulation loop
pool_was_created = false;
if config.num_iterations > 1 && numCores > 1
    [pool_created, existing_pool] = ensureParallelPool(config.num_iterations, numCores, config.workingDir);
    pool_was_created = pool_created && ~isempty(existing_pool);
end

% Loop through FOI values if sy_foi_phase1 is an array
foi_values = config.sy_foi_phase1;
for foi_idx = 1:length(foi_values)
    current_foi = foi_values(foi_idx);    
    for scenario = config.scenarios
        % Initial settings - using final calibrated population
        if ~exist('initialPopFile', 'var')
            initialPopFile = config.paths.defaultInitialPopulation;
        end
            
        % Check if we're being run from calibration_optimization_grid.m
        if config.is_calibration
            testVersion = current_version;
        else
            % New output prefix so the full 1-150 regen (expanded 319-col tally
            % schema) writes to FRESH folders and does NOT overwrite the April
            % 50-iter runs. '_hi' still denotes the FOI 0.086 calibration.
            prefix = 'Jun2026';
            if isfield(config, 'testVersionPrefix') && ~isempty(config.testVersionPrefix)
                prefix = config.testVersionPrefix;
            end
            % '_hi' (base) = FOI 0.086 projection. Sensitivity variants override
            % the suffix (_low/_extrahi/_extrahi2) via SYPHILIS_SUFFIX together
            % with the matching SYPHILIS_FOI3 phase-3 value.
            suffix = 'hi';
            if isfield(config, 'suffix') && ~isempty(config.suffix)
                suffix = config.suffix;
            end
            testVersion = sprintf('%s_S%d_%s', prefix, scenario, suffix);
        end

        testVersionPath = fullfile(config.dataDirHeader, testVersion);
        if ~exist(testVersionPath, 'dir')
            mkdir(testVersionPath);
        end

        % Update config with current FOI and scenario
        config.sy_foi_phase1 = current_foi;
        config.scenario = scenario;
        
        fprintf('*** Running Simulation: %s ***\n', testVersion);
        tStart = tic;    
        
        % Iterations 1..iter_start-1 are assumed to already exist on disk and
        % are reused (not recomputed); only iter_start..num_iterations are run
        % now. gen_avg_metric below still aggregates the full 1..num_iterations.
        if isfield(config, 'iter_start') && ~isempty(config.iter_start)
            iter_start = config.iter_start;
        else
            iter_start = 1;
        end
        n_new = config.num_iterations - iter_start + 1;

        % Only use parallel processing if we have multiple iterations to run
        if n_new > 1
            if ~isempty(gcp('nocreate'))
                fprintf('Running iterations %d-%d in parallel...\n', iter_start, config.num_iterations);
                parfor iters = iter_start:config.num_iterations
                    runIteration(iters, testVersionPath, config, initialPopFile, testVersion);
                end
                fprintf('Parallel execution completed.\n');
            else
                fprintf('Running iterations %d-%d sequentially...\n', iter_start, config.num_iterations);
                for iters = iter_start:config.num_iterations
                    runIteration(iters, testVersionPath, config, initialPopFile, testVersion);
                end
            end
        elseif n_new == 1
            % Single new iteration
            runIteration(iter_start, testVersionPath, config, initialPopFile, testVersion);
        else
            fprintf('No new iterations to compute (iter_start=%d > num_iterations=%d); re-aggregating only.\n', ...
                iter_start, config.num_iterations);
        end

        % Post-processing: aggregate ALL iterations 1..num_iterations
        gen_avg_metric;
        
        % Save configuration
        saveSimulationConfig(config, testVersionPath, testVersion, scenario_descriptions, initialPopFile);
        
        % Report execution time
        tEnd = toc(tStart);
        fprintf('Simulation completed in %d hours and %d minutes\n', ...
            floor(tEnd/3600), floor(rem(tEnd,3600)/60));
        
    end % End scenario loop

end % End FOI loop

% When called from calibration_optimization_grid (is_calibration=true) the pool
% is shared across all calibration runs and cleaned up by the outer script.
% Only destroy it here when running standalone.
if pool_was_created && (~exist('is_calibration', 'var') || ~is_calibration)
    delete(gcp('nocreate'));
end

function runIteration(iters, testVersionPath, config, initialPopFile, testVersion)

    % Create unique directory for this iteration
    sim_dataDir = fullfile(testVersionPath, sprintf('iter%d/state_matrices/', iters));
    mkdir(sim_dataDir);

    % Seed once per iteration for reproducible and independent streams.
    if isfield(config, 'base_seed')
        base_seed = config.base_seed;
    else
        base_seed = 12345;
    end
    foi_seed = round(config.sy_foi_phase1 * 1e6);
    iteration_seed = base_seed + 1000 * iters + foi_seed;
    rng(iteration_seed, 'twister');
    
    % Run simulation
    hiv_shellMod;
    clear dp_after_dpOff;
    
    % Save results
    save(fullfile(sim_dataDir, 'iteration_results.mat'), 'sy_tally_monthly');
end

function saveSimulationConfig(config, outputPath, testVersion, scenario_descriptions, initialPopFile)
    % Save simulation configuration in a structured format
    fid = fopen(fullfile(outputPath, 'simulation_config.txt'), 'w');
    
    % Write header
    fprintf(fid, 'Simulation Configuration\n');
    fprintf(fid, '=====================\n\n');
    
    % Test version
    fprintf(fid, 'Test Version:\n');
    fprintf(fid, '-------------\n');
    fprintf(fid, 'Name: %s\n', testVersion);
    fprintf(fid, 'Scenario Description: %s\n\n', scenario_descriptions{config.scenario + 1});
    
    % Basic parameters
    fprintf(fid, 'Basic Parameters:\n');
    fprintf(fid, '----------------\n');
    fprintf(fid, 'Working Directory: %s\n', describePath(config.workingDir, config.paths));
    fprintf(fid, 'Data Directory: %s\n', describePath(config.dataDirHeader, config.paths));
    fprintf(fid, 'Input Workbook: %s\n', describePath(config.inputWorkbook, config.paths));
    fprintf(fid, 'Number of Iterations: %d\n', config.num_iterations);
    fprintf(fid, 'Time Period (T): %d\n', config.T);
    fprintf(fid, 'Syphilis FOI Inputs (Phase 1): %.5f\n', config.sy_foi_phase1);
    fprintf(fid, 'Syphilis FOI Inputs (Phase 2): %.5f\n', config.sy_foi_phase2);
    if isfield(config, 'sy_foi_phase3') && ~isempty(config.sy_foi_phase3)
        fprintf(fid, 'Syphilis FOI Inputs (Phase 3): %.5f\n', config.sy_foi_phase3);
    else
        fprintf(fid, 'Syphilis FOI Inputs (Phase 3): not set (uses Phase 1)\n');
    end
    fprintf(fid, 'Scenario: %d\n', config.scenario);
    fprintf(fid, 'is_calibration: %s\n', iif(config.is_calibration, 'true', 'false'));
    fprintf(fid, 'Intervention Start Year: %d\n', config.interventionStart_yr);
    fprintf(fid, 'Initial Population File: %s\n', describePath(initialPopFile, config.paths));
    fprintf(fid, '\n');
    
    % Flags
    fprintf(fid, 'Simulation Flags:\n');
    fprintf(fid, '----------------\n');
    fprintf(fid, 'HIV Simulation: %s\n', iif(config.flags.hivOn, 'On', 'Off'));
    fprintf(fid, 'HIV PrEP: %s\n', iif(config.flags.hivPrEPOn, 'On', 'Off'));
    fprintf(fid, 'Aging: %s\n', iif(config.flags.agingOn, 'On', 'Off'));
    fprintf(fid, 'PEH: %s\n', iif(config.flags.pehOn, 'On', 'Off'));
    fprintf(fid, 'Meth: %s\n', iif(config.flags.methOn, 'On', 'Off'));
    fprintf(fid, 'DP: %s\n', iif(config.flags.dpOn, 'On', 'Off'));
    
    fclose(fid);
end

% Simple if-else function for MATLAB
function result = iif(condition, trueValue, falseValue)
    if condition
        result = trueValue;
    else
        result = falseValue;
    end
end

function path_label = describePath(path_value, paths)
    % Avoid writing machine-specific absolute roots into generated run metadata.
    path_label = char(path_value);
    project_root = char(paths.root);
    results_root = char(paths.results);

    if strcmp(path_label, project_root)
        path_label = '<PROJECT_ROOT>';
    elseif startsWith(path_label, [project_root filesep])
        path_label = fullfile('<PROJECT_ROOT>', path_label(numel(project_root)+2:end));
    elseif strcmp(path_label, results_root)
        path_label = '<RESULTS_ROOT>';
    elseif startsWith(path_label, [results_root filesep])
        path_label = fullfile('<RESULTS_ROOT>', path_label(numel(results_root)+2:end));
    end
end

function [pool_created, pool] = ensureParallelPool(num_iterations, numCores, workingDir)
    % workingDir: base directory for job storage so it is consistent whether
    % SY_ShellScript is run standalone or called from calibration_optimization_grid.m.
    pool_created = false;
    pool = gcp('nocreate');

    reserveCores = 2;
    maxWorkers = min(num_iterations, max(1, numCores - reserveCores));
    if maxWorkers <= 1
        return;
    end

    if ~isempty(pool)
        fprintf('Reusing existing parallel pool with %d workers.\n', pool.NumWorkers);
        return;
    end

    if nargin < 3 || isempty(workingDir)
        paths = project_paths();
        workingDir = paths.root;
    end

    try
        slurm_id = getenv('SLURM_JOB_ID');
        if ~isempty(slurm_id)
            % On SLURM: prefer /scratch1 (fast local scratch); fall back to workingDir
            scratch1_base = fullfile('/scratch1', getenv('USER'), slurm_id);
            if exist('/scratch1', 'dir') && (exist(scratch1_base, 'dir') || mkdir(scratch1_base))
                job_folder = fullfile(scratch1_base, 'matlab_parpool');
            else
                job_folder = fullfile(workingDir, '.parpool_storage', slurm_id);
            end
            fprintf('Running on HPC (SLURM job %s). Creating LOCAL parallel pool with %d workers.\n', ...
                slurm_id, maxWorkers);
        else
            % Local run: store under workingDir so location matches SY_ShellScript standalone runs
            job_folder = fullfile(workingDir, '.parpool_storage');
            fprintf('Running locally. Creating LOCAL parallel pool with %d workers.\n', maxWorkers);
        end

        if ~exist(job_folder, 'dir'), mkdir(job_folder); end
        fprintf('  Job storage configured for local parallel workers.\n');

        c = parcluster('local');
        c.JobStorageLocation = job_folder;
        pool = parpool(c, maxWorkers, 'IdleTimeout', 30);
        pool_created = true;
        fprintf('Parallel pool created successfully.\n');
    catch ME
        warning('SY_ShellScript:parpool', 'Parallel pool creation failed: %s', ME.message);
        fprintf('  Falling back to sequential execution.\n');
        pool = [];
    end
end
