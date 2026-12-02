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
    'num_iterations', 150, ... % TOTAL iterations to compute and aggregate (SYPHILIS_NUM_ITERATIONS)
    'iter_start', 1, ...       % first iteration to compute; >1 (SYPHILIS_ITER_START) appends to existing iterations, only when the tally schema is unchanged
    'T', 23, ... %23
    'sy_foi_phase1', 0.086, ...
    'sy_foi_phase2', 0.081, ...
    'sy_foi_phase3', [], ...
    'scenarios', [0], ... % per-scenario HPC jobs set SYPHILIS_SCENARIO
    'is_calibration', false, ...
    'interventionStart_yr', 2027, ...
    'testVersionPrefix', 'Rev2026', ... % revision runs (DoxyPEP adherence 1); Jun2026 = submitted runs (adherence 0.785)
    'flags', struct(...
        'hivOn', 1, ...
        'hivPrEPOn', 1, ...
        'agingOn', 1, ...
        'pehOn', 1, ...
        'methOn', 1, ...
        'dpOn', 1, ...
        'dpMonthlyTest', 0, ... % 1 = test every DoxyPEP user every month (Jun2026 rule); 0 = test at initiation only
        'aidsDeathAll', 1, ... % 1 = HIV-related deaths for everyone with stage 3 (Rev2026); 0 = as in Jun2026 and the calibration (no one dies in that step)
        'eicKeep', 0, ... % 1 = once EIC, stay EIC (Jun2026); 0 = EIC re-evaluated from current services every update (Rev2026)
        'dxScreen', 1, ... % 1 = monthly screening draw, symptom pathway, late latent decay on screening (Rev2026); 0 = Jun2026 diagnosis probabilities
        'hivDxMonthly', 1, ... % 1 = HIV diagnosed monthly, at every syphilis test (Rev2026; needs dxScreen); 0 = Jun2026 yearly awareness step
        'trtOnce', 1, ... % 1 = one treatment-completion draw per opportunity (Rev2026); 0 = Jun2026, the same probability every month until treated
        'trtReoffer', 1, ... % 1 = men who did not complete treatment are offered it at their next screen (Rev2026); 0 = one chance only (tested 2026-11-07, not adopted)
        'natDeathStage3', 0, ... % 0 = no natural death for stage 3 HIV, who die only in the HIV-related step, as in the original HIV model (Rev2026, adopted 2026-11-07); 1 = natural death for everyone (rev2026b calibration runs); with aidsDeathAll = 0 stage 3 men keep natural death
        'syRRNormalize', 0 ... % 1 = normalize the age, race, HIV and PEH syphilis risk ratios (sy_rr_normalizer.m); 0 = as in Jun2026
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
    % Years simulated from 2013 (e.g. 11 = 2013-2023, the calibration period); earlier years are
    % unchanged by a shorter run
    env_T = getenv('SYPHILIS_T');
    if ~isempty(env_T)
        config.T = str2double(env_T);
        fprintf('Override: T = %d years (from SYPHILIS_T)\n', config.T);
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
    % Output prefix and DoxyPEP adherence (sensitivity analysis: SYPHILIS_DP_ADH=0.8 with its own prefix)
    env_prefix = getenv('SYPHILIS_PREFIX');
    if ~isempty(env_prefix)
        config.testVersionPrefix = env_prefix;
        fprintf('Override: output prefix = %s (from SYPHILIS_PREFIX)\n', config.testVersionPrefix);
    end
    env_dp_adh = getenv('SYPHILIS_DP_ADH');
    if ~isempty(env_dp_adh)
        config.dp_adh = str2double(env_dp_adh);
        fprintf('Override: DoxyPEP adherence = %.3f (from SYPHILIS_DP_ADH)\n', config.dp_adh);
    end
    % Sensitivity analysis (resistance that also lowers cure): SYPHILIS_CURE_MULT multiplies the cure probability of
    % every completed syphilis treatment from January of the intervention start year (sy_shellMod.m, section 3).
    % Unset: no multiplier, so every other run is unchanged.
    env_cure_mult = getenv('SYPHILIS_CURE_MULT');
    if ~isempty(env_cure_mult)
        config.cure_mult = str2double(env_cure_mult);
        if ~(isfinite(config.cure_mult) && config.cure_mult > 0 && config.cure_mult <= 1)
            error('SYPHILIS_CURE_MULT must be a number above 0 and at most 1, got "%s"', env_cure_mult);
        end
        fprintf('Override: syphilis cure probability x %.3f from the intervention start year (from SYPHILIS_CURE_MULT)\n', config.cure_mult);
    end
    env_prep_age = getenv('SYPHILIS_PREP_AGE_JUN2026');
    if ~isempty(env_prep_age)
        config.prep_age_jun2026 = str2double(env_prep_age);
        fprintf('Override: Jun2026 PrEP start and stop (one value for all ages) = %d (from SYPHILIS_PREP_AGE_JUN2026)\n', config.prep_age_jun2026);
    end
    env_rr_est = getenv('SYPHILIS_RR_EST');
    if ~isempty(env_rr_est)
        config.sy_rr_est = str2double(env_rr_est);
        fprintf('Override: EIC syphilis acquisition RR = %.2f (from SYPHILIS_RR_EST)\n', config.sy_rr_est);
    end
    env_late_dx = getenv('SYPHILIS_LATE_DX_MULT');
    if ~isempty(env_late_dx)
        config.sy_late_dx_mult = str2double(env_late_dx);
        fprintf('Override: late latent diagnosis probability multiplier = %.3f (from SYPHILIS_LATE_DX_MULT)\n', config.sy_late_dx_mult);
    end
    % Symptom-driven diagnosis probability (0.25) and late latent screening decay rate (0.1 a year before the
    % calibration). Used only with config.flags.dxScreen = 1.
    env_p_sym = getenv('SYPHILIS_P_SYM');
    if ~isempty(env_p_sym)
        config.sy_p_sym = str2double(env_p_sym);
        fprintf('Override: symptom-driven diagnosis probability = %.3f (from SYPHILIS_P_SYM)\n', config.sy_p_sym);
    end
    env_late_decay = getenv('SYPHILIS_LATE_DECAY');
    if ~isempty(env_late_decay)
        config.sy_late_decay = str2double(env_late_decay);
        fprintf('Override: late latent screening decay rate = %.3f a year (from SYPHILIS_LATE_DECAY)\n', config.sy_late_decay);
    end
    % Regression check against Jun2026: SYPHILIS_DP_MONTHLY_TEST=1, SYPHILIS_DP_ADH=0.785, SYPHILIS_RR_EST=1.5,
    % SYPHILIS_AIDS_DEATH_ALL=0, SYPHILIS_PREP_AGE_JUN2026=1, SYPHILIS_EIC_KEEP=1, SYPHILIS_DX_SCREEN=0,
    % SYPHILIS_TRT_MONTHLY=1 (SYPHILIS_DX_SCREEN=0 also restores the yearly HIV awareness step); for S48 / S49 also
    % SYPHILIS_DP_TARGET_DOSES_JUN2026=1 (the Jun2026 extra-start counts); for S18 also SYPHILIS_S18_FROM_2023=1
    env_trt_monthly = getenv('SYPHILIS_TRT_MONTHLY');
    if ~isempty(env_trt_monthly)
        config.flags.trtOnce = 1 - str2double(env_trt_monthly);
        fprintf('Override: treatment drawn every month until treated (Jun2026 rule) = %s (from SYPHILIS_TRT_MONTHLY)\n', env_trt_monthly);
    end
    env_trt_reoffer = getenv('SYPHILIS_TRT_REOFFER');
    if ~isempty(env_trt_reoffer)
        config.flags.trtReoffer = str2double(env_trt_reoffer);
        fprintf('Override: treatment offered again at the next screen = %d (from SYPHILIS_TRT_REOFFER)\n', config.flags.trtReoffer);
    end
    env_nat_death3 = getenv('SYPHILIS_NAT_DEATH_STAGE3');
    if ~isempty(env_nat_death3)
        config.flags.natDeathStage3 = str2double(env_nat_death3);
        fprintf('Override: natural death for men with stage 3 HIV = %d (from SYPHILIS_NAT_DEATH_STAGE3)\n', config.flags.natDeathStage3);
    end
    env_hiv_dx_yearly = getenv('SYPHILIS_HIV_DX_YEARLY');
    if ~isempty(env_hiv_dx_yearly)
        config.flags.hivDxMonthly = 1 - str2double(env_hiv_dx_yearly);
        fprintf('Override: yearly HIV awareness step (Jun2026 rule) = %s (from SYPHILIS_HIV_DX_YEARLY)\n', env_hiv_dx_yearly);
    end
    env_eic_keep = getenv('SYPHILIS_EIC_KEEP');
    if ~isempty(env_eic_keep)
        config.flags.eicKeep = str2double(env_eic_keep);
        fprintf('Override: EIC kept once assigned (Jun2026 rule) = %d (from SYPHILIS_EIC_KEEP)\n', config.flags.eicKeep);
    end
    env_dx_screen = getenv('SYPHILIS_DX_SCREEN');
    if ~isempty(env_dx_screen)
        config.flags.dxScreen = str2double(env_dx_screen);
        fprintf('Override: screening-based syphilis diagnosis = %d (from SYPHILIS_DX_SCREEN)\n', config.flags.dxScreen);
    end
    env_dp_monthly_test = getenv('SYPHILIS_DP_MONTHLY_TEST');
    if ~isempty(env_dp_monthly_test)
        config.flags.dpMonthlyTest = str2double(env_dp_monthly_test);
        fprintf('Override: DoxyPEP monthly testing = %d (from SYPHILIS_DP_MONTHLY_TEST)\n', config.flags.dpMonthlyTest);
    end
    env_s18_from_2023 = getenv('SYPHILIS_S18_FROM_2023');
    if ~isempty(env_s18_from_2023)
        config.flags.s18From2023 = str2double(env_s18_from_2023);
        fprintf('Override: S18 allows ages 15-17 from 2023 (Jun2026 rule) = %d (from SYPHILIS_S18_FROM_2023)\n', config.flags.s18From2023);
    end
    env_dp_target_doses = getenv('SYPHILIS_DP_TARGET_DOSES_JUN2026');
    if ~isempty(env_dp_target_doses)
        config.flags.dpTargetDosesJun2026 = str2double(env_dp_target_doses);
        fprintf('Override: S48/S49 extra DoxyPEP starts from the Jun2026 file = %d (from SYPHILIS_DP_TARGET_DOSES_JUN2026)\n', config.flags.dpTargetDosesJun2026);
    end
    env_aids_death_all = getenv('SYPHILIS_AIDS_DEATH_ALL');
    if ~isempty(env_aids_death_all)
        config.flags.aidsDeathAll = str2double(env_aids_death_all);
        fprintf('Override: HIV-related deaths for everyone with stage 3 = %d (from SYPHILIS_AIDS_DEATH_ALL)\n', config.flags.aidsDeathAll);
    end
    env_rr_normalize = getenv('SYPHILIS_RR_NORMALIZE');
    if ~isempty(env_rr_normalize)
        config.flags.syRRNormalize = str2double(env_rr_normalize);
        fprintf('Override: syphilis risk-ratio normalization = %d (from SYPHILIS_RR_NORMALIZE)\n', config.flags.syRRNormalize);
    end
    % Calibration parameter values (names of calibration_parameters.csv; apply_calibration.m), e.g.
    % SYPHILIS_CALIB="prep_init_mult=0.855,hiv_infect_mult=0.72"
    env_calib = getenv('SYPHILIS_CALIB');
    if ~isempty(env_calib)
        for calib_item = strsplit(env_calib, ',')
            calib_kv = strsplit(strtrim(calib_item{1}), '=');
            config.calib.(strtrim(calib_kv{1})) = str2double(calib_kv{2});
        end
        fprintf('Override: calibration values %s (from SYPHILIS_CALIB)\n', env_calib);
        clear calib_item calib_kv
    end
end

% Create output directory if it doesn't exist
if ~exist(config.dataDirHeader, 'dir')
    mkdir(config.dataDirHeader);
end

% Scenario descriptions, indexed by scenario ID + 1; '' = retired ID (code removed 2026-10-29, see git history)
scenario_descriptions = {
    'S0: base case'
    ''  % S1 retired
    'S2: 2x DP'
    'S3: 10x DP'
    'S4: 1.1x diagnosis'
    'S5: 1.3x diagnosis'
    'S6: 4x DP'
    'S7: 1.3x diagnosis for est'
    ''  % S8 retired
    ''  % S9 retired
    ''  % S10 retired
    ''  % S11 retired
    ''  % S12 retired
    ''  % S13 retired
    'S14: 6x DP'
    'S15: 8x DP'
    'S16: 20x DP'
    ''  % S17 retired
    'S18: DP allowed for people 15-18'
    ''  % S19 retired
    'S20: 18x DP for est'
    ''  % S21 retired
    ''  % S22 retired
    ''  % S23 retired
    ''  % S24 retired
    ''  % S25 retired
    ''  % S26 retired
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
    'S50: outreach screening program, 4,000 people a month'
    'S51: outreach screening program, 8,000 people a month'
    'S52: outreach screening program, 12,000 people a month'
    'S53: outreach screening program, 16,000 people a month'
    'S54: outreach screening program, 20,000 people a month'
    'S55: outreach screening program 4,000 a month + 6x DP'
    'S56: outreach screening program 4,000 a month + 12x DP'
    'S57: outreach screening program 4,000 a month + 18x DP'
    'S58: outreach screening program 8,000 a month + 6x DP'
    'S59: outreach screening program 8,000 a month + 12x DP'
    'S60: outreach screening program 8,000 a month + 18x DP'
    'S61: outreach screening program 12,000 a month + 6x DP'
    'S62: outreach screening program 12,000 a month + 12x DP'
    'S63: outreach screening program 12,000 a month + 18x DP'
    'S64: exact S50 budget (program 4,000 a month) redirected to EIC only: 6,374 a month'
    'S65: exact S50 budget (program 4,000 a month) redirected to non-EIC only: 3,646 a month'
    'S66: outreach screening program, 4,000 EIC men a month (the S50 number of people, EIC only)'
    'S67: outreach screening program, 4,000 non-EIC men a month (the S50 number of people, non-EIC only)'
    'S68: outreach screening program, 1,000 people a month'
    'S69: outreach screening program, 2,000 people a month'
    'S70: outreach screening program, 8,000 EIC men a month (the S51 number of people, EIC only)'
    'S71: outreach screening program, 8,000 non-EIC men a month (the S51 number of people, non-EIC only)'
    'S72: outreach screening program, 12,000 EIC men a month (the S52 number of people, EIC only)'
    'S73: outreach screening program, 12,000 non-EIC men a month (the S52 number of people, non-EIC only)'
    'S74: S14 extra DoxyPEP start visits (6x DP for all - S0) redirected to EIC only'
    'S75: S14 extra DoxyPEP start visits (6x DP for all - S0) redirected to non-EIC only'
    'S76: S35 extra DoxyPEP start visits (18x DP for all - S0) redirected to EIC only'
    'S77: S35 extra DoxyPEP start visits (18x DP for all - S0) redirected to non-EIC only'
    'S78: S66 + S74: program 4,000 EIC men a month + 6x DP extra start visits to EIC only'
    'S79: S67 + S75: program 4,000 non-EIC men a month + 6x DP extra start visits to non-EIC only'
    'S80: S72 + S76: program 12,000 EIC men a month + 18x DP extra start visits to EIC only'
    'S81: S73 + S77: program 12,000 non-EIC men a month + 18x DP extra start visits to non-EIC only'
    'S82: program 4,000 EIC men a month + 18x DP extra start visits to EIC only'
    'S83: program 4,000 non-EIC men a month + 18x DP extra start visits to non-EIC only'
    'S84: program 8,000 EIC men a month + 6x DP extra start visits to EIC only'
    'S85: program 8,000 non-EIC men a month + 6x DP extra start visits to non-EIC only'
    'S86: program 8,000 EIC men a month + 18x DP extra start visits to EIC only'
    'S87: program 8,000 non-EIC men a month + 18x DP extra start visits to non-EIC only'
    'S88: program 12,000 EIC men a month + 6x DP extra start visits to EIC only'
    'S89: program 12,000 non-EIC men a month + 6x DP extra start visits to non-EIC only'
    'S90: program 4,000 EIC men a month + 12x DP extra start visits to EIC only'
    'S91: program 4,000 non-EIC men a month + 12x DP extra start visits to non-EIC only'
    'S92: program 8,000 EIC men a month + 12x DP extra start visits to EIC only'
    'S93: program 8,000 non-EIC men a month + 12x DP extra start visits to non-EIC only'
    'S94: program 12,000 EIC men a month + 12x DP extra start visits to EIC only'
    'S95: program 12,000 non-EIC men a month + 12x DP extra start visits to non-EIC only'
};
for scenario = config.scenarios
    if scenario + 1 > numel(scenario_descriptions) || isempty(scenario_descriptions{scenario + 1})
        error('SY_ShellScript:scenario', 'Scenario %d is not defined.', scenario);
    end
end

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
            % Output folder <prefix>_S<scenario>_<suffix>. Rev2026 = revision runs; Jun2026 = submitted
            % runs (DoxyPEP adherence 0.785, monthly DoxyPEP testing), never overwritten.
            prefix = 'Rev2026';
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
    if isfield(config.flags, 'dpMonthlyTest')
        fprintf(fid, 'DP syphilis testing: %s\n', iif(config.flags.dpMonthlyTest==1, 'every month', 'at initiation'));
    end
    if isfield(config.flags, 'aidsDeathAll')
        fprintf(fid, 'HIV-related deaths: %s\n', iif(config.flags.aidsDeathAll==1, 'everyone with stage 3', 'none (as in Jun2026 and the calibration)'));
    end
    fprintf(fid, 'Natural death, stage 3 HIV: %s\n', iif(~(isfield(config.flags, 'aidsDeathAll') && config.flags.aidsDeathAll==1) || ...
        (isfield(config.flags, 'natDeathStage3') && config.flags.natDeathStage3==1), ...
        'yes (rev2026b calibration runs; Jun2026)', 'no, HIV-related step only (original HIV model; Rev2026)'));
    if isfield(config.flags, 'syRRNormalize')
        fprintf(fid, 'Syphilis risk-ratio normalization: %s\n', iif(config.flags.syRRNormalize==1, 'on', 'off'));
    end
    fprintf(fid, 'PrEP start and stop: %s\n', iif(isfield(config, 'prep_age_jun2026') && config.prep_age_jun2026==1, ...
        'Jun2026 (one value for all ages)', 'Rev2026 (by age)'));
    fprintf(fid, 'Care status (EIC): %s\n', iif(isfield(config.flags, 'eicKeep') && config.flags.eicKeep==1, ...
        'kept once assigned (Jun2026)', 'service-based each month (Rev2026)'));
    if isfield(config.flags, 'dxScreen') && config.flags.dxScreen==0
        fprintf(fid, 'Syphilis diagnosis: Jun2026 diagnosis probabilities\n');
    else
        p_sym_txt = '0.25 (default)';
        if isfield(config, 'sy_p_sym'), p_sym_txt = num2str(config.sy_p_sym); end
        decay_txt = '0.1 (default)';
        if isfield(config, 'sy_late_decay'), decay_txt = num2str(config.sy_late_decay); end
        fprintf(fid, 'Syphilis diagnosis: screening draw + symptom pathway (Rev2026); symptom probability %s, late latent decay %s a year\n', ...
            p_sym_txt, decay_txt);
    end
    fprintf(fid, 'HIV diagnosis: %s\n', iif(~(isfield(config.flags, 'dxScreen') && config.flags.dxScreen==0) && ...
        ~(isfield(config.flags, 'hivDxMonthly') && config.flags.hivDxMonthly==0), ...
        'monthly, at every syphilis test (Rev2026)', 'yearly awareness step (Jun2026)'));
    fprintf(fid, 'Syphilis treatment: %s\n', iif(isfield(config.flags, 'trtOnce') && config.flags.trtOnce==0, ...
        'the same completion probability every month until treated (Jun2026)', ...
        iif(isfield(config.flags, 'trtReoffer') && config.flags.trtReoffer==0, ...
            'one completion draw per diagnosis; failures offered again, non-completers never (one chance)', ...
            'one completion draw per opportunity; failures offered again, non-completers at their next screen (Rev2026)')));
    if isfield(config, 'dp_adh') && ~isempty(config.dp_adh)
        fprintf(fid, 'DoxyPEP adherence (SYPHILIS_DP_ADH): %g\n', config.dp_adh);
    end
    if isfield(config, 'cure_mult') && ~isempty(config.cure_mult)
        fprintf(fid, 'Syphilis cure probability multiplier from %d (SYPHILIS_CURE_MULT): %g\n', ...
            config.interventionStart_yr, config.cure_mult);
    end
    if isfield(config, 'calib') && ~isempty(config.calib)
        fprintf(fid, 'Calibration values: %s\n', strjoin(cellfun(@(n) sprintf('%s = %g', n, config.calib.(n)), ...
            fieldnames(config.calib), 'UniformOutput', false), ', '));
    end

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
