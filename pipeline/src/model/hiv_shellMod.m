%%%%%%%%%%%%% HIV-Syphilis Interaction Model %%%%%%%%%%%%%%%%%%%%%%%%%
% This model simulates the interactions between HIV and syphilis in a population.
% Key interactions include:
% 1. Diagnosis Interactions:
%    - When PWH (People with HIV) get HIV diagnosis, they also get syphilis diagnosis if infected
%    - When PWH get syphilis diagnosis, they also get HIV diagnosis if infected
% 2. Infection Interactions:
%    - PWH have a higher risk of syphilis infection
%    - Syphilis-infected individuals have a higher risk of HIV infection
% 3. DoxyPEP Interactions:
%    - People on PrEP have higher rates of starting DoxyPEP
%    - People on PrEP have lower rates of stopping DoxyPEP
% 4. Treatment Interactions:
%    - Syphilis treatment is less effective on PWH
% Future Considerations:
% 1. PrEP interactions with syphilis treatment
% 2. HIV transition rates affected by syphilis status
% 3. HIV treatment interactions with syphilis treatment

% Load parameters and configurations
load_parameters;
% Calibration overrides (config.calib, from pipeline/calibration/run_calibration_job.m): in-memory values only, set
% before the normalization so it uses the set's risk ratios
if isfield(config, 'calib') && ~isempty(config.calib)
    apply_calibration;
end
% Normalization of the calibrated syphilis risk ratios (1 unless config.flags.syRRNormalize = 1)
sy_risk_ratios.norm = sy_rr_normalizer(sy_risk_ratios, config);
if sy_risk_ratios.norm ~= 1
    fprintf('Syphilis risk-ratio normalization: transmission intensity x %.4f\n', sy_risk_ratios.norm);
end
% Save the risk ratios the run uses (after config.calib and the normalization) if the file does not exist; not in
% calibration runs (their values are in param_sets.csv)
risk_ratios_file = fullfile(testVersionPath, 'sy_risk_ratios.txt');
if ~exist(risk_ratios_file, 'file') && ~(isfield(config, 'is_calibration') && config.is_calibration)
    fid = fopen(risk_ratios_file, 'w');
    fprintf(fid, 'Syphilis Risk Ratios\n');
    fprintf(fid, '===================\n\n');
    fprintf(fid, 'Age 15-24: %.2f\n', sy_risk_ratios.age1524);
    fprintf(fid, 'Age 25-34: %.2f\n', sy_risk_ratios.age2534);
    fprintf(fid, 'Age 35-44: %.2f\n', sy_risk_ratios.age3544);
    fprintf(fid, 'Age 45+: %.2f\n', sy_risk_ratios.age45);
    fprintf(fid, 'Race Multipliers: [%.2f %.2f %.2f]\n', sy_risk_ratios.race);
    fprintf(fid, 'HIV Multiplier: %.2f\n', sy_risk_ratios.hiv);
    fprintf(fid, 'Meth Multiplier: %.2f\n', sy_risk_ratios.meth);
    fprintf(fid, 'PEH Multiplier: %.2f\n', sy_risk_ratios.peh);
    fprintf(fid, 'DoxyPEP Multiplier (on PrEP): %.2f\n', sy_risk_ratios.dp_onprep);
    fprintf(fid, 'DoxyPEP Multiplier (not on PrEP): %.2f\n', sy_risk_ratios.dp_offprep);
    fprintf(fid, 'DoxyPEP Adherence: %.3f\n', sy_risk_ratios.dp_adh);
    fprintf(fid, 'Established Patients Multiplier: %.2f\n', sy_risk_ratios.est);
    fprintf(fid, 'Normalization factor on the transmission intensity: %.4f\n', sy_risk_ratios.norm);
    fclose(fid);
    fprintf('Saved sy_risk_ratios to %s\n', risk_ratios_file);
end
% Care status (updatePatientStatus.m): service-based each month (Rev2026) unless config.flags.eicKeep = 1 (Jun2026).
% Syphilis diagnosis (sy_shellMod.m section 5): screening draw and symptom pathway (Rev2026) unless
% config.flags.dxScreen = 0 (Jun2026 diagnosis probabilities from sy_aware_*.csv).
eic_keep = isfield(config.flags, 'eicKeep') && config.flags.eicKeep == 1;
dx_screen = ~(isfield(config.flags, 'dxScreen') && config.flags.dxScreen == 0);
% HIV diagnosis (sy_shellMod.m section 5): monthly, tested with syphilis, plus symptom-driven (Rev2026, needs dx_screen)
% unless config.flags.hivDxMonthly = 0 (Jun2026 yearly awareness step 2.3). Treatment (sy_shellMod.m sections 2-3): one
% completion draw per opportunity (Rev2026) unless config.flags.trtOnce = 0 (Jun2026: every month until treated).
hiv_dx_monthly = dx_screen && ~(isfield(config.flags, 'hivDxMonthly') && config.flags.hivDxMonthly == 0);
trt_once = ~(isfield(config.flags, 'trtOnce') && config.flags.trtOnce == 0);
% Test switch (2026-11-07, not adopted): config.flags.trtReoffer = 0, no treatment offer at the next screen for men who
% did not complete (one chance; sy_shellMod.m section 5).
trt_reoffer_on = trt_once && ~(isfield(config.flags, 'trtReoffer') && config.flags.trtReoffer == 0);
% Natural death of men with stage 3 HIV (2.10): none when the HIV-related step is on (Rev2026, adopted 2026-11-07), as in
% the original HIV model, where stage 3 men die only in that step (2.9) at the natural probability x DeathCalib;
% config.flags.natDeathStage3 = 1 restores it (the rev2026b calibration runs). With aidsDeathAll = 0 (Jun2026 code path,
% no deaths in 2.9) stage 3 men keep natural death, so Jun2026 runs reproduce.
aids_death_on = isfield(config.flags, 'aidsDeathAll') && config.flags.aidsDeathAll == 1;
nat_death_stage3 = ~aids_death_on || (isfield(config.flags, 'natDeathStage3') && config.flags.natDeathStage3 == 1);

% A directory to save state matrix
state_matrices_path = convertStringsToChars(sim_dataDir);

% Initial population from CSV file
[state_matrix, StateMatCols] = read_table(initialPopFile);
% Undiagnosed early syphilis pool in December 2012 set in memory (calibration parameter; [] = as in the file)
if ~isempty(sy_early_pool_n)
    state_matrix = set_early_pool(state_matrix, StateMatCols, sy_early_pool_n, sy_early_pool_seed);
end

% Load demographic group definitions and mixing matrix configurations
[demog_table, DemogTblCols] = create_demog_groups(demog_var_def_file);
[mixing_table, MixingTblCols] = create_demog_groups(mixing_mat_def_file);
mixing_matrix = importdata(mixing_mat_file);

% Load partner count data for transmission calculations
numPartners = importdata(num_partners_file);
numPartners_mth = importdata(numPartners_mth_path);

% Initialize tally tracking variable
finalTransitionTally = [];

% Clean up previous simulation data
delete(fullfile(sim_dataDir, '*.mat'));

% save iniital population as a state matrix named 0.mat (not in calibration mode, which keeps only the tally)
if ~config.is_calibration
    matrix_name = fullfile(state_matrices_path, int2str(0));
    save(matrix_name, 'state_matrix');
end

% Initialize tally matrix for tracking monthly statistics
% Note: T*12+1 rows for monthly records
% - Syphilis data recorded monthly
% - HIV data recorded annually in December (month 12)
%
% In calibration mode (config.is_calibration=true; pipeline/calibration/calibration_driver.m):
%   - tally_info is pre-loaded in config.tally_info to avoid repeated disk reads
%   - Only the columns in config.cal_tally_headers are written (year, month and every column of
%     calibration_targets.csv); all other columns are still computed (no simulation logic changes).
%   - DPTally tracking and writing and the yearly state matrices are skipped.
if isfield(config, 'tally_info') && ~isempty(config.tally_info)
    tally_info = config.tally_info;
else
    tally_info = readtable(config.paths.tallyInfoFile);
end
tallyHeaders = tally_info.tally_name;

% Extract current state variables for initial calculations
alive = state_matrix(:, StateMatCols.alive);
alive_idx = find(alive);
hiv_status = state_matrix(:, StateMatCols.hiv_status);
hiv_aware = state_matrix(:, StateMatCols.hiv_aware);
hiv_trt = state_matrix(:, StateMatCols.hiv_trt);
prep = state_matrix(:, StateMatCols.prep);
sy_status = state_matrix(:, StateMatCols.sy_status);
sy_aware = state_matrix(:, StateMatCols.sy_aware);
doxypep = state_matrix(:, StateMatCols.doxypep);
peh = state_matrix(:, StateMatCols.peh);
meth = state_matrix(:, StateMatCols.meth);
race = state_matrix(:, StateMatCols.race);
age = state_matrix(:, StateMatCols.age);
new_patient = state_matrix(:, StateMatCols.new);

% Initialize tally matrix with zeros (Month+1 to include initial state)
tally = zeros(Month+1, length(tallyHeaders));

% Yearly DP tally: unique people ever on DP and average months on DP per year
dp_tally_headers = { ...
    'year', ...
    'dp_unique_yr_total', 'dp_unique_yr_b', 'dp_unique_yr_h', 'dp_unique_yr_w', ...
    'dp_unique_yr_age1',  'dp_unique_yr_age2',  'dp_unique_yr_age3',  'dp_unique_yr_age4',  'dp_unique_yr_age5', ...
    'dp_unique_yr_b_age1','dp_unique_yr_b_age2','dp_unique_yr_b_age3','dp_unique_yr_b_age4','dp_unique_yr_b_age5', ...
    'dp_unique_yr_h_age1','dp_unique_yr_h_age2','dp_unique_yr_h_age3','dp_unique_yr_h_age4','dp_unique_yr_h_age5', ...
    'dp_unique_yr_w_age1','dp_unique_yr_w_age2','dp_unique_yr_w_age3','dp_unique_yr_w_age4','dp_unique_yr_w_age5', ...
    'dp_avg_months_total','dp_avg_months_b','dp_avg_months_h','dp_avg_months_w', ...
    'dp_avg_months_age1', 'dp_avg_months_age2', 'dp_avg_months_age3', 'dp_avg_months_age4', 'dp_avg_months_age5', ...
    'dp_avg_months_b_age1','dp_avg_months_b_age2','dp_avg_months_b_age3','dp_avg_months_b_age4','dp_avg_months_b_age5', ...
    'dp_avg_months_h_age1','dp_avg_months_h_age2','dp_avg_months_h_age3','dp_avg_months_h_age4','dp_avg_months_h_age5', ...
    'dp_avg_months_w_age1','dp_avg_months_w_age2','dp_avg_months_w_age3','dp_avg_months_w_age4','dp_avg_months_w_age5', ...
    'dp_unique_yr_age1824', 'dp_avg_months_age1824'};   % ages 18-24, appended last (young-adults paper)
dp_yearly_tally = zeros(config.T, length(dp_tally_headers));

% Record initial population state (December 2012)
init_row = [2012, 12,...
    zeros(101, 1)',...
    sum(hiv_status==0 & alive==1), sum(hiv_status==1 & alive==1), sum(hiv_status==2 & alive==1), sum(hiv_status==3 & alive==1),...
    sum(hiv_trt==1 & alive==1),...
    sum(prep==1 & alive==1),...
    sum(sy_status==0 & alive==1), sum(sy_status==1 & alive==1), sum(sy_status==2 & alive==1),...
    sum(sy_status==1 & alive==1 & hiv_status~=0), sum(sy_status==1 & alive==1 & peh==1),...
    sum(sy_status==1 & alive==1 & meth==1), sum(sy_status==1 & alive==1 & race==0),...
    sum(sy_status==1 & alive==1 & race==1), sum(sy_status==1 & alive==1 & race==2),...
    sum(sy_status==1 & alive==1 & age>=15 & age<=24), sum(sy_status==1 & alive==1 & age>=25 & age<=29),...
    sum(sy_status==1 & alive==1 & age>=30 & age<=34), sum(sy_status==1 & alive==1 & age>=35 & age<=44),...
    sum(sy_status==1 & alive==1 & age>=45),...
    sum(doxypep==1 & alive==1),...
    sum(sy_status==1 & sy_aware==1 & alive==1), sum(sy_status==2 & sy_aware==1 & alive==1),...
    sum(peh==1 & alive==1), sum(meth==1 & alive==1), sum(alive==1)];

% Write only the leading columns this row defines; the rest of the tally row
% stays zero (tally is pre-allocated to length(tallyHeaders)). Assigning by
% width like this is robust to tally_info.csv growth — no hardcoded zero pad.
tally(1, 1:numel(init_row)) = init_row;
 
avg_early_sy_mth = 0;

% Pre-load monthly extra-dose lookup for S45/S46/S47 (exact-budget targeting to 18-24)
% Rev2026 file (age_targeted_extra_doses_monthly_rev2026.csv, built by
% analysis/main_paper/build_targeted_dp_starts.py): extra DoxyPEP start visits a month
% (starts + men positive at the start visit) of the base-case Rev2026 runs, iterations 1-300:
%   s45 = S2  - S0  (2x DP for all redirected to 18-24)
%   s46 = S6  - S0  (4x DP for all redirected to 18-24)
%   s47 = S14 - S0  (6x DP for all redirected to 18-24)
% config.flags.dpTargetDosesJun2026 = 1 reads the Jun2026 file (new_on_dp_total differences, Apr082026 runs).
if config.scenario == 45 || config.scenario == 46 || config.scenario == 47
    dp_extra_age_file = 'age_targeted_extra_doses_monthly_rev2026.csv';
    if isfield(config.flags, 'dpTargetDosesJun2026') && config.flags.dpTargetDosesJun2026 == 1
        dp_extra_age_file = 'age_targeted_extra_doses_monthly.csv';
    end
    dp_extra_lookup = readtable( ...
        fullfile(config.paths.transitionInputs, dp_extra_age_file), ...
        'CommentStyle', '#');
end

% Pre-load monthly extra-dose lookup for S48/S49 (exact-budget targeting to EIC / non-EIC)
% Source: AvgTally_*.csv difference in new_on_dp_total per (year, month):
%   s48 = S32 - S0  (12x DP for all redirected to established patients only)
%   s49 = S32 - S0  (12x DP for all redirected to new patients only)
% Both columns hold the same value (same S32 - S0 budget); the targeting
% subgroup differs (set in sy_shellMod via dp_extra_eic_monthly / dp_extra_nonEic_monthly).
% Rev2026 runs read the counts rebuilt from the Rev2026 base runs (..._rev2026.csv);
% config.flags.dpTargetDosesJun2026 = 1 (SYPHILIS_DP_TARGET_DOSES_JUN2026) reads the Jun2026 file.
if config.scenario == 48 || config.scenario == 49
    dp_extra_subgroup_file = 'subgroup_targeted_extra_doses_monthly_rev2026.csv';
    if isfield(config.flags, 'dpTargetDosesJun2026') && config.flags.dpTargetDosesJun2026 == 1
        dp_extra_subgroup_file = 'subgroup_targeted_extra_doses_monthly.csv';
    end
    dp_extra_subgroup_lookup = readtable( ...
        fullfile(config.paths.transitionInputs, dp_extra_subgroup_file), ...
        'CommentStyle', '#');
end

% Pre-load the outreach screening program for S50+: people screened a month, the care-status
% group the draw comes from (all / est = EIC only / new = not-EIC only) and the DoxyPEP
% start-rate multiplier of the combined strategies (1 = status quo rates).
% Source: input_data/transitions/outreach_screening_programs.csv, one row per scenario.
% Scenarios >= 50 without a row run no program.
prog_screen_size = 0;
prog_screen_target = 'all';
prog_dp_multiplier = 1.0;
prog_dp_target = 'none';
if config.scenario >= 50
    prog_lookup = readtable( ...
        fullfile(config.paths.transitionInputs, 'outreach_screening_programs.csv'), ...
        'CommentStyle', '#');
    prog_row = prog_lookup(prog_lookup.scenario == config.scenario, :);
    if ~isempty(prog_row)
        prog_screen_target = prog_row.target{1};
        if ~any(strcmp(prog_screen_target, {'all', 'est', 'new'}))
            error('hiv_shellMod:outreachTarget', ...
                'Outreach screening target ''%s'' is not one of all / est / new.', prog_screen_target);
        end
        prog_screen_size = prog_row.monthly_screens;
        if ismember('dp_multiplier', prog_lookup.Properties.VariableNames)
            prog_dp_multiplier = prog_row.dp_multiplier;
        end
        if ~(isfinite(prog_screen_size) && prog_screen_size >= 0 && isfinite(prog_dp_multiplier) && prog_dp_multiplier > 0)
            error('hiv_shellMod:outreachRow', 'Bad outreach screening row for scenario %d.', config.scenario);
        end
        % Targeted DoxyPEP (S74-S95): dp_target est / new forces, each month from the intervention start year, the
        % extra start visits of dp_extra x DoxyPEP for all (column extra_<dp_extra>x of
        % targeted_dp_extra_starts_rev2026.csv) in that group, through the S48 / S49 code in sy_shellMod (section 4).
        if ismember('dp_target', prog_lookup.Properties.VariableNames)
            prog_dp_target = prog_row.dp_target{1};
            if ~any(strcmp(prog_dp_target, {'none', 'est', 'new'}))
                error('hiv_shellMod:outreachDpTarget', ...
                    'Targeted DoxyPEP group ''%s'' is not one of none / est / new.', prog_dp_target);
            end
            if ~strcmp(prog_dp_target, 'none')
                prog_dp_extra_col = sprintf('extra_%dx', prog_row.dp_extra);
                prog_dp_extra_lookup = readtable( ...
                    fullfile(config.paths.transitionInputs, 'targeted_dp_extra_starts_rev2026.csv'), ...
                    'CommentStyle', '#');
                if ~ismember(prog_dp_extra_col, prog_dp_extra_lookup.Properties.VariableNames) || prog_dp_multiplier ~= 1
                    error('hiv_shellMod:outreachDpExtra', ...
                        'Scenario %d: targeted DoxyPEP needs dp_multiplier 1 and a column %s.', ...
                        config.scenario, prog_dp_extra_col);
                end
            elseif prog_row.dp_extra ~= 0
                error('hiv_shellMod:outreachDpExtra', 'Scenario %d: dp_extra set without dp_target.', config.scenario);
            end
        end
    end
end

% HIV simulation loop: Process each year
for t = 1:config.T
    % Calculate current year (starting from 2012)
    yearNum = 2012 + t;

    % Calculate index for the last month of current year
    yearly_idx = 12*(t-1)+12+1;

    %%%%%%%%%%%%%%%%% 1. Syphilis Simulation %%%%%%%%%%%%%%%%%
    % Process syphilis dynamics for the year:
    % - Monthly new births
    % - Monthly syphilis transmission and progression
    % - Monthly diagnosis and treatmentco

    if yearNum < 2019
        sy_foi = config.sy_foi_phase1;
    elseif (yearNum >= 2019) && (yearNum <= 2026)
        sy_foi = config.sy_foi_phase2;
    elseif isfield(config, 'sy_foi_phase3') && ~isempty(config.sy_foi_phase3)
        sy_foi = config.sy_foi_phase3;
    else
        sy_foi = config.sy_foi_phase1;
    end

    %%%%%%%%%%%%%% Intervention Scenarios %%%%%%%%%%%%%%%%%
    % Default multipliers (1.0 = no change); targeting scenarios use CSV paths instead
    sy_diagnosis_multiplier = 1.0;
    sy_dx_mult_est = 1.0; % screening multipliers by care status (S7, S27) when dx_screen; the CSV paths otherwise
    sy_dx_mult_new = 1.0;
    doxypep_multiplier = 1.0;
    
    % Apply different intervention strategies based on scenario and year
    if config.scenario~=0
        if yearNum >= config.interventionStart_yr
            % Select appropriate transition rates based on intervention scenario
            if config.scenario==2 % S2: 2x DP for all (multiplier)
                doxypep_multiplier = 2.0;
            elseif config.scenario==3 % S3: 10x DP for all (multiplier)
                doxypep_multiplier = 10.0;
            elseif config.scenario==4 % S4: 1.1x diagnosis for ALL (multiplier)
                sy_diagnosis_multiplier = 1.1;
            elseif config.scenario==5 % S5: 1.3x diagnosis for ALL (multiplier)
                sy_diagnosis_multiplier = 1.3;
            elseif config.scenario==6 % S6: 4x DP for all (multiplier)
                doxypep_multiplier = 4.0;
            elseif config.scenario==7 % S7: 1.3x diagnosis for established ONLY (targeting -> CSV paths)
                sy_aware_early_path = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_est_early.csv');
                sy_aware_late_path  = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_est_late.csv');
                sy_dx_mult_est = 1.3;
            elseif config.scenario==14 % S14: 6x DP for all (multiplier)
                doxypep_multiplier = 6.0;
            elseif config.scenario==15 % S15: 8x DP for all (multiplier)
                doxypep_multiplier = 8.0;
            elseif config.scenario==16 % S16: 20x DP for all (multiplier)
                doxypep_multiplier = 20.0;
            elseif config.scenario==18 % S18: DP allowed for people 15-18 (no path override; sy_shellMod relaxes age)
                % doxypep_path left unset
            elseif config.scenario==20 % S20: 18x DP for established only (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '18x_doxypep_on_est.csv');
            elseif config.scenario==27 % S27: 1.3x diagnosis for new only (csv path)
                sy_aware_early_path = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_new_early.csv');
                sy_aware_late_path = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_new_late.csv');
                sy_dx_mult_new = 1.3;
            elseif config.scenario==28 % S28: 18x DP for new only (csv path)
                doxypep_path = fullfile(config.paths.transitionInputs, '18x_doxypep_on_new.csv');
            elseif config.scenario==29 % S29: 1.2x diagnosis for ALL (multiplier)
                sy_diagnosis_multiplier = 1.2;
            elseif config.scenario==30 % S30: 1.4x diagnosis for ALL (multiplier)
                sy_diagnosis_multiplier = 1.4;
            elseif config.scenario==31 % S31: 1.5x diagnosis for ALL (multiplier)
                sy_diagnosis_multiplier = 1.5;
            elseif config.scenario==32 % S32: 12x DP for all (multiplier)
                doxypep_multiplier = 12.0;
            elseif config.scenario==33 % S33: 14x DP for all (multiplier)
                doxypep_multiplier = 14.0;
            elseif config.scenario==34 % S34: 16x DP for all (multiplier)
                doxypep_multiplier = 16.0;
            elseif config.scenario==35 % S35: 18x DP for all (multiplier)
                doxypep_multiplier = 18.0;
            elseif config.scenario==36 % S36: 1.1x diagnosis + 6x DP
                sy_diagnosis_multiplier = 1.1;
                doxypep_multiplier = 6.0;
            elseif config.scenario==37 % S37: 1.1x diagnosis + 12x DP
                sy_diagnosis_multiplier = 1.1;
                doxypep_multiplier = 12.0;
            elseif config.scenario==38 % S38: 1.1x diagnosis + 18x DP
                sy_diagnosis_multiplier = 1.1;
                doxypep_multiplier = 18.0;
            elseif config.scenario==39 % S39: 1.2x diagnosis + 6x DP
                sy_diagnosis_multiplier = 1.2;
                doxypep_multiplier = 6.0;
            elseif config.scenario==40 % S40: 1.2x diagnosis + 12x DP
                sy_diagnosis_multiplier = 1.2;
                doxypep_multiplier = 12.0;
            elseif config.scenario==41 % S41: 1.2x diagnosis + 18x DP
                sy_diagnosis_multiplier = 1.2;
                doxypep_multiplier = 18.0;
            elseif config.scenario==42 % S42: 1.3x diagnosis + 6x DP
                sy_diagnosis_multiplier = 1.3;
                doxypep_multiplier = 6.0;
            elseif config.scenario==43 % S43: 1.3x diagnosis + 12x DP
                sy_diagnosis_multiplier = 1.3;
                doxypep_multiplier = 12.0;
            elseif config.scenario==44 % S44: 1.3x diagnosis + 18x DP
                sy_diagnosis_multiplier = 1.3;
                doxypep_multiplier = 18.0;
            elseif config.scenario==45 || config.scenario==46 || config.scenario==47
                % S45/S46/S47: exact S2/S6/S14 budget redirected to 18-24.
                % Baseline rates apply to all ages; per-month forced extras for
                % 18-24 are looked up inside the monthly loop below.
            elseif config.scenario==48 || config.scenario==49
                % S48/S49: exact S32 budget (12x DP for all) redirected to
                % established (EIC) / new (non-EIC) patients. Baseline rates
                % apply to everyone; per-month forced extras for the targeted
                % subgroup are looked up inside the monthly loop below.
            elseif config.scenario >= 50
                % S50+: outreach screening program (prog_screen_size people a month from the
                % prog_screen_target group; outreach_screening_programs.csv). The monthly draw is
                % made in sy_shellMod. S50-S54, S64-S95: status quo DoxyPEP rates (multiplier 1); S74-S95 add
                % forced DoxyPEP starts in one care-status group (dp_target, looked up in the monthly loop below).
                % Combined strategies S55-S63: the program plus 6x / 12x / 18x DoxyPEP starts.
                doxypep_multiplier = prog_dp_multiplier;
            end
        end
    end

    % No 2020 COVID adjustment to diagnosis (observed 2019-2020 drop about 10%, recovered in 2021)

    % Initialize yearly DP tracking vectors (reset at the start of each calendar year)
    dp_ever_flags  = false(size(state_matrix, 1), 1);
    dp_month_count = zeros(size(state_matrix, 1), 1);

    % Process syphilis dynamics for each month
    for mth = 1:12
        % S45/S46/S47: look up the exact monthly extra DP doses to redirect to 18-24
        dp_extra_1824_monthly = 0;
        if (config.scenario == 45 || config.scenario == 46 || config.scenario == 47) ...
                && yearNum >= config.interventionStart_yr
            row = dp_extra_lookup(dp_extra_lookup.year == yearNum & dp_extra_lookup.month == mth, :);
            if ~isempty(row)
                if config.scenario == 45
                    dp_extra_1824_monthly = row.s45_monthly_extra;
                elseif config.scenario == 46
                    dp_extra_1824_monthly = row.s46_monthly_extra;
                else
                    dp_extra_1824_monthly = row.s47_monthly_extra;
                end
            end
        end

        % S48/S49: look up the exact monthly extra DP doses to redirect to EIC / non-EIC
        dp_extra_eic_monthly = 0;
        dp_extra_nonEic_monthly = 0;
        if (config.scenario == 48 || config.scenario == 49) ...
                && yearNum >= config.interventionStart_yr
            row = dp_extra_subgroup_lookup( ...
                dp_extra_subgroup_lookup.year == yearNum & ...
                dp_extra_subgroup_lookup.month == mth, :);
            if ~isempty(row)
                if config.scenario == 48
                    dp_extra_eic_monthly = row.s48_monthly_extra;
                else
                    dp_extra_nonEic_monthly = row.s49_monthly_extra;
                end
            end
        end
        % S74-S95: targeted DoxyPEP of outreach_screening_programs.csv (dp_target / dp_extra), the same forced draw
        if ~strcmp(prog_dp_target, 'none') && yearNum >= config.interventionStart_yr
            row = prog_dp_extra_lookup(prog_dp_extra_lookup.year == yearNum & prog_dp_extra_lookup.month == mth, :);
            if ~isempty(row)
                if strcmp(prog_dp_target, 'est')
                    dp_extra_eic_monthly = row.(prog_dp_extra_col);
                else
                    dp_extra_nonEic_monthly = row.(prog_dp_extra_col);
                end
            end
        end

        % S50+: people screened by the outreach program this month
        prog_screen_monthly = 0;
        if prog_screen_size > 0 && yearNum >= config.interventionStart_yr
            prog_screen_monthly = prog_screen_size;
        end

        sy_shellMod;
        % Record monthly syphilis statistics
        month_idx = 12*(t-1)+mth+1;
        tally(month_idx,:) = sy_tally_monthly;

        % Update DP yearly tracking: births prepend rows, so grow vectors first
        % (skipped in calibration mode — DP metrics not needed for screening)
        if ~config.is_calibration
            n_new = size(state_matrix, 1) - length(dp_ever_flags);
            if n_new > 0
                dp_ever_flags  = [false(n_new, 1); dp_ever_flags];
                dp_month_count = [zeros(n_new, 1); dp_month_count];
            end
            dp_now = state_matrix(:, StateMatCols.doxypep) == 1 & state_matrix(:, StateMatCols.alive) == 1;
            dp_ever_flags  = dp_ever_flags  | dp_now;
            dp_month_count = dp_month_count + double(dp_now);
        end
    end

    % Compute and store yearly DP metrics after all 12 months (skip in calibration mode)
    if ~config.is_calibration
        dp_yearly_tally(t, :) = computeDPYearlyMetrics( ...
            dp_ever_flags, dp_month_count, state_matrix, StateMatCols, yearNum);
    end

    % Update PrEP adoption rates based on historical changes
    % 2014-2017: Initial PrEP adoption period
    if yearNum ==2014
        prepOn_transition_path = prepOn_transition_path_2014;
    elseif yearNum == 2015
        prepOn_transition_path = prepOn_transition_path_2015;
    elseif yearNum == 2016
        prepOn_transition_path = prepOn_transition_path_2016;
    end
    
    % 2017-2020: Period of increased PrEP adoption
    if yearNum >= 2017 && yearNum < 2020
        prepOn_transition_path = prepOn_transition_path_2017;
        prepOff_transition_path = prepOff_transition_path_2017;
    end  

    % 2020+: Current PrEP adoption rates
    if yearNum >= 2020
        prepOn_transition_path = prepOn_transition_path_2020;
    end 

    %%%%%%%%%%%%%%%%% 2. HIV Simulation %%%%%%%%%%%%%%%%%
    % Extract current state variables for HIV calculations
    alive = state_matrix(:, StateMatCols.alive);
    alive_idx = find(alive);
    age = state_matrix(:, StateMatCols.age);
    race = state_matrix(:, StateMatCols.race);
    hiv_status = state_matrix(:, StateMatCols.hiv_status);
    hiv_aware = state_matrix(:, StateMatCols.hiv_aware);
    hiv_trt = state_matrix(:, StateMatCols.hiv_trt);
    sy_status = state_matrix(:, StateMatCols.sy_status);
    sy_aware = state_matrix(:, StateMatCols.sy_aware);
    doxypep = state_matrix(:, StateMatCols.doxypep);
    prep = state_matrix(:, StateMatCols.prep);
    peh = state_matrix(:, StateMatCols.peh);
    meth = state_matrix(:, StateMatCols.meth);
    new_patient = state_matrix(:, StateMatCols.new);

    % PrEP users in the calendar year as AIDSVu counts them (anyone with PrEP at any time in the year). PrEP changes
    % only in step 2.6, so they are the men on PrEP during this year's months plus those starting in step 2.6,
    % counted before the year-end deaths (tallied below as prep_users_yr_*).
    prep_yr_start = prep;
    alive_yr_start = alive;

    %%%%%%%%%%%%%%%%%%%%%%% 2.1 PEH Status Update %%%%%%%%%%%%%%%%%%%%%%%
    % Update People Experiencing Homelessness (PEH) status based on yearly projections
    if config.flags.pehOn==1
        % Projected PEH proportions from 2013-2037 (calcultaed in Excel)
        prop_peh_total = [0.00494, 0.00544, 0.00582, 0.00613, 0.00739, 0.00708,...
            0.00792, 0.00907, 0.00929, 0.00952, 0.01068, 0.01090, 0.01146,...
            0.01203, 0.01260, 0.01318, 0.01376, 0.01434, 0.01492, 0.01551,...
            0.01610, 0.01670, 0.01730, 0.01790, 0.01850];
        
        % Assign PEH status using demographic-based distribution
        [state_matrix, peh] = assignPEHStatus(state_matrix, StateMatCols, prop_peh_total(t));
    end

    %%%%%%%%%%%%%%%%%%%%%%% 2.2 Meth Use Status Update %%%%%%%%%%%%%%%%%%%%%%%
    % Update methamphetamine use status based on yearly projections (calculated in Excel)
    if config.flags.methOn==1
        % Projected meth user counts from 2013-2037
        meth_count = [22374, 28086, 29355, 33322, 33798, 33322, 44906, 51253,...
            50407, 53928, 57234, 60540, 63846, 67151, 70457, 73763, 77069,...
            80375, 83680, 86986, 90292, 93598, 96904, 100209, 103515];
        
        % Assign meth use status using demographic-based distribution
        [state_matrix, meth] = assignMethStatus(state_matrix, StateMatCols, meth_count(t));
    end

    %%%%%%%%%%%%%%%%%%%%%% 2.3 HIV Awareness %%%%%%%%%%%%%%%%%%%%%%%%
    % Process HIV diagnosis and awareness
    if config.flags.hivOn==1
      if hiv_dx_monthly
        % Rev2026: HIV diagnoses were made month by month (sy_shellMod.m section 5), with their tallies
        newly_hiv_aware_id = [];
      else
        % Store previous awareness state for comparison
        hiv_aware_prior_hivaware = state_matrix(:, StateMatCols.hiv_aware);
        % Find individuals who are HIV+ but unaware
        hiv_unaware_idx = find(hiv_aware==0 & hiv_status ~=0 & alive==1);

        % Apply three different awareness transition rates based on HIV status
        [state_matrix, awareTally1] = transition5('hiv_aware', aware1_transition_path, ...
                                    state_matrix, StateMatCols, hiv_unaware_idx, 1);
        [state_matrix, awareTally2] = transition5('hiv_aware', aware2_transition_path, ...
                                    state_matrix, StateMatCols, hiv_unaware_idx, 1);
        [state_matrix, awareTally3] = transition5('hiv_aware', aware3_transition_path, ...
                                    state_matrix, StateMatCols, hiv_unaware_idx, 1);
    
        % Update awareness status
        hiv_aware = state_matrix(:, StateMatCols.hiv_aware);
    
        % Newly diagnosed HIV+ individuals also get syphilis diagnosis if infected
        new_hiv_aware_E_sy_infected_id = find(hiv_aware_prior_hivaware~=hiv_aware & alive==1 & sy_aware==0 & sy_status==1);
        new_hiv_aware_L_sy_infected_id = find(hiv_aware_prior_hivaware~=hiv_aware & alive==1 & sy_aware==0 & sy_status==2);
        state_matrix([new_hiv_aware_E_sy_infected_id; new_hiv_aware_L_sy_infected_id], StateMatCols.sy_aware) = 1;
    
        % Update new patient status for newly diagnosed individuals
        newly_hiv_aware_id = find(alive==1 & hiv_aware_prior_hivaware==0 & hiv_aware==1 & new_patient==1);
        state_matrix = updatePatientStatus(state_matrix, StateMatCols, newly_hiv_aware_id, eic_keep);
        new_patient = state_matrix(:, StateMatCols.new);

        % Record awareness statistics
        tally(yearly_idx,find_tally_idx('new_early_sy_aware_byhiv')) = length(new_hiv_aware_E_sy_infected_id); 
        tally(yearly_idx,find_tally_idx('new_late_sy_aware_byhiv')) = length(new_hiv_aware_L_sy_infected_id); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware')) = awareTally1+awareTally2+awareTally3; 
        new_hiv_aware_vec = hiv_aware_prior_hivaware~=hiv_aware & alive==1;
        tally(yearly_idx,find_tally_idx('new_hiv_aware_prep')) = sum(new_hiv_aware_vec & prep==1);  
        tally(yearly_idx,find_tally_idx('new_hiv_aware_noprep')) = sum(new_hiv_aware_vec & prep==0); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_b')) = sum(new_hiv_aware_vec & race==0); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_h')) = sum(new_hiv_aware_vec & race==1); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_w')) = sum(new_hiv_aware_vec & race==2); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_age39')) = sum(new_hiv_aware_vec & age<=39 & prep==0); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_age64')) = sum(new_hiv_aware_vec & age>=40 & age<=64 & prep==0); 
        tally(yearly_idx,find_tally_idx('new_hiv_aware_age65plus')) = sum(new_hiv_aware_vec & age>=65 & prep==0); 
    
        % Add these diagnoses to the year's monthly diagnosis tallies
        tally = addYearlyDiagnoses(tally, t, 'new_aware_early', new_hiv_aware_E_sy_infected_id, state_matrix, StateMatCols);
        tally = addYearlyDiagnoses(tally, t, 'new_aware_late', new_hiv_aware_L_sy_infected_id, state_matrix, StateMatCols);
      end

        % Set PrEP status = 0 for newly diagnosed individuals
        prepon_idx = find(prep==1 & alive==1);
        [state_matrix, ~] = transition5('prep', prepClean_transition_path, ...
                                    state_matrix, StateMatCols, prepon_idx, 1);
    
        % Update PrEP status
        prep = state_matrix(:, StateMatCols.prep);
    
        %%%%%%%%%%%%%%%%%%%%%% 2.4 HIV Infection %%%%%%%%%%%%%%%%%%%%%%%%   
        % Store pre-infection state for comparison
        hiv_status_prior_inf = state_matrix(:, StateMatCols.hiv_status);
        sm_prior_hiv_inf = state_matrix;
    
        % Process infections for each demographic group
        hivinfectionTally = 0;
        for demog_group_def = demog_table.'
            % Get indices for current demographic group
            sm_demog_group_idx = find_demog_rows(state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
    
            % Skip if no individuals in this demographic group
            if isempty(sm_demog_group_idx)
                continue
            end 
    
            % Calculate new infections for this demographic group
            [state_matrix, hivinfectionTallytmp] = hiv_infection(demog_group_def, DemogTblCols, mixing_matrix, mixing_table, ...
                                        MixingTblCols, state_matrix, sm_prior_hiv_inf, StateMatCols, ...
                                        prepAdherence, prepMultiplier, numPartners, artAdherence, infectCalib, ...
                                        youngInfect, raceInfect, hiv_sy_rr, hiv_meth_rr, hiv_peh_rr);   
    
            % Accumulate infection tally
            hivinfectionTally = hivinfectionTally + hivinfectionTallytmp;
        end
    
        % Update HIV status after infections
        hiv_status = state_matrix(:, StateMatCols.hiv_status);
    
        % Record infection statistics
        tally(yearly_idx,find_tally_idx('new_hiv_infect')) = hivinfectionTally;
        new_hiv_infect_vec = hiv_status_prior_inf~=hiv_status & alive==1;
        tally(yearly_idx,find_tally_idx('new_hiv_infect_b')) = sum(new_hiv_infect_vec & race==0); 
        tally(yearly_idx,find_tally_idx('new_hiv_infect_h')) = sum(new_hiv_infect_vec & race==1); 
        tally(yearly_idx,find_tally_idx('new_hiv_infect_w')) = sum(new_hiv_infect_vec & race==2); 
    
    end

    % Process each demographic group for HIV progression and treatment
    prepOnTally = 0;
    prepOffTally = 0;
    prepOnTally_b = 0;
    prepOnTally_h = 0;
    prepOnTally_w = 0;
    prepOnTally_age1 = 0;
    prepOnTally_age2 = 0;
    prepOnTally_age3 = 0;
    prepOnTally_age4 = 0;
    prepOnTally_age5 = 0;
    treatmentOnTally = 0;
    treatmentOffTally = 0;
    % Syphilis diagnoses at PrEP initiation this year (all demographic groups)
    prepSyEarlyYear_ids = [];
    prepSyLateYear_ids = [];
    % Men with undiagnosed HIV found at a PrEP initiation visit this year (hiv_dx_monthly)
    prepVisitHivYear_ids = [];

    for demog_group_def = demog_table.' 
 
        % Get indices for current demographic group
        sm_demog_group_idx = find_demog_rows(state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
          
        % Skip if no individuals in this demographic group
        if isempty(sm_demog_group_idx)
            continue
        end    

        %%%%%%%%%%%%%%%%%%%%%% 2.5 HIV Progression %%%%%%%%%%%%%%%%%%%%%%%%  
        % Process HIV disease progression stages
        if config.flags.hivOn==1
            % Find individuals at each disease stage
            symptomaticTrans_idx = find(hiv_status == 1 & alive==1);
            aidsTrans_idx = find(hiv_status == 2 & alive==1);
    
            % Create state matrices for each progression stage
            symptomatic_state_matrix = state_matrix(symptomaticTrans_idx,:);
            aids_state_matrix = state_matrix(aidsTrans_idx,:);
    
            % Get demographic indices for each stage
            symptomatic_demog_idx = find_demog_rows(symptomatic_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
            aids_demog_idx = find_demog_rows(aids_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
    
            % Process symptomatic progression
            if isempty(symptomatic_demog_idx)
                statusSymptomaticTally = 0;
            else
                [symptomatic_state_matrix, statusSymptomaticTally] = transition5('hiv_status', hiv_to_stage2_trans_path, ...
                                        symptomatic_state_matrix, StateMatCols, symptomatic_demog_idx, 1);
                state_matrix(symptomaticTrans_idx, StateMatCols.hiv_status) = symptomatic_state_matrix(:, StateMatCols.hiv_status);
            end
    
            % Process AIDS progression
            if isempty(aids_demog_idx)
                statusAIDSTally = 0;
            else
                [aids_state_matrix, statusAIDSTally] = transition5('hiv_status', hiv_to_stage3_trans_path, ...
                                        aids_state_matrix, StateMatCols, aids_demog_idx, 1);
                state_matrix(aidsTrans_idx, StateMatCols.hiv_status) = aids_state_matrix(:, StateMatCols.hiv_status);
            end   
    
            % Update HIV status after progression
            hiv_status = state_matrix(:, StateMatCols.hiv_status);

            %%%%%%%%%%%%%%%%%%%%% 2.6 HIV PrEP %%%%%%%%%%%%%%%%%%%%%%%%   
            % Process PrEP initiation and discontinuation
            if config.flags.hivPrEPOn==1
                % Store previous PrEP status
                prep_prior = state_matrix(:, StateMatCols.prep);

                % Find individuals eligible for PrEP changes
                prepOnTransIndex = find(prep==0 & alive==1);
                prepOffTransIndex = find(prep==1 & alive==1);
    
                % Create state matrices for PrEP changes
                prepOn_state_matrix = state_matrix(prepOnTransIndex,:);
                prepOff_state_matrix = state_matrix(prepOffTransIndex,:);
    
                % Get indices for different PrEP status
                prepOn_demog_idx = find_demog_rows(prepOn_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
                prepOff_demog_idx = find_demog_rows(prepOff_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
    
                % Process PrEP initiation
                if isempty(prepOn_demog_idx)
                    prepOnTallytmp = 0;
                else
                    % Rev2026 (hiv_dx_monthly): men with undiagnosed HIV seek PrEP at the same start probabilities
                    % (their HIV status is masked for the draw); the initiation visit tests HIV and syphilis, so they
                    % are diagnosed with HIV and do not start PrEP
                    if hiv_dx_monthly
                        prepOn_hiv_status = prepOn_state_matrix(:, StateMatCols.hiv_status);
                        prepOn_undx = prepOn_hiv_status~=0 & prepOn_state_matrix(:, StateMatCols.hiv_aware)==0;
                        prepOn_state_matrix(prepOn_undx, StateMatCols.hiv_status) = 0;
                    end
                    [prepOn_state_matrix, prepOnTallytmp] = transition5('prep', prepOn_transition_path, ...
                                            prepOn_state_matrix, StateMatCols, prepOn_demog_idx, prep_init_mult);
                    if hiv_dx_monthly
                        prepvisit_hiv = prepOn_undx & prepOn_state_matrix(:, StateMatCols.prep)==1;
                        prepOn_state_matrix(prepvisit_hiv, StateMatCols.prep) = 0;
                        prepOn_state_matrix(:, StateMatCols.hiv_status) = prepOn_hiv_status;
                        prepOnTallytmp = prepOnTallytmp - sum(prepvisit_hiv);
                        pv_ids = prepOnTransIndex(prepvisit_hiv);
                        state_matrix(pv_ids, StateMatCols.hiv_aware) = 1;
                        pv_sy_early = pv_ids(state_matrix(pv_ids, StateMatCols.sy_status)==1 & state_matrix(pv_ids, StateMatCols.sy_aware)==0);
                        pv_sy_late = pv_ids(state_matrix(pv_ids, StateMatCols.sy_status)==2 & state_matrix(pv_ids, StateMatCols.sy_aware)==0);
                        state_matrix([pv_sy_early; pv_sy_late], StateMatCols.sy_aware) = 1;
                        prepSyEarlyYear_ids = [prepSyEarlyYear_ids; pv_sy_early];
                        prepSyLateYear_ids = [prepSyLateYear_ids; pv_sy_late];
                        prepVisitHivYear_ids = [prepVisitHivYear_ids; pv_ids(:)];
                        newly_hiv_aware_id = [newly_hiv_aware_id; pv_ids(new_patient(pv_ids)==1)];
                        clear prepOn_hiv_status prepOn_undx prepvisit_hiv pv_ids pv_sy_early pv_sy_late
                    end
                    state_matrix(prepOnTransIndex, StateMatCols.prep) = prepOn_state_matrix(:, StateMatCols.prep);
                end
    
                % Process PrEP discontinuation
                if isempty(prepOff_demog_idx)
                    prepOffTallytmp = 0;
                else
                    [prepOff_state_matrix, prepOffTallytmp] = transition5('prep', prepOff_transition_path, ...
                                            prepOff_state_matrix, StateMatCols, prepOff_demog_idx, 1);
                    state_matrix(prepOffTransIndex, StateMatCols.prep) = prepOff_state_matrix(:, StateMatCols.prep);
                end
    
                % Update PrEP status
                prep = state_matrix(:, StateMatCols.prep);
    
                % Syphilis testing upon PrEP initiation: diagnose positives
                new_on_prep_mask = (prep_prior==0 & prep==1 & alive==1);
                prepOnTally_b = prepOnTally_b + sum(new_on_prep_mask & race==0);
                prepOnTally_h = prepOnTally_h + sum(new_on_prep_mask & race==1);
                prepOnTally_w = prepOnTally_w + sum(new_on_prep_mask & race==2);
                prepOnTally_age1 = prepOnTally_age1 + sum(new_on_prep_mask & age>=15 & age<=24);
                prepOnTally_age2 = prepOnTally_age2 + sum(new_on_prep_mask & age>=25 & age<=29);
                prepOnTally_age3 = prepOnTally_age3 + sum(new_on_prep_mask & age>=30 & age<=34);
                prepOnTally_age4 = prepOnTally_age4 + sum(new_on_prep_mask & age>=35 & age<=44);
                prepOnTally_age5 = prepOnTally_age5 + sum(new_on_prep_mask & age>=45);
                sy_early_aware_from_prep_id = find(new_on_prep_mask & sy_status==1 & sy_aware==0);
                sy_late_aware_from_prep_id = find(new_on_prep_mask & sy_status==2 & sy_aware==0);
                sy_aware_from_prep_id = [sy_early_aware_from_prep_id; sy_late_aware_from_prep_id];
                state_matrix(sy_aware_from_prep_id, StateMatCols.sy_aware) = 1;
                sy_aware = state_matrix(:, StateMatCols.sy_aware);
                % Accumulate for the yearly tallies (after the group loop)
                prepSyEarlyYear_ids = [prepSyEarlyYear_ids; sy_early_aware_from_prep_id];
                prepSyLateYear_ids = [prepSyLateYear_ids; sy_late_aware_from_prep_id];

                % Update new patient status for PrEP changes
                state_matrix = updatePatientStatus(state_matrix, StateMatCols, newly_hiv_aware_id, eic_keep);
                new_patient = state_matrix(:, StateMatCols.new);

                % Accumulate PrEP change tallies
                prepOnTally = prepOnTally + prepOnTallytmp;
                prepOffTally = prepOffTally + prepOffTallytmp;
            end

            %%%%%%%%%%%%%%%%%%%%%% 2.7 HIV Treatment %%%%%%%%%%%%%%%%%%%%%%%% 
            % Process HIV treatment initiation and discontinuation
            % Store previous treatment status
            hiv_trt_prior = state_matrix(:, StateMatCols.hiv_trt);

            % Find individuals eligible for treatment changes
            to_hiv_trt_on_idx = find(hiv_trt == 0 & hiv_status ~= 0 & alive==1);
            to_hiv_trt_off_idx = find(hiv_trt == 1 & hiv_status ~= 0 & alive==1);

            % Create treatment state matrices for treatment changes
            treatmentOn_state_matrix = state_matrix(to_hiv_trt_on_idx,:);
            treatmentOff_state_matrix = state_matrix(to_hiv_trt_off_idx,:);

            % Get indices for people eligible for treatment changes
            to_hiv_trt_on_demog_idx = find_demog_rows(treatmentOn_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);
            to_hiv_trt_off_demog_idx = find_demog_rows(treatmentOff_state_matrix, StateMatCols, demog_group_def, DemogTblCols, DemogTblCols);

            % Process treatment initiation
            if isempty(to_hiv_trt_on_demog_idx)
                treatmentOnTallytmp = 0;
            else
                [treatmentOn_state_matrix, treatmentOnTallytmp] = transition5('hiv_trt', treatmentOn_transition_path, ...
                                        treatmentOn_state_matrix, StateMatCols, to_hiv_trt_on_demog_idx, 1);
                state_matrix(to_hiv_trt_on_idx, StateMatCols.hiv_trt) = treatmentOn_state_matrix(:, StateMatCols.hiv_trt);
            end

            % Process treatment discontinuation
            if isempty(to_hiv_trt_off_demog_idx)
                treatmentOffTallytmp = 0;
            else
                [treatmentOff_state_matrix, treatmentOffTallytmp] = transition5('hiv_trt', treatmentOff_transition_path, ...
                                        treatmentOff_state_matrix, StateMatCols, to_hiv_trt_off_demog_idx, 1);
                state_matrix(to_hiv_trt_off_idx, StateMatCols.hiv_trt) = treatmentOff_state_matrix(:, StateMatCols.hiv_trt);
            end

            % Update treatment status
            hiv_trt = state_matrix(:, StateMatCols.hiv_trt);

            % Accumulate treatment change tallies
            treatmentOnTally = treatmentOnTally + treatmentOnTallytmp;
            treatmentOffTally = treatmentOffTally + treatmentOffTallytmp;

            % Update new patient status for treatment changes
            state_matrix = updatePatientStatus(state_matrix, StateMatCols, [], eic_keep);
            new_patient = state_matrix(:, StateMatCols.new);
    
        % Record PrEP and treatment statistics
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on')) = prepOnTally;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_off')) = prepOffTally;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_b')) = prepOnTally_b;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_h')) = prepOnTally_h;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_w')) = prepOnTally_w;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_age1')) = prepOnTally_age1;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_age2')) = prepOnTally_age2;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_age3')) = prepOnTally_age3;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_age4')) = prepOnTally_age4;
        tally(yearly_idx,find_tally_idx('new_hiv_prep_on_age5')) = prepOnTally_age5;

        tally(yearly_idx,find_tally_idx('new_hiv_trt_on')) = treatmentOnTally;
        tally(yearly_idx,find_tally_idx('new_hiv_trt_off')) = treatmentOffTally;

        end
    end

    % Rev2026: HIV diagnoses at PrEP initiation visits, added to this year's December HIV diagnosis tallies (the monthly
    % step fills the rest of new_hiv_aware*)
    if hiv_dx_monthly && ~isempty(prepVisitHivYear_ids)
        pv = prepVisitHivYear_ids;
        pv_race = state_matrix(pv, StateMatCols.race);
        pv_age = state_matrix(pv, StateMatCols.age);
        add_hiv = {'new_hiv_aware', numel(pv); 'new_hiv_aware_noprep', numel(pv); 'new_hiv_aware_prepvisit', numel(pv);
                   'new_hiv_aware_b', sum(pv_race==0); 'new_hiv_aware_h', sum(pv_race==1); 'new_hiv_aware_w', sum(pv_race==2);
                   'new_hiv_aware_age39', sum(pv_age<=39); 'new_hiv_aware_age64', sum(pv_age>=40 & pv_age<=64);
                   'new_hiv_aware_age65plus', sum(pv_age>=65);
                   'new_hiv_aware_stage3', sum(state_matrix(pv, StateMatCols.hiv_status)==3)};
        for k = 1:size(add_hiv, 1)
            tally(yearly_idx, find_tally_idx(add_hiv{k, 1})) = tally(yearly_idx, find_tally_idx(add_hiv{k, 1})) + add_hiv{k, 2};
        end
        clear pv pv_race pv_age add_hiv k
    end

    % Syphilis diagnoses at PrEP initiation: yearly counts, and once into the monthly diagnosis tallies
    tally(yearly_idx,find_tally_idx('new_early_sy_aware_byPrEP')) = numel(prepSyEarlyYear_ids);
    tally(yearly_idx,find_tally_idx('new_late_sy_aware_byPrEP')) = numel(prepSyLateYear_ids);
    tally = addYearlyDiagnoses(tally, t, 'new_aware_early', prepSyEarlyYear_ids, state_matrix, StateMatCols);
    tally = addYearlyDiagnoses(tally, t, 'new_aware_late', prepSyLateYear_ids, state_matrix, StateMatCols);

    %%%%%%%%%%%%%%%%%%%%% 2.8 Aging %%%%%%%%%%%%%%%%%%%%%%%% 
    % Process population aging
    if config.flags.agingOn==1 
        % Increment age for all living individuals
        state_matrix(alive_idx,StateMatCols.age) = state_matrix(alive_idx,StateMatCols.age) + 1;
    
        % Update age variable
        age = state_matrix(:, StateMatCols.age);
    end

    %%%%%%%%%%%%%%%%%%%% 2.9 HIV-related Death %%%%%%%%%%%%%%%%%%%%%%
    % Process HIV/AIDS-related mortality (stage 3, on top of natural death)
    if config.flags.hivOn==1
        % config.flags.aidsDeathAll = 1: everyone with stage 3 (the CSVs select alive, stage 3, ART
        % status and age). 0 = the code as in Jun2026 and the calibration, kept so those runs
        % reproduce: the last demographic group of the HIV loop (sm_demog_group_idx left over from
        % 2.5-2.7) and the probability column looked up as 'prop', which matches no column, so no one
        % died in this step.
        aids_death_rows = sm_demog_group_idx;
        aids_prob_col = 'prop';
        if isfield(config.flags, 'aidsDeathAll') && config.flags.aidsDeathAll==1
            aids_death_rows = (1:size(state_matrix, 1))';
            aids_prob_col = 'prob';
        end
        [state_matrix, deathAIDSTally_noTreat] = transition5_ageSplit('alive', deathAIDS_noTreat_path, ...
                                        state_matrix, StateMatCols, aids_death_rows, ...
                                        deathCalib_a1, deathCalib_a2, deathCalib_a3, deathCalib_a4, aids_prob_col);

        [state_matrix, deathAIDSTally_Treat] = transition5_ageSplit('alive', deathAIDS_Treat_path, ...
                                    state_matrix, StateMatCols, aids_death_rows, ...
                                    deathCalib_a1, deathCalib_a2, deathCalib_a3, deathCalib_a4, aids_prob_col);
        tally(yearly_idx, find_tally_idx('new_death_hiv_excess')) = deathAIDSTally_noTreat + deathAIDSTally_Treat;

        % Update alive status vector
        alive = state_matrix(:, StateMatCols.alive);
        alive_idx = find(alive);
    end

    %%%%%%%%%%%%%%%%%%%%%%%% 2.10 Yearly Natural Death %%%%%%%%%%%%%%%%%%%%%%%%
    % Process natural mortality
    alive_prior_death = state_matrix(:, StateMatCols.alive);
    [state_matrix, deathtallytmp] = sy_transition('alive', deathNatural_transition_path, ...
                                               state_matrix, StateMatCols);
    if ~nat_death_stage3
        % Rev2026 default, as in the original HIV model (deathNatural_transition_v4.csv has stage 3 rows only at age
        % 100): men with stage 3 HIV die only in the HIV-related step (2.9), at the natural probability x DeathCalib.
        % The draw above is kept for the random stream; their natural deaths below age 100 are undone.
        undo_death = alive_prior_death==1 & state_matrix(:, StateMatCols.alive)==0 & ...
                     state_matrix(:, StateMatCols.hiv_status)==3 & state_matrix(:, StateMatCols.age) < 100;
        state_matrix(undo_death, StateMatCols.alive) = 1;
        deathtallytmp = deathtallytmp - sum(undo_death);
        clear undo_death
    end

    % Update alive status vector
    alive = state_matrix(:, StateMatCols.alive);

    % Record death statistics
    tally(yearly_idx, find_tally_idx('new_natural_death')) = deathtallytmp;
    deaths_vec = alive~=alive_prior_death & alive==0;
    tally(yearly_idx, find_tally_idx('new_natural_death_peh')) = sum(deaths_vec & peh==1); 
    tally(yearly_idx, find_tally_idx('new_natural_death_meth')) = sum(deaths_vec & meth==1); 
    tally(yearly_idx, find_tally_idx('new_death_early')) = sum(deaths_vec & sy_status==1);
    tally(yearly_idx, find_tally_idx('new_death_late')) = sum(deaths_vec & sy_status==2);
    % Natural deaths among people with HIV / with stage 3 HIV (2.9 deaths are new_death_hiv_excess)
    tally(yearly_idx, find_tally_idx('new_death_hiv')) = sum(deaths_vec & hiv_status~=0);
    tally(yearly_idx, find_tally_idx('new_death_aids')) = sum(deaths_vec & hiv_status==3);

    %%%%%%%%%%%%%%%%%%%% Update New Patient Status %%%%%%%%%%%%%%%%%%%%%%
    % Reset new patient status for individuals who have received services
    state_matrix = updatePatientStatus(state_matrix, StateMatCols, [], eic_keep);
    new_patient = state_matrix(:, StateMatCols.new);   

    % Update state variables for final tally
    hiv_status = state_matrix(:, StateMatCols.hiv_status);
    sy_status = state_matrix(:, StateMatCols.sy_status);
    sy_aware = state_matrix(:, StateMatCols.sy_aware);
    doxypep = state_matrix(:, StateMatCols.doxypep);
    peh = state_matrix(:, StateMatCols.peh);
    meth = state_matrix(:, StateMatCols.meth);
    prep = state_matrix(:, StateMatCols.prep);
     
    % Record final population statistics
    tally(yearly_idx,find_tally_idx('hiv_sus')) = sum(hiv_status==0 & alive==1);
    tally(yearly_idx,find_tally_idx('hiv_s1')) = sum(hiv_status==1 & alive==1); 
    tally(yearly_idx,find_tally_idx('hiv_s2')) = sum(hiv_status==2 & alive==1); 
    tally(yearly_idx,find_tally_idx('hiv_s3')) = sum(hiv_status==3 & alive==1); 
    tally(yearly_idx,find_tally_idx('hiv_vls')) = sum(hiv_trt==1 & alive==1);
    tally(yearly_idx,find_tally_idx('on_prep')) = sum(prep==1 & alive==1); 
    tally(yearly_idx,find_tally_idx('on_prep_b')) = sum(prep==1 & alive==1 & race==0);
    tally(yearly_idx,find_tally_idx('on_prep_h')) = sum(prep==1 & alive==1 & race==1);
    tally(yearly_idx,find_tally_idx('on_prep_w')) = sum(prep==1 & alive==1 & race==2);
    tally(yearly_idx,find_tally_idx('on_prep_age1')) = sum(prep==1 & alive==1 & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('on_prep_age2')) = sum(prep==1 & alive==1 & age>=25 & age<=29);
    tally(yearly_idx,find_tally_idx('on_prep_age3')) = sum(prep==1 & alive==1 & age>=30 & age<=34);
    tally(yearly_idx,find_tally_idx('on_prep_age4')) = sum(prep==1 & alive==1 & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('on_prep_age5')) = sum(prep==1 & alive==1 & age>=45);
    tally(yearly_idx,find_tally_idx('on_prep_age1824')) = sum(prep==1 & alive==1 & age>=18 & age<=24);
    % PrEP users in the year (AIDSVu definition; calibration target), age and race at the end of the year
    prep_users_yr = alive_yr_start==1 & (prep_yr_start==1 | prep==1);
    tally(yearly_idx,find_tally_idx('prep_users_yr_total')) = sum(prep_users_yr);
    tally(yearly_idx,find_tally_idx('prep_users_yr_age1524')) = sum(prep_users_yr & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('prep_users_yr_age2534')) = sum(prep_users_yr & age>=25 & age<=34);
    tally(yearly_idx,find_tally_idx('prep_users_yr_age3544')) = sum(prep_users_yr & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('prep_users_yr_age45')) = sum(prep_users_yr & age>=45);
    tally(yearly_idx,find_tally_idx('prep_users_yr_b')) = sum(prep_users_yr & race==0);
    tally(yearly_idx,find_tally_idx('prep_users_yr_h')) = sum(prep_users_yr & race==1);
    tally(yearly_idx,find_tally_idx('prep_users_yr_w')) = sum(prep_users_yr & race==2);
    % Men with diagnosed HIV at the end of the year (with hiv_s1-hiv_s3, the share diagnosed; HIV validation target)
    tally(yearly_idx,find_tally_idx('plwh_aware')) = sum(hiv_status~=0 & state_matrix(:, StateMatCols.hiv_aware)==1 & alive==1);

    tally(yearly_idx,find_tally_idx('peh')) = sum(peh==1 & alive==1);
    tally(yearly_idx,find_tally_idx('meth_user')) = sum(meth==1 & alive==1);
    tally(yearly_idx,find_tally_idx('alive_msm')) = sum(alive==1);
    tally(yearly_idx,find_tally_idx('alive_msm_b')) = sum(alive==1 & race==0);
    tally(yearly_idx,find_tally_idx('alive_msm_h')) = sum(alive==1 & race==1);
    tally(yearly_idx,find_tally_idx('alive_msm_w')) = sum(alive==1 & race==2);
    tally(yearly_idx,find_tally_idx('alive_msm_age1')) = sum(alive==1 & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('alive_msm_age1824')) = sum(alive==1 & age>=18 & age<=24);
    tally(yearly_idx,find_tally_idx('alive_msm_age2')) = sum(alive==1 & age>=25 & age<=29);
    tally(yearly_idx,find_tally_idx('alive_msm_age3')) = sum(alive==1 & age>=30 & age<=34);
    tally(yearly_idx,find_tally_idx('alive_msm_age4')) = sum(alive==1 & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('alive_msm_age5')) = sum(alive==1 & age>=45);
    tally(yearly_idx,find_tally_idx('alive_msm_b_age1')) = sum(alive==1 & race==0 & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('alive_msm_b_age2')) = sum(alive==1 & race==0 & age>=25 & age<=29);
    tally(yearly_idx,find_tally_idx('alive_msm_b_age3')) = sum(alive==1 & race==0 & age>=30 & age<=34);
    tally(yearly_idx,find_tally_idx('alive_msm_b_age4')) = sum(alive==1 & race==0 & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('alive_msm_b_age5')) = sum(alive==1 & race==0 & age>=45);
    tally(yearly_idx,find_tally_idx('alive_msm_h_age1')) = sum(alive==1 & race==1 & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('alive_msm_h_age2')) = sum(alive==1 & race==1 & age>=25 & age<=29);
    tally(yearly_idx,find_tally_idx('alive_msm_h_age3')) = sum(alive==1 & race==1 & age>=30 & age<=34);
    tally(yearly_idx,find_tally_idx('alive_msm_h_age4')) = sum(alive==1 & race==1 & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('alive_msm_h_age5')) = sum(alive==1 & race==1 & age>=45);
    tally(yearly_idx,find_tally_idx('alive_msm_w_age1')) = sum(alive==1 & race==2 & age>=15 & age<=24);
    tally(yearly_idx,find_tally_idx('alive_msm_w_age2')) = sum(alive==1 & race==2 & age>=25 & age<=29);
    tally(yearly_idx,find_tally_idx('alive_msm_w_age3')) = sum(alive==1 & race==2 & age>=30 & age<=34);
    tally(yearly_idx,find_tally_idx('alive_msm_w_age4')) = sum(alive==1 & race==2 & age>=35 & age<=44);
    tally(yearly_idx,find_tally_idx('alive_msm_w_age5')) = sum(alive==1 & race==2 & age>=45);

    %%%%%%%%%%%%%%%%%%%%%%%%%% Save State Matrix %%%%%%%%%%%%%%%%%%%%%%%%%%
    if ~config.is_calibration
        matrix_name = fullfile(state_matrices_path, int2str(t));
        save(matrix_name, 'state_matrix');
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%% Progress Display %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    completion = t/config.T*100;
    disp(['Test version: ', testVersion, ...
      ', Iteration ', num2str(iters), ...
      ', Year ', num2str(yearNum), ...
      ', ---', num2str(completion), '% done']);
    disp(['--- new early sy: ', num2str(tally(yearly_idx-12+1:yearly_idx, find_tally_idx('new_early_infect_total'))'), '---'])
end

%%%%%%%%%%%%%%%%%%%%%%%%%% Save Final Tally %%%%%%%%%%%%%%%%%%%%%%%%%%
T_name = fullfile(state_matrices_path, ['Tally_', char(testVersion)]);
if config.is_calibration
    % Calibration mode: write only the columns the calibration targets use (config.cal_tally_headers, built by
    % calibration_driver.m from calibration_targets.csv; every column when unset). Written under a temporary name
    % and renamed, so a run stopped mid-write is rerun on resume (run_calibration_job.m skips finished runs).
    cal_cols = tallyHeaders(:)';
    if isfield(config, 'cal_tally_headers') && ~isempty(config.cal_tally_headers)
        cal_cols = config.cal_tally_headers;
    end
    [cal_found, col_idx] = ismember(cal_cols, tallyHeaders);
    if ~all(cal_found)
        error('hiv_shellMod:calColumns', 'Calibration columns not in tally_info.csv: %s', strjoin(cal_cols(~cal_found), ', '));
    end
    Tbl_cal  = array2table(tally(:, col_idx), 'VariableNames', cal_cols);
    writetable(Tbl_cal, [T_name, '.tmp.csv']);
    movefile([T_name, '.tmp.csv'], [T_name, '.csv']);
    % DPTally skipped entirely in calibration mode.
else
    Tbl = array2table(tally);
    Tbl.Properties.VariableNames = tallyHeaders;
    writetable(Tbl, [T_name, '.csv']);
    % Save yearly DP tally (unique users / avg months on DP per year)
    dp_tbl = array2table(dp_yearly_tally, 'VariableNames', dp_tally_headers);
    writetable(dp_tbl, fullfile(state_matrices_path, ['DPTally_', char(testVersion), '.csv']));
end

%%%%%%%%%%%%%%%%% Helper Functions %%%%%%%%%%%%%%%
% Assign PEH status to individuals based on demographic characteristics
function [state_matrix, peh] = assignPEHStatus(state_matrix, StateMatCols, peh_prop)
    % Extract key state variables
    alive = state_matrix(:, StateMatCols.alive);
    peh = state_matrix(:, StateMatCols.peh);
    age = state_matrix(:, StateMatCols.age);
    race = state_matrix(:, StateMatCols.race);
    
    % Calculate total number of MSM to be assigned PEH status
    peh_count = peh_prop * sum(alive == 1) - sum(peh == 1);
    
    % Pre-allocate array for PEH IDs
    peh_ids = zeros(round(peh_count), 1);
    current_idx = 1;
    
    % Define age-race combinations and their proportions
    age_race_masks = {
        % Age 15-29
        {age >= 15 & age <= 29 & race == 0, 0.0603;
         age >= 15 & age <= 29 & race == 1, 0.0639;
         age >= 15 & age <= 29 & race == 2, 0.0444},
        % Age 30-39
        {age >= 30 & age <= 39 & race == 0, 0.0804;
         age >= 30 & age <= 39 & race == 1, 0.0852;
         age >= 30 & age <= 39 & race == 2, 0.0591},
        % Age 40-49
        {age >= 40 & age <= 49 & race == 0, 0.0764;
         age >= 40 & age <= 49 & race == 1, 0.0809;
         age >= 40 & age <= 49 & race == 2, 0.0562},
        % Age 50-59
        {age >= 50 & age <= 59 & race == 0, 0.0885;
         age >= 50 & age <= 59 & race == 1, 0.0937;
         age >= 50 & age <= 59 & race == 2, 0.0651},
        % Age 60-69
        {age >= 60 & age <= 69 & race == 0, 0.0442;
         age >= 60 & age <= 69 & race == 1, 0.0468;
         age >= 60 & age <= 69 & race == 2, 0.0325},
        % Age 70+
        {age >= 70 & race == 0, 0.008;
         age >= 70 & race == 1, 0.0085;
         age >= 70 & race == 2, 0.0059}
    };
    
    % Process each age-race combination
    for age_group = 1:length(age_race_masks)
        for race_group = 1:size(age_race_masks{age_group}, 1)
            mask = age_race_masks{age_group}{race_group, 1};
            prop = age_race_masks{age_group}{race_group, 2};
            
            % Find eligible individuals
            eligible = find(mask & peh == 0 & alive == 1);
            if ~isempty(eligible)
                % Calculate number of individuals to select
                num_to_select = round(peh_count * prop);
                if num_to_select > 0
                    % Select random individuals
                    selected = randsample(eligible, min(num_to_select, length(eligible)));
                    peh_ids(current_idx:current_idx+length(selected)-1) = selected;
                    current_idx = current_idx + length(selected);
                end
            end
        end
    end
    
    % Trim any unused pre-allocated space
    peh_ids = peh_ids(1:current_idx-1);
    
    % Update PEH status
    state_matrix(peh_ids, StateMatCols.peh) = 1;
    peh = state_matrix(:, StateMatCols.peh);
end

% Assign methamphetamine use status to individuals based on demographic characteristics
function [state_matrix, meth] = assignMethStatus(state_matrix, StateMatCols, meth_count)
    % Extract key state variables
    alive = state_matrix(:, StateMatCols.alive) == 1;
    meth = state_matrix(:, StateMatCols.meth);
    age = state_matrix(:, StateMatCols.age);
    race = state_matrix(:, StateMatCols.race);
    
    % Define age ranges for meth use distribution
    age_range = [15 17; 18 20; 21 25; 26 29; 30 34; 35 39; 40 44; 45 49; 50 100];
    
    % Define proportions for each age-race combination
    meth_age_race_prop = [0.009, 0.023, 0.043, 0.074, 0.116, 0.122, 0.106, 0.127, 0.057,... % Black
                         0.002, 0.006, 0.011, 0.019, 0.03, 0.032, 0.028, 0.033, 0.015,... % Hispanic
                         0.002, 0.005, 0.009, 0.016, 0.025, 0.026, 0.023, 0.027, 0.012]; % White
    
    % Calculate number of individuals to assign for each category
    meth_age_race_count = round(meth_age_race_prop * (meth_count - sum(meth == 1 & alive)));
    
    % Pre-allocate array for Meth IDs
    meth_ids = zeros(round(meth_count), 1);
    current_idx = 1;
    
    % Process each race and age range combination
    for race_idx = 0:2
        for age_idx = 1:9
            % Find eligible individuals
            eligible = find(race == race_idx & ...
                          age >= age_range(age_idx,1) & ...
                          age <= age_range(age_idx,2) & ...
                          meth == 0 & ...
                          alive);
            
            if ~isempty(eligible)
                % Get number of individuals to select for this category
                num_to_select = meth_age_race_count(age_idx + 9*race_idx);
                
                if num_to_select > 0
                    % Select random individuals                   
                    if num_to_select > length(eligible)
                        % If we need more than available, sample with replacement
                        selected = randsample(eligible, num_to_select, true);
                        selected = unique(selected); % Remove duplicates
                    else
                        selected = randsample(eligible, num_to_select);
                    end
                    
                    % Add selected IDs to our list
                    meth_ids(current_idx:current_idx+length(selected)-1) = selected;
                    current_idx = current_idx + length(selected);
                end
            end
        end
    end
    
    % Trim any unused pre-allocated space
    meth_ids = meth_ids(1:current_idx-1);
    
    % Update Meth status
    state_matrix(meth_ids, StateMatCols.meth) = 1;
    meth = state_matrix(:, StateMatCols.meth);
end

% Compute yearly DP metrics: unique people ever on DP and average months on DP,
% broken down by total, race, age group, and race x age group.
% dp_ever_flags  – logical N-vector: true if person was ever on DP this year
% dp_month_count – double N-vector: how many months each person was on DP this year
function dp_rec = computeDPYearlyMetrics(dp_ever_flags, dp_month_count, state_matrix, StateMatCols, yearNum)
    age  = state_matrix(:, StateMatCols.age);
    race = state_matrix(:, StateMatCols.race);

    subgroup_masks = { ...
        true(size(dp_ever_flags)); ...          % total
        race == 0; ...                          % b (Black)
        race == 1; ...                          % h (Hispanic)
        race == 2; ...                          % w (White)
        age >= 15 & age <= 24; ...              % age1
        age >= 25 & age <= 29; ...              % age2
        age >= 30 & age <= 34; ...              % age3
        age >= 35 & age <= 44; ...              % age4
        age >= 45; ...                          % age5
        race == 0 & age >= 15 & age <= 24; ...  % b_age1
        race == 0 & age >= 25 & age <= 29; ...  % b_age2
        race == 0 & age >= 30 & age <= 34; ...  % b_age3
        race == 0 & age >= 35 & age <= 44; ...  % b_age4
        race == 0 & age >= 45; ...              % b_age5
        race == 1 & age >= 15 & age <= 24; ...  % h_age1
        race == 1 & age >= 25 & age <= 29; ...  % h_age2
        race == 1 & age >= 30 & age <= 34; ...  % h_age3
        race == 1 & age >= 35 & age <= 44; ...  % h_age4
        race == 1 & age >= 45; ...              % h_age5
        race == 2 & age >= 15 & age <= 24; ...  % w_age1
        race == 2 & age >= 25 & age <= 29; ...  % w_age2
        race == 2 & age >= 30 & age <= 34; ...  % w_age3
        race == 2 & age >= 35 & age <= 44; ...  % w_age4
        race == 2 & age >= 45; ...              % w_age5
        age >= 18 & age <= 24; ...              % age1824 (written last, after the avg-months block)
    };

    n_groups       = length(subgroup_masks);
    n_unique_vals  = zeros(1, n_groups);
    avg_months_vals = zeros(1, n_groups);

    for g = 1:n_groups
        sub_flags = dp_ever_flags & subgroup_masks{g};
        n_unique_vals(g) = sum(sub_flags);
        if n_unique_vals(g) > 0
            avg_months_vals(g) = sum(dp_month_count(sub_flags)) / n_unique_vals(g);
        end
    end

    % Columns as in dp_tally_headers: the 24 original groups (unique, then avg months), then age1824 (unique, avg)
    dp_rec = [yearNum, n_unique_vals(1:end-1), avg_months_vals(1:end-1), n_unique_vals(end), avg_months_vals(end)];
end

% Add diagnoses made in the yearly HIV step (at HIV diagnosis or PrEP initiation) to the monthly
% diagnosis tallies of year t: every subgroup split of <prefix> except _new/_est, which hold the
% monthly-step diagnoses only. The k-th person is counted in month mod(k-1, 12)+1, so the year adds
% up exactly and the subgroup splits agree with the total in every month.
function tally = addYearlyDiagnoses(tally, t, prefix, ids, state_matrix, StateMatCols)
    skip = [find_tally_idx([prefix '_new']), find_tally_idx([prefix '_est'])];
    for m = 1:min(12, numel(ids))
        vec = false(size(state_matrix, 1), 1);
        vec(ids(m:12:end)) = true;
        counts = calculateGroupTallies(prefix, vec, state_matrix, StateMatCols, zeros(1, size(tally, 2)), false);
        counts(skip) = 0;
        tally(12*(t-1)+m+1, :) = tally(12*(t-1)+m+1, :) + counts;
    end
end
