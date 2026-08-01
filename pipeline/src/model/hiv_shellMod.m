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

% A directory to save state matrix
state_matrices_path = convertStringsToChars(sim_dataDir);

% Initial population from CSV file
[state_matrix, StateMatCols] = read_table(initialPopFile);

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

% save iniital population as a state matrix named 0.mat
matrix_name = fullfile(state_matrices_path, int2str(0));
save(matrix_name, 'state_matrix');

% Initialize tally matrix for tracking monthly statistics
% Note: T*12+1 rows for monthly records
% - Syphilis data recorded monthly
% - HIV data recorded annually in December (month 12)
%
% In calibration mode (config.is_calibration=true):
%   - tally_info is pre-loaded in config.tally_info to avoid repeated disk reads
%   - Only new_aware_early_total is written (plus year/month); all other columns still
%     computed internally (so no simulation logic changes) but not saved to disk.
%   - DPTally tracking and writing are skipped entirely.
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
    'dp_avg_months_w_age1','dp_avg_months_w_age2','dp_avg_months_w_age3','dp_avg_months_w_age4','dp_avg_months_w_age5'};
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
% Source: AvgTally_*.csv differences in new_on_dp_total per (year, month):
%   s45 = S2  - S0  (2x DP for all redirected to 18-24)
%   s46 = S6  - S0  (4x DP for all redirected to 18-24)
%   s47 = S14 - S0  (6x DP for all redirected to 18-24)
if config.scenario == 45 || config.scenario == 46 || config.scenario == 47
    dp_extra_lookup = readtable( ...
        fullfile(config.paths.transitionInputs, 'age_targeted_extra_doses_monthly.csv'), ...
        'CommentStyle', '#');
end

% Pre-load monthly extra-dose lookup for S48/S49 (exact-budget targeting to EIC / non-EIC)
% Source: AvgTally_*.csv difference in new_on_dp_total per (year, month):
%   s48 = S32 - S0  (12x DP for all redirected to established patients only)
%   s49 = S32 - S0  (12x DP for all redirected to new patients only)
% Both columns hold the same value (same S32 - S0 budget); the targeting
% subgroup differs (set in sy_shellMod via dp_extra_eic_monthly / dp_extra_nonEic_monthly).
if config.scenario == 48 || config.scenario == 49
    dp_extra_subgroup_lookup = readtable( ...
        fullfile(config.paths.transitionInputs, 'subgroup_targeted_extra_doses_monthly.csv'), ...
        'CommentStyle', '#');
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
    doxypep_multiplier = 1.0;
    
    % Apply different intervention strategies based on scenario and year
    if config.scenario~=0
        if yearNum >= config.interventionStart_yr
            % Select appropriate transition rates based on intervention scenario
            if config.scenario==1 % S1: 2x diagnosis for ALL (multiplier; paths from load_parameters)
                sy_diagnosis_multiplier = 2.0;
            elseif config.scenario==2 % S2: 2x DP for all (multiplier)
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
            elseif config.scenario==8 % S8: 4x DP for established only (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '4x_doxypep_on_est.csv');
            elseif config.scenario==11 % S11: 2x DP for established only (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '2x_doxypep_on_est.csv');
            elseif config.scenario==9 % S9: 1.3x diagnosis (multiplier) + 4x DP for est (targeting path)
                sy_diagnosis_multiplier = 1.3;
                doxypep_path = fullfile(config.paths.transitionInputs, '4x_doxypep_on_est.csv');
            elseif config.scenario==10 % S10: 1.3x diagnosis (multiplier) + 2x DP for est (targeting path)
                sy_diagnosis_multiplier = 1.3;
                doxypep_path = fullfile(config.paths.transitionInputs, '2x_doxypep_on_est.csv');
            elseif config.scenario==13 % S13: 20x DP for people 18-24 (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '20x_doxypep_on_18_24.csv');
            elseif config.scenario==14 % S14: 6x DP for all (multiplier)
                doxypep_multiplier = 6.0;
            elseif config.scenario==15 % S15: 8x DP for all (multiplier)
                doxypep_multiplier = 8.0;
            elseif config.scenario==16 % S16: 20x DP for all (multiplier)
                doxypep_multiplier = 20.0;
            elseif config.scenario==17 % S17: 15x DP for all (multiplier)
                doxypep_multiplier = 15.0;
            elseif config.scenario==18 % S18: DP allowed for people 15-18 (no path override; sy_shellMod relaxes age)
                % doxypep_path left unset
            elseif config.scenario==19 % S19: 20x DP for people 15-24 (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '20x_doxypep_on_15_24.csv');
            elseif config.scenario==20 % S20: 18x DP for established only (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '18x_doxypep_on_est.csv');
            elseif config.scenario==21 % S21: DP for all people 15-24 (targeting -> CSV path; sy_shellMod relaxes age)
                doxypep_path = fullfile(config.paths.transitionInputs, 'full_doxypep_on_15_24.csv');
            elseif config.scenario==22 % S22: DP for all people 18-24 (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, 'full_doxypep_on_18_24.csv');
            elseif config.scenario==23 % S23: DP for all people 15-18 (targeting -> CSV path; sy_shellMod relaxes age)
                doxypep_path = fullfile(config.paths.transitionInputs, 'full_doxypep_on_15_18.csv');
            elseif config.scenario==24 % S24: 13x DP for all (multiplier)
                doxypep_multiplier = 13.0;
            elseif config.scenario==25 % S25: 20x DP for people 15-18 (targeting -> CSV path)
                doxypep_path = fullfile(config.paths.transitionInputs, '20x_doxypep_on_15_18.csv');
            elseif config.scenario==26 % S26: no DP for anyone (multiplier = 0)
                doxypep_multiplier = 0;
            elseif config.scenario==27 % S27: 1.3x diagnosis for new only (csv path)
                sy_aware_early_path = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_new_early.csv');
                sy_aware_late_path = fullfile(config.paths.transitionInputs, '1.3x_sy_aware_F_new_late.csv');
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
            end
        end
    end

    % Apply COVID-specific diagnosis reduction for 2020 (multiplier; applies on top of scenario)
    % COVID-19 led to reduced STI screening and clinic closures. 0.8× applied to diagnosis.
    if yearNum == 2020
        sy_diagnosis_multiplier = sy_diagnosis_multiplier * 1;
    end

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
        state_matrix = updatePatientStatus(state_matrix, StateMatCols, newly_hiv_aware_id);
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
    
        % Distribute yearly HIV-related syphilis awareness counts back to each month
        % Include demographic breakdowns (race, age) for proper subgroup tallies
        monthly_hiv_early = round(length(new_hiv_aware_E_sy_infected_id) / 12);
        monthly_hiv_late = round(length(new_hiv_aware_L_sy_infected_id) / 12);
        
        % Calculate demographic breakdowns for early diagnoses
        hiv_early_counts = calculateDemographicCounts(new_hiv_aware_E_sy_infected_id, state_matrix, StateMatCols);
        % Calculate demographic breakdowns for late diagnoses
        hiv_late_counts = calculateDemographicCounts(new_hiv_aware_L_sy_infected_id, state_matrix, StateMatCols);
        
        for m = 1:12
            month_idx = 12*(t-1)+m+1;
            % Distribute early diagnoses to all subgroups
            tally(month_idx, find_tally_idx('new_aware_early_total')) = tally(month_idx, find_tally_idx('new_aware_early_total')) + monthly_hiv_early;
            tally(month_idx, find_tally_idx('new_aware_early_pwh')) = tally(month_idx, find_tally_idx('new_aware_early_pwh')) + monthly_hiv_early;
            tally(month_idx, find_tally_idx('new_aware_early_b')) = tally(month_idx, find_tally_idx('new_aware_early_b')) + round(hiv_early_counts.race_b / 12);
            tally(month_idx, find_tally_idx('new_aware_early_h')) = tally(month_idx, find_tally_idx('new_aware_early_h')) + round(hiv_early_counts.race_h / 12);
            tally(month_idx, find_tally_idx('new_aware_early_w')) = tally(month_idx, find_tally_idx('new_aware_early_w')) + round(hiv_early_counts.race_w / 12);
            tally(month_idx, find_tally_idx('new_aware_early_age1')) = tally(month_idx, find_tally_idx('new_aware_early_age1')) + round(hiv_early_counts.age1 / 12);
            tally(month_idx, find_tally_idx('new_aware_early_age2')) = tally(month_idx, find_tally_idx('new_aware_early_age2')) + round(hiv_early_counts.age2 / 12);
            tally(month_idx, find_tally_idx('new_aware_early_age3')) = tally(month_idx, find_tally_idx('new_aware_early_age3')) + round(hiv_early_counts.age3 / 12);
            tally(month_idx, find_tally_idx('new_aware_early_age4')) = tally(month_idx, find_tally_idx('new_aware_early_age4')) + round(hiv_early_counts.age4 / 12);
            tally(month_idx, find_tally_idx('new_aware_early_age5')) = tally(month_idx, find_tally_idx('new_aware_early_age5')) + round(hiv_early_counts.age5 / 12);
            
            % Distribute late diagnoses to all subgroups
            tally(month_idx, find_tally_idx('new_aware_late_total')) = tally(month_idx, find_tally_idx('new_aware_late_total')) + monthly_hiv_late;
            tally(month_idx, find_tally_idx('new_aware_late_pwh')) = tally(month_idx, find_tally_idx('new_aware_late_pwh')) + monthly_hiv_late;
            tally(month_idx, find_tally_idx('new_aware_late_b')) = tally(month_idx, find_tally_idx('new_aware_late_b')) + round(hiv_late_counts.race_b / 12);
            tally(month_idx, find_tally_idx('new_aware_late_h')) = tally(month_idx, find_tally_idx('new_aware_late_h')) + round(hiv_late_counts.race_h / 12);
            tally(month_idx, find_tally_idx('new_aware_late_w')) = tally(month_idx, find_tally_idx('new_aware_late_w')) + round(hiv_late_counts.race_w / 12);
            tally(month_idx, find_tally_idx('new_aware_late_age1')) = tally(month_idx, find_tally_idx('new_aware_late_age1')) + round(hiv_late_counts.age1 / 12);
            tally(month_idx, find_tally_idx('new_aware_late_age2')) = tally(month_idx, find_tally_idx('new_aware_late_age2')) + round(hiv_late_counts.age2 / 12);
            tally(month_idx, find_tally_idx('new_aware_late_age3')) = tally(month_idx, find_tally_idx('new_aware_late_age3')) + round(hiv_late_counts.age3 / 12);
            tally(month_idx, find_tally_idx('new_aware_late_age4')) = tally(month_idx, find_tally_idx('new_aware_late_age4')) + round(hiv_late_counts.age4 / 12);
            tally(month_idx, find_tally_idx('new_aware_late_age5')) = tally(month_idx, find_tally_idx('new_aware_late_age5')) + round(hiv_late_counts.age5 / 12);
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
    % Yearly totals for PrEP-triggered syphilis diagnoses
    prepSyEarlyYear = 0;
    prepSyLateYear = 0;
    % Accumulate IDs of PrEP-triggered diagnoses for demographic breakdown
    prepSyEarlyYear_ids = [];
    prepSyLateYear_ids = [];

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
                    [prepOn_state_matrix, prepOnTallytmp] = transition5('prep', prepOn_transition_path, ...
                                            prepOn_state_matrix, StateMatCols, prepOn_demog_idx, 1);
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
                % Record yearly tallies
                idx_tmp = find_tally_idx('new_early_sy_aware_byPrEP');
                if ~isempty(idx_tmp)
                    tally(yearly_idx, idx_tmp) = length(sy_early_aware_from_prep_id);
                end
                idx_tmp = find_tally_idx('new_late_sy_aware_byPrEP');
                if ~isempty(idx_tmp)
                    tally(yearly_idx, idx_tmp) = length(sy_late_aware_from_prep_id);
                end
                % Also accumulate into yearly counters for later monthly distribution
                prepSyEarlyYear = prepSyEarlyYear + length(sy_early_aware_from_prep_id);
                prepSyLateYear = prepSyLateYear + length(sy_late_aware_from_prep_id);
                % Accumulate IDs for demographic breakdown
                prepSyEarlyYear_ids = [prepSyEarlyYear_ids; sy_early_aware_from_prep_id];
                prepSyLateYear_ids = [prepSyLateYear_ids; sy_late_aware_from_prep_id];

                % Update new patient status for PrEP changes
                state_matrix = updatePatientStatus(state_matrix, StateMatCols, newly_hiv_aware_id);
                new_patient = state_matrix(:, StateMatCols.new);

                % Accumulate PrEP change tallies
                prepOnTally = prepOnTally + prepOnTallytmp;
                prepOffTally = prepOffTally + prepOffTallytmp;
            end

            % Distribute PrEP-triggered syphilis awareness
            % Include demographic breakdowns (race, age) for proper subgroup tallies
            monthly_prep_early = round(prepSyEarlyYear / 12);
            monthly_prep_late = round(prepSyLateYear / 12);
            
            % Calculate demographic breakdowns for PrEP-triggered diagnoses using accumulated IDs
            prep_early_counts = calculateDemographicCounts(prepSyEarlyYear_ids, state_matrix, StateMatCols);
            prep_late_counts = calculateDemographicCounts(prepSyLateYear_ids, state_matrix, StateMatCols);
            
            for m = 1:12
                month_idx = 12*(t-1)+m+1;
                % Distribute early diagnoses to all subgroups
                tally(month_idx, find_tally_idx('new_aware_early_total')) = tally(month_idx, find_tally_idx('new_aware_early_total')) + monthly_prep_early;
                tally(month_idx, find_tally_idx('new_aware_early_b')) = tally(month_idx, find_tally_idx('new_aware_early_b')) + round(prep_early_counts.race_b / 12);
                tally(month_idx, find_tally_idx('new_aware_early_h')) = tally(month_idx, find_tally_idx('new_aware_early_h')) + round(prep_early_counts.race_h / 12);
                tally(month_idx, find_tally_idx('new_aware_early_w')) = tally(month_idx, find_tally_idx('new_aware_early_w')) + round(prep_early_counts.race_w / 12);
                tally(month_idx, find_tally_idx('new_aware_early_age1')) = tally(month_idx, find_tally_idx('new_aware_early_age1')) + round(prep_early_counts.age1 / 12);
                tally(month_idx, find_tally_idx('new_aware_early_age2')) = tally(month_idx, find_tally_idx('new_aware_early_age2')) + round(prep_early_counts.age2 / 12);
                tally(month_idx, find_tally_idx('new_aware_early_age3')) = tally(month_idx, find_tally_idx('new_aware_early_age3')) + round(prep_early_counts.age3 / 12);
                tally(month_idx, find_tally_idx('new_aware_early_age4')) = tally(month_idx, find_tally_idx('new_aware_early_age4')) + round(prep_early_counts.age4 / 12);
                tally(month_idx, find_tally_idx('new_aware_early_age5')) = tally(month_idx, find_tally_idx('new_aware_early_age5')) + round(prep_early_counts.age5 / 12);
                
                % Distribute late diagnoses to all subgroups
                tally(month_idx, find_tally_idx('new_aware_late_total')) = tally(month_idx, find_tally_idx('new_aware_late_total')) + monthly_prep_late;
                tally(month_idx, find_tally_idx('new_aware_late_b')) = tally(month_idx, find_tally_idx('new_aware_late_b')) + round(prep_late_counts.race_b / 12);
                tally(month_idx, find_tally_idx('new_aware_late_h')) = tally(month_idx, find_tally_idx('new_aware_late_h')) + round(prep_late_counts.race_h / 12);
                tally(month_idx, find_tally_idx('new_aware_late_w')) = tally(month_idx, find_tally_idx('new_aware_late_w')) + round(prep_late_counts.race_w / 12);
                tally(month_idx, find_tally_idx('new_aware_late_age1')) = tally(month_idx, find_tally_idx('new_aware_late_age1')) + round(prep_late_counts.age1 / 12);
                tally(month_idx, find_tally_idx('new_aware_late_age2')) = tally(month_idx, find_tally_idx('new_aware_late_age2')) + round(prep_late_counts.age2 / 12);
                tally(month_idx, find_tally_idx('new_aware_late_age3')) = tally(month_idx, find_tally_idx('new_aware_late_age3')) + round(prep_late_counts.age3 / 12);
                tally(month_idx, find_tally_idx('new_aware_late_age4')) = tally(month_idx, find_tally_idx('new_aware_late_age4')) + round(prep_late_counts.age4 / 12);
                tally(month_idx, find_tally_idx('new_aware_late_age5')) = tally(month_idx, find_tally_idx('new_aware_late_age5')) + round(prep_late_counts.age5 / 12);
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
            state_matrix = updatePatientStatus(state_matrix, StateMatCols);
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

    %%%%%%%%%%%%%%%%%%%%% 2.8 Aging %%%%%%%%%%%%%%%%%%%%%%%% 
    % Process population aging
    if config.flags.agingOn==1 
        % Increment age for all living individuals
        state_matrix(alive_idx,StateMatCols.age) = state_matrix(alive_idx,StateMatCols.age) + 1;
    
        % Update age variable
        age = state_matrix(:, StateMatCols.age);
    end

    %%%%%%%%%%%%%%%%%%%% 2.9 HIV-related Death %%%%%%%%%%%%%%%%%%%%%%
    % Process HIV/AIDS-related mortality
    if config.flags.hivOn==1
        % Calculate deaths for untreated and treated individuals
        [state_matrix, deathAIDSTally_noTreat] = transition5_ageSplit('alive', deathAIDS_noTreat_path, ...
                                        state_matrix, StateMatCols, sm_demog_group_idx, ...
                                        deathCalib_a1, deathCalib_a2, deathCalib_a3, deathCalib_a4);
    
        [state_matrix, deathAIDSTally_Treat] = transition5_ageSplit('alive', deathAIDS_Treat_path, ...
                                    state_matrix, StateMatCols, sm_demog_group_idx, ...
                                    deathCalib_a1, deathCalib_a2, deathCalib_a3, deathCalib_a4);
    
        % Update alive status vector
        alive = state_matrix(:, StateMatCols.alive);
        alive_idx = find(alive);
    end

    %%%%%%%%%%%%%%%%%%%%%%%% 2.10 Yearly Natural Death %%%%%%%%%%%%%%%%%%%%%%%%
    % Process natural mortality
    alive_prior_death = state_matrix(:, StateMatCols.alive);
    [state_matrix, deathtallytmp] = sy_transition('alive', deathNatural_transition_path, ...
                                               state_matrix, StateMatCols);
    
    % Update alive status vector
    alive = state_matrix(:, StateMatCols.alive);

    % Record death statistics
    tally(yearly_idx, find_tally_idx('new_natural_death')) = deathtallytmp;
    deaths_vec = alive~=alive_prior_death & alive==0;
    tally(yearly_idx, find_tally_idx('new_natural_death_peh')) = sum(deaths_vec & peh==1); 
    tally(yearly_idx, find_tally_idx('new_natural_death_meth')) = sum(deaths_vec & meth==1); 
    tally(yearly_idx, find_tally_idx('new_death_early')) = sum(deaths_vec & sy_status==1);
    tally(yearly_idx, find_tally_idx('new_death_late')) = sum(deaths_vec & sy_status==2);
    tally(yearly_idx, find_tally_idx('new_death_hiv')) = sum(deaths_vec & hiv_status~=0);
    tally(yearly_idx, find_tally_idx('new_death_aids')) = sum(deaths_vec & hiv_status==3);

    %%%%%%%%%%%%%%%%%%%% Update New Patient Status %%%%%%%%%%%%%%%%%%%%%%
    % Reset new patient status for individuals who have received services
    state_matrix = updatePatientStatus(state_matrix, StateMatCols);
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

    tally(yearly_idx,find_tally_idx('peh')) = sum(peh==1 & alive==1);
    tally(yearly_idx,find_tally_idx('meth_user')) = sum(meth==1 & alive==1);
    tally(yearly_idx,find_tally_idx('alive_msm')) = sum(alive==1);
    tally(yearly_idx,find_tally_idx('alive_msm_b')) = sum(alive==1 & race==0);
    tally(yearly_idx,find_tally_idx('alive_msm_h')) = sum(alive==1 & race==1);
    tally(yearly_idx,find_tally_idx('alive_msm_w')) = sum(alive==1 & race==2);
    tally(yearly_idx,find_tally_idx('alive_msm_age1')) = sum(alive==1 & age>=15 & age<=24);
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
    matrix_name = fullfile(state_matrices_path, int2str(t));
    save(matrix_name, 'state_matrix');
    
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
    % Calibration mode: write only the columns needed for screening + calibration_analysis.
    % (year, month, new_aware_early_total, new_aware_late_total — ~96% smaller than full tally)
    cal_cols = config.cal_tally_headers;   % {'year','month','new_aware_early_total'}
    col_idx  = cellfun(@(c) find(strcmp(c, tallyHeaders), 1), cal_cols);
    Tbl_cal  = array2table(tally(:, col_idx), 'VariableNames', cal_cols);
    writetable(Tbl_cal, [T_name, '.csv']);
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

% Create a function to update patient status
function state_matrix = updatePatientStatus(state_matrix, StateMatCols, include_ids)
    % Logic:
    % 1. KEEP: People who already have new=0 (already in care system)
    % 2. ADD: People who newly start any care service (HIV treatment, PrEP, doxyPEP, recent syphilis)
    % 3. REMOVE: HIV+ people not on HIV treatment
    % 4. REMOVE: Syphilis infected people with infections >12 months
    % 5. ADD: Any additional established patients if provided
    
    % Extract state variables
    alive = state_matrix(:, StateMatCols.alive);
    hiv_status = state_matrix(:, StateMatCols.hiv_status);
    hiv_trt = state_matrix(:, StateMatCols.hiv_trt);
    prep = state_matrix(:, StateMatCols.prep);
    doxypep = state_matrix(:, StateMatCols.doxypep);
    sy_status = state_matrix(:, StateMatCols.sy_status);
    sy_infct_mth = state_matrix(:, StateMatCols.sy_infct_mth);
    sy_12mo = state_matrix(:, StateMatCols.sy_12mo);
    new = state_matrix(:, StateMatCols.new);
    
    % Initialize established patients list
    established_id = [];
    
    % 1. KEEP: People who already have new=0 (already in care system)
    already_in_care = find(alive==1 & new==0);
    established_id = [established_id; already_in_care];
    
    % 2. ADD: People who newly start any care service
    % (HIV treatment, PrEP, doxyPEP, recent syphilis diagnosis)
    newly_starting_care = find(alive==1 & (hiv_trt==1 | prep==1 | doxypep==1 | sy_12mo>0));
    established_id = [established_id; newly_starting_care];
    
    % 3. REMOVE: HIV+ people not on HIV treatment
    hiv_pos_no_treatment = find(alive==1 & hiv_status~=0 & hiv_trt==0);
    % Remove these from established list
    established_id = setdiff(established_id, hiv_pos_no_treatment);
    
    % 4. REMOVE: Syphilis infected people with infections >12 months who are NOT in active care
    % Only remove from established if they are not on HIV treatment, PrEP, or DoxyPEP
    % This allows patients engaged in care to remain established even with late syphilis
    sy_longterm_infected = find(alive==1 & sy_status~=0 & sy_infct_mth>12 & hiv_trt==0 & prep==0 & doxypep==0);
    % Remove these from established list
    established_id = setdiff(established_id, sy_longterm_infected);
    
    % 5. ADD: Any additional established patients if provided
    if nargin > 2 && ~isempty(include_ids)
        established_id = [established_id; include_ids];
    end
    
    % Remove duplicates
    established_id = unique(established_id);
    
    % Mark established patients as 0 (not new)
    state_matrix(established_id, StateMatCols.new) = 0;
    
    % Mark all other alive patients as new (1)
    new_id = find(alive==1);
    new_id = setdiff(new_id, established_id);
    state_matrix(new_id, StateMatCols.new) = 1;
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

    dp_rec = [yearNum, n_unique_vals, avg_months_vals];
end

% Helper function to calculate demographic breakdowns for a set of individuals
function counts = calculateDemographicCounts(id_list, state_matrix, StateMatCols)
    % Initialize counts structure
    counts = struct();
    counts.race_b = 0;
    counts.race_h = 0;
    counts.race_w = 0;
    counts.age1 = 0;  % 15-24
    counts.age2 = 0;  % 25-29
    counts.age3 = 0;  % 30-34
    counts.age4 = 0;  % 35-44
    counts.age5 = 0;  % 45+
    
    % Return empty counts if no individuals
    if isempty(id_list)
        return;
    end
    
    % Extract demographic variables for these individuals
    race = state_matrix(id_list, StateMatCols.race);
    age = state_matrix(id_list, StateMatCols.age);
    
    % Count by race
    counts.race_b = sum(race == 0);  % Black
    counts.race_h = sum(race == 1);  % Hispanic
    counts.race_w = sum(race == 2);  % White
    
    % Count by age group
    counts.age1 = sum(age >= 15 & age <= 24);
    counts.age2 = sum(age >= 25 & age <= 29);
    counts.age3 = sum(age >= 30 & age <= 34);
    counts.age4 = sum(age >= 35 & age <= 44);
    counts.age5 = sum(age >= 45);
end
