%%%%%% Monthly syphilis simulation starts here %%%%%%
% Initialize monthly tally structure
sy_tally_monthly = zeros(1, length(tallyHeaders)); % an empty space for tally
sy_tally_monthly(find_tally_idx('year')) = yearNum;
sy_tally_monthly(find_tally_idx('month')) = mth;

%%%%%%%%%%%%%%%%%%%%%%%%%% 1. Monthly new inflow %%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate new births and add them to the state matrix
[birthMatrix, num_birth] = birth2(state_matrix, StateMatCols, age_def, race_def, race_prop, inflow);

% Append the new birth matrix to the state_matrix
state_matrix = [birthMatrix; state_matrix];

% Record number of new births in monthly tally
sy_tally_monthly(find_tally_idx('new_birth')) = num_birth;

%%%%%%%%%%%%%%%%% Update state variables %%%%%%%%%%%%%%%%%%%%% 
% Extract key state variables for use in subsequent calculations
% Extract static state variables (those that don't change in syphilis simulation)
[alive, hiv_status, race, age, peh, meth] = getStaticStateVectors(state_matrix, StateMatCols);
hiv_aware = state_matrix(:, StateMatCols.hiv_aware);
sy_infct_mth = state_matrix(:, StateMatCols.sy_infct_mth);
sy_status = state_matrix(:, StateMatCols.sy_status);
sy_aware = state_matrix(:, StateMatCols.sy_aware);
doxypep = state_matrix(:, StateMatCols.doxypep);
new_patient = state_matrix(:, StateMatCols.new);

%%%%%%%%%%%%%%%%%%%% 2. Syphilis complete treatment %%%%%%%%%%%%%%%%%%%%%
% Process treatment completion for individuals aware of their syphilis infection
sy_trt_prior_trt = state_matrix(:, StateMatCols.sy_trt);
[state_matrix, ~] = sy_transition('sy_trt', sy_trt_complete_path, state_matrix, StateMatCols);

% Update treatment status after completion
% Treatment status = 1 means treatment completed
sy_trt = state_matrix(:, StateMatCols.sy_trt);

% Record treatment completion tallies by stage
early_trt_vec = sy_trt~=sy_trt_prior_trt & sy_status==1 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_com_trt_early', early_trt_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
late_trt_vec = sy_trt~=sy_trt_prior_trt & sy_status==2 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_com_trt_late', late_trt_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

%%%%%%%%%%%%%%%%%%%%%%%%% 3. Syphilis recovery %%%%%%%%%%%%%%%%%%%%%%%%%
% Process recovery based on treatment effectiveness
% Treatment effectiveness varies by HIV status and syphilis stage
sy_status_prior_recovery = state_matrix(:, StateMatCols.sy_status);
[state_matrix, ~]  = sy_transition('sy_status', sy_trted_path, state_matrix, StateMatCols);

% Update syphilis status after recovery
sy_status = state_matrix(:, StateMatCols.sy_status);

% Record recovery tallies by stage and HIV status
early_recovered_vec = sy_status~=sy_status_prior_recovery & sy_status_prior_recovery==1 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_recovered_early', early_recovered_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
late_recovered_vec = sy_status~=sy_status_prior_recovery & sy_status_prior_recovery==2 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_recovered_late', late_recovered_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% Reset treatment status = 0 for all individuals
% If someone completes treatment but doesn't recover, their treatment status should be reset to 0
state_matrix(:, StateMatCols.sy_trt) = 0;

% Reset awareness status for recovered individuals
new_recovered_id = find(sy_status~=sy_status_prior_recovery & alive==1);
state_matrix(new_recovered_id, StateMatCols.sy_aware) = 0;

% Set sy_12mo = 1 for newly recovered individuals
% sy_12mo tracks # of months after syphilis recovery (range: [0, 12])
state_matrix(new_recovered_id, StateMatCols.sy_12mo) = 1;

% Update state variables after recovery
sy_trt = state_matrix(:, StateMatCols.sy_trt);
sy_aware = state_matrix(:, StateMatCols.sy_aware);

% Update new patient status after recovery
state_matrix = updatePatientStatus(state_matrix, StateMatCols);
new_patient = state_matrix(:, StateMatCols.new);

%%%%%%%%%%%%%%%%%%%%%%%%% 4. DoxyPEP management %%%%%%%%%%%%%%%%%%%%%%%%
% Process DoxyPEP initiation and discontinuation
% Note: Some individuals may discontinue and restart DoxyPEP in the same month
% This means no net change in DoxyPEP status for some individuals

% Store DoxyPEP status before changes
dp_prior_dp = state_matrix(:, StateMatCols.doxypep);
sy_aware_prior_aware_dp = state_matrix(:, StateMatCols.sy_aware);

if config.flags.dpOn==1
    if ((yearNum==2023 && mth >=4) || yearNum>2023) % DoxyPEP available since April 2023
        % Process DoxyPEP discontinuation
        [state_matrix, doxypep_off_tally] = sy_transition('doxypep', doxypep_off_path, state_matrix, StateMatCols);
        dp_after_dpOff = state_matrix(:, StateMatCols.doxypep);
        % doxypep_off_tally = 0;

        % Discontinue DoxyPEP for infected and aware individuals
        dp_aware_alive_idx = find(doxypep==1 & sy_aware==1 & alive==1);
        state_matrix(dp_aware_alive_idx, StateMatCols.doxypep) = 0;
    
        % Process DoxyPEP initiation
        % Targeting scenarios (S8, S11, S13, S19, S20): use CSV path. Others: base path + doxypep_multiplier.
        if exist('doxypep_path', 'var') && ~isempty(doxypep_path)
            [state_matrix, doxypep_tally] = sy_transition('doxypep', doxypep_path, state_matrix, StateMatCols);
        else
            dp_mult = 1.0;
            if exist('doxypep_multiplier', 'var'), dp_mult = doxypep_multiplier; end
            if yearNum <= 2023
                [state_matrix, doxypep_tally] = sy_transition('doxypep', doxypep_path_2023, state_matrix, StateMatCols, dp_mult);
            else
                [state_matrix, doxypep_tally] = sy_transition('doxypep', doxypep_path_2024, state_matrix, StateMatCols, dp_mult);
            end
        end

        % Update DoxyPEP status after changes
        doxypep = state_matrix(:, StateMatCols.doxypep);
        
        % Age restriction: Only people aged 18 and older can take DoxyPEP
        % Remove DoxyPEP from anyone under 18 (skip for S18 and S19, which allow <18)
        if ~(isfield(config,'scenario') && (config.scenario==18 || config.scenario==19 || config.scenario==21 || config.scenario==23 || config.scenario==25))
            under_18_on_dp = find(age < 18 & doxypep == 1 & alive == 1);
            state_matrix(under_18_on_dp, StateMatCols.doxypep) = 0;
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        % S45-S49: force exact additional DP doses to a targeted subgroup (exact-budget targeting).
        % The dp_extra_*_monthly variables are set each month in hiv_shellMod from
        % precomputed monthly lookups:
        %   S45/S46/S47 -> dp_extra_1824_monthly  (S2/S6/S14 - S0, redirected to 18-24)
        %                  from data/inputs/transitions/age_targeted_extra_doses_monthly.csv
        %   S48         -> dp_extra_eic_monthly   (S32 - S0,  redirected to established/EIC)
        %   S49         -> dp_extra_nonEic_monthly (S32 - S0, redirected to new/non-EIC)
        %                  S48/S49 from data/inputs/transitions/subgroup_targeted_extra_doses_monthly.csv
        % Eligible: alive, in the targeted subgroup, not already on DP, not currently sy_aware.
        % Forced initiates pass through the same sy_aware testing below, so infected
        % individuals are diagnosed and removed from DP identically to organic initiates.
        if exist('dp_extra_1824_monthly', 'var') && dp_extra_1824_monthly > 0
            n_extra = round(dp_extra_1824_monthly);
            eligible_extra = find(alive==1 & age>=18 & age<=24 & doxypep==0 & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        if exist('dp_extra_eic_monthly', 'var') && dp_extra_eic_monthly > 0
            n_extra = round(dp_extra_eic_monthly);
            eligible_extra = find(alive==1 & new_patient==0 & age>=18 & doxypep==0 & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        if exist('dp_extra_nonEic_monthly', 'var') && dp_extra_nonEic_monthly > 0
            n_extra = round(dp_extra_nonEic_monthly);
            eligible_extra = find(alive==1 & new_patient==1 & age>=18 & doxypep==0 & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        % Process syphilis testing during DoxyPEP initiation
        % Individuals initiating DoxyPEP are tested for syphilis
        % If found positive (sy_status=1 or 2), discontinue DoxyPEP and mark as aware
        sy_early_aware_from_dp_id = find(doxypep==1 & sy_status==1 & sy_aware==0 & alive==1);
        sy_early_aware_from_dp_vec = doxypep==1 & sy_status==1 & sy_aware==0 & alive==1;
        sy_late_aware_from_dp_id = find(doxypep==1 & sy_status==2 & sy_aware==0 & alive==1);
        sy_late_aware_from_dp_vec = doxypep==1 & sy_status==2 & sy_aware==0 & alive==1;
        sy_aware_from_dp_id = [sy_early_aware_from_dp_id; sy_late_aware_from_dp_id];
        state_matrix(sy_aware_from_dp_id, StateMatCols.doxypep) = 0;
        state_matrix(sy_aware_from_dp_id, StateMatCols.sy_aware) = 1;
    else
        doxypep_tally = 0;
        doxypep_off_tally = 0;
        sy_aware_from_dp_id = [];
        sy_early_aware_from_dp_id = [];
        sy_late_aware_from_dp_id = [];
    end
    
    % Update DoxyPEP status after all changes
    doxypep = state_matrix(:, StateMatCols.doxypep);

    % Record DoxyPEP-related tallies
    new_on_dp_vec = dp_prior_dp==0 & doxypep==1 & alive==1;
    sy_tally_monthly = calculateGroupTallies('new_on_dp', new_on_dp_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
    sy_tally_monthly(find_tally_idx('new_off_dp_total')) = doxypep_off_tally; 
    sy_tally_monthly(find_tally_idx('new_early_sy_aware_byDP')) = length(sy_early_aware_from_dp_id);
    sy_tally_monthly(find_tally_idx('new_late_sy_aware_byDP')) = length(sy_late_aware_from_dp_id);

    % Update new patient status after DoxyPEP changes
    state_matrix = updatePatientStatus(state_matrix, StateMatCols);
    new_patient = state_matrix(:, StateMatCols.new);
end

%%%%%%%%%%%%%%%%%%%%%%%%% 5. Syphilis awareness %%%%%%%%%%%%%%%%%%%%%%%%%%%
% Early-stage: CSV-based transition; apply sy_diagnosis_multiplier when set (e.g. S1, S4, S5, S9, S10)
if exist('sy_diagnosis_multiplier', 'var')
    diag_mult = sy_diagnosis_multiplier;
else
    diag_mult = 1.0;
end
[state_matrix, ~] = sy_transition('sy_aware', sy_aware_early_path, state_matrix, StateMatCols, diag_mult);

% Update awareness status after changes
sy_aware = state_matrix(:, StateMatCols.sy_aware);

% Apply time-dependent diagnosis probability for late-stage patients
% For late-stage (sy_status==2) patients (new or established), apply a monthly
% diagnosis probability that starts from the CSV-based rate and decreases
% exponentially with time since infection.

% Identify late-stage patients who are currently unaware
late_unaware = (sy_status == 2) & (sy_aware == 0) & (alive == 1);

if any(late_unaware)
    idx_late = find(late_unaware);
    
    % Time since infection in years
    t_years = sy_infct_mth(idx_late) / 12;
    
    % Read late-stage diagnosis probabilities from the late-only transition file
    [sy_aware_mat, SyAwareCols] = read_table(sy_aware_late_path);
    late_rows = sy_aware_mat;  % file contains only late-stage rows

    % Extract baseline monthly diagnosis probabilities for late-stage by
    % new/est and PEH status (if rows are missing, probabilities default to 0).
    prob_late_est_nonpeh = 0;
    prob_late_est_peh    = 0;
    prob_late_new_nonpeh = 0;
    prob_late_new_peh    = 0;

    if ~isempty(late_rows)
        mask_est_nonpeh = (late_rows(:, SyAwareCols.new) == 0) & (late_rows(:, SyAwareCols.peh) == 0);
        mask_est_peh    = (late_rows(:, SyAwareCols.new) == 0) & (late_rows(:, SyAwareCols.peh) == 1);
        mask_new_nonpeh = (late_rows(:, SyAwareCols.new) == 1) & (late_rows(:, SyAwareCols.peh) == 0);
        mask_new_peh    = (late_rows(:, SyAwareCols.new) == 1) & (late_rows(:, SyAwareCols.peh) == 1);

        if any(mask_est_nonpeh)
            prob_late_est_nonpeh = late_rows(find(mask_est_nonpeh, 1), SyAwareCols.prob);
        end
        if any(mask_est_peh)
            prob_late_est_peh = late_rows(find(mask_est_peh, 1), SyAwareCols.prob);
        end
        if any(mask_new_nonpeh)
            prob_late_new_nonpeh = late_rows(find(mask_new_nonpeh, 1), SyAwareCols.prob);
        end
        if any(mask_new_peh)
            prob_late_new_peh = late_rows(find(mask_new_peh, 1), SyAwareCols.prob);
        end
    end

    % Map each late, unaware individual to their CSV-based baseline probability
    late_is_new = new_patient(idx_late);
    late_is_peh = peh(idx_late);
    base_prob_vec = zeros(size(idx_late));

    mask_est_nonpeh_idx = (late_is_new == 0) & (late_is_peh == 0);
    mask_est_peh_idx    = (late_is_new == 0) & (late_is_peh == 1);
    mask_new_nonpeh_idx = (late_is_new == 1) & (late_is_peh == 0);
    mask_new_peh_idx    = (late_is_new == 1) & (late_is_peh == 1);

    base_prob_vec(mask_est_nonpeh_idx) = prob_late_est_nonpeh;
    base_prob_vec(mask_est_peh_idx)    = prob_late_est_peh;
    base_prob_vec(mask_new_nonpeh_idx) = prob_late_new_nonpeh;
    base_prob_vec(mask_new_peh_idx)    = prob_late_new_peh;

    % Apply intervention multiplier if it exists (set in hiv_shellMod.m for
    % diagnosis-intensifying scenarios)
    if exist('sy_diagnosis_multiplier', 'var')
        base_prob_vec = base_prob_vec * sy_diagnosis_multiplier;
    end

    % Time-dependent diagnosis probability: p(t) = base_prob * exp(-k * t)
    % As t increases, probability decreases exponentially.
    k = 0.1;  % Decay rate parameter. Reduced from 0.2 to 0.1 to slow the
              % year-over-year drop in late diagnosis probability for the
              % aging initial pool, particularly improving Years 2-4 match.
    
    % Calculate monthly diagnosis probability that decays with infection duration
    p_diagnose = base_prob_vec .* exp(-k * max(t_years, 0));
    % Ensure probabilities are within [0, 1]
    p_diagnose = min(max(p_diagnose, 0), 1);
    
    % Apply diagnosis probability: draw random numbers and diagnose based on p_diagnose
    u = rand(size(p_diagnose));
    diagnose_mask = (u < p_diagnose);
    
    if any(diagnose_mask)
        idx_diagnose = idx_late(diagnose_mask);
        % Make these individuals aware
        state_matrix(idx_diagnose, StateMatCols.sy_aware) = 1;
    end
    
    % Refresh sy_aware after applying time-dependent diagnoses
    sy_aware = state_matrix(:, StateMatCols.sy_aware);
end

% S12 Contact tracing: trace previous month's contacts of newly diagnosed index cases
% Placed here (before tally recording) so S12 diagnoses are captured in standard tallies
s12_id = [];
if (config.scenario==12) && (yearNum >= config.interventionStart_yr)
    [state_matrix, sy_tally_monthly, s12_id] = processS12ContactTracing(state_matrix, StateMatCols, sy_tally_monthly, ...
        sy_aware, sy_aware_prior_aware_dp, alive, sy_status, config, yearNum, mth);
    sy_aware = state_matrix(:, StateMatCols.sy_aware);
end

% Turn off DoxyPEP for newly diagnosed individuals (including S12 contacts)
newly_diagnosed_id = find(sy_aware~=sy_aware_prior_aware_dp & (sy_status==1 | sy_status==2) & alive==1);
state_matrix(newly_diagnosed_id, StateMatCols.doxypep) = 0;

% Calculate and record new early diagnosis tallies
new_early_diagnosed_vec = sy_aware~=sy_aware_prior_aware_dp & sy_status==1 & alive==1;
if exist('sy_early_aware_from_dp_id', 'var') && ~isempty(sy_early_aware_from_dp_id)
    new_early_diagnosed_vec(sy_early_aware_from_dp_vec) = true;
end
sy_tally_monthly = calculateGroupTallies('new_aware_early', new_early_diagnosed_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% Calculate and record new late diagnosis tallies
new_late_diagnosed_vec = sy_aware~=sy_aware_prior_aware_dp & sy_status==2 & alive==1;
if exist('sy_late_aware_from_dp_id', 'var') && ~isempty(sy_late_aware_from_dp_id)
    new_late_diagnosed_vec(sy_late_aware_from_dp_vec) = true;
end
sy_tally_monthly = calculateGroupTallies('new_aware_late', new_late_diagnosed_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% TO DO: Update sy_12mo from * to 0 for those get sy diagnosed

% Update HIV awareness based on syphilis awareness
% Assumption: Individuals aware of syphilis should also be aware of HIV if HIV+
hiv_aware_prior_aware = state_matrix(:, StateMatCols.hiv_aware);
hiv_unaware_sy_aware_idx = find(sy_aware==1 & hiv_aware==0 & hiv_status~=0 & alive==1);
state_matrix(hiv_unaware_sy_aware_idx, StateMatCols.hiv_aware) = 1;

% Update HIV awareness status
hiv_aware = state_matrix(:, StateMatCols.hiv_aware);

% Record new HIV awareness from syphilis diagnosis
sy_tally_monthly(find_tally_idx('new_hiv_aware_sy')) = sum(hiv_aware~=hiv_aware_prior_aware & alive==1);

%%%%%%%%%%%%% Update new patient status %%%%%%%%%%%%%%%%%%%%%%
% Update new patient status based on various conditions
hiv_trt = state_matrix(:, StateMatCols.hiv_trt);
prep = state_matrix(:, StateMatCols.prep);
sy_12mo = state_matrix(:, StateMatCols.sy_12mo);
newly_sy_diagnosed_id = find(new_early_diagnosed_vec);
newly_late_diagnosed_id = find(new_late_diagnosed_vec);

% Update patient status: add newly diagnosed (early + late) + S12 contacts to established patients
state_matrix = updatePatientStatus(state_matrix, StateMatCols, [newly_sy_diagnosed_id; newly_late_diagnosed_id; s12_id]);
new_patient = state_matrix(:, StateMatCols.new);

%%%%%%%%%%%%%%%%%%%%%%%%% 6. Syphilis infection %%%%%%%%%%%%%%%%%%%%%%%%%
% Process new syphilis infections
% Include DoxyPEP effect in infection step
% Probability of syphilis infection is lower for those effectively taking DoxyPEP
sy_status_prior_inf = state_matrix(:, StateMatCols.sy_status);
sm_prior_inf = state_matrix;
new_sy_infect_tally = 0;

% Prune contact history to keep only last month (used by S12 tracing)
if config.scenario==12
    contactHistory('prune_older_than', yearNum, mth);
end

total_sus_size = 0;
avg_p_infect_ls = [];

% Process infections for each demographic group
for demog_group_def = demog_table'
    % Get state matrix row indices for people in this demographic group    
    demog_group_idx = find_demog_rows2(state_matrix, StateMatCols, demog_group_def, DemogTblCols);

    % Skip if no individuals in this demographic group
    if isempty(demog_group_idx)
        continue
    end

    % Process infections for this demographic group
    [state_matrix, sy_infct_Tallytmp, sus_size, avg_p_infect] = sy_infection(demog_group_def, DemogTblCols,...
                                mixing_matrix, mixing_table, MixingTblCols,...
                                state_matrix, sm_prior_inf, StateMatCols, ...
                                numPartners_mth, sy_foi, ...
                                sy_risk_ratios);

    % Mixing-aware contact history (Scenario S12): record contacts for infectious individuals this month
    if config.scenario==12
        % Identify infectious "infectors" at the start of the month within this demographic group
        infectious_pool = intersect(demog_group_idx, find(sm_prior_inf(:, StateMatCols.sy_status)==1 & sm_prior_inf(:, StateMatCols.alive)==1));
        if ~isempty(infectious_pool)
            % Determine mixing row and partner intensity for this reference group
            demog_row = find_demog_rows(mixing_table, MixingTblCols, demog_group_def, DemogTblCols, MixingTblCols);
            partners_mean = max(numPartners_mth(demog_row), 0);
            % Handle fractional partners via stochastic rounding (works when mean < 1 as relative magnitude)
            % contacts_n = floor(partners_mean) + (rand < (partners_mean - floor(partners_mean)));
            % Precompute alive candidate pools for each target group
            num_groups = size(mixing_matrix, 2);
            mixing_probs = mixing_matrix(demog_row, :);
            if any(mixing_probs < 0) || sum(mixing_probs) <= 0
                mixing_probs = ones(1, num_groups) / num_groups;
            else
                mixing_probs = mixing_probs / sum(mixing_probs);
            end
            alive_by_group = cell(num_groups,1);
            for j = 1:num_groups
                tgt_def = mixing_table(j,:);        
                pool_idx = find_demog_rows2(state_matrix, StateMatCols, tgt_def', DemogTblCols);
                if ~isempty(pool_idx)
                    pool_idx = pool_idx(state_matrix(pool_idx, StateMatCols.alive)==1);
                end
                alive_by_group{j} = pool_idx;
            end
            % For each infector, sample contacts by mixing probabilities and record pairs
            for k = 1:length(infectious_pool)
                inf_id = infectious_pool(k);
                % stochastic rounding for number of contacts per infector
                base_c = floor(partners_mean);
                frac_c = partners_mean - base_c;
                contacts_n = base_c + (rand < frac_c);
                if contacts_n <= 0
                    continue
                end
                % sample target groups for each contact, with replacement, using mixing probabilities
                target_groups = randsample(1:num_groups, contacts_n, true, mixing_probs);
                selected_contacts = [];
                for tg = 1:length(target_groups)
                    g = target_groups(tg);
                    pool = alive_by_group{g};
                    if isempty(pool)
                        continue
                    end
                    % exclude self
                    pool = pool(pool ~= inf_id);
                    if isempty(pool)
                        continue
                    end
                    sel = randsample(pool, 1, true);
                    selected_contacts(end+1,1) = sel;
                end
                if ~isempty(selected_contacts)
                    contactHistory('append', repmat(inf_id, numel(selected_contacts), 1), selected_contacts, yearNum, mth);
                end
            end
        end
    end

    % Accumulate infection tallies
    new_sy_infect_tally = new_sy_infect_tally + sy_infct_Tallytmp;
    total_sus_size = total_sus_size + sus_size;
    avg_p_infect_ls = [avg_p_infect_ls, avg_p_infect];
end

% Note: S12 contact tracing is now processed in section 5 (before tally recording)
% so that S12 diagnoses are captured in all standard tally breakdowns.
% Contact RECORDING for S12 still happens above during the infection step.

% Display simulation metrics - delete after calibration
% disp(strcat('Iteration ', num2str(iters), ', Year ', num2str(yearNum), ', Month ', num2str(mth), ' ---',...
%     'sus:', num2str(total_sus_size), '---',...
%     'new early sy:', num2str(new_sy_infect_tally), '---',...
%     'Avg. P(infect):', num2str(mean(avg_p_infect_ls)), '---',...
%     'foi:', num2str(sy_foi)))

% Record simulation metrics
sy_tally_monthly(find_tally_idx('avg_P_infect')) = mean(avg_p_infect_ls);

% Calculate R_t (reproduction number)
% Formula: (new infections this month / infectious syphilis cases) * average months infectious
sy_tally_monthly(find_tally_idx('r_t')) = (new_sy_infect_tally / sum(sy_status==1 & alive==1))*avg_early_sy_mth;

% Update syphilis status after infection
sy_status = state_matrix(:, StateMatCols.sy_status);

% Reset sy_12mo for newly infected individuals
new_infected_id = find(sy_status_prior_inf~=sy_status & alive==1);
state_matrix(new_infected_id, StateMatCols.sy_12mo) = 0;
sy_12mo = state_matrix(:, StateMatCols.sy_12mo);

% Record new infection tallies
new_infected_vec = sy_status_prior_inf~=sy_status & alive==1;
sy_tally_monthly = calculateGroupTallies('new_early_infect', new_infected_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
sy_tally_monthly(find_tally_idx('new_early_infect_dp')) = sum(new_infected_vec & doxypep==1);

%%%%%%%%%%%%%%%%%%%%%%%% 7. Syphilis progression %%%%%%%%%%%%%%%%%%%%%%%%
% Process progression from early to late stage syphilis
sy_status_prior_prog = state_matrix(:, StateMatCols.sy_status);
% Progress all early stage cases (sy_status=1) to late stage after 12 months
early_sy_12m_idx = find(sy_status==1 & sy_infct_mth==12 & alive==1);
state_matrix(early_sy_12m_idx, StateMatCols.sy_status) = 2;

% Update syphilis status after progression
sy_status = state_matrix(:, StateMatCols.sy_status);

% Record new late stage cases
new_late_vec = sy_status~=sy_status_prior_prog & alive==1;
sy_tally_monthly = calculateGroupTallies('new_late_infect', new_late_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

%%%%%%%%%%%%% 8. Update syphilis infection duration %%%%%%%%%%%%%%
% Track infection duration to manage progression from early to late stage
% Add one month to sy_infct_mth for active infections
active_sy_idx = find(sy_status~=0 & alive==1);
state_matrix(active_sy_idx, StateMatCols.sy_infct_mth) = state_matrix(active_sy_idx, StateMatCols.sy_infct_mth) + 1;

% Reset infection duration for recovered individuals
recovered_sy_idx = find(sy_status==0 & alive==1);
state_matrix(recovered_sy_idx, StateMatCols.sy_infct_mth) = 0;

% Update infection duration
sy_infct_mth = state_matrix(:, StateMatCols.sy_infct_mth);

% Record infection duration metrics
sy_tally_monthly(find_tally_idx('max_sy_inf_mth')) = max(sy_infct_mth);

% Calculate average duration of early stage syphilis
% Include individuals who: 1) progressed to late stage, 2) recovered from early stage, 3) are currently in early stage
% question: should we include those who are currently in early stage? mean of total or total of mean?
avg_early_sy_mth = mean(sy_infct_mth((sy_status_prior_prog==1 & sy_status==2 & alive==1) |...
                                     (sy_status_prior_recovery==1 & sy_status_prior_inf==0 & alive==1) |...
                                     (sy_status==1 & alive==1)));
avg_early_sy_mth_meth = mean(sy_infct_mth((sy_status_prior_prog==1 & sy_status==2 & alive==1 & meth==1) |...
                                          (sy_status_prior_recovery==1 & sy_status_prior_inf==0 & alive==1 & meth==1) |...
                                          (sy_status==1 & alive==1 & meth==1)));
avg_early_sy_mth_peh = mean(sy_infct_mth((sy_status_prior_prog==1 & sy_status==2 & alive==1 & peh==1) |...
                                         (sy_status_prior_recovery==1 & sy_status_prior_inf==0 & alive==1 & peh==1) |...
                                         (sy_status==1 & alive==1 & peh==1)));

% Calculate average duration of late stage syphilis
avg_late_sy_mth = mean(sy_infct_mth(sy_status_prior_recovery==2 & sy_status_prior_inf==0 & alive==1));

% Record duration metrics
sy_tally_monthly(find_tally_idx('avg_early_sy_mth')) = avg_early_sy_mth;
sy_tally_monthly(find_tally_idx('avg_early_sy_mth_meth')) = avg_early_sy_mth_meth;
sy_tally_monthly(find_tally_idx('avg_early_sy_mth_peh')) = avg_early_sy_mth_peh;
sy_tally_monthly(find_tally_idx('avg_late_sy_mth')) = avg_late_sy_mth;

% Calculate R_t (reproduction number) - moved here after avg_early_sy_mth calculation
% Formula: (new infections this month / infectious syphilis cases) * average months infectious
sy_tally_monthly(find_tally_idx('r_t')) = (new_sy_infect_tally / sum(sy_status==1 & alive==1))*avg_early_sy_mth;
% Calculate average duration of late stage syphilis
avg_late_sy_mth = mean(sy_infct_mth(sy_status_prior_recovery==2 & sy_status_prior_inf==0 & alive==1));

% Record duration metrics
sy_tally_monthly(find_tally_idx('avg_early_sy_mth')) = avg_early_sy_mth;
sy_tally_monthly(find_tally_idx('avg_early_sy_mth_meth')) = avg_early_sy_mth_meth;
sy_tally_monthly(find_tally_idx('avg_early_sy_mth_peh')) = avg_early_sy_mth_peh;
sy_tally_monthly(find_tally_idx('avg_late_sy_mth')) = avg_late_sy_mth;

%%%%%%%%%%%%%%%%%%%%% 9. Update post-treatment monitoring %%%%%%%%%%%%%%%%%%%%%%%%%%
% Add one month to sy_12mo for eligible individuals
sy_trt12mo_id = find(alive==1 & sy_12mo>0);
state_matrix(sy_trt12mo_id, StateMatCols.sy_12mo) = state_matrix(sy_trt12mo_id, StateMatCols.sy_12mo) + 1;

% Reset sy_12mo after 12 months of monitoring
sy_trtmorethan12mo_id = find(alive==1 & sy_12mo>12);
state_matrix(sy_trtmorethan12mo_id, StateMatCols.sy_12mo) = 0;
sy_12mo = state_matrix(:, StateMatCols.sy_12mo);

% Update patient status after sy_12mo reset
% Individuals who completed monitoring may become new patients if no other services
state_matrix = updatePatientStatus(state_matrix, StateMatCols);

% %%%%%%%%%%%%%%%%%%%%%%%% 10. Monthly natural death %%%%%%%%%%%%%%%%%%%%%%%%
% % Note: HIV-related deaths are handled in yearly cycle
% % Natural death simulation is currently disabled
% alive_prior_death = state_matrix(:, StateMatCols.alive);
% [state_matrix, deathtallytmp] = sy_transition('alive', deathNatural_transition_path, ...
%                                                state_matrix, StateMatCols);
% 
% Update alive status after natural death
alive = state_matrix(:, StateMatCols.alive);
sy_status = state_matrix(:, StateMatCols.sy_status);
sy_aware = state_matrix(:, StateMatCols.sy_aware);
doxypep = state_matrix(:, StateMatCols.doxypep);
hiv_status = state_matrix(:, StateMatCols.hiv_status);
peh = state_matrix(:, StateMatCols.peh); 
meth = state_matrix(:, StateMatCols.meth);

%%%%%%%%%%%%%%%%% Calculate final monthly tallies %%%%%%%%%%%%%%%
% Record current state of key metrics
early_sy_vec = sy_status==1 & alive==1;
sy_tally_monthly = calculateGroupTallies('sy_early', early_sy_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

sy_tally_monthly(find_tally_idx('sy_sus_total')) = sum(sy_status==0 & alive==1);
late_sy_vec = sy_status==2 & alive==1;
sy_tally_monthly = calculateGroupTallies('sy_late', late_sy_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
sy_tally_monthly = calculateGroupTallies('on_dp', doxypep==1 & alive==1, state_matrix, StateMatCols, sy_tally_monthly, false);
sy_tally_monthly(find_tally_idx('sy_aware_early')) = sum(sy_status==1 & sy_aware==1 & alive==1);
sy_tally_monthly(find_tally_idx('sy_aware_late')) = sum(sy_status==2 & sy_aware==1 & alive==1);
sy_tally_monthly(find_tally_idx('new_patients')) = sum(alive==1 & new_patient==1);
sy_tally_monthly(find_tally_idx('est_patients')) = sum(alive==1 & new_patient==0);

%%%%%%%%%%%%%%%%% Helper functions %%%%%%%%%%%%%%%
% Helper function to calculate demographic group tallies
function sy_tally_monthly = calculateGroupTallies(tallyPrefix, condition, state_matrix, StateMatCols, sy_tally_monthly, debug)
    % Extract key state variables once
    alive = state_matrix(:, StateMatCols.alive);
    hiv_aware = state_matrix(:, StateMatCols.hiv_aware);
    peh = state_matrix(:, StateMatCols.peh);
    meth = state_matrix(:, StateMatCols.meth);
    race = state_matrix(:, StateMatCols.race);
    age = state_matrix(:, StateMatCols.age);
    new_patient = state_matrix(:, StateMatCols.new);
    
    % Pre-calculate common conditions
    alive_condition = condition & (alive == 1);
    pwh_condition = alive_condition & (hiv_aware == 1);
    
    % Define demographic groups and their corresponding conditions
    demographic_conditions = {
        '_total', alive_condition;
        '_pwh', pwh_condition;
        '_peh', alive_condition & (peh == 1);
        '_meth', alive_condition & (meth == 1);
        '_b', alive_condition & (race == 0);
        '_h', alive_condition & (race == 1);
        '_w', alive_condition & (race == 2);
        '_age1', alive_condition & (age >= 15) & (age <= 24);
        '_age2', alive_condition & (age >= 25) & (age <= 29);
        '_age3', alive_condition & (age >= 30) & (age <= 34);
        '_age4', alive_condition & (age >= 35) & (age <= 44);
        '_age5', alive_condition & (age >= 45);
        '_new', alive_condition & (new_patient == 1);
        '_est', alive_condition & (new_patient == 0);
        '_b_age1', alive_condition & (race == 0) & (age >= 15) & (age <= 24);
        '_b_age2', alive_condition & (race == 0) & (age >= 25) & (age <= 29);
        '_b_age3', alive_condition & (race == 0) & (age >= 30) & (age <= 34);
        '_b_age4', alive_condition & (race == 0) & (age >= 35) & (age <= 44);
        '_b_age5', alive_condition & (race == 0) & (age >= 45);
        '_h_age1', alive_condition & (race == 1) & (age >= 15) & (age <= 24);
        '_h_age2', alive_condition & (race == 1) & (age >= 25) & (age <= 29);
        '_h_age3', alive_condition & (race == 1) & (age >= 30) & (age <= 34);
        '_h_age4', alive_condition & (race == 1) & (age >= 35) & (age <= 44);
        '_h_age5', alive_condition & (race == 1) & (age >= 45);
        '_w_age1', alive_condition & (race == 2) & (age >= 15) & (age <= 24);
        '_w_age2', alive_condition & (race == 2) & (age >= 25) & (age <= 29);
        '_w_age3', alive_condition & (race == 2) & (age >= 30) & (age <= 34);
        '_w_age4', alive_condition & (race == 2) & (age >= 35) & (age <= 44);
        '_w_age5', alive_condition & (race == 2) & (age >= 45);
    };
    
    % Calculate all tallies in one vectorized operation
    for i = 1:size(demographic_conditions, 1)
        try
            idx = find_tally_idx([tallyPrefix demographic_conditions{i,1}]);
            if ~isempty(idx)
                sy_tally_monthly(idx) = sum(demographic_conditions{i,2});
            end
        catch
            continue;
        end
    end
    
    % Display debug information if enabled
    if nargin > 5 && debug
        fprintf('\n=== %s Tallies ===\n', tallyPrefix);
        for i = 1:size(demographic_conditions, 1)
            try
                idx = find_tally_idx([tallyPrefix demographic_conditions{i,1}]);
                if ~isempty(idx)
                    fprintf('%s: %d\n', demographic_conditions{i,1}, sy_tally_monthly(idx));
                end
            catch
                continue;
            end
        end
        fprintf('================\n\n');
    end
end

% Helper function to process S12 contact tracing
% SUMMARY: Traces last month's recorded contacts of newly diagnosed index cases and diagnoses infected contacts.
% Returns s12_id so the caller can include traced contacts in standard tallies and patient status updates.
function [state_matrix, sy_tally_monthly, s12_id] = processS12ContactTracing(state_matrix, StateMatCols, sy_tally_monthly, ...
    sy_aware, sy_aware_prior_aware, alive, sy_status, config, yearNum, mth)

    s12_id = [];  % Initialize for early return paths

    % Only run under S12 and from the intervention start year onward
    if ~(config.scenario==12 && yearNum >= config.interventionStart_yr)
        return
    end

    % Identify newly diagnosed index cases this month
    new_aware_mask = sy_aware ~= sy_aware_prior_aware & (alive == 1);
    newly_diagnosed = find(new_aware_mask);

    if isempty(newly_diagnosed)
        sy_tally_monthly(find_tally_idx('s12_traced')) = 0;
        sy_tally_monthly(find_tally_idx('s12_aware')) = 0;
        return
    end

    % Determine previous month (year, month)
    [prevYr, prevMth] = prevMonth(yearNum, mth);

    % Fetch last month's contacts for these infectors and mark as traced
    contacts_to_trace = contactHistory('fetch_prev_for_infectors', prevYr, prevMth, newly_diagnosed);

    % Remove duplicates (first come, first served across multiple index cases)
    contacts_to_trace = unique(contacts_to_trace);

    % Diagnose infected but unaware traced contacts
    unaware_infected = find((sy_status==1 | sy_status==2) & sy_aware==0 & alive==1);
    s12_id = intersect(contacts_to_trace, unaware_infected);
    state_matrix(s12_id, StateMatCols.sy_aware) = 1;

    % Record S12-specific tallies
    sy_tally_monthly(find_tally_idx('s12_traced')) = length(contacts_to_trace);
    sy_tally_monthly(find_tally_idx('s12_aware')) = length(s12_id);
end

% Persistent contact history manager
% Modes:
%  - 'append', infector_ids, contact_ids, yearNum, month
%  - 'fetch_prev_for_infectors', prevYear, prevMonth, infector_ids -> contact_ids (and mark as traced)
%  - 'prune_older_than', yearNum, month  % keep only previous month relative to (yearNum, month)
function out = contactHistory(mode, varargin)
    persistent ch
    if isempty(ch)
        ch = struct('infector', [], 'contact', [], 'year', [], 'month', [], 'traced', []);
    end
    switch mode
        case 'append'
            inf = varargin{1}; ct = varargin{2}; yr = varargin{3}; mo = varargin{4};
            ch.infector = [ch.infector; inf(:)];
            ch.contact  = [ch.contact;  ct(:)];
            ch.year     = [ch.year;     repmat(yr, numel(ct), 1)];
            ch.month    = [ch.month;    repmat(mo, numel(ct), 1)];
            ch.traced   = [ch.traced;   zeros(numel(ct), 1)];
            out = [];
        case 'fetch_prev_for_infectors'
            py = varargin{1}; pm = varargin{2}; infectors = varargin{3};
            mask = (ch.year==py) & (ch.month==pm) & (ch.traced==0) & ismember(ch.infector, infectors);
            out = ch.contact(mask);
            ch.traced(mask) = 1;
        case 'prune_older_than'
            yr = varargin{1}; mo = varargin{2};
            [py, pm] = prevMonth(yr, mo);
            keep = (ch.year==py) & (ch.month==pm);
            fields = fieldnames(ch);
            for i = 1:numel(fields)
                ch.(fields{i}) = ch.(fields{i})(keep);
            end
            out = [];
        otherwise
            out = [];
    end
end

% Return previous (year, month)
function [py, pm] = prevMonth(yr, mo)
    if mo == 1
        py = yr - 1; pm = 12;
    else
        py = yr; pm = mo - 1;
    end
end

% Patient Status Definition:
% - Established Patients (new=0): Currently receiving any of:
%   * HIV treatment (hiv_trt=1)
%   * PrEP (prep=1)
%   * DoxyPEP (doxypep=1)
%   * Within 12-month post-syphilis treatment monitoring period (sy_12mo > 0)
% - New Patients (new=1): Not receiving any of the above services
% Note: Patient status is updated after all service changes in each time step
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

% Helper function to get static state vectors
function [alive, hiv_status, race, age, peh, meth] = getStaticStateVectors(state_matrix, StateMatCols)
    alive = state_matrix(:, StateMatCols.alive);
    hiv_status = state_matrix(:, StateMatCols.hiv_status);
    race = state_matrix(:, StateMatCols.race);
    age = state_matrix(:, StateMatCols.age);
    peh = state_matrix(:, StateMatCols.peh);
    meth = state_matrix(:, StateMatCols.meth);
end
