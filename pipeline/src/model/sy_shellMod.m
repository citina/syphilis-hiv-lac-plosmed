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

% Rev2026 (trt_once): this was the man's one draw for this opportunity (the month after diagnosis, sy_trt 0, after a
% failed treatment, sy_trt 3, or after treatment was offered again at a screen, sy_trt 4); a man who did not complete
% gets no further draws until he is next screened (sy_trt 2; section 5). Jun2026: sy_trt is reset to 0 below and the
% draw repeats every month.
if trt_once
    trt_missed = alive==1 & sy_aware==1 & sy_status~=0 & ...
                 (sy_trt_prior_trt==0 | sy_trt_prior_trt==3 | sy_trt_prior_trt==4) & sy_trt~=1;
    state_matrix(trt_missed, StateMatCols.sy_trt) = 2;
    sy_tally_monthly(find_tally_idx('new_trt_missed_early')) = sum(trt_missed & sy_status==1);
    sy_tally_monthly(find_tally_idx('new_trt_missed_late')) = sum(trt_missed & sy_status==2);
    % Completions at the first draw after diagnosis (surveillance counts each diagnosis adequately treated once)
    trt_first = alive==1 & sy_trt==1 & sy_trt_prior_trt==0;
    sy_tally_monthly(find_tally_idx('new_com_trt_first_early')) = sum(trt_first & sy_status==1);
    sy_tally_monthly(find_tally_idx('new_com_trt_first_late')) = sum(trt_first & sy_status==2);
end

%%%%%%%%%%%%%%%%%%%%%%%%% 3. Syphilis recovery %%%%%%%%%%%%%%%%%%%%%%%%%
% Process recovery based on treatment effectiveness
% Treatment effectiveness varies by HIV status and syphilis stage
sy_status_prior_recovery = state_matrix(:, StateMatCols.sy_status);
% Sensitivity analysis: config.cure_mult (SYPHILIS_CURE_MULT) multiplies every cure probability from January of the
% intervention start year. It is 1 before that year and when the field is absent; sy_transition draws one random
% number per eligible man whatever the probability, so the random stream does not change.
cure_mult = 1.0;
if isfield(config, 'cure_mult') && ~isempty(config.cure_mult) && yearNum >= config.interventionStart_yr
    cure_mult = config.cure_mult;
end
[state_matrix, ~]  = sy_transition('sy_status', sy_trted_path, state_matrix, StateMatCols, cure_mult);

% Update syphilis status after recovery
sy_status = state_matrix(:, StateMatCols.sy_status);

% Record recovery tallies by stage and HIV status
early_recovered_vec = sy_status~=sy_status_prior_recovery & sy_status_prior_recovery==1 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_recovered_early', early_recovered_vec, state_matrix, StateMatCols, sy_tally_monthly, false);
late_recovered_vec = sy_status~=sy_status_prior_recovery & sy_status_prior_recovery==2 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_recovered_late', late_recovered_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% Reset treatment status = 0 for all individuals
% If someone completes treatment but doesn't recover, their treatment status should be reset to 0
% Rev2026 (trt_once): recovered men return to 0; a completed treatment that did not cure is a failure (sy_trt 3),
% offered again next month at the first-month probability; men who did not complete keep 2.
if trt_once
    sy_trt_now = state_matrix(:, StateMatCols.sy_trt);
    state_matrix(sy_trt_now==1 & sy_status==0, StateMatCols.sy_trt) = 0;
    state_matrix(sy_trt_now==1 & sy_status~=0, StateMatCols.sy_trt) = 3;
    clear sy_trt_now
else
    state_matrix(:, StateMatCols.sy_trt) = 0;
end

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
state_matrix = updatePatientStatus(state_matrix, StateMatCols, [], eic_keep);
new_patient = state_matrix(:, StateMatCols.new);

%%%%%%%%%%%%%%%%%%%%%%%%% 4. DoxyPEP management %%%%%%%%%%%%%%%%%%%%%%%%
% Process DoxyPEP initiation and discontinuation
% Note: Some individuals may discontinue and restart DoxyPEP in the same month
% This means no net change in DoxyPEP status for some individuals

% Store DoxyPEP status before changes
dp_prior_dp = state_matrix(:, StateMatCols.doxypep);
sy_aware_prior_aware_dp = state_matrix(:, StateMatCols.sy_aware);
dp_tested = false(size(dp_prior_dp)); % tested for syphilis at DoxyPEP initiation this month (set below)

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
        % Targeting scenarios (S20, S28): use CSV path. Others: base path + doxypep_multiplier.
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
        % Remove DoxyPEP from anyone under 18 (skip for S18, which allows ages 15-17 from the intervention
        % start year, January 2027, like every other strategy; Rev2026). config.flags.s18From2023 = 1
        % (SYPHILIS_S18_FROM_2023=1) keeps the Jun2026 rule: 15-17 allowed whenever DoxyPEP is available (April 2023).
        allow_1517 = isfield(config,'scenario') && config.scenario==18 && ...
            (yearNum >= config.interventionStart_yr || (isfield(config.flags,'s18From2023') && config.flags.s18From2023==1));
        if ~allow_1517
            under_18_on_dp = find(age < 18 & doxypep == 1 & alive == 1);
            state_matrix(under_18_on_dp, StateMatCols.doxypep) = 0;
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        % S45-S49: force exact additional DP doses to a targeted subgroup (exact-budget targeting).
        % The dp_extra_*_monthly variables are set each month in hiv_shellMod from
        % precomputed monthly lookups:
        %   S45/S46/S47 -> dp_extra_1824_monthly  (S2/S6/S14 - S0, redirected to 18-24)
        %                  from input_data/transitions/age_targeted_extra_doses_monthly_rev2026.csv
        %                  (Jun2026 file age_targeted_extra_doses_monthly.csv with dpTargetDosesJun2026 = 1)
        %   S48         -> dp_extra_eic_monthly   (S32 - S0,  redirected to established/EIC)
        %   S49         -> dp_extra_nonEic_monthly (S32 - S0, redirected to new/non-EIC)
        %                  S48/S49 from input_data/transitions/subgroup_targeted_extra_doses_monthly.csv
        %   S74-S95     -> dp_extra_eic_monthly or dp_extra_nonEic_monthly (6x / 12x / 18x DP - S0 to EIC / non-EIC,
        %                  dp_target / dp_extra of outreach_screening_programs.csv; counts from
        %                  input_data/transitions/targeted_dp_extra_starts_rev2026.csv)
        % Eligible: alive, in the targeted subgroup, not already on DP, not currently sy_aware.
        % Forced initiates pass through the same sy_aware testing below, so infected
        % individuals are diagnosed and removed from DP identically to organic initiates.
        % Rev2026 (S45-S49, S74-S95): the forced starts go to men who were not on DoxyPEP at the start of the
        % month. A man who stopped this month and is drawn again is not a new start in the tally
        % (dp_prior_dp==0 & doxypep==1), so his forced visit would be used without a counted start.
        % config.flags.dpTargetDosesJun2026 = 1 keeps the Jun2026 draw (anyone with doxypep==0).
        dp_extra_off_vec = doxypep==0 & dp_prior_dp==0;
        if isfield(config.flags, 'dpTargetDosesJun2026') && config.flags.dpTargetDosesJun2026==1
            dp_extra_off_vec = doxypep==0;
        end

        if exist('dp_extra_1824_monthly', 'var') && dp_extra_1824_monthly > 0
            n_extra = round(dp_extra_1824_monthly);
            eligible_extra = find(alive==1 & age>=18 & age<=24 & dp_extra_off_vec & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        if exist('dp_extra_eic_monthly', 'var') && dp_extra_eic_monthly > 0
            n_extra = round(dp_extra_eic_monthly);
            eligible_extra = find(alive==1 & new_patient==0 & age>=18 & dp_extra_off_vec & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        if exist('dp_extra_nonEic_monthly', 'var') && dp_extra_nonEic_monthly > 0
            n_extra = round(dp_extra_nonEic_monthly);
            eligible_extra = find(alive==1 & new_patient==1 & age>=18 & dp_extra_off_vec & sy_aware==0);
            if n_extra > 0 && ~isempty(eligible_extra)
                n_to_add = min(n_extra, length(eligible_extra));
                sel_idx = eligible_extra(randperm(length(eligible_extra), n_to_add));
                state_matrix(sel_idx, StateMatCols.doxypep) = 1;
            end
            doxypep = state_matrix(:, StateMatCols.doxypep);
        end

        % Tally initiators who test positive at the initiation visit, by care status before
        % initiation. They are diagnosed and do not start DoxyPEP (below), so new_on_dp misses
        % them; the cost model charges them the initiation visit and tests without doxycycline.
        dp_init_sy_pos_vec = dp_prior_dp==0 & doxypep==1 & (sy_status==1 | sy_status==2) & sy_aware==0 & alive==1;
        sy_tally_monthly(find_tally_idx('new_dp_init_sy_pos_new')) = sum(dp_init_sy_pos_vec & new_patient==1);
        sy_tally_monthly(find_tally_idx('new_dp_init_sy_pos_est')) = sum(dp_init_sy_pos_vec & new_patient==0);

        % Process syphilis testing during DoxyPEP initiation
        % Individuals initiating DoxyPEP are tested for syphilis; continuing users are
        % screened on the routine EIC schedule (section 5).
        % If found positive (sy_status=1 or 2), discontinue DoxyPEP and mark as aware
        % config.flags.dpMonthlyTest = 1 restores the Jun2026 rule (every user tested every month).
        dp_tested = dp_prior_dp==0 & doxypep==1;
        if isfield(config.flags, 'dpMonthlyTest') && config.flags.dpMonthlyTest==1
            dp_tested = doxypep==1;
        end
        sy_early_aware_from_dp_id = find(dp_tested & sy_status==1 & sy_aware==0 & alive==1);
        sy_early_aware_from_dp_vec = dp_tested & sy_status==1 & sy_aware==0 & alive==1;
        sy_late_aware_from_dp_id = find(dp_tested & sy_status==2 & sy_aware==0 & alive==1);
        sy_late_aware_from_dp_vec = dp_tested & sy_status==2 & sy_aware==0 & alive==1;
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
    state_matrix = updatePatientStatus(state_matrix, StateMatCols, [], eic_keep);
    new_patient = state_matrix(:, StateMatCols.new);
end

%%%%%%%%%%%%%%%%%%%%%%%%% 5. Syphilis awareness %%%%%%%%%%%%%%%%%%%%%%%%%%%
% S50+: outreach screening program. prog_screen_monthly (set in hiv_shellMod) people are
% drawn at random from MSM who are alive and not already diagnosed (sy_aware==0), DoxyPEP
% users included (S64-S67, S70-S73, S78-S95: from EIC men only / not-EIC men only, prog_screen_target = est / new);
% those with early or late latent syphilis are diagnosed. Placed before
% routine diagnosis, so people the program diagnoses are not diagnosed again by routine
% screening this month; program diagnoses also enter the standard new_aware_* tallies.
% Program tallies are by care status at screening (new = not-EIC, est = EIC). With dx_screen, everyone
% the program screens (negatives included) is left out of this month's routine screening draw.
prog_screened = false(size(alive));
if exist('prog_screen_monthly', 'var') && prog_screen_monthly > 0
    sy_aware = state_matrix(:, StateMatCols.sy_aware); % includes diagnoses at DoxyPEP initiation
    eligible_prog_vec = alive==1 & sy_aware==0;
    if exist('prog_screen_target', 'var')   % S64 / S65: the draw comes from one care-status group
        if strcmp(prog_screen_target, 'est')
            eligible_prog_vec = eligible_prog_vec & new_patient==0;
        elseif strcmp(prog_screen_target, 'new')
            eligible_prog_vec = eligible_prog_vec & new_patient==1;
        end
    end
    eligible_prog = find(eligible_prog_vec);
    n_prog = min(round(prog_screen_monthly), length(eligible_prog));
    prog_idx = eligible_prog(randperm(length(eligible_prog), n_prog));
    prog_early_idx = prog_idx(sy_status(prog_idx)==1);
    prog_late_idx = prog_idx(sy_status(prog_idx)==2);
    state_matrix([prog_early_idx; prog_late_idx], StateMatCols.sy_aware) = 1;
    prog_screened(prog_idx) = true;

    sy_tally_monthly(find_tally_idx('new_prog_screen_new')) = sum(new_patient(prog_idx)==1);
    sy_tally_monthly(find_tally_idx('new_prog_screen_est')) = sum(new_patient(prog_idx)==0);
    sy_tally_monthly(find_tally_idx('new_prog_aware_early_new')) = sum(new_patient(prog_early_idx)==1);
    sy_tally_monthly(find_tally_idx('new_prog_aware_early_est')) = sum(new_patient(prog_early_idx)==0);
    sy_tally_monthly(find_tally_idx('new_prog_aware_late_new')) = sum(new_patient(prog_late_idx)==1);
    sy_tally_monthly(find_tally_idx('new_prog_aware_late_est')) = sum(new_patient(prog_late_idx)==0);
end
sy_aware_prior_routine = state_matrix(:, StateMatCols.sy_aware);

% Scenario diagnosis multiplier (S4, S5, S29-S31, S36-S44): on the Jun2026 diagnosis probabilities, or on the
% routine screening probability with dx_screen
if exist('sy_diagnosis_multiplier', 'var')
    diag_mult = sy_diagnosis_multiplier;
else
    diag_mult = 1.0;
end

if ~dx_screen
    sy_dx_jun2026; % Jun2026 diagnosis probabilities (sy_dx_jun2026.m)
else
    % Rev2026 (config.flags.dxScreen = 1; parameters sy_dx in load_parameters.m). An early infection still
    % undiagnosed sym_month months after infection is diagnosed through symptoms with probability p_sym (PEH
    % half); late latent syphilis has no symptom pathway. Then alive men not yet diagnosed, and not tested this
    % month at DoxyPEP initiation, by the outreach program, or at a symptom-driven visit, are screened with
    % probability 1 - exp(-1/T): T = 4.5 months EIC, 12 not-EIC, PEH half, times the scenario multipliers. Each
    % man's screen is his own draw, so a man tested elsewhere this month is not replaced by another. For late
    % latent syphilis the probability falls by exp(-k t), t = years since infection (men undiagnosed for years
    % test less). A screen finds any infection (sensitivity 1); uninfected men screened are negatives, tallied
    % for the routine screening cost.
    p_sym = sy_dx.p_sym * ones(size(alive));
    p_sym(peh==1) = p_sym(peh==1) * sy_dx.peh_rel;
    sym_dx = alive==1 & sy_status==1 & sy_infct_mth==sy_dx.sym_month & sy_aware_prior_routine==0 & ...
             (rand(size(alive)) < p_sym);
    state_matrix(sym_dx, StateMatCols.sy_aware) = 1;

    p_screen = zeros(size(alive));
    p_screen(new_patient==0) = (1 - exp(-1/sy_dx.T_est)) * diag_mult * sy_dx_mult_est;
    p_screen(new_patient==1) = (1 - exp(-1/sy_dx.T_new)) * diag_mult * sy_dx_mult_new;
    p_screen(peh==1) = p_screen(peh==1) * sy_dx.peh_rel;
    if hiv_dx_monthly   % men with undiagnosed HIV test less (their screens also test HIV, below)
        undx_hiv = hiv_status~=0 & hiv_aware==0;
        p_screen(undx_hiv) = p_screen(undx_hiv) * hiv_dx.screen_rel_undx;
    end
    p_screen_care = min(p_screen, 1); % before the late latent decay (treatment re-offer below)
    late_vec = sy_status==2;
    p_screen(late_vec) = p_screen(late_vec) .* exp(-sy_dx.late_decay * max(sy_infct_mth(late_vec) / 12, 0));
    p_screen = min(p_screen, 1);
    screened = alive==1 & sy_aware_prior_routine==0 & ~sym_dx & ~dp_tested & ~prog_screened & ...
               (rand(size(alive)) < p_screen);
    state_matrix(screened & sy_status~=0, StateMatCols.sy_aware) = 1;
    sy_aware = state_matrix(:, StateMatCols.sy_aware);

    % Rev2026 (trt_once): a man who did not complete treatment in an earlier month (sy_trt 2, still diagnosed and
    % infected) is offered treatment again when he is next screened, with his care status's screening probability
    % (no late latent decay: he was diagnosed). The screen is counted with the routine screens (cost) but is not a
    % new diagnosis; he gets one more completion draw next month (sy_trt 4).
    if trt_once
        trt_reoffer = alive==1 & sy_trt_prior_trt==2 & sy_aware_prior_routine==1 & sy_status~=0 & ...
                      (rand(size(alive)) < p_screen_care);
        if ~trt_reoffer_on   % config.flags.trtReoffer = 0: one treatment chance only (the draw is kept for the random stream)
            trt_reoffer(:) = false;
        end
        state_matrix(trt_reoffer, StateMatCols.sy_trt) = 4;
        sy_tally_monthly(find_tally_idx('new_trt_reoffer_early')) = sum(trt_reoffer & sy_status==1);
        sy_tally_monthly(find_tally_idx('new_trt_reoffer_late')) = sum(trt_reoffer & sy_status==2);
        screened = screened | trt_reoffer;
        clear trt_reoffer
    end
    clear p_screen_care

    % Routine screens (negatives included) by care status, DoxyPEP use (inside DoxyPEP care for cost), PEH,
    % HIV and PrEP; symptom-driven early diagnoses by care status
    prep_now = state_matrix(:, StateMatCols.prep);
    sy_tally_monthly(find_tally_idx('new_routine_screen_new')) = sum(screened & new_patient==1);
    sy_tally_monthly(find_tally_idx('new_routine_screen_est')) = sum(screened & new_patient==0);
    sy_tally_monthly(find_tally_idx('new_routine_screen_dp_new')) = sum(screened & doxypep==1 & new_patient==1);
    sy_tally_monthly(find_tally_idx('new_routine_screen_dp_est')) = sum(screened & doxypep==1 & new_patient==0);
    sy_tally_monthly(find_tally_idx('new_routine_screen_peh')) = sum(screened & peh==1);
    sy_tally_monthly(find_tally_idx('new_routine_screen_pwh')) = sum(screened & hiv_status~=0);
    sy_tally_monthly(find_tally_idx('new_routine_screen_prep')) = sum(screened & prep_now==1);
    sy_tally_monthly(find_tally_idx('new_sym_aware_early_new')) = sum(sym_dx & new_patient==1);
    sy_tally_monthly(find_tally_idx('new_sym_aware_early_est')) = sum(sym_dx & new_patient==0);
end

% Routine diagnoses this month (screening on the usual schedule and symptoms), by care status.
% Excludes diagnoses at DoxyPEP initiation (section 4) and by the outreach program (above);
% new_aware_early_* / new_aware_late_* include all of them. The _dp columns are the early part
% among DoxyPEP users, whose screens are inside DoxyPEP care.
routine_dx_vec = sy_aware~=sy_aware_prior_routine & alive==1;
sy_tally_monthly(find_tally_idx('new_routine_aware_early_new')) = sum(routine_dx_vec & sy_status==1 & new_patient==1);
sy_tally_monthly(find_tally_idx('new_routine_aware_early_est')) = sum(routine_dx_vec & sy_status==1 & new_patient==0);
sy_tally_monthly(find_tally_idx('new_routine_aware_late_new')) = sum(routine_dx_vec & sy_status==2 & new_patient==1);
sy_tally_monthly(find_tally_idx('new_routine_aware_late_est')) = sum(routine_dx_vec & sy_status==2 & new_patient==0);
sy_tally_monthly(find_tally_idx('new_routine_aware_early_dp_new')) = sum(routine_dx_vec & sy_status==1 & doxypep==1 & new_patient==1);
sy_tally_monthly(find_tally_idx('new_routine_aware_early_dp_est')) = sum(routine_dx_vec & sy_status==1 & doxypep==1 & new_patient==0);

% Rev2026 (hiv_dx_monthly; hiv_shellMod.m 2.3 skips the yearly awareness step): HIV and syphilis are tested together.
% Every syphilis test this month (routine screen, outreach program, DoxyPEP initiation, symptom-driven visit) also tests
% HIV, so men with undiagnosed HIV who were tested are diagnosed. Men not tested can be diagnosed through HIV symptoms
% with the monthly probability of their stage (hiv_dx.p_sym, 0 in the base case) and are then tested for syphilis.
% HIV tests for the cost:
% men screened without diagnosed HIV who are not on PrEP (PrEP visits include HIV tests).
hiv_dx_vec = false(size(alive));
if hiv_dx_monthly
    hiv_undx = alive==1 & hiv_status~=0 & hiv_aware==0;
    hiv_tested = screened | prog_screened | dp_tested | sym_dx;
    p_hiv_sym = zeros(size(alive));
    for hiv_stage = 1:3
        p_hiv_sym(hiv_status==hiv_stage) = hiv_dx.p_sym(hiv_stage);
    end
    hiv_by_sym = hiv_undx & ~hiv_tested & (rand(size(alive)) < p_hiv_sym);
    sy_at_hiv_vec = hiv_by_sym & sy_status~=0 & sy_aware==0;
    state_matrix(sy_at_hiv_vec, StateMatCols.sy_aware) = 1;
    sy_aware = state_matrix(:, StateMatCols.sy_aware);
    hiv_dx_vec = hiv_undx & (hiv_tested | hiv_by_sym);
    state_matrix(hiv_dx_vec, StateMatCols.hiv_aware) = 1;

    sy_tally_monthly(find_tally_idx('new_hiv_aware_screen')) = sum(hiv_undx & screened);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_prog')) = sum(hiv_undx & prog_screened);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_dp')) = sum(hiv_undx & dp_tested & ~prog_screened);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_sysym')) = sum(hiv_undx & sym_dx);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_sym')) = sum(hiv_by_sym);
    sy_tally_monthly(find_tally_idx('new_early_sy_aware_byhiv')) = sum(sy_at_hiv_vec & sy_status==1);
    sy_tally_monthly(find_tally_idx('new_late_sy_aware_byhiv')) = sum(sy_at_hiv_vec & sy_status==2);
    sy_tally_monthly(find_tally_idx('new_hiv_test_routine')) = sum(screened & hiv_aware==0 & prep_now==0);
    sy_tally_monthly(find_tally_idx('new_hiv_test_prog')) = sum(prog_screened & hiv_aware==0 & prep_now==0);
    clear hiv_undx hiv_tested p_hiv_sym hiv_stage hiv_by_sym sy_at_hiv_vec
end

% Turn off DoxyPEP for newly diagnosed individuals
newly_diagnosed_id = find(sy_aware~=sy_aware_prior_aware_dp & (sy_status==1 | sy_status==2) & alive==1);
state_matrix(newly_diagnosed_id, StateMatCols.doxypep) = 0;

% Calculate and record new early diagnosis tallies
new_early_diagnosed_vec = sy_aware~=sy_aware_prior_aware_dp & sy_status==1 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_aware_early', new_early_diagnosed_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% Calculate and record new late diagnosis tallies
new_late_diagnosed_vec = sy_aware~=sy_aware_prior_aware_dp & sy_status==2 & alive==1;
sy_tally_monthly = calculateGroupTallies('new_aware_late', new_late_diagnosed_vec, state_matrix, StateMatCols, sy_tally_monthly, false);

% Update HIV awareness based on syphilis awareness
% Assumption: Individuals aware of syphilis should also be aware of HIV if HIV+
hiv_aware_prior_aware = state_matrix(:, StateMatCols.hiv_aware);
hiv_unaware_sy_aware_idx = find(sy_aware==1 & hiv_aware==0 & hiv_status~=0 & alive==1);
state_matrix(hiv_unaware_sy_aware_idx, StateMatCols.hiv_aware) = 1;

% Update HIV awareness status
hiv_aware = state_matrix(:, StateMatCols.hiv_aware);

% Record new HIV awareness from syphilis diagnosis
sy_tally_monthly(find_tally_idx('new_hiv_aware_sy')) = sum(hiv_aware~=hiv_aware_prior_aware & alive==1);

% Rev2026 (hiv_dx_monthly): all HIV diagnoses this month, in the columns the yearly step fills in Jun2026 (same
% definitions); PrEP stops at diagnosis
newly_hiv_dx_id = [];
if hiv_dx_monthly
    new_hiv_vec = (hiv_dx_vec | hiv_aware~=hiv_aware_prior_aware) & alive==1;
    prep_at_dx = state_matrix(:, StateMatCols.prep);
    sy_tally_monthly(find_tally_idx('new_hiv_aware')) = sum(new_hiv_vec);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_prep')) = sum(new_hiv_vec & prep_at_dx==1);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_noprep')) = sum(new_hiv_vec & prep_at_dx==0);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_b')) = sum(new_hiv_vec & race==0);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_h')) = sum(new_hiv_vec & race==1);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_w')) = sum(new_hiv_vec & race==2);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_age39')) = sum(new_hiv_vec & age<=39 & prep_at_dx==0);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_age64')) = sum(new_hiv_vec & age>=40 & age<=64 & prep_at_dx==0);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_age65plus')) = sum(new_hiv_vec & age>=65 & prep_at_dx==0);
    sy_tally_monthly(find_tally_idx('new_hiv_aware_stage3')) = sum(new_hiv_vec & hiv_status==3);
    state_matrix(new_hiv_vec & prep_at_dx==1, StateMatCols.prep) = 0;
    newly_hiv_dx_id = find(new_hiv_vec & new_patient==1);
    clear new_hiv_vec prep_at_dx
end

%%%%%%%%%%%%% Update new patient status %%%%%%%%%%%%%%%%%%%%%%
% Update new patient status based on various conditions
hiv_trt = state_matrix(:, StateMatCols.hiv_trt);
prep = state_matrix(:, StateMatCols.prep);
sy_12mo = state_matrix(:, StateMatCols.sy_12mo);
newly_sy_diagnosed_id = find(new_early_diagnosed_vec);
newly_late_diagnosed_id = find(new_late_diagnosed_vec);

% Update patient status: add newly diagnosed (early + late) to established patients; with hiv_dx_monthly also men
% newly diagnosed with HIV, as the yearly step does
state_matrix = updatePatientStatus(state_matrix, StateMatCols, [newly_sy_diagnosed_id; newly_late_diagnosed_id; newly_hiv_dx_id], eic_keep);
new_patient = state_matrix(:, StateMatCols.new);

%%%%%%%%%%%%%%%%%%%%%%%%% 6. Syphilis infection %%%%%%%%%%%%%%%%%%%%%%%%%
% Process new syphilis infections
% Include DoxyPEP effect in infection step
% Probability of syphilis infection is lower for those effectively taking DoxyPEP
sy_status_prior_inf = state_matrix(:, StateMatCols.sy_status);
sm_prior_inf = state_matrix;
new_sy_infect_tally = 0;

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

    % Accumulate infection tallies
    new_sy_infect_tally = new_sy_infect_tally + sy_infct_Tallytmp;
    total_sus_size = total_sus_size + sus_size;
    avg_p_infect_ls = [avg_p_infect_ls, avg_p_infect];
end

% Record simulation metrics
sy_tally_monthly(find_tally_idx('avg_P_infect')) = mean(avg_p_infect_ls);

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
sy_tally_monthly(find_tally_idx('new_early_infect_prep')) = sum(new_infected_vec & prep==1);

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

% Calculate R_t (reproduction number), after this month's avg_early_sy_mth
% Formula: (new infections this month / infectious syphilis cases) * average months infectious
sy_tally_monthly(find_tally_idx('r_t')) = (new_sy_infect_tally / sum(sy_status==1 & alive==1))*avg_early_sy_mth;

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
state_matrix = updatePatientStatus(state_matrix, StateMatCols, [], eic_keep);

% Refresh state vectors for the end-of-month tallies (deaths are applied in the yearly HIV step)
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
% Routine screening population (not on DoxyPEP; DoxyPEP users are tested in DoxyPEP care), by care
% status, and its PEH part (PEH have half the diagnosis probability, so half the screening visits)
routine_pool_vec = alive==1 & doxypep==0;
sy_tally_monthly(find_tally_idx('routine_pool_new')) = sum(routine_pool_vec & new_patient==1);
sy_tally_monthly(find_tally_idx('routine_pool_est')) = sum(routine_pool_vec & new_patient==0);
sy_tally_monthly(find_tally_idx('routine_pool_peh_new')) = sum(routine_pool_vec & peh==1 & new_patient==1);
sy_tally_monthly(find_tally_idx('routine_pool_peh_est')) = sum(routine_pool_vec & peh==1 & new_patient==0);

%%%%%%%%%%%%%%%%% Helper functions %%%%%%%%%%%%%%%
% Helper function to get static state vectors
function [alive, hiv_status, race, age, peh, meth] = getStaticStateVectors(state_matrix, StateMatCols)
    alive = state_matrix(:, StateMatCols.alive);
    hiv_status = state_matrix(:, StateMatCols.hiv_status);
    race = state_matrix(:, StateMatCols.race);
    age = state_matrix(:, StateMatCols.age);
    peh = state_matrix(:, StateMatCols.peh);
    meth = state_matrix(:, StateMatCols.meth);
end
