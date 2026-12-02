% Jun2026 syphilis diagnosis (config.flags.dxScreen = 0), moved unchanged from sy_shellMod.m section 5:
% early syphilis from the sy_aware early CSV (x the scenario diagnosis multiplier); late latent syphilis from the
% late CSV x exp(-0.1 t). Run as a script inside sy_shellMod.m (same workspace).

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
    [sy_aware_mat, SyAwareCols] = read_table_cached(sy_aware_late_path);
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

    % Calibrated multiplier on the late latent diagnosis probabilities (Rev2026 recalibration;
    % config.sy_late_dx_mult, SYPHILIS_LATE_DX_MULT). Unset = 1, as in Jun2026.
    if isfield(config, 'sy_late_dx_mult') && config.sy_late_dx_mult ~= 1
        base_prob_vec = base_prob_vec * config.sy_late_dx_mult;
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
