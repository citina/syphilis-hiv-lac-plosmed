function state_matrix = updatePatientStatus(state_matrix, StateMatCols, include_ids, keep_eic)
% Update care status: new = 0 (engaged in care, EIC) or new = 1 (not-EIC), for everyone alive.
% Rev2026 (keep_eic false): EIC is service-based, re-evaluated at every call from current ART, PrEP or
% DoxyPEP use or the 12 months after syphilis recovery (rules 2-5), as the manuscript defines it.
% Jun2026 (keep_eic true, config.flags.eicKeep = 1): rule 1 also applies, so once EIC a person stays
% EIC unless rule 3 or 4 applies, and stopping PrEP or DoxyPEP alone never removes anyone.
% Logic:
% 1. KEEP (Jun2026 only): People who already have new=0 (already in care system)
% 2. ADD: People who newly start any care service (HIV treatment, PrEP, doxyPEP, recent syphilis)
% 3. REMOVE: HIV+ people not on HIV treatment
% 4. REMOVE: Syphilis infected people with infections >12 months who are not on ART, PrEP or DoxyPEP
% 5. ADD: Any additional established patients if provided (include_ids, e.g. newly diagnosed)
% Called after every service change in hiv_shellMod.m and sy_shellMod.m.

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

    % 1. KEEP (Jun2026 only): People who already have new=0 (already in care system)
    if nargin > 3 && keep_eic
        already_in_care = find(alive==1 & new==0);
        established_id = [established_id; already_in_care];
    end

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
