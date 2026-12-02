function sy_tally_monthly = calculateGroupTallies(tallyPrefix, condition, state_matrix, StateMatCols, sy_tally_monthly, debug)
% Tallies of the people in `condition` (alive only) for every subgroup column <tallyPrefix><suffix>
% listed in tally_info.csv: _total, _pwh (HIV-aware), _peh, _meth, race, age, care status (_new/_est)
% and race x age. Used by sy_shellMod.m (monthly) and hiv_shellMod.m (yearly HIV-step diagnoses).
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
        % Ages 18-24, the DoxyPEP-eligible part of age1 (young-adults paper; 15-17 = age1 - age1824).
        % Only the prefixes with an _age1824 row in tally_info.csv are written.
        '_age1824', alive_condition & (age >= 18) & (age <= 24);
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
