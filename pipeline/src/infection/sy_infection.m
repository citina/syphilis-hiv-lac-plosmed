% This function simulates syphilis infection within a specific demographic group.
% It takes into account:
% - Demographic characteristics (age, race)
% - Mixing patterns between different demographic groups
% - Risk factors (HIV status, meth use, PEH status)
% - DoxyPEP usage and adherence
% - Number of sexual partners
%
% Inputs:
% - reference_group_def: Demographic group definition [age_min, age_max, race]
% - DemogTblCols: Column definitions for demographic table
% - mixing_matrix: Matrix defining mixing probabilities between demographic groups
% - mixing_table: Table containing demographic group definitions
% - MixingTblCols: Column definitions for mixing table
% - state_matrix: Current state matrix of the population
% - sm_prior_inf: State matrix from beginning of time window (needed for accurate infection probability calculation)
% - StateMatCols: Column definitions for state matrix
% - numPartners_mth: Average number of partners per month for each demographic group
% - sy_foi: Base force of infection for syphilis
% - Various risk ratios (sy_hiv_rr, sy_meth_rr, etc.)
% - DoxyPEP parameters (dp_adh, dp_onprep, dp_offprep) are provided via sy_risk_ratios
%
% Outputs:
% - updated_state_matrix: State matrix after infection events
% - sy_infct_Tally: Number of new infections
% - sus_size: Number of susceptible individuals in the demographic group
% - avg_p_infect: Average probability of infection for the demographic group

function [updated_state_matrix, sy_infct_Tally, sus_size, avg_p_infect] = sy_infection(reference_group_def, DemogTblCols,...
                                                               mixing_matrix, mixing_table, MixingTblCols,...
                                                               state_matrix, sm_prior_inf, StateMatCols,...
                                                               numPartners_mth,...
                                                               sy_foi,...
                                                               sy_risk_ratios)

    % Create a copy of the state matrix to track changes during infection process
    state_matrix_to_update = state_matrix;
    
    % Define age group boundaries for risk stratification
    AGE_GROUP_15_24 = [15, 24];
    AGE_GROUP_25_34 = [25, 34];
    AGE_GROUP_35_44 = [35, 44];
    AGE_GROUP_45_PLUS = 45;

    % Validate age range input
    if reference_group_def(1) < 0 || reference_group_def(2) < reference_group_def(1)
        error('Invalid age range: age_min must be non-negative and age_max must be >= age_min');
    end

    % Calculate age-specific force of infection
    age_min = reference_group_def(1);
    age_max = reference_group_def(2);

    % Normalization of the risk ratios (sy_rr_normalizer.m; 1 = none)
    if isfield(sy_risk_ratios, 'norm')
        sy_foi = sy_foi * sy_risk_ratios.norm;
    end

    % Age multiplier (α)
    if age_min >= AGE_GROUP_15_24(1) && age_max <= AGE_GROUP_15_24(2)
        ForceOfInfection = sy_foi * sy_risk_ratios.age1524;
    elseif age_min >= AGE_GROUP_25_34(1) && age_max <= AGE_GROUP_25_34(2)
        ForceOfInfection = sy_foi * sy_risk_ratios.age2534;
    elseif age_min >= AGE_GROUP_35_44(1) && age_max <= AGE_GROUP_35_44(2)
        ForceOfInfection = sy_foi * sy_risk_ratios.age3544;
    elseif age_min >= AGE_GROUP_45_PLUS
        ForceOfInfection = sy_foi * sy_risk_ratios.age45;
    else
        ForceOfInfection = sy_foi;
    end

    % Race multiplier (β)
    race_idx = reference_group_def(3) + 1;  % Add 1 because demographic group starts at 0
    if race_idx < 1 || race_idx > length(sy_risk_ratios.race)
        error('Invalid race index: must be within bounds of race risk factors');
    end
    ForceOfInfection = ForceOfInfection * sy_risk_ratios.race(race_idx);

    % Returns the demographic row index for the reference group in the mixing matrix
    demog_row = find_demog_rows(mixing_table, MixingTblCols, reference_group_def, DemogTblCols, MixingTblCols);
 
    % Extract mixing probabilities for the reference demographic group
    mixingProbabilites = mixing_matrix(demog_row,:);
    
    % Initialize the total probability of no infection
    % This will be the product of (1 - FoI_i * (I_j / N_j) ^ P_i * M_i,j) for all mixing groups j
    total_no_infec_prob = 1;
    
    % Get the average number of partners for the reference demographic group
    numPart = numPartners_mth(demog_row);

    % Calculate infection probability by considering all possible mixing groups
    % For each mixing group j:
    % - Calculate probability of infection from group j
    % - Apply mixing probability between reference group and group j
    % - Consider number of partners
    for demog_group_idx = 1:size(mixingProbabilites, 2)
        % Get demographic characteristics of the mixing group
        mix_demog_group_def = mixing_table(demog_group_idx,:);        

        % Get probability of mixing between reference group and current mixing group
        mixingProb_group = mixingProbabilites(demog_group_idx);
   
        % Skip calculation if no mixing occurs between groups
        if mixingProb_group==0
            no_infec_prob = 1;
        else
            % Calculate probability of infection from a partner in the mixing group
            I_N = sy_infectious_fraction(sm_prior_inf, StateMatCols, mix_demog_group_def, MixingTblCols, MixingTblCols);
    
            % Calculate probability of no infection from one partner in this group
            no_infec_prob_1par = (1 - ForceOfInfection*I_N);
    
            % Ensure probability is non-negative
            if no_infec_prob_1par < 0
                no_infec_prob_1par = 0;
            end
            % Calculate probability of no infection considering number of partners and mixing probability
            no_infec_prob = no_infec_prob_1par .^ (numPart * mixingProb_group);
        end
        
        % Update total probability of no infection
        total_no_infec_prob = total_no_infec_prob * no_infec_prob;  
    end  
    % Calculate final probability of infection
    P_infect = 1 - total_no_infec_prob;

    % Identify susceptible individuals in the reference demographic group
    % A person is considered susceptible if they are:
    % 1. Alive and not infected with syphilis
    % 2. Either not on DoxyPEP or on DoxyPEP with low adherence
    % 3. On DoxyPEP with regular adherence (protected)

    reference_grp_idx = find_demog_rows2(state_matrix, StateMatCols,...
                                        reference_group_def, DemogTblCols);
    
    alive = state_matrix(reference_grp_idx, StateMatCols.alive);
    sy_status = state_matrix(reference_grp_idx, StateMatCols.sy_status);
    doxypep = state_matrix(reference_grp_idx, StateMatCols.doxypep);
    
    % Find people who are sy susceptible and on doxypep 
    sy_sus_dp_idx = reference_grp_idx(alive==1 & sy_status==0 & doxypep==1);

    % Find people who are sy susceptible and not on doxypep 
    sy_sus_nodp_idx = reference_grp_idx(alive==1 & sy_status==0 & doxypep==0);
    
    % For each DoxyPEP user, classify adherence using dp_adh:
    %   - With probability dp_adh: "high adherence" (eligible for DP protection)
    %   - With probability 1 - dp_adh: "low adherence"  (no DP protection applied)
    unif_prob = rand([1, length(sy_sus_dp_idx)]);
    sy_sus_dp_low_adh = sy_risk_ratios.dp_adh < unif_prob;  
    sy_sus_dp_low_idx = sy_sus_dp_idx(sy_sus_dp_low_adh);

    % Indices for DP users with high adherence (eligible for DP risk reduction)
    sy_sus_dp_high_idx = sy_sus_dp_idx(~ismember(sy_sus_dp_idx, sy_sus_dp_low_idx));

    % The final suspectible indecies
    susceptible = [sy_sus_nodp_idx; sy_sus_dp_low_idx; sy_sus_dp_high_idx];   
    
    % save the number of susceptible in this demog group
    sus_size = length(susceptible);

    % Apply risk factors to susceptible individuals:
    % 1. HIV status (HIV+ have higher risk)
    % 2. Methamphetamine use
    % 3. PEH (People Experiencing Homelessness) status
    % 4. DoxyPEP protection level
    % 5. People under care have a higher risk (rr_est)

    % 1. HIV+ and HIV-
    susceptible_hiv = state_matrix(susceptible, StateMatCols.hiv_status)~=0;

    % 2. meth and non-meth users
    susceptible_meth = state_matrix(susceptible, StateMatCols.meth)==1;
    
    % 3. PEH and non-PEH users
    susceptible_peh = state_matrix(susceptible, StateMatCols.peh)==1;

    % 4. on DP and with DP protection (high-adherence DoxyPEP users)
    susceptible_high_dp = ismember(susceptible, sy_sus_dp_high_idx);

    % 5. Established patients
    susceptible_est = state_matrix(susceptible, StateMatCols.new)==0;

    % assign rr for different groups
    foi_rr = ones(length(susceptible), 1);
    % HIV multiplier (γ)
    foi_rr(susceptible_hiv) = foi_rr(susceptible_hiv) * sy_risk_ratios.hiv;
    % Meth multiplier (δ)
    foi_rr(susceptible_meth) = foi_rr(susceptible_meth) * sy_risk_ratios.meth;
    % PEH multiplier (ε)
    foi_rr(susceptible_peh) = foi_rr(susceptible_peh) * sy_risk_ratios.peh;
    % DP multiplier (ζ) - differentiated by PrEP status
    prep_status = state_matrix(susceptible, StateMatCols.prep)==1;
    susceptible_high_dp_onprep = susceptible_high_dp & prep_status;
    susceptible_high_dp_offprep = susceptible_high_dp & ~prep_status;
    foi_rr(susceptible_high_dp_onprep) = foi_rr(susceptible_high_dp_onprep) * sy_risk_ratios.dp_onprep;
    foi_rr(susceptible_high_dp_offprep) = foi_rr(susceptible_high_dp_offprep) * sy_risk_ratios.dp_offprep;
    % Established patients multiplier
    foi_rr(susceptible_est) = foi_rr(susceptible_est) * sy_risk_ratios.est;

    % Ensure infection probability does not exceed 1
    susceptible_Pinfect = min(foi_rr * P_infect, 1);

    % Calculate average infection probability for the demographic group
    avg_p_infect = mean(susceptible_Pinfect);

    % Determine which susceptible individuals become infected based on their individual probabilities
    unif_prob = rand([1, length(susceptible)]);
    susceptible_to_infect = susceptible_Pinfect > unif_prob';
                        
    % Get indices of individuals to infect
    susceptible_to_infect_idx = susceptible(susceptible_to_infect);

    % Validate indices before updating state matrix
    if ~isempty(susceptible_to_infect_idx)
        % Check if indices are within valid range
        if any(susceptible_to_infect_idx < 1) || any(susceptible_to_infect_idx > size(state_matrix_to_update, 1))
            error('Invalid indices detected for state matrix update');
        end
        
        % Check if any of these individuals are already infected
        current_status = state_matrix_to_update(susceptible_to_infect_idx, StateMatCols.sy_status);
        if any(current_status ~= 0)
            error('Attempting to infect already infected individuals');
        end
        
        % Check if all individuals are alive
        alive_status = state_matrix_to_update(susceptible_to_infect_idx, StateMatCols.alive);
        if any(alive_status ~= 1)
            error('Attempting to infect deceased individuals');
        end
    end

    % Update syphilis status for newly infected individuals
    state_matrix_to_update(susceptible_to_infect_idx, StateMatCols.sy_status) = 1;
 
    % Return the updated state matrix and infection statistics
    updated_state_matrix = state_matrix_to_update;

    % Count the number of new infections by comparing original and updated state matrices
    sy_infct_Tally = sum(state_matrix(:, StateMatCols.sy_status) ~= updated_state_matrix(:, StateMatCols.sy_status));

end
