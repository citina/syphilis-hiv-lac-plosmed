% This function calculates the probability of infection for a specific demographic group.
% The infection probability is calculated using the formula: P(infection) = (I/N)
% where:
% - I: Number of infectious individuals in the demographic group
% - N: Total number of alive individuals in the demographic group
%
% Inputs:
% - state_matrix: Matrix containing the current state of all individuals
% - StateMatCols: Structure containing column indices for state matrix
% - mix_demog_group_def: Demographic group definition [age_min, age_max, race]
% - mix_demog_col_struct: Column definitions for mixing demographic table
% - common_col_struct: Common column definitions
% - artAdherence: ART adherence rate for treated individuals
%
% Output:
% - infection_probability: Probability of infection for the demographic group

function infection_probability = hiv_infectious_fraction(state_matrix, StateMatCols, mix_demog_group_def, mix_demog_col_struct, common_col_struct, artAdherence)

    % Find indices of individuals in the specified demographic group
    demog_mat_indices = find_demog_rows(state_matrix, StateMatCols, mix_demog_group_def, mix_demog_col_struct, common_col_struct);    
    
    % Return 0 if no individuals found in the demographic group
    if isempty(demog_mat_indices)
       infection_probability = 0;
       return;
    end

    % Find alive individuals in the demographic group
    alive = find_indices(state_matrix, demog_mat_indices, StateMatCols.alive, '=', 1);

    % Calculate total number of alive individuals in the demographic group (N)
    N = length(alive);

    % Return 0 if no alive individuals in the demographic group
    if N == 0
       infection_probability = 0;
       return;
    end

    % Identify infectious individuals by checking various conditions:
    % 1. Find HIV+ individuals
    has_disease = find_indices(state_matrix, alive, StateMatCols.hiv_status, '>', 0);
    
    % 2. Split into treated and untreated groups
    has_disease_no_treatment = find_indices(state_matrix, has_disease, StateMatCols.hiv_trt, '=', 0);
    has_disease_treatment = find_indices(state_matrix, has_disease, StateMatCols.hiv_trt, '=', 1);
    
    % 3. Further split untreated into PrEP and non-PrEP users
    has_disease_no_treatment_prep = find_indices(state_matrix, has_disease_no_treatment, StateMatCols.prep, '=', 1);
    has_disease_no_treatment_no_prep = find_indices(state_matrix, has_disease_no_treatment, StateMatCols.prep, '=', 0);

    % Calculate total number of infectious individuals (I):
    % - All untreated individuals (both PrEP and non-PrEP)
    % - Treated individuals weighted by their non-adherence rate
    I = length(has_disease_no_treatment_no_prep) + length(has_disease_no_treatment_prep) + length(has_disease_treatment)*(1-artAdherence);
    
    % Calculate final infection probability as ratio of infectious to total individuals
    infection_probability = I/N;
    
end
