% This function calculates the probability of syphilis infection from a partner in a specific demographic group.
% The probability is calculated using the formula: P(infection) = I_j/N_j
% where:
% - I_j: Number of infectious individuals (early syphilis cases) in demographic group j
% - N_j: Total number of alive individuals in demographic group j
%
% Note: Early syphilis cases are considered infectious regardless of DoxyPEP or treatment status.
%
% Inputs:
% - state_matrix: Matrix containing the current state of all individuals
% - StateMatCols: Structure containing column indices for state matrix
% - mix_demog_group_def: Demographic group definition [age_min, age_max, race]
% - mix_demog_col_struct: Column definitions for mixing demographic table
% - common_col_struct: Common column definitions
%
% Output:
% - infection_probability: Probability of infection from a partner in the specified demographic group

function infection_probability = sy_infectious_fraction(state_matrix, StateMatCols, mix_demog_group_def,...
                                                    mix_demog_col_struct, common_col_struct)

    % Find indices of individuals in the specified demographic group
    demog_mat_indices = find_demog_rows(state_matrix, StateMatCols, mix_demog_group_def, mix_demog_col_struct, common_col_struct);   
    
    % Return 0 if no individuals found in the demographic group
    if isempty(demog_mat_indices)
       infection_probability = 0;
       return;
    end

    % Find indices of alive individuals in the demographic group
    alive_idx = state_matrix(demog_mat_indices, StateMatCols.alive)==1;
    alive_idx = demog_mat_indices(alive_idx);

    % Calculate total number of alive individuals in the demographic group (N)
    N = length(alive_idx);

    % Return 0 if no alive individuals in the demographic group
    if N == 0
       infection_probability = 0;
       return;
    end

    % Find number of infectious individuals (I):
    % - Consider only alive individuals
    % - Count those with early syphilis (sy_status == 1)
    % - Note: Early syphilis cases are considered infectious regardless of DoxyPEP or treatment status
    early_sy_idx = find(state_matrix(alive_idx, StateMatCols.sy_status)==1);
    I = length(early_sy_idx);

    % Calculate final infection probability as ratio of infectious to total individuals
    infection_probability = I/N;
    
end
