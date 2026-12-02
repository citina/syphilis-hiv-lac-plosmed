function [updated_state_matrix, num_transition] = sy_transition(transition, transition_path,...
                                                state_matrix, StateMatCols, prob_multiplier)
  
    [n_row, ~] = size(state_matrix); 

    % make a copy of the state matrix such that a tally can be made of the number of changes that occur
    state_matrix_copy = state_matrix;

    % Read in transition matrix (cached: called every month)
    [state_trans_mat, StateTransCols] = read_table_cached(transition_path);
    
    % Optional prob multiplier (e.g. for scenario interventions); default 1.0
    if nargin < 5 || isempty(prob_multiplier)
        prob_multiplier = 1.0;
    end
    
    % iterate through the rows of the transition matrix.
    % each row in the transition matrix has a different transition probability
    for initialState = 1:size(state_trans_mat, 1)
        % iterate through the field names in the transition
        % find the set of eligible rows
        eligible_idx = 1:n_row;      

        for field = fieldnames(StateTransCols)'
            field_string = string(field);

            if(~strcmp(field_string, 'state') && ~strcmp(field_string, 'prob'))
                % each value in the transition matrix
                start_state_value = state_trans_mat(initialState, StateTransCols.(field_string));
                 
                % check if fieldname contains age_min or age_max
                if(contains(field_string,'age_min'))
                    % age_col = state_matrix(eligible_idx, StateMatCols.age);
                    % eligible_idx = find(age_col >= start_state_value);
                    eligible_idx = find_indices(state_matrix, eligible_idx, StateMatCols.age, '>=', start_state_value);
                elseif(contains(field_string,'age_max'))
                    % age_col = state_matrix(eligible_idx, StateMatCols.age);
                    % eligible_idx = find(age_col <= start_state_value);
                    eligible_idx = find_indices(state_matrix, eligible_idx, StateMatCols.age, '<=', start_state_value);
                else
                    % selected_col = state_matrix(eligible_idx, StateMatCols.(field_string));
                    % eligible_idx = find(selected_col == start_state_value);
                    eligible_idx = find_indices(state_matrix, eligible_idx, StateMatCols.(field_string), '=', start_state_value);
                end

            end
        end

        % Look up transition probabilities from the table associated with 
        % this particular initial state. Apply optional multiplier (cap at 1).
        drawComp = state_trans_mat(initialState, StateTransCols.prob);
        newState = state_trans_mat(initialState, StateTransCols.state);
        drawComp = drawComp * prob_multiplier;
        % draw comp cannot surpass 1 or the process does not work... this is why we run into issues with death
        drawComp = min(drawComp, 1);

        % create a random draw value for all eligible rows
        unif_prob = rand([1, length(eligible_idx)]);
        
        % compare the prob with the random number to determine if the 
        % person transition to the new state     
        to_transition = drawComp >= unif_prob;
        
        % identify which transitions should occur
        state_mat_transition_rows = eligible_idx(to_transition);
        
        % transition people to appropriate stae
        state_matrix(state_mat_transition_rows, StateMatCols.(transition)) = newState;
                   
    end

    A = state_matrix_copy(:, StateMatCols.(transition)) ~= state_matrix(:, StateMatCols.(transition));

    num_transition = sum(A);
    
    updated_state_matrix = state_matrix;
end
