function mat_indices = find_indices(state_matrix, eligible_idx, column_idx, comparison_type, valid_values)
    % FIND_INDICES Find row indices meeting specific criteria in a state matrix
    %
    %   INDICES = FIND_INDICES(STATE_MATRIX, ELIGIBLE_IDX, COLUMN_IDX, COMPARISON_TYPE, VALID_VALUES)
    %   finds row indices that are both in ELIGIBLE_IDX and meet the comparison criteria
    %   specified by COMPARISON_TYPE and VALID_VALUES for the column COLUMN_IDX.
    %
    %   Input:
    %       state_matrix: matrix of (people, features)
    %       eligible_idx: vector of eligible row indices in state_matrix
    %       column_idx: column index specifying what variable to restrict on
    %       comparison_type: defines comparison ('=', '<=', '<', '>=', '>')
    %       valid_values: vector of valid values for the specified column
    %
    %   Output:
    %       indices: vector of row indices meeting all criteria
    
    % Handle NaN and Inf values in the column
    column_data = state_matrix(eligible_idx, column_idx);
    
    % Perform comparison based on type
    switch comparison_type
        case '='
            if ~isnumeric(valid_values) && ~ischar(valid_values)
                error('For equality comparison, valid_values must be numeric or character array');
            end
            relative_indices = find(ismember(column_data, valid_values));
            
        case {'<=', '<', '>=', '>'}
            if ~isnumeric(valid_values) || length(valid_values) > 1
                error('For numeric comparison, valid_values must be a single numeric value');
            end
            switch comparison_type
                case '<='
                    relative_indices = find(column_data <= valid_values(1));
                case '<'
                    relative_indices = find(column_data < valid_values(1));
                case '>='
                    relative_indices = find(column_data >= valid_values(1));
                case '>'
                    relative_indices = find(column_data > valid_values(1));
            end
            
        otherwise
            error('Invalid comparison_type. Must be one of: =, <=, <, >=, >');
    end
    
    % Get final indices
    if isempty(relative_indices)
        mat_indices = [];
    else
        mat_indices = eligible_idx(relative_indices);
    end
    
    % Validate output
    if ~isempty(mat_indices) && (any(mat_indices < 1) || any(mat_indices > size(state_matrix,1)))
        error('Internal error: Invalid indices generated');
    end
end