% Find index for each demographic group
function demog_mat_indices = find_demog_rows2(state_matrix, StateMatCols, demog_group_def, DemogTblCols)
    % FIND_DEMOG_ROWS2 Find row indices for specific demographic groups in a state matrix
    %
    %   INDICES = FIND_DEMOG_ROWS2(STATE_MATRIX, STATEMATCOLS, DEMOG_GROUP_DEF, DEMOGTBLCOLS)
    %   finds row indices in STATE_MATRIX that match specific demographic criteria defined
    %   by age range and race.
    %
    %   Input:
    %       state_matrix: matrix of (people, features) containing demographic data
    %       StateMatCols: structure containing column indices for state_matrix
    %           Required fields:
    %           - age: column index for age values
    %           - race: column index for race values
    %       demog_group_def: matrix containing demographic group definitions
    %           Required columns:
    %           - age_min: minimum age for the group
    %           - age_max: maximum age for the group
    %           - race: race value for the group
    %       DemogTblCols: structure containing column indices for demog_group_def
    %           Required fields:
    %           - age_min: column index for minimum age
    %           - age_max: column index for maximum age
    %           - race: column index for race value
    %
    %   Output:
    %       demog_mat_indices: vector of row indices in state_matrix where:
    %           - age is within the specified range (inclusive)
    %           - race matches the specified value
    %
    %   Example:
    %       % Find indices for people aged 18-25 of race 1
    %       indices = find_demog_rows2(state_matrix, StateMatCols, demog_group_def, DemogTblCols);
    %
    %   Note:
    %       This is a specialized version of find_demog_rows that specifically handles
    %       age range and race criteria. It uses direct matrix operations for better
    %       performance but is less flexible than the general version.
    
    % Find matching indices
    demog_mat_indices = ...
    find((state_matrix(:,StateMatCols.age) >= demog_group_def(DemogTblCols.age_min,1)) &...
        (state_matrix(:,StateMatCols.age) <= demog_group_def(DemogTblCols.age_max,1)) &...
         state_matrix(:,StateMatCols.race) == demog_group_def(DemogTblCols.race,1));
end