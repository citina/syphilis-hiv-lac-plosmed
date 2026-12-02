function merged = merge_config(defaults, overrides)
    % Fill missing config fields from defaults; nested structs (flags) merge field by field.
    merged = defaults;
    fields = fieldnames(overrides);
    for i = 1:length(fields)
        field = fields{i};
        if isstruct(overrides.(field)) && isfield(defaults, field) && isstruct(defaults.(field))
            merged.(field) = merge_config(defaults.(field), overrides.(field));
        else
            merged.(field) = overrides.(field);
        end
    end
end
