function resolved_path = resolve_input_path(path_value, paths)
%RESOLVE_INPUT_PATH Map legacy workbook paths into the reorganized data tree.

    if nargin < 2 || isempty(paths)
        paths = project_paths();
    end

    raw_path = char(string(path_value));
    normalized = strrep(raw_path, '\', '/');

    if is_absolute_path(raw_path)
        resolved_path = raw_path;
        return;
    end

    mappings = {
        'input/transitions/', paths.transitionInputs
        'input/calibration_data/', paths.calibrationTargets
        'input/init_pop/', paths.initialPopulationInputs
        'input/mixing/', paths.mixingInputs
        'input/', paths.modelInputs
    };

    for i = 1:size(mappings, 1)
        prefix = mappings{i, 1};
        if startsWith(normalized, prefix)
            relative_name = extractAfter(normalized, strlength(prefix));
            resolved_path = fullfile(mappings{i, 2}, char(relative_name));
            if startsWith(prefix, 'input/init_pop/') && ~isfile(resolved_path)
                derived_path = fullfile(paths.derivedInitialPopulations, char(relative_name));
                if isfile(derived_path)
                    resolved_path = derived_path;
                end
            end
            return;
        end
    end

    resolved_path = fullfile(paths.root, raw_path);
end

function tf = is_absolute_path(path_value)
    tf = startsWith(path_value, filesep) || ...
        ~isempty(regexp(path_value, '^[A-Za-z]:[\\/]', 'once'));
end
