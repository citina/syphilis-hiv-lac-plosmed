function steps = read_calibration_steps(stepsFile)
    % The steps table (calibration_steps.csv): name, stage, sets, ranges_from, and optional center_from, iterations
    % and T.
    opts = detectImportOptions(stepsFile, 'Delimiter', ',');
    opts = setvartype(opts, intersect({'name', 'ranges_from', 'center_from'}, opts.VariableNames), 'char');
    numeric = intersect({'stage', 'sets', 'iterations', 'T'}, opts.VariableNames);
    opts = setvartype(opts, numeric, 'double');
    steps = readtable(stepsFile, opts);
end
