function calib_config = calibration_step_config(steps, k, outputDir, pythonBin, overrides)
    % calib_config (calibration_driver.m) for step k of the steps table (calibration_steps.csv), shared by
    % run_calibration_chain.m and run_calibration_step.m. A stage's parameters are fixed at the best-scoring set of
    % the previous stage's steps listed before step k, over its rounds (calib_fixed_from); a later round narrows the
    % ranges of the round named in ranges_from; the joint run (stage 0) centres on the best-scoring set of the last
    % stage and takes each parameter's range from the last step (round) of its own stage. A round with center_from
    % instead samples around the best set of that step, best / (1 + calib_center_span) to best x (1 +
    % calib_center_span) (0.25), for stages where the round-2 rule does not narrow the ranges (the risk-ratio stage:
    % seven parameters). A joint step with center_from (a second joint round) keeps that earlier joint round's range
    % widths, re-centred on its best set. Columns center_from, iterations and T are optional (blank: none, 5
    % iterations, T = 11).
    % overrides.sets / .iterations / .T replace the table's values (tests only).
    if nargin < 5
        overrides = struct();
    end
    name = steps.name{k};
    stage = steps.stage(k);
    calib_config = struct('calib_stage', stage, 'calib_run_name', name, 'calib_num_sets', steps.sets(k), ...
                          'outputDir', outputDir, 'calib_python', pythonBin);
    if ismember('iterations', steps.Properties.VariableNames) && ~isnan(steps.iterations(k))
        calib_config.calib_iterations = steps.iterations(k);
    end
    if ismember('T', steps.Properties.VariableNames) && ~isnan(steps.T(k))
        calib_config.T = steps.T(k);
    end
    if isfield(overrides, 'sets'); calib_config.calib_num_sets = overrides.sets; end
    if isfield(overrides, 'iterations'); calib_config.calib_iterations = overrides.iterations; end
    if isfield(overrides, 'T'); calib_config.T = overrides.T; end

    function folders = all_of(s)
        j = find(steps.stage(1:k-1) == s);
        if isempty(j)
            error('calibration_step_config:order', 'Step %s needs a stage-%d step listed before it.', name, s);
        end
        folders = fullfile(outputDir, steps.name(j))';
    end
    function folder = last_of(s)
        folders = all_of(s);
        folder = folders{end};
    end

    if stage > 1
        calib_config.calib_fixed_from = all_of(stage - 1);
    end
    if ~isempty(steps.ranges_from{k})
        calib_config.calib_ranges_from = fullfile(outputDir, steps.ranges_from{k});
    end
    if ismember('center_from', steps.Properties.VariableNames) && ~isempty(steps.center_from{k})
        calib_config.calib_center_from = {fullfile(outputDir, steps.center_from{k})};
    end
    if stage == 0 && isfield(calib_config, 'calib_center_from')
        % A second joint round (center_from = an earlier joint round): that round's ranges, same widths, centred on its
        % best set
        calib_config.calib_recenter_from = calib_config.calib_center_from{1};
    elseif stage == 0
        last_stage = max(steps.stage);
        calib_config.calib_center_from = all_of(last_stage);
        calib_config.calib_joint_ranges_from = arrayfun(@last_of, 1:last_stage, 'UniformOutput', false);
    end
end
