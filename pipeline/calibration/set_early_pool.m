function state_matrix = set_early_pool(state_matrix, StateMatCols, n_target, seed)
% Sets the number of men with undiagnosed early syphilis in the initial population (December 2012) to n_target, in
% memory (calibration parameter sy_early_pool; init_pop_950.csv has 951), instead of one init_pop_<n>.csv per value.
% A larger pool adds infections to susceptible men of the same age band, race and care status as randomly chosen
% members of the file's pool, with those members' months since infection, so the pool keeps the file's composition
% (init_pop_utils.m drew it by age band, race and care status). A smaller pool returns randomly chosen members to
% susceptible. Draws come from their own stream (seed), so the model's random stream is the same for every pool size.
    stream = RandStream('twister', 'Seed', seed);
    alive = state_matrix(:, StateMatCols.alive) == 1;
    sy_status = state_matrix(:, StateMatCols.sy_status);
    pool = find(alive & sy_status == 1 & state_matrix(:, StateMatCols.sy_aware) == 0);
    n_now = numel(pool);
    if n_target < n_now
        drop = pool(randperm(stream, n_now, n_now - n_target));
        state_matrix(drop, StateMatCols.sy_status) = 0;
        state_matrix(drop, StateMatCols.sy_infct_mth) = 0;
    elseif n_target > n_now
        band = discretize(state_matrix(:, StateMatCols.age), [15 20 25 30 35 45 55 65 Inf]);  % init_pop_utils bands
        group = band * 100 + state_matrix(:, StateMatCols.race) * 10 + state_matrix(:, StateMatCols.new);
        templates = pool(randi(stream, n_now, n_target - n_now, 1));
        [groups, ~, which_group] = unique(group(templates));
        susceptible = alive & sy_status == 0;
        n_added = 0;
        for g = 1:numel(groups)
            from = templates(which_group == g);
            candidates = find(susceptible & group == groups(g));
            n = min(numel(from), numel(candidates));
            picked = candidates(randperm(stream, numel(candidates), n));
            state_matrix(picked, StateMatCols.sy_status) = 1;
            state_matrix(picked, StateMatCols.sy_aware) = 0;
            state_matrix(picked, StateMatCols.sy_infct_mth) = state_matrix(from(1:n), StateMatCols.sy_infct_mth);
            n_added = n_added + n;
        end
        if n_added < n_target - n_now
            warning('set_early_pool:short', 'Early pool set to %d, not %d: too few susceptible men in some groups.', ...
                    n_now + n_added, n_target);
        end
    end
end
