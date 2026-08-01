% helper function to assign tally index given a name
% Uses a persistent cache so tally_info.csv is read at most ONCE per worker
% across all simulations in a calibration session.
function tally_idx = find_tally_idx(tally_name_to_find)
    persistent tally_cache;
    if isempty(tally_cache)
        paths = project_paths();
        opts = detectImportOptions(paths.tallyInfoFile);
        opts.SelectedVariableNames = {'tally_idx', 'tally_name'};
        tally_cache = readtable(paths.tallyInfoFile, opts);
    end
    tally_idx = tally_cache.tally_idx(string(tally_cache.tally_name) == tally_name_to_find);
end
