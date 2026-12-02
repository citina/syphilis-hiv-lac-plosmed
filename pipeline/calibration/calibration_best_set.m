function [best, folder] = calibration_best_set(folders)
    % Best-scoring parameter set (lowest score) over the fit_scores.csv of one or more scored run folders, e.g. both
    % rounds of a stage: appendix Section 3 holds earlier stages at the best-scoring set of their stage. Scores of a
    % stage's rounds are comparable (same targets, same seeds). Returns the rank-1 row of the winning folder (the
    % first folder on a tie or when no score is defined) and that folder.
    folders = cellstr(folders);
    best = [];
    folder = '';
    for i = 1:numel(folders)
        scores = readtable(fullfile(folders{i}, 'fit_scores.csv'), 'Delimiter', ',');
        top = scores(scores.rank == 1, :);
        if isempty(best) || top.score(1) < best.score(1) || (isnan(best.score(1)) && ~isnan(top.score(1)))
            best = top;
            folder = folders{i};
        end
    end
end
