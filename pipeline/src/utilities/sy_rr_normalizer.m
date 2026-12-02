% Scale factor for the syphilis transmission intensity that normalizes the calibrated risk ratios
% (age, race, HIV, PEH), as in jid_long_acting_arv: each set is divided by its mean weighted by each
% group's share of infections at multiplier 1 (input_data/model/sy_rr_infection_weights.csv), so the
% ratios move infections between groups without changing the total to first order and the
% intensity alone sets the overall level. Returns 1 when config.flags.syRRNormalize is off (Jun2026).

function norm = sy_rr_normalizer(sy_risk_ratios, config)
    norm = 1;
    if ~isfield(config.flags, 'syRRNormalize') || config.flags.syRRNormalize ~= 1
        return
    end
    paths = project_paths();
    w = readtable(fullfile(paths.modelInputs, 'sy_rr_infection_weights.csv'), 'TextType', 'string', ...
                  'Delimiter', ',', 'ReadVariableNames', true);
    wt = @(factor, group) w.weight(w.factor == factor & w.group == group);

    age_mean = wt("age", "age1524") * sy_risk_ratios.age1524 + wt("age", "age2534") * sy_risk_ratios.age2534 + ...
               wt("age", "age3544") * sy_risk_ratios.age3544 + wt("age", "age45") * sy_risk_ratios.age45;
    race_mean = [wt("race", "black"), wt("race", "hispanic"), wt("race", "white")] * sy_risk_ratios.race(:);
    hiv_mean = wt("hiv", "pwh") * sy_risk_ratios.hiv + (1 - wt("hiv", "pwh"));
    peh_mean = wt("peh", "peh") * sy_risk_ratios.peh + (1 - wt("peh", "peh"));
    norm = 1 / (age_mean * race_mean * hiv_mean * peh_mean);
end
