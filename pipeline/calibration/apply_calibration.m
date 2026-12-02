%% Apply calibration overrides (config.calib, set by run_calibration_job.m)
% Runs in hiv_shellMod.m right after load_parameters.m and before the risk-ratio normalization
% (sy_rr_normalizer.m), so the normalization uses the set's risk ratios. Each field of config.calib is one row of
% input_data/calibration_targets/calibration_param/calibration_parameters.csv; only the in-memory values change,
% the input files are never rewritten:
%   prep_init_mult       multiplier on the PrEP start probabilities, every period and age band (transition5)
%   sy_foi_phase1/2      transmission intensities 2013-2018 / 2019-2026 (normalized scale when syRRNormalize = 1)
%   sy_early_pool        MSM with undiagnosed early syphilis in December 2012 (set_early_pool.m, own random stream)
%   sy_late_decay        late latent screening decay rate k (sy_dx.late_decay)
%   sy_rr_hiv, sy_rr_peh, sy_rr_age2534, sy_rr_age3544, sy_rr_age45, sy_rr_black, sy_rr_hispanic
%                        syphilis acquisition risk ratios (reference: HIV-negative, housed, 15-24, White)
%   sy_rr_est, sy_p_sym  fixed in the calibration (calibrate = 0); accepted so a sensitivity run can set them
%   hiv_infect_mult      multiplier on the HIV transmission constant (infectCalib, workbook sheet InfectCalib)
%   hiv_screen_rel       routine screening of men with undiagnosed HIV relative to their care status (hiv_dx)
%   hiv_p_sym3           monthly probability of diagnosis through HIV symptoms in stage 3 (hiv_dx.p_sym(3); 0 in the base
%                        case, no HIV symptom pathway); fixed in the calibration, accepted for sensitivity runs

calib_names = fieldnames(config.calib);
for calib_i = 1:numel(calib_names)
    calib_v = config.calib.(calib_names{calib_i});
    switch calib_names{calib_i}
        case 'prep_init_mult'
            prep_init_mult = calib_v;
        case 'sy_foi_phase1'
            config.sy_foi_phase1 = calib_v;
        case 'sy_foi_phase2'
            config.sy_foi_phase2 = calib_v;
        case 'sy_early_pool'
            sy_early_pool_n = round(calib_v);
            % Own stream, seeded from the iteration only, so every set starts from the same draws
            if isfield(config, 'calib_seed')
                sy_early_pool_seed = config.calib_seed + 1;
            else
                sy_early_pool_seed = 12345 + 1000 * iters + 1;
            end
        case 'sy_late_decay'
            sy_dx.late_decay = calib_v;
        case 'sy_p_sym'
            sy_dx.p_sym = calib_v;
        case 'sy_rr_hiv'
            sy_risk_ratios.hiv = calib_v;
        case 'sy_rr_peh'
            sy_risk_ratios.peh = calib_v;
        case 'sy_rr_age2534'
            sy_risk_ratios.age2534 = calib_v;
        case 'sy_rr_age3544'
            sy_risk_ratios.age3544 = calib_v;
        case 'sy_rr_age45'
            sy_risk_ratios.age45 = calib_v;
        case 'sy_rr_black'
            sy_risk_ratios.race(1) = calib_v;
        case 'sy_rr_hispanic'
            sy_risk_ratios.race(2) = calib_v;
        case 'sy_rr_est'
            sy_risk_ratios.est = calib_v;
        case 'hiv_infect_mult'   % replaces config.hiv_infect_mult, if set
            infectCalib = infectCalib_workbook * calib_v;
        case 'hiv_screen_rel'
            hiv_dx.screen_rel_undx = calib_v;
        case 'hiv_p_sym3'
            hiv_dx.p_sym(3) = calib_v;
        otherwise
            error('apply_calibration:unknown', 'Unknown calibration parameter %s.', calib_names{calib_i});
    end
end
clear calib_names calib_i calib_v
