%% init_pop_utils.m
% Utility class for creating initial population files
% Shared by: create_initial_populations_corrected.m and calibration_optimization_grid.m
%
% Functions:
%   - calculate_unaware_proportions: Calculate proportions of unaware groups
%   - modify_initial_population_corrected: Create initial population file
%   - assign_syphilis_by_group_corrected: Assign syphilis status to individuals
%
% Version: 1.0
% Last updated: Feb 2026

classdef init_pop_utils
    methods (Static)
        
        function [prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW] = calculate_unaware_proportions(data_aware, sy_aware_early_path, sy_aware_late_path)
            % Calculate proportions of UNAWARE syphilis groups using data-based estimation
            % CORRECTED: Uses actual data counts and NEW status (not HIV status)
            %
            % Inputs:
            %   data_aware: Table of aware syphilis cases
            %   sy_aware_early_path: (optional) Path to sy_aware_F_early.csv; if provided with late_path, probs read from CSVs
            %   sy_aware_late_path:  (optional) Path to sy_aware_F_late.csv
            %
            % Outputs:
            %   prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW: Proportions of unaware groups
            
            % Get monthly diagnosis probabilities: from CSV if both paths provided and valid, else defaults
            probs = [];
            if nargin >= 3 && ~isempty(sy_aware_early_path) && ~isempty(sy_aware_late_path)
                probs = init_pop_utils.read_diagnosis_probs_from_csv(sy_aware_early_path, sy_aware_late_path);
            end
            if isempty(probs)
                Input_sy_aware_given_early_EST = 0.2844;
                Input_sy_aware_given_early_NEW = 0.1168;
                % Late defaults are effective rates (base * factor) matching
                % the time-dependent diagnosis p(t)=base*exp(-k*t) in sy_shellMod.m.
                % base_EST=0.1535, base_NEW=0.0408, factor≈0.70 (k=0.2).
                Input_sy_aware_given_late_EST  = 0.1075;
                Input_sy_aware_given_late_NEW  = 0.0286;
            else
                Input_sy_aware_given_early_EST = probs.p_E_EST;
                Input_sy_aware_given_early_NEW = probs.p_E_NEW;
                Input_sy_aware_given_late_EST  = probs.p_L_EST;
                Input_sy_aware_given_late_NEW = probs.p_L_NEW_effective;
            end
            
            % Count aware cases by syphilis stage and NEW status from data
            early_sy_aware_established = sum(data_aware.sy_aware == 1 & data_aware.sy_status == 1 & data_aware.new == 0);
            early_sy_aware_new = sum(data_aware.sy_aware == 1 & data_aware.sy_status == 1 & data_aware.new == 1);
            late_sy_aware_established = sum(data_aware.sy_aware == 1 & data_aware.sy_status == 2 & data_aware.new == 0);
            late_sy_aware_new = sum(data_aware.sy_aware == 1 & data_aware.sy_status == 2 & data_aware.new == 1);
            
            % Calculate steady-state unaware populations using data
            % unaware_population = aware_cases_from_data / monthly_probability
            sy_unaware_E_EST = round(early_sy_aware_established / Input_sy_aware_given_early_EST);
            sy_unaware_E_NEW = round(early_sy_aware_new / Input_sy_aware_given_early_NEW);
            sy_unaware_L_EST = round(late_sy_aware_established / Input_sy_aware_given_late_EST);
            sy_unaware_L_NEW = round(late_sy_aware_new / Input_sy_aware_given_late_NEW);
            
            % Sum to get total unaware population and derive proportions
            total_unaware = sy_unaware_E_EST + sy_unaware_E_NEW + sy_unaware_L_EST + sy_unaware_L_NEW;
            if total_unaware == 0
                % Fallback to equal split to avoid divide-by-zero in degenerate cases
                prop_E_EST = 0.25; prop_E_NEW = 0.25; prop_L_EST = 0.25; prop_L_NEW = 0.25;
                return;
            end
            prop_E_EST = sy_unaware_E_EST / total_unaware;
            prop_E_NEW = sy_unaware_E_NEW / total_unaware;
            prop_L_EST = sy_unaware_L_EST / total_unaware;
            prop_L_NEW = sy_unaware_L_NEW / total_unaware;
            
            fprintf('Data counts: E_EST = %d, E_NEW = %d, L_EST = %d, L_NEW = %d\n', ...
                early_sy_aware_established, early_sy_aware_new, late_sy_aware_established, late_sy_aware_new);
            fprintf('Calculated unaware: E_EST = %d, E_NEW = %d, L_EST = %d, L_NEW = %d\n', ...
                sy_unaware_E_EST, sy_unaware_E_NEW, sy_unaware_L_EST, sy_unaware_L_NEW);
        end
        
        function probs = read_diagnosis_probs_from_csv(sy_aware_early_path, sy_aware_late_path)
            % Read monthly diagnosis probabilities from sy_aware early/late CSV paths (same as load_parameters.m).
            % Returns struct with p_E_EST, p_E_NEW, p_L_EST, p_L_NEW_effective, or [] if paths invalid/missing.
            % Both late groups use effective rates matching sy_shellMod time-dependent p(t)=base*exp(-k*t), k=0.2.
            probs = [];
            if nargin < 2 || isempty(sy_aware_early_path) || isempty(sy_aware_late_path)
                return;
            end
            if ~isfile(sy_aware_early_path) || ~isfile(sy_aware_late_path)
                return;
            end
            try
                [early_mat, EarlyCols] = read_table(sy_aware_early_path);
                [late_mat, LateCols] = read_table(sy_aware_late_path);
            catch
                return;
            end
            if isempty(early_mat) || isempty(late_mat)
                return;
            end
            if ~isfield(EarlyCols, 'new') || ~isfield(EarlyCols, 'prob') || ~isfield(LateCols, 'new') || ~isfield(LateCols, 'prob')
                return;
            end
            % Restrict to PEH=0 rows if peh column exists
            if isfield(EarlyCols, 'peh')
                early_peh0 = (early_mat(:, EarlyCols.peh) == 0);
                early_mat = early_mat(early_peh0, :);
            end
            if isfield(LateCols, 'peh')
                late_peh0 = (late_mat(:, LateCols.peh) == 0);
                late_mat = late_mat(late_peh0, :);
            end
            % Early: use prob for new=0 (EST) and new=1 (NEW); take first matching row (PEH=0 only if peh col used)
            idx_est = (early_mat(:, EarlyCols.new) == 0);
            idx_new = (early_mat(:, EarlyCols.new) == 1);
            p_E_EST = early_mat(find(idx_est, 1), EarlyCols.prob);
            p_E_NEW = early_mat(find(idx_new, 1), EarlyCols.prob);
            if isempty(idx_est) || isnan(p_E_EST), p_E_EST = 0.2844; end
            if isempty(idx_new) || isnan(p_E_NEW), p_E_NEW = 0.1085; end
            % Late: use prob for new=0 (EST) and new=1 (NEW)
            idx_est = (late_mat(:, LateCols.new) == 0);
            idx_new = (late_mat(:, LateCols.new) == 1);
            base_late_est = late_mat(find(idx_est, 1), LateCols.prob);
            base_late_new = late_mat(find(idx_new, 1), LateCols.prob);
            if isempty(idx_est) || isnan(base_late_est), base_late_est = 0.1535; end
            if isempty(idx_new) || isnan(base_late_new), base_late_new = 0.0408; end
            % Effective monthly rate for ALL late cases: E[base*exp(-k*T)]
            % for T uniform on [13/12, 36/12] years.  Matches the
            % time-dependent diagnosis p(t)=base*exp(-k*t) in sy_shellMod.m.
            % Range extended to 36 months (3yr) to match sy_infct_mth assignment.
            k = 0.1;  % Must match k in sy_shellMod.m
            t_lo = 13/12; t_hi = 36/12;
            factor = (12/23) * (exp(-k*t_lo) - exp(-k*t_hi)) / k;
            p_L_EST_effective = base_late_est * factor;
            p_L_NEW_effective = base_late_new * factor;
            probs = struct('p_E_EST', p_E_EST, 'p_E_NEW', p_E_NEW, 'p_L_EST', p_L_EST_effective, 'p_L_NEW_effective', p_L_NEW_effective);
        end
        
        function init_pop_file_path = modify_initial_population_corrected(config_wd, data_aware, data_remaining, num_unaware_early, prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW, num_unaware_late_override)
            % CORRECTED VERSION: Create population with proper early and late syphilis distribution
            %
            % Inputs:
            %   config_wd: Working directory path
            %   data_aware: Table of aware syphilis cases
            %   data_remaining: Table of remaining population
            %   num_unaware_early: Target number of unaware early cases
            %   prop_E_EST, prop_E_NEW, prop_L_EST, prop_L_NEW: Proportions from calculate_unaware_proportions
            %   num_unaware_late_override: (optional) Override total late unaware count independently
            %       of num_unaware_early. Useful when the late reservoir needs to be larger than
            %       what the steady-state proportions imply (e.g. to match higher early-year
            %       late diagnosis targets). EST/NEW split is preserved from prop_L_EST/prop_L_NEW.
            %
            % Output:
            %   init_pop_file_path: Path to created initial population file
            
            fprintf('  Target: %d unaware early syphilis cases\n', num_unaware_early);
            
            % Calculate total unaware population
            % Since num_unaware_early is the sum of early unaware cases (num_E_EST + num_E_NEW)
            % and we know the proportions of early cases in total unaware population
            total_unaware = round(num_unaware_early / (prop_E_EST + prop_E_NEW));
            
            % Calculate number of people for each group based on their proportions in total unaware population
            num_E_EST = round(prop_E_EST * total_unaware);
            num_E_NEW = round(prop_E_NEW * total_unaware);
            num_L_EST = round(prop_L_EST * total_unaware);
            num_L_NEW = round(prop_L_NEW * total_unaware);

            % Override late pool if requested (decouples late reservoir from early pool size)
            if nargin >= 9 && ~isempty(num_unaware_late_override) && num_unaware_late_override > 0
                late_total = num_unaware_late_override;
                late_prop_sum = prop_L_EST + prop_L_NEW;
                if late_prop_sum > 0
                    num_L_EST = round(prop_L_EST / late_prop_sum * late_total);
                    num_L_NEW = round(prop_L_NEW / late_prop_sum * late_total);
                else
                    num_L_EST = round(late_total * 0.75);
                    num_L_NEW = late_total - num_L_EST;
                end
                fprintf('  Late pool override: %d total (EST=%d, NEW=%d)\n', late_total, num_L_EST, num_L_NEW);
            end

            fprintf('  Calculated groups: E_EST=%d, E_NEW=%d, L_EST=%d, L_NEW=%d\n', ...
                num_E_EST, num_E_NEW, num_L_EST, num_L_NEW);

            % Define probability matrices for each group
            % Early syphilis, HIV aware
            early_probs = struct(...
                'White', [0.00584795321637427, 0.01754385964912280, 0.03508771929824560, ...
                         0.02923976608187130, 0.09941520467836260, 0.09941520467836260, ...
                         0.01754385964912280, 0.00584795321637427], ...
                'Black', [0.01169590643274850, 0.04678362573099410, 0.05847953216374270, ...
                         0.02339181286549710, 0.04093567251461990, 0.03508771929824560, ...
                         0.00584795321637427, 0.00000000000000000], ...
                'Latino', [0.00584795321637427, 0.06432748538011700, 0.08187134502923980, ...
                           0.07602339181286550, 0.13450292397660800, 0.08771929824561400, ...
                           0.01169590643274850, 0.00584795321637427]);
            
            % Late syphilis
            late_probs = struct(...
                'White', [0.00729004665629860, 0.03207620528771380, 0.04045975894245720, ...
                         0.03462772161741840, 0.05431084758942460, 0.04118876360808710, ...
                         0.01676710730948680, 0.00765454898911353], ...
                'Black', [0.00729004665629860, 0.03207620528771380, 0.04045975894245720, ...
                         0.03462772161741840, 0.05431084758942460, 0.04118876360808710, ...
                         0.01676710730948680, 0.00765454898911353], ...
                'Latino', [0.01652410575427680, 0.07270606531881810, 0.09170878693623640, ...
                           0.07848950233281490, 0.12310458786936200, 0.09336119751166410, ...
                           0.03800544323483670, 0.01735031104199070]);

            % Remove existing syphilis-related columns from remaining data
            data_remaining.sy_status = [];
            data_remaining.sy_aware = [];
            data_remaining.sy_infct_mth = [];
            
            % Initialize syphilis-related columns in remaining data
            data_remaining.sy_status = zeros(height(data_remaining), 1);
            data_remaining.sy_aware = zeros(height(data_remaining), 1);
            data_remaining.sy_infct_mth = zeros(height(data_remaining), 1);
            
            % Assign syphilis status based on the probability distributions
            % Group 1: Early syphilis, Established patients (new=0)
            data_established = data_remaining(data_remaining.new == 0, :);
            data_established = init_pop_utils.assign_syphilis_by_group_corrected(data_established, early_probs, 1, num_E_EST);
            
            % Group 2: Early syphilis, New patients (new=1)
            data_new = data_remaining(data_remaining.new == 1, :);
            data_new = init_pop_utils.assign_syphilis_by_group_corrected(data_new, early_probs, 1, num_E_NEW);
            
            % Group 3: Late syphilis, Established patients (new=0)
            data_established = init_pop_utils.assign_syphilis_by_group_corrected(data_established, late_probs, 2, num_L_EST);
            
            % Group 4: Late syphilis, New patients (new=1)
            data_new = init_pop_utils.assign_syphilis_by_group_corrected(data_new, late_probs, 2, num_L_NEW);
            
            % Combine the aware data with the newly assigned remaining data
            data_remaining = [data_established; data_new];
            data_final = [data_aware; data_remaining];
            
            % Separate people who don't need sy_infct_mth assignment (sy_status == 0)
            data_no_sy = data_final(data_final.sy_status == 0, :);
            data_with_sy = data_final(data_final.sy_status > 0, :);
            
            % Calculate probabilities for infection months
            aver_mth_diag = 12;
            exp_rate = 1 - exp(-1/aver_mth_diag);
            
            % Early syphilis months (1-12)
            % Use exponential distribution (diagnosis rate is constant for early cases)
            early_months = 1:12;
            early_probs = exp(-exp_rate * early_months);
            early_probs = early_probs / sum(early_probs);
            
            % Late syphilis months (13-36)
            % With k=0.1, the annual diagnosis rate varies only ~3% between months 13 and 30
            % (57.3% at t=1.08yr vs 54.3% at t=2.5yr), so the month-13 concentration in the
            % old exponential distribution gives negligible advantage over a uniform distribution.
            % Using uniform over 13-36 (extending to 3yr) slightly lowers the mean Year 1 rate
            % and allows a fraction of cases to persist into Year 2-3 from later starting months.
            late_months = 13:36;
            late_probs = ones(1, length(late_months));
            late_probs = late_probs / sum(late_probs);

            % Assign infection months for early syphilis cases
            early_cases = data_with_sy.sy_status == 1;
            if any(early_cases)
                data_with_sy.sy_infct_mth(early_cases) = randsample(early_months, sum(early_cases), true, early_probs);
            end

            % Assign infection months for late syphilis cases
            late_cases = data_with_sy.sy_status == 2;
            if any(late_cases)
                data_with_sy.sy_infct_mth(late_cases) = randsample(late_months, sum(late_cases), true, late_probs);
            end

            % Recombine the tables - columns will automatically align
            data_final = [data_no_sy; data_with_sy];

            % Generated populations are kept separate from canonical inputs.
            paths = project_paths();
            init_pop_dir = paths.derivedInitialPopulations;
            if ~exist(init_pop_dir, 'dir')
                mkdir(init_pop_dir);
            end

            % Save the modified population file
            init_pop_file_path = fullfile(init_pop_dir, strcat('init_pop_', num2str(num_unaware_early), '.csv'));
            writetable(data_final, init_pop_file_path);
            
            % Verify the result
            actual_early_unaware = sum(data_final.sy_status == 1 & data_final.sy_aware == 0);
            actual_late_unaware = sum(data_final.sy_status == 2 & data_final.sy_aware == 0);
            actual_early_aware = sum(data_final.sy_status == 1 & data_final.sy_aware == 1);
            actual_late_aware = sum(data_final.sy_status == 2 & data_final.sy_aware == 1);
            
            fprintf('  Created population with %d people\n', height(data_final));
            fprintf('  Early unaware: %d (target: %d)\n', actual_early_unaware, num_unaware_early);
            fprintf('  Late unaware: %d\n', actual_late_unaware);
            fprintf('  Early aware: %d\n', actual_early_aware);
            fprintf('  Late aware: %d\n', actual_late_aware);
        end
        
        function data = assign_syphilis_by_group_corrected(data, probs, sy_status, num_people)
            % CORRECTED VERSION: Assign exactly num_people syphilis cases based on probability distribution
            %
            % Inputs:
            %   data: Table of individuals to assign syphilis to
            %   probs: Struct with probability distributions by race
            %   sy_status: Syphilis status to assign (1=early, 2=late)
            %   num_people: Number of people to assign syphilis to
            %
            % Output:
            %   data: Updated table with assigned syphilis cases
            
            age_groups = {'15-19', '20-24', '25-29', '30-34', '35-44', '45-54', '55-64', '65+'};
            age_ranges = {[15,19], [20,24], [25,29], [30,34], [35,44], [45,54], [55,64], [65,100]};
            races = {'White', 'Black', 'Latino'};
            race_codes = [2, 0, 1];  % White=2, Black=0, Latino=1
            
            % Create a matrix to store the target number of people for each age-race combination
            num_targets = zeros(length(age_groups), length(races));
            for race_idx = 1:length(races)
                num_targets(:, race_idx) = round(num_people * probs.(races{race_idx})');
            end
            
            total_assigned = 0;
            
            % Assign syphilis status for each age-race combination
            for age_idx = 1:length(age_groups)
                for race_idx = 1:length(races)
                    race_code = race_codes(race_idx);
                    age_range = age_ranges{age_idx};
                    
                    % Find people in this age-race group who don't already have syphilis
                    age_mask = data.age >= age_range(1) & data.age <= age_range(2);
                    race_mask = data.race == race_code;
                    no_syphilis_mask = data.sy_status == 0;
                    group_mask = age_mask & race_mask & no_syphilis_mask;
                    
                    if sum(group_mask) > 0
                        % Select random people from this group
                        group_indices = find(group_mask);
                        num_to_select = min(num_targets(age_idx, race_idx), length(group_indices));
                        
                        if num_to_select > 0
                            selected_indices = group_indices(randperm(length(group_indices), num_to_select));
                            data.sy_status(selected_indices) = sy_status;
                            data.sy_aware(selected_indices) = 0; % Unaware cases
                            total_assigned = total_assigned + num_to_select;
                        end
                    end
                end
            end
            
            fprintf('    Assigned %d syphilis cases (target: %d)\n', total_assigned, num_people);
        end
        
    end % methods (Static)
end % classdef
