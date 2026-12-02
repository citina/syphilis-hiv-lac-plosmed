%% HIV and Syphilis Model Configuration Parameters
% This script loads and defines all configuration parameters for the HIV and syphilis model
% from an Excel workbook and sets up various transition probability paths.

%% 1. Basic Simulation Parameters
Month = config.T*12;
inflow = readmatrix(config.inputWorkbook, 'Sheet', 'InflowProportion');

%% 2. Population Demographics (age and race)
age_def = readmatrix(config.inputWorkbook, 'Sheet', 'AgeDef')';
race_def = readmatrix(config.inputWorkbook, 'Sheet', 'RaceDef')';
race_prop = readmatrix(config.inputWorkbook, 'Sheet', 'RaceProp')';

%% 3. Calibration Parameters (HIV infection and RR death by age)
infectCalib_workbook = readmatrix(config.inputWorkbook, 'Sheet', 'InfectCalib');
% Rev2026: HIV transmission multiplier on the workbook constant (calibration parameter hiv_infect_mult; 1 = workbook)
infectCalib = infectCalib_workbook;
if isfield(config, 'hiv_infect_mult') && ~isempty(config.hiv_infect_mult)
    infectCalib = infectCalib_workbook * config.hiv_infect_mult;
end
deathCalib = readmatrix(config.inputWorkbook, 'Sheet', 'DeathCalib');

% Split death calibration parameters by age group
deathCalib_a1 = deathCalib(1); % 15-29
deathCalib_a2 = deathCalib(2); % 30-49
deathCalib_a3 = deathCalib(3); % 50-64
deathCalib_a4 = deathCalib(4); % 65+

%% 4. HIV Prevention and Treatment Parameters
% PrEP Adherence levels (three levels: not detectable, low adherence, high adherence)
prepAdherence = readmatrix(config.inputWorkbook, 'Sheet', 'PrepAdherence')';
prepMultiplier = readmatrix(config.inputWorkbook, 'Sheet', 'PrepMult')';  % 0.1 = 90% efficacy, 1 = 0% efficacy

% ART Adherence parameters
artAdherence = readmatrix(config.inputWorkbook, 'Sheet', 'ArtAdherence');

%% 5. Risk Factor Multipliers for HIV
% Multipliers for increased force of infection based on age and race
youngInfect = readmatrix(config.inputWorkbook, 'Sheet', 'YoungInfect');
raceInfect = readmatrix(config.inputWorkbook, 'Sheet', 'RaceInfect');

% Load all file paths from Excel workbook
filePaths = readcell(config.inputWorkbook, 'Sheet', 'FilePaths', 'Range', 'B1:B32');
if ~isfield(config, 'paths') || isempty(config.paths)
    config.paths = project_paths();
end
for file_idx = 1:numel(filePaths)
    filePaths{file_idx} = resolve_input_path(filePaths{file_idx}, config.paths);
end

%% 6. Initial Population File Path
% initialPopFile = filePaths{1};
% Undiagnosed early syphilis pool in December 2012: [] keeps the initial-population file; a number sets it in memory
% (set_early_pool.m with its own random stream sy_early_pool_seed; calibration parameter sy_early_pool)
sy_early_pool_n = [];
sy_early_pool_seed = [];

% File path for demographic definitions
demog_var_def_file = filePaths{2};

% File path for table that defines all the demographic variables for mixing matrix
mixing_mat_def_file = filePaths{3};

%% 7. File Paths for Mixing Matrix and Number of Partners
mixing_mat_file = filePaths{4};

% File path for number of partners based on mixing stratification;
num_partners_file = filePaths{5}; % yearly
numPartners_mth_path = filePaths{6}; % monthly

%% 8. File Paths for HIV Awareness, Treatment, and Progression
% HIV awareness transition paths
aware1_transition_path = filePaths{7};
aware2_transition_path = filePaths{8};
aware3_transition_path = filePaths{9};

% HIV-related death transition paths
deathAIDS_noTreat_path = filePaths{10};
deathAIDS_Treat_path = filePaths{11};

% Natural death transition path (meth, PEH adjusted)
deathNatural_transition_path = filePaths{12};

% PrEP-related transition paths
prepOn_transition_path = filePaths{13};
prepOn_transition_path_2014 = filePaths{14};
prepOn_transition_path_2015 = filePaths{15};
prepOn_transition_path_2016 = filePaths{16};
prepOn_transition_path_2017 = filePaths{17};
prepOn_transition_path_2020 = filePaths{18};
prepOff_transition_path = filePaths{19};
prepOff_transition_path_2017 = filePaths{20};
prepClean_transition_path = filePaths{21};
% PrEP start and stop by age (15-24, 25-34, 35-44, 45+), Rev2026: each period's start value x a relative rate fitted to
% the AIDSVu LAC age mix of male PrEP users, stopping x Huang 2021 hazard ratios (*_rev2026.csv; README). Jun2026 used
% one value for all ages: config.prep_age_jun2026 = 1 (SYPHILIS_PREP_AGE_JUN2026=1) reproduces it.
if ~(isfield(config, 'prep_age_jun2026') && config.prep_age_jun2026 == 1)
    prepOn_transition_path = fullfile(config.paths.transitionInputs, 'prepOn_transition2012_rev2026.csv');
    prepOn_transition_path_2014 = fullfile(config.paths.transitionInputs, 'prepOn_transition2014_rev2026.csv');
    prepOn_transition_path_2015 = fullfile(config.paths.transitionInputs, 'prepOn_transition2015_rev2026.csv');
    prepOn_transition_path_2016 = fullfile(config.paths.transitionInputs, 'prepOn_transition2016_rev2026.csv');
    prepOn_transition_path_2017 = fullfile(config.paths.transitionInputs, 'prepOn_transition2017_rev2026.csv');
    prepOn_transition_path_2020 = fullfile(config.paths.transitionInputs, 'prepOn_transition2020_rev2026.csv');
    prepOff_transition_path = fullfile(config.paths.transitionInputs, 'prepOff_transition_rev2026.csv');
    prepOff_transition_path_2017 = fullfile(config.paths.transitionInputs, 'prepOff_transition_2017_rev2026.csv');
end
% Multiplier on the PrEP start probabilities of every period and age band (calibration parameter prep_init_mult)
prep_init_mult = 1;

% HIV status transition paths
hiv_to_stage3_trans_path = filePaths{22};
hiv_to_stage2_trans_path = filePaths{23};

% HIV treatment transition paths
treatmentOn_transition_path = filePaths{24};
treatmentOff_transition_path = filePaths{25};

%% 9. File Paths for Syphilis and Treatment-Related Transitions
% Paths for syphilis and treatment-related transitions
doxypep_path_2023 = filePaths{26};
doxypep_path_2024 = filePaths{27};
% DoxyPEP start among PrEP users stays at 1% a year from 2024 (half in 2023) in the status quo (decided
% 2026-10-30): the LA LGBT Center's 10% reflects a program promoting DoxyPEP, which the expansion scenarios represent.
doxypep_off_path = filePaths{28};
sy_trt_complete_path = filePaths{29};
% Treatment (Rev2026, config.flags.trtOnce = 1; sy_shellMod.m sections 2-3): one completion draw per treatment
% opportunity, at the LAC share of diagnoses adequately treated (early 0.969, late latent 0.547; PEH 0.923, 0.456).
% The first opportunity is the month after diagnosis (sy_trt 0); a man whose treatment failed (completed, not cured;
% sy_trt 3) gets one more draw at the same probability; a man who did not complete (sy_trt 2) gets no further draws
% until he is next screened (routine screening probability of his care status), then one more draw (sy_trt 4; needs
% dxScreen). The rows are those of sy_trt_complete.csv for sy_trt 0, repeated for sy_trt 3 and 4. trtOnce = 0
% (SYPHILIS_TRT_MONTHLY=1): the Jun2026 rule, the same probability every month until treated.
if ~(isfield(config.flags, 'trtOnce') && config.flags.trtOnce == 0)
    sy_trt_complete_path = fullfile(config.paths.transitionInputs, 'sy_trt_complete_rev2026.csv');
end
sy_trted_path = filePaths{30};
sy_aware_early_path = filePaths{31};
sy_aware_late_path = filePaths{32};

%% 10. Risk Ratio Parameters for Syphilis Infection
sy_risk_ratios = struct();

% Age-specific risk ratios
sy_risk_ratios.age1524 = 1.0;  % Ages 15-24
sy_risk_ratios.age2534 = 1.4;  % Ages 25-34
sy_risk_ratios.age3544 = 1.22;  % Ages 35-44
sy_risk_ratios.age45 = 0.5;    % Ages 45+

% Race-specific syphilis infection risk ratios
sy_risk_ratios.race = [1.10 1.13 1];

% Other syphilis infection risk multipliers
sy_risk_ratios.hiv = 3.9;      % HIV infection
sy_risk_ratios.peh = 6;      % People experiencing homelessness
sy_risk_ratios.dp_onprep = 0.13;    % DoxyPEP, trial PrEP cohort (Luetkemeyer 2023)
sy_risk_ratios.dp_offprep = 0.23;    % DoxyPEP, trial PWH cohort
% DoxyPEP adherence: share of users protected each month. 1 = base case (the trial RRs are
% intention-to-treat, so they already include adherence); 0.8 = sensitivity analysis (0.785, the
% value in the Jun2026 runs, rounded). Override with config.dp_adh (SYPHILIS_DP_ADH in SY_ShellScript).
sy_risk_ratios.dp_adh = 1;
if isfield(config, 'dp_adh') && ~isempty(config.dp_adh)
    sy_risk_ratios.dp_adh = config.dp_adh;
end
% EIC (established patients): STI incidence ratio after vs before PrEP start, 1.41 (Traeger 2019).
% Jun2026 used 1.5; override with config.sy_rr_est (SYPHILIS_RR_EST in SY_ShellScript).
sy_risk_ratios.est = 1.41;
if isfield(config, 'sy_rr_est') && ~isempty(config.sy_rr_est)
    sy_risk_ratios.est = config.sy_rr_est;
end
sy_risk_ratios.meth = 1;

%% 11. Syphilis diagnosis (Rev2026, config.flags.dxScreen = 1; sy_shellMod.m section 5)
% Monthly screening probability 1 - exp(-1/T): T = 4.5 months EIC (midpoint of the recommended 3-6 months),
% 12 months not-EIC; PEH x 0.5. Late latent syphilis: x exp(-late_decay x years since infection) (calibrated).
% Symptom pathway: an early infection still undiagnosed sym_month months after infection is diagnosed with
% probability p_sym (PEH x 0.5) before that month's routine screening draw; men diagnosed this way are not screened.
sy_dx = struct('T_est', 4.5, 'T_new', 12, 'peh_rel', 0.5, 'p_sym', 0.25, 'sym_month', 3, 'late_decay', 0.1);
if isfield(config, 'sy_p_sym') && ~isempty(config.sy_p_sym)
    sy_dx.p_sym = config.sy_p_sym;
end
if isfield(config, 'sy_late_decay') && ~isempty(config.sy_late_decay)
    sy_dx.late_decay = config.sy_late_decay;
end

%% 11b. HIV diagnosis in the monthly cycle (Rev2026, config.flags.hivDxMonthly = 1 with dxScreen = 1; sy_shellMod.m
% section 5; hiv_shellMod.m 2.3 then skips the yearly awareness step). HIV and syphilis are tested together: every
% syphilis test (routine screen, outreach program, DoxyPEP initiation, symptom-driven syphilis visit; PrEP initiation in
% hiv_shellMod.m) also tests HIV. screen_rel_undx: routine screening probability of men with undiagnosed HIV relative to
% other men of their care status (men who test often are diagnosed soon after infection, so those still undiagnosed are
% mostly men who rarely test); 0.32 gives the yearly step's mean diagnosis probability among the December 2012
% undiagnosed in stages 1-2 (about 0.27 a year: 1 - (1 - 0.32 x 0.080)^12). p_sym: monthly probability of diagnosis
% through HIV symptoms in HIV stage 1, 2, 3 (then tested for syphilis); 0 (2026-11-06: HIV is found only by tests that
% also test syphilis; 0.19 in stage 3 reproduces the yearly step's 0.94 a year, for sensitivity runs). screen_rel_undx
% is calibrated with the HIV transmission multiplier (calibration stage 2: hiv_screen_rel, hiv_infect_mult).
hiv_dx = struct('screen_rel_undx', 0.32, 'p_sym', [0 0 0]);
if isfield(config, 'hiv_screen_rel') && ~isempty(config.hiv_screen_rel)
    hiv_dx.screen_rel_undx = config.hiv_screen_rel;
end
if isfield(config, 'hiv_p_sym3') && ~isempty(config.hiv_p_sym3)
    hiv_dx.p_sym(3) = config.hiv_p_sym3;
end

% HIV-related infection risk multipliers
hiv_sy_rr = 3.21;   % Syphilis
hiv_meth_rr = 1.5;  % Methamphetamine
hiv_peh_rr = 1;     % People experiencing homelessness

% sy_risk_ratios.txt is written by hiv_shellMod.m, after the calibration values and the normalization are applied
