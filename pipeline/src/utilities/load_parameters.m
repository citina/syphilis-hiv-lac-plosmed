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
infectCalib = readmatrix(config.inputWorkbook, 'Sheet', 'InfectCalib');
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
doxypep_off_path = filePaths{28};
sy_trt_complete_path = filePaths{29};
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
sy_risk_ratios.dp_onprep = 0.13;    % DoxyPEP
sy_risk_ratios.dp_offprep = 0.23;    % DoxyPEP
sy_risk_ratios.dp_adh = 0.785;   % DoxyPEP adherence
sy_risk_ratios.est = 1.5;
sy_risk_ratios.meth = 1;

% HIV-related infection risk multipliers
hiv_sy_rr = 3.21;   % Syphilis
hiv_meth_rr = 1.5;  % Methamphetamine
hiv_peh_rr = 1;     % People experiencing homelessness

% Save risk ratios to file if it doesn't exist
risk_ratios_file = fullfile(testVersionPath, 'sy_risk_ratios.txt');
if ~exist(risk_ratios_file, 'file')
    fid = fopen(risk_ratios_file, 'w');
    fprintf(fid, 'Syphilis Risk Ratios\n');
    fprintf(fid, '===================\n\n');
    fprintf(fid, 'Age 15-24: %.2f\n', sy_risk_ratios.age1524);
    fprintf(fid, 'Age 25-34: %.2f\n', sy_risk_ratios.age2534);
    fprintf(fid, 'Age 35-44: %.2f\n', sy_risk_ratios.age3544);
    fprintf(fid, 'Age 45+: %.2f\n', sy_risk_ratios.age45);
    fprintf(fid, 'Race Multipliers: [%.2f %.2f %.2f]\n', sy_risk_ratios.race);
    fprintf(fid, 'HIV Multiplier: %.2f\n', sy_risk_ratios.hiv);
    fprintf(fid, 'Meth Multiplier: %.2f\n', sy_risk_ratios.meth);
    fprintf(fid, 'PEH Multiplier: %.2f\n', sy_risk_ratios.peh);
    fprintf(fid, 'DoxyPEP Multiplier: %.2f\n', sy_risk_ratios.dp_onprep);
    fprintf(fid, 'DoxyPEP Multiplier: %.2f\n', sy_risk_ratios.dp_offprep);
    fprintf(fid, 'DoxyPEP Adherence: %.2f\n', sy_risk_ratios.dp_adh);
    fprintf(fid, 'Established Patients Multiplier: %.2f\n', sy_risk_ratios.est);
    fclose(fid);
    fprintf('Saved sy_risk_ratios to %s\n', risk_ratios_file);
end
