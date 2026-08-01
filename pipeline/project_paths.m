function paths = project_paths()
%PROJECT_PATHS Absolute locations for source, inputs, and generated outputs.

    paths.pipeline = fileparts(mfilename('fullpath'));
    paths.root = fileparts(paths.pipeline);

    paths.src = fullfile(paths.pipeline, 'src');
    paths.simulation = fullfile(paths.pipeline, 'simulation');
    paths.calibration = fullfile(paths.pipeline, 'calibration');
    paths.initialPopulationCreation = fullfile(paths.pipeline, 'initial_population_creation');
    paths.initialPopulationWorkflow = paths.initialPopulationCreation;
    paths.analysis = fullfile(paths.root, 'analysis');

    paths.data = fullfile(paths.root, 'data');
    paths.inputs = fullfile(paths.data, 'inputs');
    paths.modelInputs = fullfile(paths.inputs, 'model');
    paths.transitionInputs = fullfile(paths.inputs, 'transitions');
    paths.calibrationTargets = fullfile(paths.inputs, 'calibration_targets');
    paths.calibrationInputs = paths.calibrationTargets;
    paths.legacyMixingInputs = fullfile(paths.root, 'archive', 'legacy_input_scripts', 'mixing');
    paths.mixingInputs = paths.legacyMixingInputs;
    paths.initialPopulationInputs = fullfile(paths.inputs, 'initial_population');
    paths.derivedInitialPopulations = fullfile(paths.data, 'derived', 'initial_population');

    results_override = getenv('SYPHILIS_RESULTS_ROOT');
    if isempty(results_override)
        paths.results = fullfile(paths.root, 'results');
    else
        paths.results = results_override;
    end
    paths.runs = fullfile(paths.results, 'runs');
    paths.calibrationResults = fullfile(paths.results, 'calibration');
    paths.calibrationPlotResults = fullfile(paths.calibrationResults, 'plots');
    paths.processedResults = fullfile(paths.results, 'processed');
    paths.analysisResults = paths.processedResults;
    paths.scenarioReasonsResults = fullfile(paths.processedResults, 'scenario_reasons');
    paths.scenarioComparisonResults = fullfile(paths.processedResults, 'scenario_comparisons');
    paths.figures = paths.scenarioComparisonResults;
    paths.archiveResults = fullfile(paths.root, 'archive', 'archived_results');

    paths.inputWorkbook = fullfile(paths.modelInputs, 'Inputs_all_v63_Base_Case.xlsx');
    paths.tallyInfoFile = fullfile(paths.modelInputs, 'tally_info.csv');
    paths.defaultInitialPopulation = fullfile(paths.initialPopulationInputs, 'init_pop_950.csv');
    paths.baseInitialPopulation = fullfile(paths.initialPopulationInputs, 'init_pop_April_updated.csv');
    paths.calibrationMonthly = fullfile(paths.calibrationInputs, 'calibration_sy_aware_monthly.csv');
    paths.calibrationYearly = fullfile(paths.calibrationInputs, 'calibration_sy_aware.csv');
end
