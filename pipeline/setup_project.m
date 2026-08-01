function paths = setup_project()
%SETUP_PROJECT Add executable MATLAB source folders to the path.

    paths = project_paths();
    addpath(paths.pipeline);
    addpath(fullfile(paths.src, 'model'));
    addpath(fullfile(paths.src, 'infection'));
    addpath(fullfile(paths.src, 'transitions'));
    addpath(fullfile(paths.src, 'utilities'));
    addpath(paths.calibration);
    addpath(paths.initialPopulationCreation);
    addpath(paths.simulation);
end
