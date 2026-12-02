function repoRoot = setup_project
%SETUP_PROJECT Add the organized source and benchmark folders to MATLAB.
%
%   Run this once after cloning or opening the repository. Generated output
%   folders are intentionally excluded from the MATLAB search path.

    repoRoot = fileparts(mfilename('fullpath'));
    addpath(repoRoot);
    addpath(genpath(fullfile(repoRoot, 'src')));
    addpath(genpath(fullfile(repoRoot, 'cases')));
    addpath(fullfile(repoRoot, 'tests'));

    fprintf('OpenCFD-FWH MATLAB paths configured: %s\n', repoRoot);
end
