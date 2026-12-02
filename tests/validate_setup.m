function validate_setup
%VALIDATE_SETUP Run lightweight repository and configuration checks.

    caseNames = {'monopole', 'dipole', 'quadrupole'};
    signatures = zeros(numel(caseNames), 3);
    for k = 1:numel(caseNames)
        cfg = fwh_case_config(caseNames{k});
        signatures(k,:) = [cfg.M0, cfg.AoADeg, cfg.frequency];
        assert(cfg.nTheta*cfg.nPhi > 0 && cfg.nObs >= 4);
        assert(cfg.duration*cfg.frequency >= 5, ...
            '%s case must contain at least five source periods.', caseNames{k});
    end
    assert(size(unique(signatures, 'rows'), 1) == numel(caseNames), ...
        'Each source case must have a distinct flow/frequency signature.');

    rootDir = fileparts(fileparts(mfilename('fullpath')));
    requiredFiles = {'README.md', 'LICENSE', 'NOTICE', 'CITATION.cff', ...
        fullfile('src', 'solver', 'FWH_Solver.m'), ...
        fullfile('cases', 'monopole', 'MonopoleData.m'), ...
        fullfile('cases', 'dipole', 'DipoleData.m'), ...
        fullfile('cases', 'quadrupole', 'QuadrupoleData.m')};
    for k = 1:numel(requiredFiles)
        assert(isfile(fullfile(rootDir, requiredFiles{k})), ...
            'Required repository file is missing: %s', requiredFiles{k});
    end

    fprintf('Repository setup validated for all three source cases.\n');
end
