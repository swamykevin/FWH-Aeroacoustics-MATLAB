function summaries = run_all_cases
%RUN_ALL_CASES Run the monopole, dipole, and quadrupole workflows.
%
%   This writes several thousand ASCII snapshots and may take substantial
%   time and disk space. Use run_case for a single benchmark.

    setup_project;
    caseNames = {'monopole', 'dipole', 'quadrupole'};
    summaries = repmat(run_case(caseNames{1}), numel(caseNames), 1);
    for k = 2:numel(caseNames)
        summaries(k) = run_case(caseNames{k});
    end
end
