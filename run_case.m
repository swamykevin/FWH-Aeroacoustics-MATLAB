function summary = run_case(caseName)
%RUN_CASE Generate, solve, and validate one FW-H benchmark.
%
%   SUMMARY = RUN_CASE('monopole') runs the complete three-stage workflow.

    setup_project;
    caseName = validatestring(lower(char(caseName)), ...
        {'monopole', 'dipole', 'quadrupole'});
    functionStem = [upper(caseName(1)) caseName(2:end)];

    fprintf('\n=== %s: data generation ===\n', functionStem);
    feval([functionStem 'Data']);

    fprintf('\n=== %s: FW-H propagation ===\n', functionStem);
    FWH_Solver(caseName);

    fprintf('\n=== %s: analytical validation ===\n', functionStem);
    summary = feval([functionStem 'Validation']);
end
