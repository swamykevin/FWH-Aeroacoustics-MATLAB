function cfg = fwh_case_config(caseName)
%FWH_CASE_CONFIG Return the benchmark definition for an acoustic source.
%
%   CFG = FWH_CASE_CONFIG(CASENAME) returns one of the deliberately revised
%   air-flow cases: 'monopole', 'dipole', or 'quadrupole'. Centralising these
%   values keeps data generation, validation, and documentation consistent.
%
%   The monopole and dipole formulations are derived from the OpenCFD-FWH
%   tutorials by Keli Zhang et al. The quadrupole is a manufactured-field
%   extension in this MATLAB port. See NOTICE and CITATION.cff.

    arguments
        caseName (1,:) char
    end

    caseName = validatestring(lower(caseName), ...
        {'monopole', 'dipole', 'quadrupole'});

    % Shared dry-air and discretisation properties.
    cfg.caseName    = caseName;
    cfg.projectName = ['FWH-' caseName];
    cfg.repoRoot    = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    cfg.outputRoot  = fullfile(cfg.repoRoot, 'outputs');
    cfg.projectDir  = fullfile(cfg.outputRoot, cfg.projectName);
    cfg.c0          = 343.0;       % Speed of sound [m/s]
    cfg.rho0        = 1.225;       % Ambient density [kg/m^3]
    cfg.nTime       = 1000;
    cfg.duration    = 1.0;         % Physical sampling duration [s]
    cfg.nTheta      = 18;
    cfg.nPhi        = 36;
    cfg.lengthScale = 1.0;         % Nondimensional reference length [m]
    cfg.nThreads    = 12;          % Retained for control-file compatibility

    switch caseName
        case 'monopole'
            cfg.M0            = 0.18;
            cfg.AoADeg        = 22.0;
            cfg.amplitude     = 0.75;
            cfg.frequency     = 14.0;    % [Hz]
            cfg.rFwh          = 2.5;     % [m]
            cfg.rObs          = 60.0;    % [m]
            cfg.nObs          = 48;
            cfg.hGradient     = 5.0e-4;  % [m]
            cfg.observerDeg   = 210.0;

        case 'dipole'
            cfg.M0            = 0.28;
            cfg.AoADeg        = -17.0;
            cfg.amplitude     = 0.90;
            cfg.frequency     = 11.0;    % [Hz]
            cfg.rFwh          = 3.0;     % [m]
            cfg.rObs          = 75.0;    % [m]
            cfg.nObs          = 48;
            cfg.hDipole       = 1.0e-3;  % [m]
            cfg.hGradient     = 1.0e-3;  % [m]
            cfg.observerDeg   = 270.0;

        case 'quadrupole'
            cfg.M0            = 0.22;
            cfg.AoADeg        = 33.0;
            cfg.amplitude     = 2.00;
            cfg.frequency     = 9.0;     % [Hz]
            cfg.rFwh          = 3.5;     % [m]
            cfg.rObs          = 80.0;    % [m]
            cfg.nObs          = 72;
            cfg.hSecond       = 5.0e-3;  % Inner second derivative [m]
            cfg.hGradient     = 5.0e-3;  % Outer gradient [m]
            cfg.observerDeg   = 90.0;
    end

    cfg.omega = 2*pi*cfg.frequency;
    cfg.U0    = cfg.M0*cfg.c0;
    cfg.AoA   = deg2rad(cfg.AoADeg);
    cfg.M1    = cfg.M0*cos(cfg.AoA);
    cfg.M2    = cfg.M0*sin(cfg.AoA);

    assert(cfg.M0 > 0 && cfg.M0 < 1, ...
        'The supplied FW-H formulation requires 0 < M0 < 1.');
    assert(cfg.nTime >= 3, ...
        'At least three frames are required by the time derivatives.');
end
