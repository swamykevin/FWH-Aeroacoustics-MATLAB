function params = fwh_read_control(controlFile)
%FWH_READ_CONTROL Read physical parameters written by a data generator.

    assert(isfile(controlFile), 'Control file not found: %s', controlFile);
    data = importdata(controlFile);
    assert(isnumeric(data) && numel(data) >= 10, ...
        'Invalid matlab.control file: %s', controlFile);

    params.c0        = data(1);
    params.M0        = data(2);
    params.rho0      = data(3);
    params.AoADeg    = data(4);
    params.AoA       = deg2rad(data(4));
    params.A         = data(5);
    params.f         = data(6);
    params.omega     = 2*pi*params.f;
    params.nTime     = round(data(7));
    params.rFwh      = data(8);
    params.rObs      = data(9);
    params.nObs      = round(data(10));
    if numel(data) >= 11
        params.duration = data(11);
    else
        params.duration = 2.5; % Backward compatibility with legacy datasets.
        warning('Legacy control file: assuming a 2.5 s duration.');
    end

    params.M1 = params.M0*cos(params.AoA);
    params.M2 = params.M0*sin(params.AoA);
    params.U0 = params.M0*params.c0;

    fprintf(['Loaded %s: c0=%.1f m/s, M=%.3f, rho0=%.4f kg/m^3, ', ...
             'AoA=%.1f deg, f=%.1f Hz\n'], controlFile, params.c0, ...
             params.M0, params.rho0, params.AoADeg, params.f);
end
