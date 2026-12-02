function MonopoleData
%MONOPOLEDATA Generate a convected monopole permeable-surface dataset.
%
%   Derived from the OpenCFD-FWH Fortran 90 solver and monopole tutorial:
%   K. Zhang et al., arXiv:2312.16263, 2023.
%   Original software: https://github.com/Z-K-L/OpenCFD-FWH (MIT).
%   MATLAB port and revised benchmark: Swamy Kevin Savio, 2025-2026.
%   See NOTICE, LICENSE, and CITATION.cff for complete attribution.

    close all;
    format compact;
    timer = tic;

    cfg = fwh_case_config('monopole');
    fprintf('Generating revised monopole benchmark (%s).\n', cfg.projectName);

    %% Permeable FW-H sphere and time grid
    theta = linspace(pi/(2*cfg.nTheta), ...
                     pi-pi/(2*cfg.nTheta), cfg.nTheta);
    phi = linspace(pi/cfg.nPhi, 2*pi-pi/cfg.nPhi, cfg.nPhi);
    [PHI, THETA] = meshgrid(phi, theta);
    X1 = cfg.rFwh*sin(THETA).*cos(PHI);
    X2 = cfg.rFwh*sin(THETA).*sin(PHI);
    X3 = cfg.rFwh*cos(THETA);
    t = linspace(cfg.duration/cfg.nTime, cfg.duration, cfg.nTime);

    %% Convected Green function and spatial derivatives
    h = cfg.hGradient;
    [Rs0, R0] = convected_radius(X1, X2, X3, cfg);
    [RsXp, RXp] = convected_radius(X1+h, X2, X3, cfg);
    [RsXm, RXm] = convected_radius(X1-h, X2, X3, cfg);
    [RsYp, RYp] = convected_radius(X1, X2+h, X3, cfg);
    [RsYm, RYm] = convected_radius(X1, X2-h, X3, cfg);
    [RsZp, RZp] = convected_radius(X1, X2, X3+h, cfg);
    [RsZm, RZm] = convected_radius(X1, X2, X3-h, cfg);

    phi0 = green_potential(Rs0, R0, t, cfg);
    u = real((green_potential(RsXp, RXp, t, cfg) - ...
              green_potential(RsXm, RXm, t, cfg))/(2*h));
    v = real((green_potential(RsYp, RYp, t, cfg) - ...
              green_potential(RsYm, RYm, t, cfg))/(2*h));
    w = real((green_potential(RsZp, RZp, t, cfg) - ...
              green_potential(RsZm, RZm, t, cfg))/(2*h));

    % Linearised pressure: p' = -rho0*(partial(phi)/partial(t)+U.grad(phi)).
    pConvective = -cfg.rho0*cfg.c0*(cfg.M1*u + cfg.M2*v);
    pUnsteady = real(-cfg.rho0*1i*cfg.omega*phi0);
    p = pConvective + pUnsteady;
    rho = p/cfg.c0^2;

    outDir = cfg.projectDir;
    fwh_write_case_files(cfg, t, X1, X2, X3, u, v, w, p, rho, outDir);
    fprintf('Monopole dataset complete in %.2f s: %s\n', toc(timer), outDir);
end

function [Rs, R] = convected_radius(x1, x2, x3, cfg)
    beta2 = 1-cfg.M0^2;
    Mx = cfg.M1*x1 + cfg.M2*x2;
    Rs = sqrt(Mx.^2 + beta2*(x1.^2+x2.^2+x3.^2));
    R = (-Mx+Rs)/beta2;
end

function potential = green_potential(Rs, R, t, cfg)
    spatialSize = size(Rs);
    Rs3 = reshape(Rs, [spatialSize, 1]);
    R3 = reshape(R, [spatialSize, 1]);
    t3 = reshape(t, 1, 1, []);
    potential = cfg.amplitude./(4*pi*Rs3) .* ...
        exp(1i*cfg.omega*(t3-R3/cfg.c0));
end
