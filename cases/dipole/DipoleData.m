function DipoleData
%DIPOLEDATA Generate a convected transverse-dipole FW-H dataset.
%
%   Derived from the OpenCFD-FWH Fortran 90 solver and dipole tutorial:
%   K. Zhang et al., arXiv:2312.16263, 2023.
%   Original software: https://github.com/Z-K-L/OpenCFD-FWH (MIT).
%   MATLAB port and revised benchmark: Swamy Kevin Savio, 2025-2026.
%   See NOTICE, LICENSE, and CITATION.cff for complete attribution.

    close all;
    format compact;
    timer = tic;

    cfg = fwh_case_config('dipole');
    fprintf('Generating revised dipole benchmark (%s).\n', cfg.projectName);

    %% Permeable FW-H sphere and time grid
    theta = linspace(pi/(2*cfg.nTheta), ...
                     pi-pi/(2*cfg.nTheta), cfg.nTheta);
    phi = linspace(pi/cfg.nPhi, 2*pi-pi/cfg.nPhi, cfg.nPhi);
    [PHI, THETA] = meshgrid(phi, theta);
    X1 = cfg.rFwh*sin(THETA).*cos(PHI);
    X2 = cfg.rFwh*sin(THETA).*sin(PHI);
    X3 = cfg.rFwh*cos(THETA);
    t = linspace(cfg.duration/cfg.nTime, cfg.duration, cfg.nTime);

    %% Transverse dipole potential and gradient
    % The dipole axis is x2. An inner central difference forms dG/dx2;
    % an outer central difference forms the acoustic velocity gradient.
    hD = cfg.hDipole;
    hV = cfg.hGradient;
    phiDipole = dipole_potential(X1, X2, X3, t, cfg, hD);
    u = real((dipole_potential(X1+hV, X2, X3, t, cfg, hD) - ...
              dipole_potential(X1-hV, X2, X3, t, cfg, hD))/(2*hV));
    v = real((dipole_potential(X1, X2+hV, X3, t, cfg, hD) - ...
              dipole_potential(X1, X2-hV, X3, t, cfg, hD))/(2*hV));
    w = real((dipole_potential(X1, X2, X3+hV, t, cfg, hD) - ...
              dipole_potential(X1, X2, X3-hV, t, cfg, hD))/(2*hV));

    % Harmonic time differentiation avoids a slow pointwise gradient loop.
    pConvective = -cfg.rho0*cfg.c0*(cfg.M1*u + cfg.M2*v);
    pUnsteady = real(-cfg.rho0*1i*cfg.omega*phiDipole);
    p = pConvective + pUnsteady;
    rho = p/cfg.c0^2;

    outDir = cfg.projectDir;
    fwh_write_case_files(cfg, t, X1, X2, X3, u, v, w, p, rho, outDir);
    fprintf('Dipole dataset complete in %.2f s: %s\n', toc(timer), outDir);
end

function phiD = dipole_potential(x1, x2, x3, t, cfg, h)
    plus = monopole_green(x1, x2+h, x3, t, cfg);
    minus = monopole_green(x1, x2-h, x3, t, cfg);
    phiD = cfg.amplitude*(plus-minus)/(2*h);
end

function G = monopole_green(x1, x2, x3, t, cfg)
    beta2 = 1-cfg.M0^2;
    Mx = cfg.M1*x1 + cfg.M2*x2;
    Rs = sqrt(Mx.^2 + beta2*(x1.^2+x2.^2+x3.^2));
    R = (-Mx+Rs)/beta2;
    spatialSize = size(Rs);
    G = 1./(4*pi*reshape(Rs, [spatialSize, 1])) .* ...
        exp(1i*cfg.omega*(reshape(t,1,1,[]) - ...
        reshape(R,[spatialSize,1])/cfg.c0));
end
