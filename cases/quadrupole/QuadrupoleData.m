function QuadrupoleData
%QUADRUPOLEDATA Generate a compact Q11=-Q22 manufactured FW-H dataset.
%
%   The surface-data interface and propagation solver are derived from the
%   OpenCFD-FWH Fortran 90 code by Keli Zhang et al. (arXiv:2312.16263,
%   2023; https://github.com/Z-K-L/OpenCFD-FWH, MIT license).
%
%   This quadrupole benchmark is an extension by Swamy Kevin Savio. It tests
%   whether the thickness and loading surface terms reconstruct a prescribed
%   quadrupolar field crossing a permeable surface. It does NOT implement or
%   validate an explicit Lighthill/FW-H volume-quadrupole integral.
%   See NOTICE, LICENSE, and CITATION.cff for complete attribution.

    close all;
    format compact;
    timer = tic;

    cfg = fwh_case_config('quadrupole');
    fprintf('Generating revised quadrupole benchmark (%s).\n', cfg.projectName);

    %% Permeable FW-H sphere and time grid
    theta = linspace(pi/(2*cfg.nTheta), ...
                     pi-pi/(2*cfg.nTheta), cfg.nTheta);
    phi = linspace(pi/cfg.nPhi, 2*pi-pi/cfg.nPhi, cfg.nPhi);
    [PHI, THETA] = meshgrid(phi, theta);
    X1 = cfg.rFwh*sin(THETA).*cos(PHI);
    X2 = cfg.rFwh*sin(THETA).*sin(PHI);
    X3 = cfg.rFwh*cos(THETA);
    t = linspace(cfg.duration/cfg.nTime, cfg.duration, cfg.nTime);

    %% Manufactured quadrupole field and acoustic variables
    hQ = cfg.hSecond;
    hV = cfg.hGradient;
    phiQ = quadrupole_potential(X1, X2, X3, t, cfg, hQ);
    u = real((quadrupole_potential(X1+hV, X2, X3, t, cfg, hQ) - ...
              quadrupole_potential(X1-hV, X2, X3, t, cfg, hQ))/(2*hV));
    v = real((quadrupole_potential(X1, X2+hV, X3, t, cfg, hQ) - ...
              quadrupole_potential(X1, X2-hV, X3, t, cfg, hQ))/(2*hV));
    w = real((quadrupole_potential(X1, X2, X3+hV, t, cfg, hQ) - ...
              quadrupole_potential(X1, X2, X3-hV, t, cfg, hQ))/(2*hV));

    p = -cfg.rho0*cfg.c0*(cfg.M1*u + cfg.M2*v) + ...
        real(-cfg.rho0*1i*cfg.omega*phiQ);
    rho = p/cfg.c0^2;

    outDir = cfg.projectDir;
    fwh_write_case_files(cfg, t, X1, X2, X3, u, v, w, p, rho, outDir);
    fprintf('Quadrupole dataset complete in %.2f s: %s\n', ...
        toc(timer), outDir);
end

function phiQ = quadrupole_potential(x1, x2, x3, t, cfg, h)
    G0 = monopole_green(x1, x2, x3, t, cfg);
    Gxp = monopole_green(x1+h, x2, x3, t, cfg);
    Gxm = monopole_green(x1-h, x2, x3, t, cfg);
    Gyp = monopole_green(x1, x2+h, x3, t, cfg);
    Gym = monopole_green(x1, x2-h, x3, t, cfg);
    phiQ = cfg.amplitude*((Gxp-2*G0+Gxm)-(Gyp-2*G0+Gym))/h^2;
end

function G = monopole_green(x1, x2, x3, t, cfg)
    beta2 = 1-cfg.M0^2;
    Mx = cfg.M1*x1 + cfg.M2*x2;
    Rs = sqrt(Mx.^2 + beta2*(x1.^2+x2.^2+x3.^2));
    R = (-Mx+Rs)/beta2;
    spatialSize = size(Rs);
    G = 1./(4*pi*reshape(Rs,[spatialSize,1])) .* ...
        exp(1i*cfg.omega*(reshape(t,1,1,[]) - ...
        reshape(R,[spatialSize,1])/cfg.c0));
end
