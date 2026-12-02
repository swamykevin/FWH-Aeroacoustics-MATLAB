function summary = QuadrupoleValidation
%QUADRUPOLEVALIDATION Validate a manufactured Q11=-Q22 acoustic field.
%
%   The propagation solver is a MATLAB port of OpenCFD-FWH by Keli Zhang
%   et al. (arXiv:2312.16263, 2023; MIT). This manufactured quadrupole case,
%   its metrics, and plot design are extensions by Swamy Kevin Savio.
%
%   Passing this test validates reconstruction by permeable-surface
%   thickness and loading terms. It does not validate a volume-source term.

    close all;
    cfg = fwh_case_config('quadrupole');
    projectDir = cfg.projectDir;
    params = fwh_read_control(fullfile(projectDir, 'matlab.control'));
    params.hSecond = cfg.hSecond;
    params.hGradient = cfg.hGradient;

    %% Dense analytical directivity
    phiExact = linspace(0, 2*pi, 361);
    x1 = params.rObs*cos(phiExact);
    x2 = params.rObs*sin(phiExact);
    x3 = zeros(size(phiExact));
    tExact = linspace(params.duration/params.nTime, ...
                      params.duration, params.nTime);
    pExact = quadrupole_pressure(x1, x2, x3, tExact, params);
    rmsExact = squeeze(sqrt(mean(pExact.^2, 3)));

    %% FW-H observer histories and error metrics
    [tFwh, pFwh] = fwh_load_results(fullfile(projectDir, 'FWH_result'), ...
        params.nObs, params.rho0, params.U0);
    phiFwh = linspace(2*pi/params.nObs, 2*pi, params.nObs);
    rmsFwh = nan(params.nObs,1);
    rmsReference = nan(params.nObs,1);
    relativeL2 = nan(params.nObs,1);
    phaseError = nan(params.nObs,1);

    for j = 1:params.nObs
        good = isfinite(tFwh(j,:)) & isfinite(pFwh(j,:));
        tj = tFwh(j,good);
        pj = pFwh(j,good);
        pe = squeeze(quadrupole_pressure(params.rObs*cos(phiFwh(j)), ...
            params.rObs*sin(phiFwh(j)), 0, tj, params));
        metric = fwh_validation_metrics(tj, pj, pe, params.f);
        rmsFwh(j) = metric.rmsNumerical;
        rmsReference(j) = metric.rmsAnalytical;
        relativeL2(j) = metric.relativeL2;
        phaseError(j) = metric.phaseErrorDeg;
    end

    %% Time history away from a quadrupole node
    [~, observerIndex] = min(abs(wrap_to_pi(phiFwh-deg2rad(cfg.observerDeg))));
    good = isfinite(tFwh(observerIndex,:)) & isfinite(pFwh(observerIndex,:));
    tHistory = tFwh(observerIndex,good);
    pHistory = pFwh(observerIndex,good);
    pReference = squeeze(quadrupole_pressure( ...
        params.rObs*cos(phiFwh(observerIndex)), ...
        params.rObs*sin(phiFwh(observerIndex)), 0, tHistory, params));
    selectedMetric = fwh_validation_metrics( ...
        tHistory, pHistory, pReference, params.f);

    cfg.observerDeg = rad2deg(phiFwh(observerIndex));
    fwh_plot_validation(phiExact, rmsExact, phiFwh, rmsFwh, ...
        tHistory, pReference, tHistory, pHistory, cfg, selectedMetric);

    summary.caseName = cfg.caseName;
    active = rmsReference > 0.01*max(rmsReference, [], 'omitnan');
    summary.medianRelativeL2 = median(relativeL2(active), 'omitnan');
    summary.maxRelativeL2 = max(relativeL2(active), [], 'omitnan');
    summary.maxAbsPhaseErrorDeg = max(abs(phaseError(active)), [], 'omitnan');
    print_summary(summary, selectedMetric);
end

function p = quadrupole_pressure(x1, x2, x3, t, q)
    hQ = q.hSecond;
    hV = q.hGradient;
    phiQ = quadrupole_potential(x1, x2, x3, t, q, hQ);
    phiXp = quadrupole_potential(x1+hV, x2, x3, t, q, hQ);
    phiXm = quadrupole_potential(x1-hV, x2, x3, t, q, hQ);
    phiYp = quadrupole_potential(x1, x2+hV, x3, t, q, hQ);
    phiYm = quadrupole_potential(x1, x2-hV, x3, t, q, hQ);
    u = (phiXp-phiXm)/(2*hV);
    v = (phiYp-phiYm)/(2*hV);
    p = real(-q.rho0*(1i*q.omega*phiQ + q.c0*(q.M1*u+q.M2*v)));
end

function phiQ = quadrupole_potential(x1, x2, x3, t, q, h)
    G0 = monopole_green(x1, x2, x3, t, q);
    Gxp = monopole_green(x1+h, x2, x3, t, q);
    Gxm = monopole_green(x1-h, x2, x3, t, q);
    Gyp = monopole_green(x1, x2+h, x3, t, q);
    Gym = monopole_green(x1, x2-h, x3, t, q);
    phiQ = q.A*((Gxp-2*G0+Gxm)-(Gyp-2*G0+Gym))/h^2;
end

function G = monopole_green(x1, x2, x3, t, q)
    beta2 = 1-q.M0^2;
    Mx = q.M1*x1 + q.M2*x2;
    Rs = sqrt(Mx.^2 + beta2*(x1.^2+x2.^2+x3.^2));
    R = (-Mx+Rs)/beta2;
    spatialSize = size(Rs);
    G = 1./(4*pi*reshape(Rs,[spatialSize,1])) .* ...
        exp(1i*q.omega*(reshape(t,1,1,[]) - ...
        reshape(R,[spatialSize,1])/q.c0));
end

function angle = wrap_to_pi(angle)
    angle = mod(angle+pi, 2*pi)-pi;
end

function print_summary(summary, selected)
    fprintf('\nQuadrupole validation summary\n');
    fprintf('  Median observer relative L2 error : %.3f %%\n', ...
        100*summary.medianRelativeL2);
    fprintf('  Maximum observer relative L2 error: %.3f %%\n', ...
        100*summary.maxRelativeL2);
    fprintf('  Maximum absolute phase error      : %.3f deg\n', ...
        summary.maxAbsPhaseErrorDeg);
    fprintf('  Selected-observer RMS ratio       : %.6f\n\n', ...
        selected.rmsNumerical/selected.rmsAnalytical);
end
