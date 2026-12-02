function summary = DipoleValidation
%DIPOLEVALIDATION Compare the MATLAB FW-H solution with the exact field.
%
%   Analytical benchmark derived from the OpenCFD-FWH dipole tutorial by
%   Keli Zhang et al., arXiv:2312.16263 (2023), MIT licensed. MATLAB port,
%   revised flow case, metrics, and plots: Swamy Kevin Savio, 2025-2026.

    close all;
    cfg = fwh_case_config('dipole');
    projectDir = cfg.projectDir;
    params = fwh_read_control(fullfile(projectDir, 'matlab.control'));
    params.hDipole = cfg.hDipole;
    params.hGradient = cfg.hGradient;

    %% Dense analytical directivity
    phiExact = linspace(0, 2*pi, 361);
    x1 = params.rObs*cos(phiExact);
    x2 = params.rObs*sin(phiExact);
    x3 = zeros(size(phiExact));
    tExact = linspace(params.duration/params.nTime, ...
                      params.duration, params.nTime);
    pExact = dipole_pressure(x1, x2, x3, tExact, params);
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
        pe = squeeze(dipole_pressure(params.rObs*cos(phiFwh(j)), ...
            params.rObs*sin(phiFwh(j)), 0, tj, params));
        metric = fwh_validation_metrics(tj, pj, pe, params.f);
        rmsFwh(j) = metric.rmsNumerical;
        rmsReference(j) = metric.rmsAnalytical;
        relativeL2(j) = metric.relativeL2;
        phaseError(j) = metric.phaseErrorDeg;
    end

    %% Time history at a configured, reproducible observer
    [~, observerIndex] = min(abs(wrap_to_pi(phiFwh-deg2rad(cfg.observerDeg))));
    good = isfinite(tFwh(observerIndex,:)) & isfinite(pFwh(observerIndex,:));
    tHistory = tFwh(observerIndex,good);
    pHistory = pFwh(observerIndex,good);
    pReference = squeeze(dipole_pressure( ...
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

function p = dipole_pressure(x1, x2, x3, t, q)
    hD = q.hDipole;
    hV = q.hGradient;
    phiD = dipole_potential(x1, x2, x3, t, q, hD);
    phiXp = dipole_potential(x1+hV, x2, x3, t, q, hD);
    phiXm = dipole_potential(x1-hV, x2, x3, t, q, hD);
    phiYp = dipole_potential(x1, x2+hV, x3, t, q, hD);
    phiYm = dipole_potential(x1, x2-hV, x3, t, q, hD);
    u = (phiXp-phiXm)/(2*hV);
    v = (phiYp-phiYm)/(2*hV);
    p = real(-q.rho0*(1i*q.omega*phiD + q.c0*(q.M1*u+q.M2*v)));
end

function phiD = dipole_potential(x1, x2, x3, t, q, h)
    phiD = q.A*(monopole_green(x1,x2+h,x3,t,q) - ...
                monopole_green(x1,x2-h,x3,t,q))/(2*h);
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
    fprintf('\nDipole validation summary\n');
    fprintf('  Median observer relative L2 error : %.3f %%\n', ...
        100*summary.medianRelativeL2);
    fprintf('  Maximum observer relative L2 error: %.3f %%\n', ...
        100*summary.maxRelativeL2);
    fprintf('  Maximum absolute phase error      : %.3f deg\n', ...
        summary.maxAbsPhaseErrorDeg);
    fprintf('  Selected-observer RMS ratio       : %.6f\n\n', ...
        selected.rmsNumerical/selected.rmsAnalytical);
end
