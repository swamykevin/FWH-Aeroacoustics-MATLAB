function metrics = fwh_validation_metrics(t, numerical, analytical, frequency)
%FWH_VALIDATION_METRICS Compute amplitude, waveform, and phase errors.

    t = t(:);
    numerical = numerical(:);
    analytical = analytical(:);
    good = isfinite(t) & isfinite(numerical) & isfinite(analytical);
    t = t(good);
    numerical = numerical(good);
    analytical = analytical(good);

    period = 1/frequency;
    if numel(t) > 4 && (t(end)-t(1)) > 2.5*period
        keep = t >= t(1)+period & t <= t(end)-period;
        t = t(keep);
        numerical = numerical(keep);
        analytical = analytical(keep);
    end

    assert(~isempty(t), 'No common finite samples are available for validation.');
    metrics.rmsNumerical = sqrt(mean(numerical.^2));
    metrics.rmsAnalytical = sqrt(mean(analytical.^2));
    metrics.relativeL2 = norm(numerical-analytical) / ...
                         max(norm(analytical), eps);

    kernel = exp(-1i*2*pi*frequency*t);
    cAnalytical = sum(analytical.*kernel);
    cNumerical = sum(numerical.*kernel);
    metrics.phaseErrorDeg = rad2deg(angle(cNumerical/cAnalytical));
end
