function fwh_plot_validation(phiExact, rmsExact, phiFwh, rmsFwh, ...
    tExact, pExact, tFwh, pFwh, cfg, metrics)
%FWH_PLOT_VALIDATION Create and export publication-style PNG validation plots.

    navy   = [0.090, 0.286, 0.430];
    orange = [0.850, 0.325, 0.098];
    grey   = [0.30, 0.33, 0.36];
    figureDir = fullfile(cfg.projectDir, 'figures');
    if ~isfolder(figureDir), mkdir(figureDir); end

    directivityFigure = figure('Color', 'w', ...
        'Name', [title_case(cfg.caseName) ' directivity'], ...
        'Position', [100 100 760 640]);
    axPolar = polaraxes(directivityFigure);
    hold(axPolar, 'on');
    polarplot(axPolar, phiExact, rmsExact, '-', ...
        'Color', navy, 'LineWidth', 2.5, ...
        'DisplayName', 'Analytical field');
    polarplot(axPolar, phiFwh, rmsFwh, 'o', ...
        'Color', orange, 'MarkerFaceColor', orange, ...
        'MarkerEdgeColor', 'w', 'MarkerSize', 6, ...
        'LineStyle', 'none', 'DisplayName', 'MATLAB FW-H');
    axPolar.ThetaZeroLocation = 'right';
    axPolar.ThetaDir = 'counterclockwise';
    axPolar.FontName = 'Helvetica';
    axPolar.FontSize = 11;
    axPolar.LineWidth = 1.0;
    axPolar.GridAlpha = 0.25;
    axPolar.RColor = grey;
    axPolar.ThetaColor = grey;
    radialMax = max([rmsExact(:); rmsFwh(:)], [], 'omitnan');
    if isfinite(radialMax) && radialMax > 0
        rlim(axPolar, [0, 1.08*radialMax]);
    end
    title(axPolar, sprintf('%s RMS directivity | M = %.2f, AoA = %.0f^\\circ, f = %.0f Hz', ...
        title_case(cfg.caseName), cfg.M0, cfg.AoADeg, cfg.frequency), ...
        'FontWeight', 'bold', 'FontSize', 13);
    legend(axPolar, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
        'Box', 'off');
    export_figure(directivityFigure, figureDir, ...
        [cfg.caseName '_directivity']);

    historyFigure = figure('Color', 'w', ...
        'Name', [title_case(cfg.caseName) ' time history'], ...
        'Position', [160 140 920 500]);
    ax = axes(historyFigure);
    hold(ax, 'on');
    plot(ax, tExact, pExact, '-', 'Color', navy, 'LineWidth', 2.2, ...
        'DisplayName', 'Analytical field');
    markerStep = max(1, floor(numel(tFwh)/65));
    plot(ax, tFwh, pFwh, '-', 'Color', orange, 'LineWidth', 1.2, ...
        'Marker', 'o', 'MarkerIndices', 1:markerStep:numel(tFwh), ...
        'MarkerSize', 4.5, 'MarkerFaceColor', 'w', ...
        'DisplayName', 'MATLAB FW-H');
    xlabel(ax, 'Physical time, t [s]');
    ylabel(ax, 'Acoustic pressure, p'' [Pa]');
    title(ax, sprintf(['Observer %.0f^\\circ | relative L_2 error %.2f%% | ', ...
        'phase error %.2f^\\circ'], cfg.observerDeg, ...
        100*metrics.relativeL2, metrics.phaseErrorDeg), ...
        'FontWeight', 'bold', 'FontSize', 13);
    legend(ax, 'Location', 'best', 'Box', 'off');
    grid(ax, 'on');
    box(ax, 'on');
    ax.GridAlpha = 0.18;
    ax.MinorGridAlpha = 0.10;
    ax.FontName = 'Helvetica';
    ax.FontSize = 11;
    ax.LineWidth = 1.0;
    axis(ax, 'tight');
    export_figure(historyFigure, figureDir, ...
        [cfg.caseName '_time_history']);
end

function export_figure(fig, folder, stem)
    pngFile = fullfile(folder, [stem '.png']);
    if exist('exportgraphics', 'file') == 2
        exportgraphics(fig, pngFile, 'Resolution', 300);
    else
        saveas(fig, pngFile);
    end
end

function text = title_case(text)
    text(1) = upper(text(1));
end
