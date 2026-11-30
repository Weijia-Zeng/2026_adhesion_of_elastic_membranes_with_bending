clear; clc

%% Fig. 7 | Pull-off force and representative force-displacement curves
scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(scriptDir, 'data', 'micro_data');
outputDir = fullfile(scriptDir, 'results');
if ~isfolder(outputDir)
    mkdir(outputDir);
end

muTokens = ["1e-2", "1e-4"];
curveIndices = [10 16 22];
colorMap = makeSweepColormap();

for muToken = muTokens
    filename = "Rs_0.8_Gamma_0.01_mu_" + muToken + "_xi_t.mat";
    sweep = load(fullfile(dataDir, filename), ...
        'xi_t', 'xi_sigma', 'Fmax_all', 'H', 'F', 'Gamma', 'Rs');
    forceScale = pi * sweep.Gamma^4 * sweep.Rs;
    figureName = "Fig. 7 - mu = " + muToken;

    % Overview: peak force vs. xi_t, colored by log10(xi_sigma).
    fig = figure('Name', figureName + " - overview", 'NumberTitle', 'off', ...
        'Color', 'w', 'Units', 'centimeters', 'Position', [10 10 8 6]);
    ax = axes('Parent', fig);
    hold(ax, 'on');
    x = sweep.xi_t(:).';
    y = sweep.Fmax_all(:).';
    c = log10(sweep.xi_sigma(:).');
    surface(ax, [x; x], [y; y], zeros(2, numel(x)), [c; c], ...
        'FaceColor', 'none', 'EdgeColor', 'interp', ...
        'CDataMapping', 'scaled', 'LineWidth', 1.5);
    view(ax, 2);
    set(ax, 'XScale', 'log', 'Box', 'on');
    colormap(ax, colorMap);
    colorLimit = max(abs(c));
    clim(ax, [-colorLimit colorLimit]);

    % Match each force-displacement curve to its marker in this overview.
    nColors = size(colorMap, 1);
    bins = 1 + floor(nColors * (c(curveIndices) + colorLimit) / (2 * colorLimit));
    curveColors = colorMap(max(1, min(nColors, bins)), :);
    scatter(ax, x(curveIndices), y(curveIndices), 48, curveColors, ...
        'Marker', 'o', 'LineWidth', 1.5);
    cb = colorbar(ax, 'northoutside');
    cb.Label.Interpreter = 'latex';
    cb.Label.String = '$\log_{10}\xi_\sigma$';
    cb.Label.FontSize = 10;
    xlabel(ax, '$\xi_t=\sqrt{\gamma R_s^2/[(1+\alpha)Et^3]}$', 'Interpreter', 'latex');
    ylabel(ax, '$\mathcal{F}_{\mathrm{max}}=F_{\mathrm{max}}/(\pi\gamma R_s)$', ...
        'Interpreter', 'latex');

    % Export the two color-interpolated overviews as white-background rasters.
    exportgraphics(fig, fullfile(outputDir, "Fig_7_mu_" + muToken + "_overview.png"), ...
        'ContentType', 'image', 'Resolution', 600, 'BackgroundColor', 'white');

    % Three force-displacement panels in the same order as the overview markers.
    for j = 1:numel(curveIndices)
        idx = curveIndices(j);
        fig = figure('Name', figureName + " - curve " + string(idx), 'NumberTitle', 'off', ...
            'Color', 'w', 'Units', 'centimeters', 'Position', [10 10 8 3]);
        ax = axes('Parent', fig);
        plot(ax, sweep.H{idx}, sweep.F{idx} / forceScale, ...
            'Color', curveColors(j, :), 'LineWidth', 1.5);
        box(ax, 'on');
        xlabel(ax, '$H=h/R_p$', 'Interpreter', 'latex');
        ylabel(ax, '$\mathcal{F}=F/(\pi\gamma R_s)$', 'Interpreter', 'latex');

        if muToken == "1e-2"
            xlim(ax, [0 0.1]);
            ylim(ax, [0 2]);
        elseif idx == 10
            ylim(ax, [0 1.6]);
            addPullOffInset(ax, scriptDir);
        end
        % At mu = 1e-4, curves 16 and 22 retain automatic limits on both axes.
    end
end

function addPullOffInset(ax, scriptDir)
    % BaseZoom reads parameters.json from the working folder.
    previousDir = cd(scriptDir);
    restoreDir = onCleanup(@() cd(previousDir));
    % Both rectangles use [left bottom width height] in the main axes' data units.
    insetPosition = [0.0012  0.5  0.004  1.0];
    zoomRegion    = [0.0012  0.0  0.001  0.1];
    inset = BaseZoom(ax, insetPosition, zoomRegion);
    inset.run();
    set(inset.subAxes, 'Color', 'white', 'YAxisLocation', 'right', ...
        'XTick', [], 'YTick', []);
end

function map = makeSweepColormap()
    % An odd map length places log10(xi_sigma) = 0 at the central gold anchor.
    positions = [0 0.25 0.45 0.50 0.55 0.75 1].';
    anchors = [35 68 140; 78 144 202; 210 181 104; 250 210 60; ...
               236 154 58; 220 91 70; 137 35 55] / 255;
    n = 257;
    query = linspace(0, 1, n).';
    if exist('rgb2lab', 'file') == 2
        lab = reshape(rgb2lab(reshape(anchors, 1, [], 3)), [], 3);
        values = interp1(positions, lab, query, 'pchip');
        map = reshape(lab2rgb(reshape(values, 1, n, 3)), n, 3);
    else
        map = interp1(positions, anchors, query, 'pchip');
    end
    map = max(0, min(1, map));
end
