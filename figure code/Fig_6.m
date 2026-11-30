clear; clc

%% Fig. 6 | Plate and membrane pull-off curves for two interaction ranges
scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(scriptDir, 'data', 'micro_data');
outputDir = fullfile(scriptDir, 'results');
exportPng = true;                     % Set to false to display the figures only.

muTokens = ["1e-2", "1e-4"];          % Filenames retain scientific notation.
yLimits = [0.8 2.3; 0.5 2.3];         % One row per mu, in the same order.

for k = 1:numel(muTokens)
    muToken = muTokens(k);
    stem = "Rs_0.8_Gamma_0.01_mu_" + muToken;
    membrane = load(fullfile(dataDir, "film_" + stem + "_xi_sigma.mat"), ...
        'xi_sigma', 'Fmax_all', 'lambda_film');
    plate = load(fullfile(dataDir, stem + "_xi_sigma.mat"), ...
        'xi_sigma', 'xi_t', 'Fmax_all');

    fig = figure('Name', sprintf('Fig. 6 - mu = %g', str2double(muToken)), ...
        'NumberTitle', 'off', 'Color', 'w', 'Units', 'centimeters', ...
        'Position', [10 10 8 6]);
    ax = axes(fig);
    hold(ax, 'on');
    set(ax, 'XScale', 'log', 'XLim', [1e-2 1e2], 'YLim', yLimits(k,:), 'Box', 'on');
    view(ax, 2);

    % The membrane color encodes lambda_E; the plate color encodes xi_sigma.
    plotGradient(ax, membrane.xi_sigma, membrane.Fmax_all, membrane.lambda_film, '--');
    plotGradient(ax, plate.xi_sigma, plate.Fmax_all, plate.xi_sigma, '-');

    targets = [1 10];
    markers = {'^', 's'};
    for j = 1:numel(targets)
        idx = find(abs(plate.xi_t - targets(j)) < 1e-6, 1);
        if isempty(idx)
            warning('No plate point at xi_t = %g for mu = %s.', targets(j), muToken);
        else
            scatter(ax, plate.xi_sigma(idx), plate.Fmax_all(idx), 54, 'k', ...
                'Marker', markers{j}, 'LineWidth', 1.5);
        end
    end

    cb = colorbar(ax);
    cb.Label.Interpreter = 'latex';
    cb.Label.String = '$\log_{10}(\xi_\sigma\;\mathrm{or}\;\lambda_E)$';
    cb.Label.FontSize = 10;

    xregion(ax, 1e-2, 1, 'FaceColor', '#A8D0DB', 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    xregion(ax, 1, 1e2, 'FaceColor', '#E49273', 'FaceAlpha', 0.25, 'EdgeColor', 'none');
    plot(ax, [10^0.5 1e2], [1 1], 'k:', 'LineWidth', 1.5);
    plot(ax, [1e-2 10^-0.5], [2 2], 'k:', 'LineWidth', 1.5);
    xlabel(ax, '$\xi_\sigma=\sqrt{\gamma R_s^2/(Et\sigma^2+\alpha Et^3)}$', ...
        'Interpreter', 'latex');
    ylabel(ax, '$\mathcal{F}_{\mathrm{max}}=F_{\mathrm{max}}/(\pi\gamma R_s)$', ...
        'Interpreter', 'latex');
    plateKey = plot(ax, NaN, NaN, 'k-', 'LineWidth', 1.5);
    membraneKey = plot(ax, NaN, NaN, 'k--', 'LineWidth', 1.5);
    key = legend(ax, [plateKey membraneKey], {'plate','membrane'}, ...
        'Box', 'off', 'Location', 'best');
    key.ItemTokenSize = [15 15];

    % Raster export preserves the appearance of the color-interpolated dashes.
    if exportPng
        if ~isfolder(outputDir)
            mkdir(outputDir);
        end
        exportgraphics(fig, fullfile(outputDir, "Fig_6_mu_" + muToken + ".png"), ...
            'ContentType', 'image', 'Resolution', 600, 'BackgroundColor', 'white');
    end
end

function plotGradient(ax, x, y, colorValue, style)
    x = x(:).';  y = y(:).';
    c = log10(colorValue(:).');
    surface(ax, [x; x], [y; y], zeros(2, numel(x)), [c; c], ...
        'FaceColor', 'none', 'EdgeColor', 'interp', 'CDataMapping', 'scaled', ...
        'LineStyle', style, 'LineWidth', 1.5);
end
