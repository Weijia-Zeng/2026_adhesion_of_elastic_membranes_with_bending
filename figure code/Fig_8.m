clear; clc

%% Fig. 8 | Maximum pull-off force versus xi_t
% Overlay the theoretical curves and the PDMS and graphene measurements.
scriptDir = fileparts(mfilename('fullpath'));
theoryDir = fullfile(scriptDir, 'data', 'micro_data');
resultsDir = fullfile(scriptDir, 'results');

%% Experimental parameters in SI units
pdms.Rs    = 1e-2;      % Spherical indenter radius [m]
pdms.E     = 10e6;      % Young's modulus [Pa]
pdms.nu    = 0.49;      % Poisson's ratio [dimensionless]
pdms.sigma = 1e-9;      % Equilibrium separation [m]

graphene.Rs    = 1e-6;  % Spherical indenter radius [m]
graphene.E     = 1e12;  % Young's modulus [Pa]
graphene.nu    = 0.165; % Poisson's ratio [dimensionless]
graphene.sigma = 1e-9;  % Equilibrium separation [m]
% Experimental R_p values: 2e-2 m for PDMS and 2e-6 m for graphene.

%% PDMS | Calibrate the work of adhesion with the 25 um reference
P = readtable(fullfile(resultsDir, 'PDMS_pull_off_statistics.xlsx'), ...
    'Sheet', 'ThicknessSummary');
P = P(ismember(P.Thickness_um, [25 50 100]), :);
assert(isequal(sort(P.Thickness_um), [25; 50; 100]), ...
    'ThicknessSummary must contain one row each for 25, 50 and 100 um.');
referenceForce = P.MeanPullOffForce_mN(P.Thickness_um == 25) * 1e-3;  % [N]
gammaPDMS = referenceForce / (pi * pdms.Rs);                         % [N/m]
[P.xi_t, P.xi_sigma] = dimensionlessGroups(P.Thickness_um * 1e-6, gammaPDMS, pdms);
P.force = P.MeanPullOffForce_mN * 1e-3 / referenceForce;
P.forceSD = P.StdPullOffForce_mN * 1e-3 / referenceForce;

%% Graphene | Use the supported measurements to calibrate each thickness
% Sheet1 column pairs A:B, C:D and E:F each contain suspended/supported
% pull-off forces [nN]. The first specimen is approximately three layers.
thickness_nm = [3 * 0.34; 7.1; 20.42];
measurements = readmatrix(fullfile(resultsDir, 'graphene_pull_off_summary.xlsx'), ...
    'Sheet', 'Sheet1', 'NumHeaderLines', 2);
suspended = measurements(:, [1 3 5]) * 1e-9;  % [N]
supported = measurements(:, [2 4 6]) * 1e-9;  % [N]
% Each column is an independent series; blank cells separate or pad measurements.
meanSusp = mean(suspended, 1, 'omitnan').';
meanSupp = mean(supported, 1, 'omitnan').';
sdSusp = std(suspended, 0, 1, 'omitnan').';   % Sample SD [N]
sdSupp = std(supported, 0, 1, 'omitnan').';
gammaGraphene = meanSupp / (2 * pi * graphene.Rs);  % Work of adhesion [N/m]

G = table(thickness_nm);
[G.xi_t, G.xi_sigma] = dimensionlessGroups(thickness_nm * 1e-9, gammaGraphene, graphene);
G.force = 2 * meanSusp ./ meanSupp;
% First-order propagation of the two independent sample SDs (vertical bars).
G.forceSD = G.force .* hypot(sdSusp ./ meanSusp, sdSupp ./ meanSupp);

%% Theory | Numerical solutions and analytical approximations
muTokens = ["1e-2", "1e-3", "1e-4"];
theory = cell(size(muTokens));
xMicro = logspace(-2, -0.3, 600);
microForce = zeros(numel(muTokens), numel(xMicro));
for k = 1:numel(muTokens)
    name = "Rs_0.8_Gamma_0.01_mu_" + muTokens(k) + "_xi_t.mat";
    T = load(fullfile(theoryDir, name), 'xi_t', 'Fmax_all', 'mu', 'v', 'Rs');
    theory{k} = T;
    % The stored force, radius ratio Rs and interaction range mu are dimensionless.
    alpha = 1 / (12 * (1 - T.v^2));
    microForce(k, :) = 2 - (1 + alpha) / alpha * xMicro.^2 ...
        * (log(1 / sqrt(2 * T.mu * T.Rs)) - 0.436);
end

%% Combined figure
allX = [P.xi_t; G.xi_t];
allY = [P.force; G.force];
allSD = [P.forceSD; G.forceSD];
xLimits = [min(1e-2, min(allX) / 1.2), max(1e2, max(allX) * 1.2)];
yLimits = [min(0.5, min(allY - allSD) - 0.06), max(2.3, max(allY + allSD) + 0.08)];
fig = figure('Name', 'Fig. 8 - Maximum pull-off force versus xi_t', 'NumberTitle', 'off', ...
    'Color', 'w', 'Units', 'centimeters', 'Position', [3 3 12 9], ...
    'PaperUnits', 'centimeters', 'PaperSize', [12 9], 'PaperPosition', [0 0 12 9]);
ax = axes('Parent', fig, 'Position', [0.17 0.16 0.79 0.80], 'XScale', 'log', ...
    'XLim', xLimits, 'YLim', yLimits, 'Box', 'on', 'Layer', 'top', ...
    'TickDir', 'in', 'FontName', 'Times New Roman', 'FontSize', 11, 'LineWidth', 1);
hold(ax, 'on');
colors = colororder(ax);

% Shade the distinct regimes before drawing their boundaries and the data.
clipped = max(microForce, yLimits(1));
lower = repmat(yLimits(1), size(xMicro));
for k = numel(muTokens):-1:1
    shadeBand(ax, xMicro, lower, clipped(k, :), colors(k, :));
    lower = clipped(k, :);
end
xMembrane = logspace(-0.3, log10(xLimits(2)), 400);
membraneForce = 1 - 0.464 ./ xMembrane;
shadeBand(ax, xMembrane, yLimits(1) * ones(size(xMembrane)), ...
    max(membraneForce, yLimits(1)), [0.62 0.64 0.67]);
shadeBand(ax, xLimits, [2 2], [yLimits(2) yLimits(2)], [0.30 0.55 0.85]);

theoryLines = gobjects(1, numel(muTokens));
for k = 1:numel(muTokens)
    T = theory{k};
    theoryLines(k) = plot(ax, T.xi_t, T.Fmax_all, '-', 'Color', colors(k, :), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('$\\mu=10^{%d}$', round(log10(T.mu))), ...
        'Tag', 'TheoryCurve');
    plot(ax, xMicro, microForce(k, :), '-.', 'LineWidth', 1.5, ...
        'Color', colors(k, :), 'Tag', 'TheoryApproximation');
end
plot(ax, xMembrane, membraneForce, 'k-.', 'LineWidth', 1.5, 'Tag', 'TheoryApproximation');
yline(ax, 2, 'k-.', 'LineWidth', 1.5);

blue = [0.10 0.27 0.42];
red = [0.72 0.13 0.16];
markerStyle = {'LineStyle', 'none', 'MarkerFaceColor', 'w', 'MarkerSize', 8, 'LineWidth', 1.2};
pdmsPoints = errorbar(ax, P.xi_t, P.force, P.forceSD, 'o', 'Color', blue, ...
    markerStyle{:}, 'CapSize', 8, 'Tag', 'PDMSExperiment');
graphenePoints = errorbar(ax, G.xi_t, G.force, G.forceSD, 's', 'Color', red, ...
    markerStyle{:}, 'CapSize', 8, 'Tag', 'GrapheneExperiment');
xlabel(ax, '$\xi_t=\sqrt{\gamma R_s^2/[(1+\alpha)Et^3]}$', 'Interpreter', 'latex');
ylabel(ax, '$F_{\mathrm{max}}/(\pi\gamma_{\mathrm{eff}}R_s)$', 'Interpreter', 'latex');
% Use marker-only legend entries for the two experimental series.
pdmsKey = plot(ax, NaN, NaN, 'o', 'Color', blue, markerStyle{:}, 'DisplayName', 'PDMS exp');
grapheneKey = plot(ax, NaN, NaN, 's', 'Color', red, markerStyle{:}, 'DisplayName', 'Graphene exp');
key = legend(ax, [theoryLines pdmsKey grapheneKey], 'Location', 'northeast', ...
    'Box', 'on', 'Color', 'w', 'EdgeColor', 'none', 'Interpreter', 'latex', ...
    'FontSize', 9, 'AutoUpdate', 'off');
pointColors = [repmat(blue, height(P), 1); repmat(red, height(G), 1)];
labelExperiments(ax, allX, allY, allSD, [P.xi_sigma; G.xi_sigma], pointColors, key);
uistack([pdmsPoints graphenePoints], 'top');

function [xi_t, xi_sigma] = dimensionlessGroups(t, gamma, material)
    % t and sigma [m], gamma [N/m], E [Pa]; both outputs are dimensionless.
    alpha = 1 / (12 * (1 - material.nu^2));
    bending = material.E .* t.^3;
    xi_t = sqrt(gamma .* material.Rs^2 ./ ((1 + alpha) * bending));
    xi_sigma = sqrt(gamma .* material.Rs^2 ./ (material.E .* t .* material.sigma^2 + alpha * bending));
end

function shadeBand(ax, x, lower, upper, color)
    fill(ax, [x fliplr(x)], [upper fliplr(lower)], color, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
end

function labelExperiments(ax, x, y, e, xiSigma, colors, legendHandle)
    % Work in axes fractions so horizontal offsets respect the log scale.
    xl = log10(ax.XLim);
    yl = ax.YLim;
    px = (log10(x) - xl(1)) / diff(xl);
    py = (y - yl(1)) / diff(yl);
    pe = e / diff(yl);
    drawnow;
    legendHandle.Units = 'normalized';
    a = ax.Position;
    l = legendHandle.Position;
    legendBox = [(l(1:2) - a(1:2)) ./ a(3:4), l(3:4) ./ a(3:4)];
    % Each row holds [left bottom width height] for an area to avoid.
    occupied = [legendBox; px-0.02, py-pe-0.02, 0.04*ones(size(px)), 2*pe+0.04];

    % Sample the theory lines once, including the spaces between data points.
    curves = [findall(ax, 'Tag', 'TheoryCurve'); findall(ax, 'Tag', 'TheoryApproximation')];
    samples = cell(numel(curves), 1);
    fraction = linspace(0, 1, 12).';
    for j = 1:numel(curves)
        cx = (log10(curves(j).XData(:).') - xl(1)) / diff(xl);
        cy = (curves(j).YData(:).' - yl(1)) / diff(yl);
        xx = cx(1:end-1) + fraction .* diff(cx);
        yy = cy(1:end-1) + fraction .* diff(cy);
        samples{j} = [xx(:), yy(:)];
    end
    theory = vertcat(zeros(0, 2), samples{:});

    for k = 1:numel(x)
        label = text('Parent', ax, 'Units', 'normalized', 'Position', [0.5 0.5 0], ...
            'String', sprintf('$\\xi_{\\sigma}=%.3g$', xiSigma(k)), ...
            'Interpreter', 'latex', 'FontSize', 10.5, 'Color', colors(k,:), ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Tag', 'XiSigmaLabel');
        drawnow;
        extent = label.Extent;
        offset = extent(1:2) - label.Position(1:2);
        w = extent(3);
        h = extent(4);

        % Prefer nearby labels clear of errors, other labels and theory lines.
        gap = [0.025 0.055 0.10 0.16];
        rise = pe(k) + [0.008 0.04 0.09 0.14];
        [dx, dy] = ndgrid([gap, -gap], [0, rise, -rise]);
        left = px(k) + dx(:) - w*(dx(:) < 0);
        bottom = py(k) + dy(:) - h*(dy(:) < 0) - h/2*(dy(:) == 0);
        score = hypot(1.3*dx(:), dy(:));
        for j = 1:numel(score)
            r = left(j) + w;
            t = bottom(j) + h;
            outside = left(j)<0.005 || bottom(j)<0.005 || r>0.995 || t>0.995;
            overlaps = left(j)<occupied(:,1)+occupied(:,3) & r>occupied(:,1) & ...
                bottom(j)<occupied(:,2)+occupied(:,4) & t>occupied(:,2);
            onTheory = theory(:,1)>left(j)-0.005 & theory(:,1)<r+0.005 & ...
                theory(:,2)>bottom(j)-0.005 & theory(:,2)<t+0.005;
            score(j) = score(j) + 1000*outside + 100*nnz(overlaps) + any(onTheory);
        end
        [~, best] = min(score);
        corner = [left(best), bottom(best)];
        label.Position = [corner-offset, 0];
        occupied(end+1, :) = [corner, w, h]; %#ok<AGROW>

        if abs(dx(best))>0.05 || abs(dy(best))>0.08
            tip = min(max([px(k), py(k)], corner), corner+[w h]);
            plot(ax, 10.^(xl(1)+[px(k),tip(1)]*diff(xl)), yl(1)+[py(k),tip(2)]*diff(yl), ...
                'Color', 0.45*colors(k,:)+0.55, 'LineWidth', 0.6, ...
                'HandleVisibility', 'off', 'Tag', 'AnnotationLeader');
        end
    end
end
