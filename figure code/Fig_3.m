clear; clc

%% Fig. 3 | Force-displacement curves and peak-force scaling
dataDir = fullfile(fileparts(mfilename('fullpath')), 'data', 'macro_data');
labelGapFraction = 0.40;  % Clearance from the triangle edges, in units of the label font size

% File tokens preserve the spelling used in the simulation filenames.
% Each triangle is [log10(x0), log10(y0), width in decades, reference slope].
sweeps = struct('field', 'S', 'symbol', 'S', 'axisLabel', '$S=t/R_p$', ...
    'tokens', ["5e-5" "1e-4" "5e-4" "1e-3" "2e-3"], ...
    'pattern', 'Rsratio_0.8_Gamma_0.01_S_%s.mat', ...
    'xLimits', [0 0.07], 'triangle', [-3.5 -2 0.5 1.5]);
sweeps(2) = struct('field', 'Gamma', 'symbol', '\Gamma', ...
    'axisLabel', '$\Gamma=(\gamma/(E R_p))^{1/4}$', ...
    'tokens', ["0.001" "0.003" "0.005" "0.008" "0.01"], ...
    'pattern', 'Rsratio_0.8_Gamma_%s_S_1e-4.mat', ...
    'xLimits', [-0.01 0.06], 'triangle', [-2.6 -0.5 0.3 -2]);
sweeps(3) = struct('field', 'Rs', 'symbol', '\mathcal{R}_s', ...
    'axisLabel', '$\mathcal{R}_s=R_s/R_p$', ...
    'tokens', ["0.005" "0.008" "0.03" "0.08" "0.3"], ...
    'pattern', 'Rsratio_%s_Gamma_0.01_S_1e-4.mat', ...
    'xLimits', [0 0.045], 'triangle', [-1.5 -0.5 0.5 -1]);

%% Read the three sweeps before opening the six figures
series = cell(size(sweeps));
for k = 1:numel(sweeps)
    series{k} = readSweep(dataDir, sweeps(k));
end

%% Draw one force-displacement panel and one log-log panel per sweep
for k = 1:numel(sweeps)
    sweep = sweeps(k);
    traces = series{k};
    ax = panelAxes([sweep.field ' - force vs displacement']);
    colors = colororder(ax);
    for j = 1:numel(traces)
        film = traces(j).film;
        plot(ax, film.Delta, film.F, 'Color', 0.35*colors(j,:) + 0.65, 'LineWidth', 2);
    end
    for j = 1:numel(traces)
        model = traces(j).bending;
        peak = traces(j).maxIndex;
        plot(ax, model.Delta, model.F, 'Color', colors(j,:), 'LineWidth', 1.5);
        plot(ax, model.Delta(peak), model.F(peak), 'o', 'Color', colors(j,:), 'LineWidth', 1.5);
    end
    yline(ax, 1, 'k--', 'LineWidth', 1.5);
    xlim(ax, sweep.xLimits);
    ylim(ax, [0 1.2]);
    xlabel(ax, '$H=h/R_p$', 'Interpreter', 'latex');
    ylabel(ax, '$\mathcal{F}=F/(\pi\gamma R_s)$', 'Interpreter', 'latex');

    ax = panelAxes([sweep.field ' - peak force scaling']);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    x = [traces.parameter];
    y = [traces.deficit];
    plot(ax, x, y, 'k--', 'HandleVisibility', 'off');
    points = gobjects(size(x));
    for j = 1:numel(x)
        value = regexprep(sprintf('%.5f', str2double(sweep.tokens(j))), '\.?0+$', '');
        points(j) = plot(ax, x(j), y(j), 'o', 'Color', colors(j,:), 'LineWidth', 1.5, ...
            'DisplayName', sprintf('$%s=%s$', sweep.symbol, value));
    end
    xlabel(ax, sweep.axisLabel, 'Interpreter', 'latex');
    ylabel(ax, '$1-F_\mathrm{max}/(\pi\gamma R_s)$', 'Interpreter', 'latex');
    drawSlopeTriangle(ax, sweep.triangle, labelGapFraction);
    if sweep.triangle(4) > 0
        corner = 'northwest';
    else
        corner = 'southwest';
    end
    key = legend(ax, points, 'Interpreter', 'latex', 'Location', corner, 'Box', 'off');
    key.ItemTokenSize = [14 14];
end

%% Local plotting and data-reading functions
function traces = readSweep(dataDir, sweep)
traces = struct('film', [], 'bending', [], 'parameter', [], ...
    'maxIndex', [], 'deficit', []);
for j = 1:numel(sweep.tokens)
    name = sprintf(sweep.pattern, sweep.tokens(j));
    filmFile = fullfile(dataDir, ['film_' name]);
    modelFile = fullfile(dataDir, name);
    film = load(filmFile, 'Delta', 'F');
    model = load(modelFile, 'Delta', 'F', sweep.field);
    [maxForce, index] = max(model.F);
    parameter = model.(sweep.field);
    deficit = 1 - maxForce;  % F in the MAT file is already normalized.
    if ~isscalar(parameter) || ~isfinite(parameter) || parameter <= 0 || ...
            ~isscalar(deficit) || ~isfinite(deficit) || deficit <= 0
        error('Expected a positive parameter and positive 1-max(F) for the log plot in %s.', modelFile);
    end
    traces(j).film = film;
    traces(j).bending = model;
    traces(j).parameter = parameter;
    traces(j).maxIndex = index;
    traces(j).deficit = deficit;
end
end

function ax = panelAxes(name)
fig = figure('Name', ['Fig. 3 | ' name], 'NumberTitle', 'off', ...
    'Units', 'centimeters', 'Position', [10 10 8 6], 'Color', 'w');
ax = axes(fig);
hold(ax, 'on');
box(ax, 'on');
end

function drawSlopeTriangle(ax, triangle, labelGapFraction)
% Construct the triangle in log10 space so its hypotenuse has the given slope.
x0 = triangle(1);  y0 = triangle(2);
width = triangle(3);  slope = triangle(4);
x1 = x0 + width;  y1 = y0 + slope*width;
plot(ax, 10.^[x0 x1 x1 x0], 10.^[y0 y0 y1 y0], 'k-', ...
    'LineWidth', 1.5, 'HandleVisibility', 'off');
base = text(ax, 10^((x0+x1)/2), 10^y0, '1', ...
    'FontUnits', 'points', 'FontSize', 11, 'HorizontalAlignment', 'center');
side = text(ax, 10^x1, 10^((y0+y1)/2), num2str(abs(slope)), ...
    'FontUnits', 'points', 'FontSize', 11, 'VerticalAlignment', 'middle');
if y1 > y0
    base.VerticalAlignment = 'top';
else
    base.VerticalAlignment = 'bottom';
end
if width > 0
    side.HorizontalAlignment = 'left';
else
    side.HorizontalAlignment = 'right';
end

% Measure spacing in typographic points, then convert it to decades.
fig = ancestor(ax, 'figure');
update = @(~,~) positionLabels(ax, base, side, [x0 x1], [y0 y1], labelGapFraction);
drawnow;
update([], []);
fig.SizeChangedFcn = update;
addlistener(ax, {'XLim','YLim'}, 'PostSet', update);
end

function positionLabels(ax, base, side, logX, logY, labelGapFraction)
plotBox = hgconvertunits(ancestor(ax, 'figure'), ax.Position, ax.Units, 'points', ax.Parent);
gap = labelGapFraction * base.FontSize;
dx = gap * diff(log10(xlim(ax))) / plotBox(3);
dy = gap * diff(log10(ylim(ax))) / plotBox(4);
base.Position = [10^mean(logX), 10^(logY(1) - sign(diff(logY))*dy), 0];
side.Position = [10^(logX(2) + sign(diff(logX))*dx), 10^mean(logY), 0];
end
