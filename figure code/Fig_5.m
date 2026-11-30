clear; clc

%% Fig. 5 | Force-displacement curves and deformation at pull-off
dataDir = fullfile(fileparts(mfilename('fullpath')), 'data');
microDir = fullfile(dataDir, 'micro_data');
macroDir = fullfile(dataDir, 'macro_data');
muOverS = [10 100 1000];

% The numerical JKR reference already uses H = h/R_p and normalized force.
jkr = load(fullfile(macroDir, 'Rsratio_0.8_Gamma_0.01_S_1e-4.mat'), 'Delta', 'F');
cases = cell(size(muOverS));
for k = 1:numel(muOverS)
    file = sprintf('mu_to_S_%d_vary_mu.mat', muOverS(k));
    cases{k} = load(fullfile(microDir, file));
end

%% Force-displacement comparisons
bradleyAxes = makePanel('Fig. 5 - Bradley comparison');
colors = colororder(bradleyAxes);
height = linspace(0.8, 60, 5000);            % H/mu = h/sigma
bradleyForce = 8 ./ (3*height.^2) - 2 ./ (3*height.^8);
plotForce(bradleyAxes, height, bradleyForce, [0 0 0], 'Bradley limit',1);

jkrAxes = makePanel('Fig. 5 - JKR comparison');
plotForce(jkrAxes, jkr.Delta, jkr.F, [0 0 0], 'JKR-type limit',0);

for k = 1:numel(muOverS)
    d = cases{k};
    force = d.F / (pi * d.Gamma^4 * d.Rs);
    label = sprintf('$\\mu/S=%d$', muOverS(k));
    plotForce(bradleyAxes, d.H / d.mu, force, colors(k,:), label,1);
    if ismember(muOverS(k), [10 100])
        plotForce(jkrAxes, d.H, force, colors(k,:), label,1);
    end
end

for ax = [bradleyAxes, jkrAxes]
    set(ax, 'XScale', 'log', 'YLim', [0 2.2]);
    ylabel(ax, '$\mathcal{F}=F/(\pi\gamma R_s)$', 'Interpreter', 'latex');
    legend(ax, 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');
end
xlabel(bradleyAxes, '$H/\mu=h/\sigma$', 'Interpreter', 'latex');
xlim(bradleyAxes, [-inf 60]);                 % Automatic positive lower bound on a log axis
ylim(bradleyAxes, [0 2.2]);
xlabel(jkrAxes, '$H=h/R_p$', 'Interpreter', 'latex');
xlim(jkrAxes, [1e-2 1e-1]);
ylim(jkrAxes, [0 1.5]);

%% Film profile and indenter at peak force
theta = linspace(-pi/2, pi/2, 3000);
for k = 1:numel(muOverS)
    d = cases{k};
    ax = makePanel(sprintf('Fig. 5 - Deformation (mu/S = %d)', muOverS(k)));
    fig = ancestor(ax, 'figure');
    fig.Position(4) = 3;    % Figure height in cm; width remains 8 cm
    color = colors(k,:);

    % The stored profile contains the interior nodes of the normalized radius.
    n = numel(d.w_pulloff);
    rho = (1:n) / (n+1);
    plot(ax, rho, d.w_pulloff, 'Color', color, 'LineWidth', 1.5);

    indenterR = d.Rs * cos(theta);
    indenterW = d.H_pulloff + d.Rs + d.Rs * sin(theta);
    fill(ax, indenterR, indenterW, color, 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    outline = plot(ax, indenterR, indenterW, 'Color', color, 'LineWidth', 1.5);
    legend(ax, outline, sprintf('$\\mu/S=%d$', muOverS(k)), ...
        'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');
    xlabel(ax, '$\rho=r/R_p$', 'Interpreter', 'latex');
    ylabel(ax, '$W=w/R_p$', 'Interpreter', 'latex');
    xlim(ax, [0 1]);
    ylim(ax, [0 0.375]);
end

function ax = makePanel(name)
    fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', ...
        'Units', 'centimeters', 'Position', [10 10 8 6]);
    ax = axes(fig);
    hold(ax, 'on');
    box(ax, 'on');
end

function plotForce(ax, height, force, color, label, flag)
    plot(ax, height, force, 'Color', color, 'LineWidth', 1.5, 'DisplayName', label);
    [peakForce, index] = max(force);
    if flag
        plot(ax, height(index), peakForce, 'o', 'Color', color, ...
            'LineWidth', 1, 'HandleVisibility', 'off');
    end
end
