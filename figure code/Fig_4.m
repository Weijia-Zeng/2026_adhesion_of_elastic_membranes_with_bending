clear; clc

%% Fig. 4 | Scaling of the normalized pull-off force deficit
dataDir = fullfile(fileparts(mfilename('fullpath')), 'data', 'macro_data');

% Each pattern selects a sweep by fixing the other two parameters.
patterns = {'Rsratio_0.8_Gamma_0.01_S_*.mat', ...     % Vary film thickness S
            'Rsratio_0.8_*_S_1e-4.mat', ...           % Vary adhesion parameter Gamma
            'Rsratio_*_Gamma_0.01_S_1e-4.mat'};       % Vary indenter radius ratio Rs
xiBySweep = cell(size(patterns));
deficitBySweep = cell(size(patterns));

for k = 1:numel(patterns)
    files = dir(fullfile(dataDir, patterns{k}));
    if isempty(files)
        error('No files matching %s in %s.', patterns{k}, dataDir);
    end
    xi = zeros(numel(files), 1);
    deficit = zeros(numel(files), 1);
    for j = 1:numel(files)
        filename = fullfile(dataDir, files(j).name);
        d = load(filename, 'F', 'S', 'Gamma', 'Rs', 'v');
        alphaNu = 1 / (12 * (1 - d.v^2));   % d.v is Poisson's ratio.
        xi(j) = sqrt(d.Gamma^4 * d.Rs^2 / ((1 + alphaNu) * d.S^3));
        deficit(j) = 1 - max(d.F);          % F is already normalized by pi*gamma*Rs.
        if ~isreal(xi(j)) || ~isfinite(xi(j)) || xi(j) <= 0 || ...
                ~isfinite(deficit(j)) || deficit(j) <= 0
            error('The log-log fit requires positive, finite coordinates in %s.', filename);
        end
    end
    xiBySweep{k} = xi;
    deficitBySweep{k} = deficit;
end

%% Fit deficit = C / xi with a fixed log-log slope of -1
% A file shared by multiple sweeps contributes once per matching sweep.
xi = vertcat(xiBySweep{:});
deficit = vertcat(deficitBySweep{:});
fitC = 10^mean(log10(xi) + log10(deficit));
xiLimits = [min(xi), max(xi)];
xiFit = logspace(log10(xiLimits(1)), log10(xiLimits(2)), 200);

%% Plot the sweeps, fitted curve, and reference bands
fig = figure('Name', 'Fig. 4 - Pull-off force scaling', 'NumberTitle', 'off', ...
    'Units', 'centimeters', 'Position', [10 10 12 9]);
ax = axes(fig);
hold(ax, 'on');
set(ax, 'XScale', 'log', 'YScale', 'log', 'Box', 'on');
colors = colororder(ax);
for k = 1:numel(patterns)
    scatter(ax, xiBySweep{k}, deficitBySweep{k}, 72, colors(k,:), 'filled');
end
plot(ax, xiFit, fitC ./ xiFit, 'k--', 'LineWidth', 1.5);

% The fitted deficits at xi = 1 and xi = 10 set the two band boundaries.
xiRef = [1 10];
deficitRef = fitC ./ xiRef;
yLimits = [1e-3, 10^0.5];
bandEdges = [yLimits(2), deficitRef, yLimits(1)];
bandColors = {'#CB8072', '#A4303F', '#870058'};   % Top to bottom
for k = 1:numel(bandColors)
    yregion(ax, bandEdges(k+1), bandEdges(k), 'FaceColor', bandColors{k}, ...
        'FaceAlpha', 0.2, 'EdgeColor', 'none');
end
for k = 1:numel(xiRef)
    plot(ax, [xiRef(k) xiRef(k)], [yLimits(1) deficitRef(k)], '--', ...
        'Color', bandColors{k+1}, 'LineWidth', 1.5);
end

xlabel(ax, '$\xi_t=\sqrt{\gamma R_s^2/(Et^3+B)}=\sqrt{\Gamma^4\mathcal{R}_s^2/[(1+\alpha)S^3]}$', ...
    'Interpreter', 'latex');
ylabel(ax, '$1-F_\mathrm{max}/(\pi\gamma R_s)$', 'Interpreter', 'latex');
xlim(ax, xiLimits);
ylim(ax, yLimits);
xticks(ax, [1 10 100]);
xticklabels(ax, {'10^{0}', '10^{1}', '10^{2}'});
yticks(ax, [1e-3 1e-2 1e-1 1]);
yticklabels(ax, {'10^{-3}', '10^{-2}', '10^{-1}', '10^{0}'});
