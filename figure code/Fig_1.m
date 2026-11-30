clear; clc

% Fig. 1 | Representative force-displacement curves for PDMS and graphene.
% Keep this script next to data/pdms_curves.mat and data/graphene_curves.mat.
projectDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(projectDir, 'data');
pdms = load(fullfile(dataDir, 'pdms_curves.mat'), 'groups');
graphene = load(fullfile(dataDir, 'graphene_curves.mat'), 'curves');

%% PDMS: plot the representative and measure every included trace
pdmsAxes = makePanel('Fig. 1 - PDMS', [3 10 8 6], 'mm', 'mN');
colors = colororder(pdmsAxes);
groups = pdms.groups;
thickness_um = [groups.thickness_um]';
nGroups = numel(groups);
peakTables = cell(nGroups, 1);
meanForce = zeros(nGroups, 1);
stdForce = zeros(nGroups, 1);
sampleCount = zeros(nGroups, 1);

for k = 1:nGroups
    traces = groups(k).curves;
    sampleCount(k) = numel(traces);
    peakForce = zeros(numel(traces), 1);
    peakDisplacement = zeros(numel(traces), 1);

    for j = 1:numel(traces)
        x = traces(j).displacement_mm;
        y = traces(j).force_mN;
        [~, turn] = max(x);                     % First maximum indentation
        [minimum, offset] = min(y(turn:end));   % Minimum during retraction
        peak = turn + offset - 1;
        peakForce(j) = -minimum;                % Positive pull-off magnitude
        peakDisplacement(j) = x(peak);

        if j == 1  % The MAT file stores the original representative first.
            plot(pdmsAxes, x, y, 'Color', colors(k,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('%g \\mum', thickness_um(k)));
            markPeak(pdmsAxes, x(peak), minimum, colors(k,:));
        end
    end

    meanForce(k) = mean(peakForce);
    stdForce(k) = std(peakForce);                % Sample standard deviation
    peakTables{k} = table(repmat(thickness_um(k), sampleCount(k), 1), ...
        peakForce, peakDisplacement, 'VariableNames', ...
        {'Thickness_um', 'PullOffForce_mN', 'PullOffDisplacement_mm'});
end
ylim(pdmsAxes, [-15 30]);
legend(pdmsAxes, 'Location', 'best', 'Box', 'off');

%% Graphene: plot the two measured branches of each representative curve
grapheneAxes = makePanel('Fig. 1 - Graphene', [13 10 8 6], 'nm', 'nN');
colors = colororder(grapheneAxes);
for k = 1:numel(graphene.curves)
    curve = graphene.curves(k);
    retract = curve.retract;
    extend = curve.extend;
    color = colors(k,:);

    plot(grapheneAxes, retract.displacement_nm, retract.force_nN, ...
        'Color', color, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('~ %g layers', curve.approxLayers));
    plot(grapheneAxes, extend.displacement_nm, extend.force_nN, ...
        'Color', color, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    [minimum, peak] = min(retract.force_nN);
    markPeak(grapheneAxes, retract.displacement_nm(peak), minimum, color);
end
xlim(grapheneAxes, [-160 50]);
ylim(grapheneAxes, [-200 250]);
legend(grapheneAxes, 'Location', 'best', 'Box', 'off');

%% Update the two PDMS worksheets
allPeaks = vertcat(peakTables{:});
summary = table(thickness_um, meanForce, stdForce, sampleCount, ...
    'VariableNames', {'Thickness_um', 'MeanPullOffForce_mN', ...
    'StdPullOffForce_mN', 'SampleCount'});
outputDir = fullfile(projectDir, 'results');
if ~isfolder(outputDir)
    mkdir(outputDir);
end
resultsFile = fullfile(outputDir, 'PDMS_pull_off_statistics.xlsx');
writetable(allPeaks, resultsFile, 'Sheet', 'CurvePeaks', 'WriteMode', 'overwritesheet');
writetable(summary, resultsFile, 'Sheet', 'ThicknessSummary', 'WriteMode', 'overwritesheet');
disp(summary);

%% Shared appearance for the two panels
function ax = makePanel(name, position, displacementUnit, forceUnit)
    fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', ...
        'Units', 'centimeters', 'Position', position);
    ax = axes(fig);
    hold(ax, 'on');
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 12, 'Box', 'on');
    xlabel(ax, sprintf('Displacement (%s)', displacementUnit));
    ylabel(ax, sprintf('Force (%s)', forceUnit));
end

function markPeak(ax, displacement, force, color)
    plot(ax, displacement, force, 'o', 'Color', color, ...
        'LineWidth', 1.5, 'HandleVisibility', 'off');
end
