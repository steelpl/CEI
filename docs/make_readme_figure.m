%% Overview figure for the README (docs/cei_overview.png)
% Synthetic 3-hourly series, 20 years, 5 extreme rain events per year.
%   a  one year of 1-day rain and moisture (W) in the coupled case, with
%      the selected extreme rain events
%   b  percentile of W at the rain events for the three cases, and CEI
%   c  CEI against accumulation duration for the three cases
% Uses the functions in src only. Run from any folder.

clear; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

%% Synthetic data (same recipe as examples/example1_single_series.m)
rng(1);
dt = 3; nYears = 20; N = 5;
nt = round(nYears * 365.25 * 24 / dt);
tDay = (0:nt-1)' * dt / 24;
season = sin(2 * pi * tDay / 365.25);
aW = ar1(nt, dt);
aX = ar1(nt, dt);
W = max(30 + 10 * season + 8 * aW, 1);
Pc = makePrecip(0.6 * season + 0.7 * aW + 0.4 * aX);   % coupled
Ps = makePrecip(0.6 * season + 0.8 * aX);              % seasonal only
Pi = Pc(randperm(nt));                                 % independent
cases = {Pc, Ps, Pi};
names = {'Coupled', 'Seasonal only', 'Independent'};
cols = [0.12 0.37 0.66; 0.85 0.50 0.15; 0.55 0.55 0.55];

%% CEI at 1 day and across durations
D = [1 4 8 16 40 80];
dLab = {'3 h', '12 h', '1 d', '2 d', '5 d', '10 d'};
cei = nan(3, numel(D));
info1d = cell(3, 1);
for k = 1:3
    for j = 1:numel(D)
        [cei(k, j), info] = cei_compute(cases{k}, W, 'Duration', D(j), ...
            'EventsPerYear', N, 'NumYears', nYears);
        if D(j) == 8, info1d{k} = info; end
    end
end
fprintf('CEI at 1 day: %s\n', sprintf('%.2f ', cei(:, 3)));

%% Figure
fs = [9 8 7];                                % base, annotation, tick
grey = [0.45 0.45 0.45];
set(groot, 'defaultAxesFontName', 'Arial', 'defaultTextFontName', 'Arial');
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 7.6 3.0]);
tl = tiledlayout(fig, 2, 9, 'TileSpacing', 'compact', 'Padding', 'compact');

% a: one year, coupled case
PD = cei_accumulate(Pc, 8);
WD = cei_accumulate(W, 8) / 8;               % daily mean W
yr = 4;
win = find(tDay >= (yr - 1) * 365.25 & tDay < yr * 365.25);
td = tDay(win) - (yr - 1) * 365.25;
ev = info1d{1}.t(info1d{1}.t >= win(1) & info1d{1}.t <= win(end));
tev = tDay(ev) - (yr - 1) * 365.25;

axA1 = nexttile(tl, 1, [1 3]);
plot(axA1, td, PD(win), 'Color', [0.35 0.35 0.35], 'LineWidth', 0.6); hold(axA1, 'on')
xline(axA1, tev, 'Color', [cols(1, :) 0.35], 'LineWidth', 0.8);
plot(axA1, tev, PD(ev), 'o', 'MarkerSize', 4, 'MarkerFaceColor', cols(1, :), ...
    'MarkerEdgeColor', 'none');
ylabel(axA1, {'Rain', '(mm/day)'});
set(axA1, 'XTickLabel', [], 'XLim', [0 365], 'YLim', [0 65]);
title(axA1, '\bfa\rm   Rain extremes fall on moist days');
text(axA1, 0.99, 0.97, 'extreme rain events', 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
    'Color', cols(1, :), 'FontSize', fs(2));

axA2 = nexttile(tl, 10, [1 3]);
plot(axA2, td, WD(win), 'Color', [0.35 0.35 0.35], 'LineWidth', 0.6); hold(axA2, 'on')
xline(axA2, tev, 'Color', [cols(1, :) 0.35], 'LineWidth', 0.8);
plot(axA2, tev, WD(ev), 'o', 'MarkerSize', 4, 'MarkerFaceColor', cols(1, :), ...
    'MarkerEdgeColor', 'none');
ylabel(axA2, {'Moisture W', '(mm)'});
xlabel(axA2, 'Day of year (coupled case)');
set(axA2, 'XLim', [0 365], 'XTick', 0:90:360, 'YLim', [0 65]);

% b: percentile of W at the rain events
tick3 = {'Coupled', 'Seasonal only', 'Independent'};
axB = nexttile(tl, 4, [2 3]); hold(axB, 'on')
yline(axB, 0.5, ':', 'Color', grey, 'LineWidth', 0.8);
for k = 1:3
    fw = info1d{k}.Fw;
    xj = k + 0.22 * (rand(size(fw)) - 0.5);
    plot(axB, xj, fw, 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', cols(k, :), ...
        'MarkerEdgeColor', 'none');
    plot(axB, k + [-0.25 0.25], median(fw) * [1 1], '-', 'Color', 'k', 'LineWidth', 1.4);
    text(axB, k, 1.03, sprintf('%.2f', cei(k, 3)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', fs(2), 'Color', cols(k, :), ...
        'FontWeight', 'bold');
end
text(axB, 0.55, 1.13, 'CEI', 'FontSize', fs(2), 'Color', grey, ...
    'VerticalAlignment', 'bottom');
set(axB, 'XLim', [0.5 3.5], 'XTick', 1:3, 'XTickLabel', tick3, ...
    'YLim', [-0.03 1.2], 'YTick', 0:0.25:1, 'XTickLabelRotation', 0);
ylabel(axB, 'Percentile of 1-day W at rain events');
title(axB, '\bfb\rm   W at each rain event');

% c: CEI against duration
axC = nexttile(tl, 7, [2 3]); hold(axC, 'on')
yline(axC, 0, ':', 'Color', grey, 'LineWidth', 0.8);
for k = 1:3
    plot(axC, D * dt, cei(k, :), '-o', 'Color', cols(k, :), ...
        'MarkerFaceColor', cols(k, :), 'MarkerSize', 3, 'LineWidth', 1.2);
end
set(axC, 'XScale', 'log', 'XLim', [2.4 300], 'XTick', D * dt, ...
    'XTickLabel', strrep(dLab, ' ', ''), 'YLim', [-0.35 1.05], ...
    'YTick', 0:0.25:1, 'XMinorTick', 'off', 'XTickLabelRotation', 0);
% direct labels in free space
text(axC, 3.2, 0.66, 'Coupled', 'Color', cols(1, :), 'FontSize', fs(2));
text(axC, 3.2, 0.15, 'Seasonal only', 'Color', cols(2, :), 'FontSize', fs(2));
text(axC, 3.2, -0.2, 'Independent', 'Color', cols(3, :), 'FontSize', fs(2));
xlabel(axC, 'Accumulation duration');
ylabel(axC, 'CEI');
title(axC, '\bfc\rm   CEI by duration');

% common style
allAx = [axA1 axA2 axB axC];
set(allAx, 'FontSize', fs(3), 'TickDir', 'out', 'Box', 'off', 'LineWidth', 0.6, ...
    'TitleHorizontalAlignment', 'left');
for a = allAx
    a.XLabel.FontSize = fs(1); a.YLabel.FontSize = fs(1);
    a.Title.FontSize = fs(1); a.Title.FontWeight = 'normal';
end

exportgraphics(fig, fullfile(here, 'cei_overview.png'), 'Resolution', 220);
fprintf('saved %s\n', fullfile(here, 'cei_overview.png'));

%% Local functions
function a = ar1(nt, dt)
phi = exp(-dt / 72);
a = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
end

function P = makePrecip(s)
wet = rand(numel(s), 1) < 1 ./ (1 + exp(-(1.5 * s - 1.5)));
P = zeros(numel(s), 1);
P(wet) = exp(0.8 * randn(nnz(wet), 1)) .* exp(0.6 * s(wet));
end
