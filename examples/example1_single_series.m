%% Example 1: CEI for one pair of synthetic 3-hourly series
% Builds 20 years of synthetic total precipitable water (W) and three
% precipitation (P) series, computes CEI against accumulation duration D
% and plots the result.
%
%   coupled         P is driven by the seasonal cycle, the W anomaly and
%                   an independent anomaly
%   seasonal only   P is driven by the seasonal cycle and an independent
%                   anomaly (no link to the W anomaly)
%   independent     coupled P randomly permuted in time
%
% Requires base MATLAB only. Run from any folder.

clear; clc; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

%% Synthetic data
rng(1);
dt = 3;                                   % time step (hours)
nYears = 20;
nt = round(nYears * 365.25 * 24 / dt);
tDay = (0:nt-1)' * dt / 24;

season = sin(2 * pi * tDay / 365.25);
aW = ar1(nt, dt);                         % W anomaly, 3-day memory
aX = ar1(nt, dt);                         % anomaly unrelated to W
W = max(30 + 10 * season + 8 * aW, 1);    % TPW (mm)

Pc = makePrecip(0.6 * season + 0.7 * aW + 0.4 * aX);   % coupled
Ps = makePrecip(0.6 * season + 0.8 * aX);              % seasonal only
Pi = Pc(randperm(nt));                                 % independent

%% CEI against duration
D = [1 4 8 16 40 80];                     % steps of 3 h: 3h ... 10d
labels = {'3h', '12h', '1d', '2d', '5d', '10d'};
cases = {Pc, Ps, Pi};
names = {'coupled', 'seasonal only', 'independent'};

ceiLegacy = nan(numel(cases), numel(D));  % Fref = 0.005 (original code)
ceiMedian = nan(numel(cases), numel(D));  % Fref = 0.5 (Eq. 2, default)
for k = 1:numel(cases)
    for j = 1:numel(D)
        ceiLegacy(k, j) = cei_compute(cases{k}, W, 'Duration', D(j), ...
            'EventsPerYear', 1, 'NumYears', nYears, 'Reference', 0.005);
        ceiMedian(k, j) = cei_compute(cases{k}, W, 'Duration', D(j), ...
            'EventsPerYear', 1, 'NumYears', nYears);
    end
end

fprintf('CEI, 1 event per year, Fref = 0.005 (original code)\n');
fprintf('%-14s', 'case'); fprintf('%7s', labels{:}); fprintf('\n');
for k = 1:numel(cases)
    fprintf('%-14s', names{k}); fprintf('%7.3f', ceiLegacy(k, :)); fprintf('\n');
end
fprintf('\nCEI, 1 event per year, Fref = 0.5 (Eq. 2, default)\n');
fprintf('%-14s', 'case'); fprintf('%7s', labels{:}); fprintf('\n');
for k = 1:numel(cases)
    fprintf('%-14s', names{k}); fprintf('%7.3f', ceiMedian(k, :)); fprintf('\n');
end

%% Event-level view for D = 8 (1 day), coupled case
[c8, info] = cei_compute(Pc, W, 'Duration', 8, 'EventsPerYear', 1, ...
    'NumYears', nYears);
fprintf('\nCoupled, D = 1 day: CEI = %.3f, wet-only CEI = %.3f, %d events\n', ...
    c8, info.ceiWet, info.nEvents);

%% Plots
hours = D * dt;                           % 3, 12, 24, 48, 120, 240 h
figure('Color', 'w', 'Position', [100 100 950 380]);

subplot(1, 2, 1)
semilogx(hours, ceiMedian', '-o', 'LineWidth', 1.2);
set(gca, 'XTick', hours, 'XTickLabel', labels, 'XMinorTick', 'off');
xlim([2.5 300]); ylim([-0.2 1.05]); grid on
xlabel('Accumulation duration'); ylabel('CEI');
legend(names, 'Location', 'southeast');
title('CEI against duration');

subplot(1, 2, 2)
[~, infoI] = cei_compute(Pi, W, 'Duration', 8, 'EventsPerYear', 1, ...
    'NumYears', nYears);
edges = 0:0.1:1;
histogram(info.Fw, edges, 'FaceAlpha', 0.6); hold on
histogram(infoI.Fw, edges, 'FaceAlpha', 0.6); hold off
xlabel('F_W at the P events'); ylabel('Number of events'); grid on
legend(sprintf('coupled, CEI = %.2f', c8), ...
    sprintf('independent, CEI = %.2f', infoI.cei), 'Location', 'northwest');
title('D = 1 day, 1 event per year');

%% Local functions
function a = ar1(nt, dt)
% AR(1) anomaly with unit variance and a 3-day e-folding time
phi = exp(-dt / 72);
a = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
end

function P = makePrecip(s)
% Wet probability and intensity both increase with the driver s
wet = rand(numel(s), 1) < 1 ./ (1 + exp(-(1.5 * s - 1.5)));
P = zeros(numel(s), 1);
P(wet) = exp(0.8 * randn(nnz(wet), 1)) .* exp(0.6 * s(wet));
end
