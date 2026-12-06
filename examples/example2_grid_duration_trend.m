%% Example 2: CEI on a small synthetic grid, decay with duration, JT test
% A 4 x 6 grid in which the coupling between P and W weakens from the
% left column (strong) to the right column (none). For each cell the
% script
%   1. computes CEI for D = 1, 4, 8, 16, 40, 80 (cei_grid),
%   2. fits CEI(t) = CEI3h exp(tau (t - 3)), t in hours (cei_expfit),
%      Eq. (3) of Kim et al. (2024),
%      With Eq. (2) CEI is near 0 for uncoupled cells and can be
%      negative; the exponential model is then poorly constrained and tau
%      is unstable (right-hand column), so interpret tau only where CEI is
%      clearly positive.
%   3. tests for an ordered trend of CEI across D over all cells
%      (cei_jttrend), as in d4JT_CEI_byD.m.
% The arrays are stored as uint16 with a fill value and scale factor, as
% the ERA5 / MSWEP inputs were, to show the decoding options.
%
% Requires base MATLAB only. Runtime: under a minute.

clear; clc; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

%% Synthetic grid
rng(2);
dt = 3; nYears = 10;
nt = round(nYears * 365.25 * 24 / dt);
tDay = (0:nt-1)' * dt / 24;
nr = 4; nc = 6;
coupling = linspace(1, 0, nc);            % 1 = coupled, 0 = independent

fillValue = 65535; scaleFactor = 10;
Pgrid = zeros(nr, nc, nt, 'uint16');
Wgrid = zeros(nr, nc, nt, 'uint16');
phi = exp(-dt / 72);
for r = 1:nr
    for c = 1:nc
        aW = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
        aX = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
        W = max(30 + 10 * sin(2 * pi * tDay / 365.25) + 8 * aW, 1);
        % driver of P: mixture of the W anomaly and an independent anomaly
        s = coupling(c) * aW + sqrt(1 - coupling(c)^2) * aX;
        pWet = 1 ./ (1 + exp(-(1.5 * s - 1.5)));
        wet = rand(nt, 1) < pWet;
        P = zeros(nt, 1);
        P(wet) = exp(0.8 * randn(nnz(wet), 1)) .* exp(0.6 * s(wet));
        P(rand(nt, 1) < 0.001) = NaN;      % a few missing values
        Pq = round(P * scaleFactor); Pq(isnan(P)) = fillValue;
        Pgrid(r, c, :) = uint16(min(Pq, fillValue));
        Wgrid(r, c, :) = uint16(round(W * scaleFactor));
    end
end

%% 1. CEI for each duration
D = [1 4 8 16 40 80];
CEI = nan(nr, nc, numel(D));
for j = 1:numel(D)
    out = cei_grid(Pgrid, Wgrid, 'FillValue', fillValue, ...
        'ScaleFactor', scaleFactor, 'Duration', D(j), ...
        'EventsPerYear', 1, 'NumYears', nYears);
    CEI(:, :, j) = out.CEI;
end

%% 2. Exponential decay with duration
x = 3 * D - 3;                            % t - 3 hours, Eq. (3)
B = nan(nr, nc); A = nan(nr, nc);
for r = 1:nr
    for c = 1:nc
        [B(r, c), A(r, c)] = cei_expfit(x, squeeze(CEI(r, c, :)), 'fminsearch');
    end
end

fprintf('Column-mean CEI (rows averaged), coupling from 1 to 0\n');
fprintf('%-6s', 'D'); fprintf('%8.2f', coupling); fprintf('\n');
for j = 1:numel(D)
    fprintf('%-6d', D(j)); fprintf('%8.3f', mean(CEI(:, :, j), 1)); fprintf('\n');
end
fprintf('%-6s', 'tau'); fprintf('%8.4f', mean(B, 1)); fprintf('   (1/hour)\n');

%% 3. Ordered trend of CEI across D, all cells pooled
xx = reshape(CEI, [], 1);
gg = reshape(repmat(reshape(1:numel(D), 1, 1, []), nr, nc, 1), [], 1);
jt = cei_jttrend(xx, gg);
fprintf('\nJT test across D: z = %.2f, p = %.3g, direction %s\n', ...
    jt.z, jt.p, jt.direction);
fprintf('U ratio = %.3f (no trend = 1), legacy U ratio = %.3f (no trend = %.3f)\n', ...
    jt.Uratio, jt.UratioLegacy, 1 - sum(jt.n.^2) / sum(jt.n)^2);

%% Plots
figure('Color', 'w', 'Position', [100 100 1200 360]);
subplot(1, 3, 1)
imagesc(CEI(:, :, 3)); axis image; colorbar; clim([-0.2 1]);
xlabel('Column (coupling 1 to 0)'); ylabel('Row'); title('CEI, D = 1 day');

subplot(1, 3, 2)
plot(x, squeeze(mean(CEI, 1))', '-o'); grid on
xlabel('t - 3 (hours)'); ylabel('CEI (row mean)');
legend(compose('coupling %.1f', coupling), 'Location', 'eastoutside', 'FontSize', 7);
title('CEI against duration');

subplot(1, 3, 3)
imagesc(B); axis image; colorbar;
xlabel('Column (coupling 1 to 0)'); ylabel('Row'); title('Fitted tau (1/hour)');
