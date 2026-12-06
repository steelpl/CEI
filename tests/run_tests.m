function results = run_tests(legacyDir)
%RUN_TESTS Tests for the CEI functions.
%
%   RUN_TESTS runs all tests that need base MATLAB only.
%   RUN_TESTS(LEGACYDIR) also compares cei_compute with the original
%   per-cell code (legacy_cei_cell.m) and cei_nonexceed with invprctile.m.
%   LEGACYDIR is the folder holding invprctile.m (the original
%   2021/06.TPW_3hourly folder). These comparisons also need findpeaks
%   (Signal Processing Toolbox) and are skipped if it is missing.
%
%   RESULTS is a table with one row per test (test, status, message);
%   status is PASS, FAIL or SKIP.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));
addpath(here);
if nargin >= 1 && ~isempty(legacyDir)
    addpath(legacyDir);
end

tests = {
    @t_nonexceed_basic
    @t_findpeaks_basic
    @t_accumulate
    @t_perfect_concurrency
    @t_independent_baseline
    @t_reference_option
    @t_block_equals_moving_D1
    @t_too_few_events
    @t_grid_matches_cell
    @t_expfit_recovers
    @t_jttrend
    @t_findpeaks_vs_toolbox
    @t_nonexceed_vs_invprctile
    @t_legacy_regression
    };

names = cell(numel(tests), 1);
status = cell(numel(tests), 1);
msgs = cell(numel(tests), 1);
for k = 1:numel(tests)
    names{k} = func2str(tests{k});
    try
        m = tests{k}();
        status{k} = 'PASS';
        if isempty(m), m = 'ok'; end
        msgs{k} = m;
    catch err
        if strncmp(err.message, 'SKIP', 4)
            status{k} = 'SKIP';
        else
            status{k} = 'FAIL';
        end
        msgs{k} = err.message;
    end
    fprintf('%-30s %-5s %s\n', names{k}, status{k}, msgs{k});
end
results = table(names, status, msgs, 'VariableNames', {'test', 'status', 'message'});
fprintf('\n%d passed, %d failed, %d skipped\n', nnz(strcmp(status, 'PASS')), ...
    nnz(strcmp(status, 'FAIL')), nnz(strcmp(status, 'SKIP')));
end

% ---------------------------------------------------------------- data
function [P, W] = synth(nYears, coupling, seed)
rng(seed);
dt = 3; nt = round(nYears * 365.25 * 24 / dt);
tDay = (0:nt-1)' * dt / 24;
phi = exp(-dt / 72);
aW = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
aX = filter(sqrt(1 - phi^2), [1 -phi], randn(nt, 1));
W = max(30 + 10 * sin(2 * pi * tDay / 365.25) + 8 * aW, 1);
s = coupling * aW + sqrt(1 - coupling^2) * aX;
wet = rand(nt, 1) < 1 ./ (1 + exp(-(1.5 * s - 1.5)));
P = zeros(nt, 1);
P(wet) = exp(0.8 * randn(nnz(wet), 1)) .* exp(0.6 * s(wet));
P = round(P * 10) / 10;                   % 0.1 mm resolution, many ties
W = round(W * 10) / 10;
end

% --------------------------------------------------------------- tests
function m = t_nonexceed_basic()
x = (1:10)';
F = cei_nonexceed(x, [5; 0; 11; 5.5; NaN]);
assert(abs(F(1) - 0.45) < 1e-12, 'F(5) should be 0.45');
assert(F(2) == 0 && F(3) == 1, 'out-of-range values should give 0 and 1');
assert(abs(F(4) - 0.5) < 1e-12, 'F(5.5) should be 0.5');
assert(isnan(F(5)), 'NaN query should give NaN');
F0 = cei_nonexceed([0 0 0 1 2], 0);       % ties take the largest rank
assert(abs(F0 - 0.5) < 1e-12, 'tie handling');
F1 = cei_nonexceed([3 3 3], [2 3 4]);
assert(isequal(F1, [0 1 1]), 'single distinct value');
m = '';
end

function m = t_findpeaks_basic()
y = [0 1 0 3 0 2 0];
[p, l] = cei_findpeaks(y, 0);
assert(isequal(l', [2 4 6]) && isequal(p', [1 3 2]), 'all local maxima');
[~, l] = cei_findpeaks(y, 2);
assert(isequal(l', 4), 'separation removes smaller neighbours');
[~, l] = cei_findpeaks([0 2 2 0 1 0], 0);
assert(isequal(l', [2 5]), 'plateau peak at first sample');
[~, l] = cei_findpeaks([5 1 1 5], 0);
assert(isempty(l), 'end points are not peaks');
m = '';
end

function m = t_accumulate()
x = [1 2 NaN 4 5 6]';
[m3, t3] = cei_accumulate(x, 3, 'moving');
assert(isequal(m3', [1 3 3 6 9 15]) && isequal(t3', 1:6), 'moving sum');
[b3, tb] = cei_accumulate(x, 3, 'block');
assert(isequal(b3', [3 15]) && isequal(tb', [3 6]), 'block sum');
m = '';
end

function m = t_perfect_concurrency()
[P, ~] = synth(10, 1, 11);
for D = [1 8 40]
    c = cei_compute(P, P, 'Duration', D, 'NumYears', 10);
    assert(abs(c - 1) < 1e-12, sprintf('W = P should give CEI = 1 (D = %d)', D));
end
m = '';
end

function m = t_independent_baseline()
[P, W] = synth(20, 1, 12);
rng(5);
Pi = P(randperm(numel(P)));
c1 = cei_compute(Pi, W, 'EventsPerYear', 10, 'NumYears', 20, 'Reference', 0.005);
c2 = cei_compute(Pi, W, 'EventsPerYear', 10, 'NumYears', 20);
assert(abs(c1 - 0.5) < 0.06, sprintf('legacy CEI of independent W = %.3f, expected about 0.5', c1));
assert(abs(c2) < 0.12, sprintf('median-anchored CEI of independent W = %.3f, expected about 0', c2));
cc = cei_compute(P, W, 'EventsPerYear', 10, 'NumYears', 20);
assert(cc > c2 + 0.3, 'coupled CEI should exceed the independent baseline');
d = cei_compute(Pi, W, 'EventsPerYear', 10, 'NumYears', 20, 'Reference', 0.5);
assert(c2 == d, 'default Reference should be 0.5');
m = sprintf('independent %.3f (legacy), %.3f (Eq. 2); coupled %.3f (Eq. 2)', c1, c2, cc);
end

function m = t_reference_option()
[P, W] = synth(10, 0.7, 13);
[~, info] = cei_compute(P, W, 'Duration', 4, 'NumYears', 10);
for fref = [0 0.005 0.5]
    c = cei_compute(P, W, 'Duration', 4, 'NumYears', 10, 'Reference', fref);
    cManual = 1 - mean((info.Fp - info.Fw) ./ (info.Fp - fref));
    assert(abs(c - cManual) < 1e-12, 'Reference not applied as documented');
end
m = '';
end

function m = t_block_equals_moving_D1()
[P, W] = synth(10, 0.7, 14);
a = cei_compute(P, W, 'Duration', 1, 'NumYears', 10, 'Accumulation', 'moving');
b = cei_compute(P, W, 'Duration', 1, 'NumYears', 10, 'Accumulation', 'block');
assert(abs(a - b) < 1e-12, 'moving and block should agree for D = 1');
m = '';
end

function m = t_too_few_events()
[P, W] = synth(2, 0.7, 15);
c = cei_compute(P, W, 'EventsPerYear', 100, 'NumYears', 2);
assert(isnan(c), 'too few peaks should give NaN');
m = '';
end

function m = t_grid_matches_cell()
nt = round(3 * 365.25 * 8);
P = zeros(2, 3, nt); W = zeros(2, 3, nt);
for r = 1:2
    for c = 1:3
        [p, w] = synth(3, 0.3 * c, 100 + 10 * r + c);
        P(r, c, :) = p(1:nt); W(r, c, :) = w(1:nt);
    end
end
mask = true(2, 3); mask(2, 3) = false;
Pu = uint16(round(P * 10)); Wu = uint16(round(W * 10));
Pu(1, 1, 5) = 65535;                      % one missing value
out = cei_grid(Pu, Wu, 'Mask', mask, 'FillValue', 65535, ...
    'ScaleFactor', 10, 'Duration', 8, 'NumYears', 3);
assert(isnan(out.CEI(2, 3)), 'masked cell should be NaN');
for r = 1:2
    for c = 1:3
        if ~mask(r, c), continue; end
        p = double(squeeze(Pu(r, c, :))); p(p == 65535) = NaN; p = p / 10;
        w = double(squeeze(Wu(r, c, :))) / 10;
        [v, info] = cei_compute(p, w, 'Duration', 8, 'NumYears', 3);
        assert(abs(out.CEI(r, c) - v) < 1e-12, 'grid CEI differs from cell CEI');
        assert(abs(out.CEIwet(r, c) - info.ceiWet) < 1e-12, 'grid wet CEI differs');
    end
end
m = '';
end

function m = t_expfit_recovers()
x = [0 9 21 45 117 237];
y = 0.92 * exp(-0.0011 * x);
[b, a, info] = cei_expfit(x, y, 'fminsearch');
assert(abs(b + 0.0011) < 1e-7 && abs(a - 0.92) < 1e-7, 'fminsearch fit');
assert(abs(info.efoldTime - 1 / 0.0011) < 1e-2, 'e-folding time');
rng(3);
yn = y + 0.005 * randn(size(y));
[b1, a1] = cei_expfit(x, yn, 'fminsearch');
m = sprintf('noisy fit b = %.5f, a = %.4f', b1, a1);
if ~isempty(ver('curvefit')) && license('test', 'Curve_Fitting_Toolbox')
    [b2, a2] = cei_expfit(x, yn, 'fit');
    assert(abs(b1 - b2) < 1e-5 && abs(a1 - a2) < 1e-4, ...
        sprintf('fminsearch (%.6f) and fit (%.6f) disagree', b1, b2));
    m = [m, '; matches fit(exp1)'];
end
end

function m = t_jttrend()
rng(4);
k = 6; n = 200;
x = []; g = [];
for j = 1:k
    x = [x; 0.9 - 0.03 * j + 0.05 * randn(n, 1)]; %#ok<AGROW>
    g = [g; j * ones(n, 1)]; %#ok<AGROW>
end
r1 = cei_jttrend(x, g);
assert(strcmp(r1.direction, 'Decreasing') && r1.p < 1e-6, 'decreasing trend not detected');
x0 = 0.8 + 0.05 * randn(k * n, 1);
r0 = cei_jttrend(x0, g);
assert(abs(r0.Uratio - 1) < 0.05, 'U ratio under no trend should be near 1');
assert(abs(r0.UratioLegacy - 5/6) < 0.05, 'legacy U ratio under no trend should be near 5/6');
% brute-force U for a small case
xs = [1 2 2 3 1 4]'; gs = [1 1 2 2 3 3]';
U = 0;
for i = 1:3
    for j = i+1:3
        a = xs(gs == i); b = xs(gs == j);
        for q = 1:numel(a)
            U = U + sum(a(q) < b) + 0.5 * sum(a(q) == b);
        end
    end
end
rs = cei_jttrend(xs, gs);
assert(abs(rs.U - U) < 1e-12, 'U statistic');
m = sprintf('no-trend U ratio %.3f, legacy %.3f', r0.Uratio, r0.UratioLegacy);
end

function m = t_findpeaks_vs_toolbox()
if isempty(which('findpeaks'))
    error('SKIP: findpeaks not available');
end
[P, ~] = synth(5, 0.7, 21);
for D = [1 8 40]
    x = movsum(P, [D-1 0], 'omitnan');
    for d = [0 36 4.5]
        [p1, l1] = findpeaks(x, 'MinPeakDistance', d);
        [p2, l2] = cei_findpeaks(x, d);
        assert(isequal(l1(:), l2(:)) && isequal(p1(:), p2(:)), ...
            sprintf('peaks differ for D = %d, distance = %g', D, d));
    end
end
m = '';
end

function m = t_nonexceed_vs_invprctile()
if isempty(which('invprctile'))
    error('SKIP: invprctile not on path (pass the legacy folder)');
end
[P, W] = synth(5, 0.7, 22);
P(100:120) = NaN;
q = [P(1:500); W(1:500); -1; 1e6];
for x = {P, W}
    a = cei_nonexceed(x{1}, q);
    b = invprctile(x{1}, q) / 100;
    assert(max(abs(a(:) - b(:)), [], 'omitnan') < 1e-12, 'differs from invprctile');
    assert(isequal(isnan(a(:)), isnan(b(:))), 'NaN pattern differs');
end
m = '';
end

function m = t_legacy_regression()
if isempty(which('findpeaks')) || isempty(which('invprctile'))
    error('SKIP: needs findpeaks and invprctile');
end
worst = 0; nCmp = 0;
for seed = 31:33
    [P, W] = synth(8, 0.6, seed);
    P(50:60) = NaN;
    for N = [0.5 1 5]
        for D = [1 4 8 16 40 80]
            [a1, w1, a2, w2] = legacy_cei_cell(P, W, N, D, 8);
            [c1, i1] = cei_compute(P, W, 'Duration', D, 'EventsPerYear', N, ...
                'NumYears', 8, 'Accumulation', 'moving', 'Reference', 0.005);
            [c2, i2] = cei_compute(P, W, 'Duration', D, 'EventsPerYear', N, ...
                'NumYears', 8, 'Accumulation', 'block', 'Reference', 0.005);
            v = [a1 w1 a2 w2] - [c1 i1.ceiWet c2 i2.ceiWet];
            assert(isequal(isnan([a1 w1 a2 w2]), isnan([c1 i1.ceiWet c2 i2.ceiWet])), ...
                sprintf('NaN pattern differs (N = %g, D = %d)', N, D));
            worst = max([worst, abs(v(~isnan(v)))]);
            nCmp = nCmp + 1;
        end
    end
end
assert(worst < 1e-12, sprintf('max difference from legacy code %.3g', worst));
m = sprintf('%d cases, max |difference| %.2g', nCmp, worst);
end
