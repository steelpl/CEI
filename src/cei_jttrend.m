function res = cei_jttrend(x, g)
%CEI_JTTREND Jonckheere-Terpstra test for an ordered trend across groups.
%
%   RES = CEI_JTTREND(X, G) tests whether X tends to increase (or decrease)
%   with the ordered group index G = 1, 2, ..., k. In the CEI analysis the
%   groups are accumulation durations D (d4JT_CEI_byD.m) or event rarity N
%   (d7JT_CEI_byE.m), and X pools the CEI of all cells in a region.
%
%   This is a toolbox-free version of jttrend_modified.m (no crosstab,
%   combnk or boxplot) with two corrections that are reported separately:
%
%   RES fields
%   ----------
%   U          JT statistic, sum over group pairs i < j of
%              #(x_i < x_j) + 0.5 #(x_i == x_j)
%   EU, VarU   mean and variance of U under no trend (no tie correction,
%              as in the original)
%   z          (U - EU) / sqrt(VarU), signed
%   p          two-sided p-value, 2 * (1 - Phi(|z|))
%   pLegacy    one-sided p-value of the original code, 1 - Phi(|z|)
%   Uratio     U / EU, equals 1 under no trend
%   UratioLegacy  U / (N^2 / 4) of the original code and of Kim et al.
%              (2024, Section 6.6). Under no trend its expected value is
%              1 - sum(n_i^2) / N^2 (0.833 for 6 equal groups, 0.75 for 4),
%              not 1, so values slightly below 1 do not indicate a
%              decreasing trend.
%   direction  'Increasing', 'Decreasing' or 'No trend' from the sign of z
%   n          group sizes
%
%   NaNs in X are removed. G must hold positive integers.

x = x(:); g = g(:);
ok = ~isnan(x) & ~isnan(g);
x = x(ok); g = g(ok);
if any(g ~= fix(g)) || any(g < 1)
    error('cei_jttrend:BadGroups', 'G must hold positive integers.');
end

k = max(g);
n = accumarray(g, 1, [k, 1]);
N = sum(n);

U = 0;
for i = 1:k-1
    xi = x(g == i);
    for j = i+1:k
        xj = sort(x(g == j));
        if isempty(xi) || isempty(xj)
            continue
        end
        % count of xj greater than each xi, and ties, via sorted search
        nLess = numel(xj) - countLE(xj, xi);         % #(xi < xj)
        nTie = countLE(xj, xi) - countLT(xj, xi);    % #(xi == xj)
        U = U + sum(nLess) + 0.5 * sum(nTie);
    end
end

EU = (N^2 - sum(n.^2)) / 4;
VarU = (N^2 * (2*N + 3) - sum(n.^2 .* (2*n + 3))) / 72;
z = (U - EU) / sqrt(VarU);
Phi = @(t) 0.5 * erfc(-t / sqrt(2));

res.U = U;
res.EU = EU;
res.VarU = VarU;
res.z = z;
res.p = 2 * (1 - Phi(abs(z)));
res.pLegacy = 1 - Phi(abs(z));
res.Uratio = U / EU;
res.UratioLegacy = U / (N^2 / 4);
if z > 0
    res.direction = 'Increasing';
elseif z < 0
    res.direction = 'Decreasing';
else
    res.direction = 'No trend';
end
res.n = n;
end

% number of elements of sorted vector s that are <= each value of v
function c = countLE(s, v)
c = zeros(size(v));
for m = 1:numel(v)
    c(m) = find([s; Inf] > v(m), 1) - 1;
end
end

% number of elements of sorted vector s that are < each value of v
function c = countLT(s, v)
c = zeros(size(v));
for m = 1:numel(v)
    c(m) = find([s; Inf] >= v(m), 1) - 1;
end
end
