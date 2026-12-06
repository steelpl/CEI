function F = cei_nonexceed(x, xq)
%CEI_NONEXCEED Empirical non-exceedance probability (Hazen plotting position).
%
%   F = CEI_NONEXCEED(X, XQ) returns the non-exceedance probability of each
%   value in XQ within the sample X, in probability units (0 to 1).
%
%   Method (identical to invprctile.m by D. L. Shrestha with the default
%   'Hazen' plotting position, divided by 100):
%     1. Drop NaNs from X and sort it.
%     2. Assign p_i = (i - 0.5) / n to the i-th order statistic.
%     3. For tied values keep the largest rank (unique(...,'last')).
%     4. Interpolate linearly at XQ. XQ below min(X) gives 0 and XQ above
%        max(X) gives 1. If X has a single distinct value, F = 1 for
%        XQ >= that value and 0 otherwise.
%
%   The output has the same size as XQ. NaN in XQ gives NaN.

x = x(:);
x = sort(x(~isnan(x)));
n = numel(x);
F = nan(size(xq));
if n == 0
    return
end

pp = ((1:n)' - 0.5) ./ n;
[xu, ind] = unique(x, 'last');
pu = pp(ind);

xqv = xq(:);
if numel(xu) == 1
    Fv = double(xqv >= xu);
    Fv(isnan(xqv)) = NaN;
else
    Fv = interp1(xu, pu, xqv, 'linear');
    Fv(xqv < xu(1)) = 0;
    Fv(xqv > xu(end)) = 1;
end
F(:) = Fv;
end
