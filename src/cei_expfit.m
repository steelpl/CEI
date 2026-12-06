function [b, a, info] = cei_expfit(x, y, method)
%CEI_EXPFIT Fit CEI(x) = a * exp(b * x) by least squares.
%
%   [B, A] = CEI_EXPFIT(X, Y) fits Y = A * exp(B * X), as fit(X, Y, 'exp1')
%   did in the original scripts (e1fit_TauD.m, e3fit_TauE.m). B is the
%   quantity stored there as 'Tau' (Tauall). It is a rate, not a time
%   scale: with X in hours, B has units of 1/hour, and the e-folding time
%   is -1/B (returned in INFO.efoldTime when B < 0).
%
%
%   Kim et al. (2024), Eq. (3): CEI(t) = CEI3h * exp(tau * (t - 3)), with t
%   the duration in hours (3, 12, 24, 48, 120, 240). Pass X = t - 3, which
%   is what e1fit_TauD.m used (X = 3*D - 3 for D = 1, 4, 8, 16, 40, 80
%   steps of 3 h); then B = tau and A is the fitted 3-hour value.
%   d2plot_CEI_Trend_byD_AR6.m used X = D, so its B (used there only to
%   order the regional curves) is 3 times larger.
%
%   [B, A, INFO] = CEI_EXPFIT(X, Y, METHOD)
%     METHOD = 'auto'       : Curve Fitting Toolbox if available, otherwise
%                             fminsearch (default)
%     METHOD = 'fit'        : fit(X, Y, 'exp1')
%     METHOD = 'fminsearch' : base-MATLAB nonlinear least squares started
%                             from a log-linear fit
%
%   NaNs are removed first. Fewer than 3 valid points give NaN.
%   INFO has fields sse, n, efoldTime, method.

if nargin < 3 || isempty(method)
    method = 'auto';
end
x = double(x(:)); y = double(y(:));
ok = ~isnan(x) & ~isnan(y);
x = x(ok); y = y(ok);

b = NaN; a = NaN;
info = struct('sse', NaN, 'n', numel(y), 'efoldTime', NaN, 'method', method);
if numel(y) < 3
    return
end

if strcmpi(method, 'auto')
    if hasCurveFitting()
        method = 'fit';
    else
        method = 'fminsearch';
    end
end
info.method = method;

switch lower(method)
    case 'fit'
        f = fit(x, y, 'exp1');
        a = f.a; b = f.b;
    case 'fminsearch'
        if all(y > 0)
            c = polyfit(x, log(y), 1);
            p0 = [exp(c(2)), c(1)];
        else
            p0 = [mean(y), 0];
        end
        sse = @(p) sum((p(1) * exp(p(2) * x) - y).^2);
        o = optimset('TolX', 1e-12, 'TolFun', 1e-16, ...
            'MaxIter', 2e4, 'MaxFunEvals', 4e4, 'Display', 'off');
        p = fminsearch(sse, p0, o);
        a = p(1); b = p(2);
    otherwise
        error('cei_expfit:BadMethod', 'Unknown method ''%s''.', method);
end

info.sse = sum((a * exp(b * x) - y).^2);
if b < 0
    info.efoldTime = -1 / b;
end
end

function tf = hasCurveFitting()
tf = ~isempty(ver('curvefit')) && license('test', 'Curve_Fitting_Toolbox');
end
