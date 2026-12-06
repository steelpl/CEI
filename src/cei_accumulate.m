function [xD, tIdx] = cei_accumulate(x, D, mode)
%CEI_ACCUMULATE Accumulate a time series over D consecutive time steps.
%
%   [XD, TIDX] = CEI_ACCUMULATE(X, D, MODE)
%     MODE = 'moving' : trailing moving sum, XD(t) = sum(X(t-D+1:t)).
%                       The first D-1 values are partial sums.
%                       TIDX = (1:numel(X))'.
%     MODE = 'block'  : non-overlapping D-step totals, taken from the
%                       moving sum at t = D, 2D, 3D, ...
%                       TIDX holds the last time step of each block.
%
%   NaNs are skipped in the sums (movsum 'omitnan'), as in the original
%   research code, so a missing value contributes zero.

if nargin < 3 || isempty(mode)
    mode = 'moving';
end
x = double(x(:));
m = movsum(x, [D-1, 0], 'omitnan');

switch lower(mode)
    case 'moving'
        xD = m;
        tIdx = (1:numel(x))';
    case 'block'
        tIdx = (D:D:numel(x))';
        xD = m(tIdx);
    otherwise
        error('cei_accumulate:BadMode', 'MODE must be ''moving'' or ''block''.');
end
end
