function [pks, locs] = cei_findpeaks(y, minPeakDistance)
%CEI_FINDPEAKS Local maxima with a minimum separation (toolbox-free).
%
%   [PKS, LOCS] = CEI_FINDPEAKS(Y, D) returns the local maxima of the vector
%   Y and their indices, keeping only peaks that are more than D samples
%   away from any larger peak. Both outputs are column vectors in
%   ascending order of LOCS.
%
%   This reproduces findpeaks(Y, 'MinPeakDistance', D) of the Signal
%   Processing Toolbox for real, finite input:
%     - a peak is a sample (or the first sample of a flat plateau) that is
%       higher than its neighbours; the first and last samples are never
%       peaks;
%     - peaks are visited from the largest to the smallest and every
%       smaller peak with |loc - loc_i| <= D is removed.
%
%   D may be non-integer. D = 0 keeps all local maxima.

y = double(y(:));
n = numel(y);
pks = zeros(0, 1);
locs = zeros(0, 1);
if n < 3
    return
end

% local maxima (same logic as findpeaks/findLocalMaxima)
yT = [NaN; y; NaN];
iT = (1:numel(yT))';
yFinite = ~isnan(yT);
iNeq = [1; 1 + find((yT(1:end-1) ~= yT(2:end)) & ...
    (yFinite(1:end-1) | yFinite(2:end)))];
iT = iT(iNeq);
s = sign(diff(yT(iT)));
iMax = 1 + find(diff(s) < 0);
iPk = iT(iMax) - 1;

if isempty(iPk)
    return
end

% minimum peak distance (same logic as findpeaks)
if minPeakDistance > 0
    pk = y(iPk);
    [~, sortIdx] = sort(pk, 'descend');
    locsTemp = iPk(sortIdx);
    idelete = false(size(locsTemp));
    for i = 1:numel(locsTemp)
        if ~idelete(i)
            idelete = idelete | (locsTemp >= locsTemp(i) - minPeakDistance & ...
                locsTemp <= locsTemp(i) + minPeakDistance);
            idelete(i) = false;
        end
    end
    iPk = sort(locsTemp(~idelete));
end

locs = iPk(:);
pks = y(locs);
end
