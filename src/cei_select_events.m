function [ex, idx] = cei_select_events(xD, nEvents, minPeakDistance)
%CEI_SELECT_EVENTS Largest n independent peaks of an accumulated series.
%
%   [EX, IDX] = CEI_SELECT_EVENTS(XD, N, D) finds the local maxima of XD
%   separated by more than D samples (cei_findpeaks), keeps the N largest
%   and returns them in time order. If fewer than N peaks exist, EX and
%   IDX are empty (the original code then leaves the grid cell as NaN).
%
%   Ties in peak height keep the earlier peak (stable sort), as sortrows
%   did in the original code.

[pks, locs] = cei_findpeaks(xD, minPeakDistance);
if numel(pks) < nEvents
    ex = zeros(0, 1);
    idx = zeros(0, 1);
    return
end
[~, ord] = sort(pks, 'descend');
keep = sort(ord(1:nEvents));
idx = locs(keep);
ex = pks(keep);
end
