function out = cei_grid(P, W, varargin)
%CEI_GRID CEI for every cell of gridded time series.
%
%   OUT = CEI_GRID(P, W, Name, Value, ...) applies cei_compute to each grid
%   cell of P and W, both NR x NC x NT arrays on the same grid and time
%   axis. Integer-coded arrays (e.g. uint16 with a fill value and a scale
%   factor) are decoded cell by cell, so the full arrays are never
%   converted to double.
%
%   Grid options (Name, Value)
%   --------------------------
%   'Mask'         NR x NC logical, cells to compute          (all true)
%   'FillValue'    fill value of P and W, scalar or [fillP fillW]  ([])
%   'ScaleFactor'  divide decoded values by this, scalar or [sP sW] (1)
%   'UseParallel'  run rows with parfor (Parallel Computing Toolbox)
%                                                                (false)
%   'Verbose'      print progress every 10 rows                  (false)
%
%   All other Name, Value pairs are passed to cei_compute ('Duration',
%   'EventsPerYear', 'NumYears', 'StepHours', 'MinSepDays',
%   'Accumulation', 'Reference'; default Reference = 0.5, Eq. (2) of
%   Kim et al. 2024).
%
%   OUT fields
%   ----------
%   CEI       NR x NC, CEI (CIaall1 or CIaall2 in the original code)
%   CEIwet    NR x NC, wet-only CEI (CIwall1 or CIwall2)
%   nEvents   number of events per cell
%   opts      options passed to cei_compute
%
%   Example (original ERA5 / MSWEP set-up: 3-hourly, uint16)
%   -------
%   mask = false(180, 360); mask(31:150, :) = true;
%   out = cei_grid(P_all, TPW_all, 'Mask', mask, 'FillValue', 65535, ...
%         'ScaleFactor', 10, 'Duration', 8, 'EventsPerYear', 1, ...
%         'NumYears', 38);
%   Add 'Reference', 0.005 to reproduce the original CIaall1 fields.
%
%   See also CEI_COMPUTE.

[nr, nc, nt] = size(P);
if ~isequal(size(W), [nr, nc, nt])
    error('cei_grid:SizeMismatch', 'P and W must have the same size.');
end

[gopts, ceiArgs] = splitOptions(nr, nc, varargin{:});
fillP = gopts.FillValue; fillW = gopts.FillValue;
if numel(gopts.FillValue) == 2
    fillP = gopts.FillValue(1); fillW = gopts.FillValue(2);
end
sP = gopts.ScaleFactor(1); sW = gopts.ScaleFactor(end);
mask = logical(gopts.Mask);
verbose = gopts.Verbose;

if gopts.UseParallel
    nWorkers = Inf;
else
    nWorkers = 0;   % parfor with 0 workers runs serially in the client
end

CEI = nan(nr, nc);
CEIwet = nan(nr, nc);
nEv = nan(nr, nc);

parfor (r = 1:nr, nWorkers)
    rowC = nan(1, nc);
    rowW = nan(1, nc);
    rowN = nan(1, nc);
    Pr = P(r, :, :);
    Wr = W(r, :, :);
    mr = mask(r, :);
    for c = 1:nc
        if ~mr(c)
            continue
        end
        p = decode(reshape(Pr(1, c, :), [], 1), fillP, sP);
        w = decode(reshape(Wr(1, c, :), [], 1), fillW, sW);
        [v, info] = cei_compute(p, w, ceiArgs{:});
        rowC(c) = v;
        rowW(c) = info.ceiWet;
        rowN(c) = info.nEvents;
    end
    CEI(r, :) = rowC;
    CEIwet(r, :) = rowW;
    nEv(r, :) = rowN;
    if verbose && mod(r, 10) == 0
        fprintf('cei_grid: row %d / %d\n', r, nr);
    end
end

out.CEI = CEI;
out.CEIwet = CEIwet;
out.nEvents = nEv;
out.opts = ceiArgs;
end

% -------------------------------------------------------------------------
function x = decode(x, fillValue, scale)
x = double(x);
if ~isempty(fillValue)
    x(x == fillValue) = NaN;
end
x = x / scale;
end

function [g, rest] = splitOptions(nr, nc, varargin)
g = struct('Mask', true(nr, nc), 'FillValue', [], 'ScaleFactor', 1, ...
    'UseParallel', false, 'Verbose', false);
names = fieldnames(g);
rest = {};
if mod(numel(varargin), 2) ~= 0
    error('cei_grid:BadOptions', 'Options must be Name, Value pairs.');
end
for k = 1:2:numel(varargin)
    hit = strcmpi(varargin{k}, names);
    if any(hit)
        g.(names{hit}) = varargin{k+1};
    else
        rest = [rest, varargin(k:k+1)]; %#ok<AGROW>
    end
end
end
