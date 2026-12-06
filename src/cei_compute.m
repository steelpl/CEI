function [cei, info] = cei_compute(P, W, varargin)
%CEI_COMPUTE Concurrent Extremes Index (CEI) for one pair of time series.
%
%   CEI = CEI_COMPUTE(P, W) returns the CEI between precipitation P and a
%   covariate W (e.g. total precipitable water, TPW) sampled on the same
%   regular time axis (default 3-hourly).
%
%   [CEI, INFO] = CEI_COMPUTE(P, W, Name, Value, ...) sets options and
%   returns event-level details.
%
%   Definition (Kim et al., 2022, 2024)
%   ----------
%   1. P and W are accumulated over D time steps (cei_accumulate).
%   2. The n largest independent peaks of accumulated P are selected,
%      n = floor(EventsPerYear * NumYears), with peaks separated by more
%      than MinSepDays (cei_select_events).
%   3. For each event i (time t_i):
%        Fp(i) = non-exceedance probability of P_D(t_i) in the P_D sample
%        Fw(i) = non-exceedance probability of W_D(t_i) in the W_D sample
%      (empirical, Hazen plotting position; cei_nonexceed).
%   4. CEI = 1 - mean( (Fp - Fw) ./ (Fp - Fref) )
%      Kim et al. (2024), Eq. (2): CEI = 1 - E[(FP(EP) - FW(W|EP)) /
%      (FP(EP) - 0.5)]
%
%   CEI = 1 when W is as extreme as P at every event (Fw = Fp).
%   CEI = 0 when Fw = Fref at every event.
%   Values above 1 occur when Fw > Fp (W rarer than P).
%
%   Options (Name, Value)
%   ---------------------
%   'Duration'      D, accumulation window in time steps            (1)
%   'EventsPerYear' N, extreme events per year                       (1)
%   'NumYears'      years in the record                 (record length)
%                   default: round(numel(P) * StepHours / 24 / 365.25)
%   'StepHours'     time step of P and W in hours                    (3)
%   'MinSepDays'    minimum separation of P events in days         (4.5)
%                   (the original code used 4.5; Kim et al. 2024 state 4)
%   'Accumulation'  'moving' or 'block'                       ('moving')
%   'Reference'     Fref in probability units (0 to 1)            (0.5)
%
%   Note on 'Reference'
%   -------------------
%   The default Fref = 0.5 is Eq. (2) of Kim et al. (2024): CEI = 0 when
%   there is no relation between EP and W (Fw = 0.5).
%   The original research code (2021/06.TPW_3hourly/b1cal_Ex_R_PW_Prob.m)
%   took Fp and Fw from invprctile, which returns PERCENT (0 to 100), and
%   then subtracted 0.5, i.e. Fref = 0.005 in probability units. Use
%   'Reference', 0.005 to reproduce the stored CIaall1 / CIaall2 fields
%   and the published figures. On that scale an independent W gives CEI
%   of about 0.5 (CEI is close to mean(Fw ./ Fp)).
%
%   Outputs
%   -------
%   CEI    scalar, NaN if fewer than n peaks are found
%   INFO   struct with fields
%            cei, ceiWet  CEI and the wet-only variant (Fp and Fw computed
%                         from time steps with P_D > 0; CIwall in the
%                         original code)
%            nEvents      n
%            t            event times (indices of the original series)
%            Pex, Wex     accumulated P and W at the events
%            Fp, Fw       non-exceedance probabilities (all time steps)
%            FpWet, FwWet non-exceedance probabilities (wet time steps)
%            minPeakDist  peak separation used, in accumulated samples
%            opts         options used
%
%   Example
%   -------
%   [c, info] = cei_compute(P, W, 'Duration', 8, 'EventsPerYear', 1);
%
%   References
%   ----------
%   Kim, S., Sharma, A., Wasko, C., & Nathan, R. (2022). Linking total
%   precipitable water to precipitation extremes globally. Earth's Future,
%   10(2), e2021EF002473. https://doi.org/10.1029/2021EF002473
%   Kim, S., Wasko, C., Sharma, A., & Nathan, R. (2024). The role of
%   regional water vapor dynamics in creating precipitation extremes.
%   Journal of Hydrology X, 24, 100181.
%   https://doi.org/10.1016/j.hydroa.2024.100181
%
%   See also CEI_GRID, CEI_SELECT_EVENTS, CEI_NONEXCEED, CEI_EXPFIT.

opts = parseOptions(numel(P), varargin{:});

D = opts.Duration;
[PD, tIdx] = cei_accumulate(P, D, opts.Accumulation);
WD = cei_accumulate(W, D, opts.Accumulation);

% peak separation in accumulated samples, as in the original code
stepsPerDay = 24 / opts.StepHours;
if strcmpi(opts.Accumulation, 'moving')
    minDist = max(opts.MinSepDays * stepsPerDay, D);
else
    minDist = opts.MinSepDays * stepsPerDay / D;
end

nEvents = floor(opts.EventsPerYear * opts.NumYears + 1e-9);

info = struct('cei', NaN, 'ceiWet', NaN, 'nEvents', nEvents, ...
    't', [], 'Pex', [], 'Wex', [], 'Fp', [], 'Fw', [], ...
    'FpWet', [], 'FwWet', [], 'minPeakDist', minDist, 'opts', opts);
cei = NaN;

if nEvents < 1 || all(isnan(P(:))) || all(isnan(W(:)))
    return
end

[Pex, iEv] = cei_select_events(PD, nEvents, minDist);
if isempty(iEv)
    return
end
Wex = WD(iEv);

Fp = cei_nonexceed(PD, Pex);
Fw = cei_nonexceed(WD, Wex);
cei = 1 - mean((Fp - Fw) ./ (Fp - opts.Reference));

wet = PD > 0;
FpWet = cei_nonexceed(PD(wet), Pex);
FwWet = cei_nonexceed(WD(wet), Wex);
ceiWet = 1 - mean((FpWet - FwWet) ./ (FpWet - opts.Reference));

info.cei = cei;
info.ceiWet = ceiWet;
info.t = tIdx(iEv);
info.Pex = Pex;
info.Wex = Wex;
info.Fp = Fp;
info.Fw = Fw;
info.FpWet = FpWet;
info.FwWet = FwWet;
end

% -------------------------------------------------------------------------
function opts = parseOptions(nt, varargin)
p = inputParser;
p.FunctionName = 'cei_compute';
p.addParameter('Duration', 1, @(v) isscalar(v) && v >= 1 && v == fix(v));
p.addParameter('EventsPerYear', 1, @(v) isscalar(v) && v > 0);
p.addParameter('NumYears', [], @(v) isempty(v) || (isscalar(v) && v > 0));
p.addParameter('StepHours', 3, @(v) isscalar(v) && v > 0);
p.addParameter('MinSepDays', 4.5, @(v) isscalar(v) && v >= 0);
p.addParameter('Accumulation', 'moving', @(v) any(strcmpi(v, {'moving', 'block'})));
p.addParameter('Reference', 0.5, @(v) isscalar(v) && v >= 0 && v < 1);
p.parse(varargin{:});
opts = p.Results;
if isempty(opts.NumYears)
    opts.NumYears = round(nt * opts.StepHours / 24 / 365.25);
end
end
