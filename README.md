# CEI: Concurrent Extremes Index

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/CEI&file=examples/example1_single_series.m)

![CEI overview: rain extremes, moisture percentiles at the events and CEI by duration](docs/cei_overview.png)

*Synthetic 3-hourly series, 20 years, 5 extreme rain events per year
(`docs/make_readme_figure.m`). Coupled: rain driven partly by the W
anomaly; seasonal only: rain shares only the seasonal cycle with W;
independent: coupled rain shuffled in time. (a) One year of 1-day rain and moisture W in
the coupled case; vertical lines mark the selected extreme rain events.
(b) Percentile of 1-day W at each event (dots, bar = median) and the
resulting CEI; the dotted line is the median of W (no relation).
(c) CEI by accumulation duration: 1 when W is as extreme as rain at every
event, 0 when there is no relation.*

MATLAB code for the Concurrent Extremes Index (CEI), which measures how
extreme total precipitable water (W) is at the times of extreme
precipitation (EP). CEI was proposed in Kim et al. (2022) and applied to
durations from 3 hours to 10 days and to event rarities from 0.5 to 10
events per year in Kim et al. (2024).

The code is a cleaned, toolbox-free version of the analysis scripts behind
Kim et al. (2024) (folder `01.Research/2021/06.TPW_3hourly`: ERA5 total
column water vapour and MSWEP V2.2 precipitation, 1 degree, 3-hourly, IPCC
AR6 land regions). It implements Eq. (2) of the paper by default and can
reproduce the original CEI fields exactly (see "Original code and paper").

## Source publications

Please cite the original articles when using CEI:

> Kim, S., Sharma, A., Wasko, C., & Nathan, R. (2022). Linking total
> precipitable water to precipitation extremes globally. *Earth's Future*,
> 10(2), e2021EF002473. https://doi.org/10.1029/2021EF002473

> Kim, S., Wasko, C., Sharma, A., & Nathan, R. (2024). The role of
> regional water vapor dynamics in creating precipitation extremes.
> *Journal of Hydrology X*, 24, 100181.
> https://doi.org/10.1016/j.hydroa.2024.100181

Related conference paper on the duration analysis:

> Kim, S., Lee, G., & Sharma, A. (2023). Evaluating the impact of rainfall
> duration on the relationship between atmospheric moisture and extreme
> precipitation. *MODSIM2023, 25th International Congress on Modelling and
> Simulation*, Darwin, NT, Australia.
> https://www.mssanz.org.au/modsim2023/files/kim530.pdf

## Definition (Kim et al., 2024)

Section 6.4 of Kim et al. (2024) defines the index as

```
CEI = 1 - E[ (FP(EP) - FW(W|EP)) / (FP(EP) - 0.5) ]        (Eq. 2)
```

where FX is the cumulative distribution function (CDF) of variable X and
E is the expectation over the selected extreme events. CEI is 1 when EP
coincides with extreme W (FW = FP) and 0 when there is no relation
(FW(W|EP) = 0.5). Extreme precipitation is the largest events at a given
rate of occurrence (E events per year on average), separated by a minimum
interval to keep them independent.

The change of CEI with duration t (hours) is summarised by

```
CEI(t) = CEI3h exp( tau (t - 3) ),   t = 3, 12, 24, 48, 120, 240   (Eq. 3)
```

and ordered trends of CEI across durations or rarities are tested with the
Jonckheere-Terpstra test (Section 6.6).

### Implementation

For accumulation duration D (time steps) and rarity N (events per year),
`cei_compute`:

1. accumulates P and W over D steps (trailing moving sum by default);
2. selects the n = floor(N x years) largest peaks of accumulated P that
   are separated by more than max(4.5 days, D);
3. takes the empirical non-exceedance probabilities (Hazen plotting
   position) of accumulated P and W at each event, Fp(i) and Fw(i);
4. returns `CEI = 1 - mean((Fp - Fw) ./ (Fp - Fref))` with Fref = 0.5 by
   default (Eq. 2), and a wet-only variant (CDFs from steps with P > 0)
   as `info.ceiWet`.

`cei_expfit` fits Eq. 3 (pass x = t - 3; the fitted rate is tau) and
`cei_jttrend` runs the Jonckheere-Terpstra test.

## Original code and paper: differences to be aware of

The default options follow the paper. The original scripts differ from it
in the points below; each one can be reproduced with an option, and the
regression test confirms exact agreement with the original code.

| # | Item | Kim et al. (2024) | Original code (2021) | Here |
|---|---|---|---|---|
| 1 | CEI anchor | `FP(EP) - 0.5`, CDFs in probability, no relation gives 0 | `invprctile` returns percent (0 to 100) and 0.5 is subtracted, so the anchor is the 0.5th percentile; no relation gives about 0.5 | `'Reference', 0.5` (default); `'Reference', 0.005` reproduces the code |
| 2 | Event separation | at least 4 days | 4.5 days (36 steps), or D if longer | `'MinSepDays', 4.5` (default) |
| 3 | Record length | 37 years, 1980-2016 | `b1cal` date list 1979-2016, n = N x 38 events | `'NumYears'` set by the user |
| 4 | U ratio | U / (N^2/4), "no trend" taken as 1 | same | `cei_jttrend` returns U / E[U] and the legacy ratio |
| 5 | tau | Eq. 3 with t - 3 | `e1fit_TauD.m`: x = 3D - 3 = t - 3 (consistent) | `cei_expfit(t - 3, CEI)` |

Notes:

- Item 1 matters most. With the original scale CEI is close to
  mean(Fw ./ Fp): independent series give about 0.5 instead of 0, and all
  stored `CIaall1` / `CIwall1` fields and the figures built from them
  (Figs. 1 to 4, S2, S3) are on this scale. Because Fp is close to 1 for
  extreme events, CEI (Eq. 2) is approximately 2 x CEI (original) - 1, so
  rankings and trends across regions, durations and rarities are largely
  preserved, but the absolute values and the meaning of 0 differ from
  Eq. 2 (an original value of 0.75 corresponds to about 0.5).
- Item 4: the expected U under no trend is (N^2 - sum n_i^2) / 4, not
  N^2 / 4. For six equal groups (durations) the no-trend U ratio is
  therefore 0.83, and for four groups (rarities) 0.75. Significant cells
  with 0.83 < U ratio < 1 (durations) or 0.75 < U ratio < 1 (rarities) are
  increasing trends shown as decreasing. The p-value of
  `jttrend_modified.m` is 1 - Phi(|z|), a one-sided value in the observed
  direction (equivalent to a two-sided test at alpha = 0.10).
- Missing values are summed as zero (`movsum ... 'omitnan'`), as in the
  original code.

Synthetic example (example 1, 20 years, 1 event per year, D = 3 h to 10 d):

| Case | CEI, Fref = 0.5 (Eq. 2) | CEI, Fref = 0.005 (original code) |
|---|---|---|
| coupled | 0.78 to 0.96 | 0.89 to 0.98 |
| seasonal cycle only | 0.38 to 0.59 | 0.69 to 0.80 |
| independent (permuted) | -0.08 to 0.05 | 0.46 to 0.52 |

## Files

| File | Purpose |
|---|---|
| `src/cei_compute.m` | CEI for one pair of series (main function) |
| `src/cei_grid.m` | CEI for every cell of NR x NC x NT arrays, with fill value, scale factor, mask, optional parfor |
| `src/cei_accumulate.m` | Moving or block D-step sums |
| `src/cei_select_events.m` | Largest n independent P peaks |
| `src/cei_findpeaks.m` | Toolbox-free equivalent of `findpeaks(y, 'MinPeakDistance', d)` |
| `src/cei_nonexceed.m` | Empirical non-exceedance probability, equal to `invprctile(x, q) / 100` |
| `src/cei_expfit.m` | Fit of Eq. 3, CEI(t) = CEI3h exp(tau (t - 3)) |
| `src/cei_jttrend.m` | Jonckheere-Terpstra trend test across ordered groups (durations or rarities) |
| `examples/example1_single_series.m` | Synthetic coupled, seasonal-only and independent cases; CEI against duration |
| `examples/example2_grid_duration_trend.m` | Synthetic grid: cei_grid, Eq. 3 fit, JT test |
| `examples/example3_era5_mswep.m` | Template for the global ERA5 / MSWEP run (data not included) |
| `docs/make_readme_figure.m` | Draws `docs/cei_overview.png`, the figure at the top of this README |
| `tests/run_tests.m` | Unit and regression tests |
| `tests/legacy_cei_cell.m` | Original per-cell code, used only as the regression reference |

## Requirements

MATLAB R2022a or later (the examples use `clim`); no toolbox is required.

- `cei_expfit` uses `fit(x, y, 'exp1')` from the Curve Fitting Toolbox
  when it is installed and licensed (`'auto'`), otherwise `fminsearch`.
  Both give the same fit (difference below 1e-5 in tau). Example 2 calls
  the `fminsearch` path directly.
- `cei_grid` loops over rows with `parfor (r = 1:nr, M)`. With the
  default `'UseParallel', false` M is 0 and the loop runs serially, so the
  Parallel Computing Toolbox is not needed.
- `matlab.codetools.requiredFilesAndProducts` therefore lists only MATLAB
  for example 1, and MATLAB plus these two optional toolboxes for example 2
  (static references to the branches above, not used when the example
  runs).
- `tests/run_tests.m` compares with `findpeaks` (Signal Processing
  Toolbox) and the original `invprctile.m` only when they are available;
  otherwise those tests are reported as SKIP.

## Quick start

### In the browser (MATLAB Online)

1. Click the "Open in MATLAB Online" badge at the top.
2. Sign in with a MathWorks account (a free account is enough) and accept
   the clone of this repository.
3. `examples/example1_single_series.m` opens; press Run. It runs in about
   5 s and prints the CEI tables and draws the figure. Example 2 is in the
   same folder (about 5 s).

MATLAB Online basic (free) limits: 20 hours per month, 15 minutes of
continuous execution, 15 minutes idle timeout and 5 GB of storage. The
global ERA5 / MSWEP run (example 3) needs the full input files and is meant
for a local MATLAB.

### On a local MATLAB

```matlab
addpath('src')
% P, W: column vectors, 3-hourly, same length
[c, info] = cei_compute(P, W, 'Duration', 8, 'EventsPerYear', 1);

% Gridded uint16 inputs as in the original analysis
mask = false(180, 360); mask(31:150, :) = true;
out = cei_grid(P_all, TPW_all, 'Mask', mask, 'FillValue', 65535, ...
    'ScaleFactor', 10, 'Duration', 8, 'EventsPerYear', 1, 'NumYears', 37);

% Duration dependence (Eq. 3) for one cell
t = [3 12 24 48 120 240];
[tau, cei3h] = cei_expfit(t - 3, ceiByDuration);
```

## Options of cei_compute

| Name | Default | Meaning |
|---|---|---|
| `Duration` | 1 | D, accumulation window in time steps |
| `EventsPerYear` | 1 | N (E in the paper), extreme events per year |
| `NumYears` | record length | years used for n = floor(N x years) |
| `StepHours` | 3 | time step in hours |
| `MinSepDays` | 4.5 | minimum separation of P events |
| `Accumulation` | `'moving'` | `'moving'` (CIaall1) or `'block'` (CIaall2) |
| `Reference` | 0.5 | anchor in probability units; 0.005 reproduces the original code |

## Verification

`tests/run_tests.m` in MATLAB R2025b (Signal Processing and Curve Fitting
Toolboxes installed), with the original folder on the path:

```matlab
cd tests
run_tests('path/to/2021/06.TPW_3hourly')   % 14 passed, 0 failed, 0 skipped
```

- `cei_compute` with `'Reference', 0.005` against the original per-cell
  code (`legacy_cei_cell.m`, copied from `b1cal_Ex_R_PW_Prob.m`): 54 cases
  (3 synthetic series x N = 0.5, 1, 5 x D = 1 to 80), moving and block
  sums, all-step and wet-only CEI; maximum absolute difference 2.2e-16 and
  identical NaN patterns.
- `cei_findpeaks` equals `findpeaks(..., 'MinPeakDistance', d)` and
  `cei_nonexceed` equals `invprctile(...) / 100` on synthetic series.
- `cei_grid` equals cell-by-cell `cei_compute` with fill values, scaling
  and a mask; `cei_expfit` (fminsearch) agrees with `fit(..., 'exp1')`.

Not yet done: a run of `examples/example3_era5_mswep.m` on the full ERA5 /
MSWEP inputs and comparison with the stored `PW_R_Prob_ERA5_N*_D*.mat`.

## Other issues in the original scripts (not CEI)

- `b1cal_Ex_R_PW_Prob.m` (co-occurrence probability): the upper-bound
  clamp is applied to `idxW1` instead of `idxW2`, and the W peak separation
  for the moving sum uses 4.5 days / D instead of max(4.5 days, D).
- `d1plot_Box_Ovr_CEI.m`: the tropical block loads `N10_D40` three times
  (D10 to D12); the N10 columns are not plotted at present.

## License

MIT License. See [LICENSE](LICENSE).
