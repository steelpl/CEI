# CEI: Concurrent Extremes Index

MATLAB code for the Concurrent Extremes Index (CEI), which measures how
extreme total precipitable water (W) is at the times of extreme
precipitation (EP). CEI was proposed in Kim et al. (2022) for daily and
longer durations and extended to durations from 3 hours to 10 days and to
different event rarities in Kim et al. (2023, 2024).

This repository is a cleaned, toolbox-free version of the analysis code
behind Kim et al. (2024) (folder `01.Research/2021/06.TPW_3hourly`: ERA5
TPW and MSWEP precipitation, 3-hourly, 1979-2016, IPCC AR6 land regions).
With the default options it reproduces the original CEI fields exactly
(see Verification).

## Source publications

Please cite the original article when using CEI:

> Kim, S., Sharma, A., Wasko, C., & Nathan, R. (2022). Linking total
> precipitable water to precipitation extremes globally. *Earth's Future*,
> 10(2), e2021EF002473. https://doi.org/10.1029/2021EF002473

The duration and rarity analysis implemented here (3 h to 10 d, N events
per year, exponential decay of CEI with duration, Jonckheere-Terpstra
trend tests by AR6 region) follows:

> Kim, S., Wasko, C., Sharma, A., & Nathan, R. (2024). The role of
> regional water vapor dynamics in creating precipitation extremes.
> *Journal of Hydrology X*, 24, 100181.
> https://doi.org/10.1016/j.hydroa.2024.100181

> Kim, S., Lee, G., & Sharma, A. (2023). Evaluating the impact of rainfall
> duration on the relationship between atmospheric moisture and extreme
> precipitation. In *MODSIM2023, 25th International Congress on Modelling
> and Simulation*, Darwin, NT, Australia, July 2023.
> https://www.mssanz.org.au/modsim2023/files/kim530.pdf

## Definition

For accumulation duration D (time steps) and rarity N (events per year):

1. Accumulate P and W over D steps (trailing moving sum by default).
2. Select the n = floor(N x years) largest peaks of accumulated P that are
   separated by more than max(4.5 days, D).
3. For each event i, take the empirical non-exceedance probabilities
   (Hazen plotting position) of accumulated P and W at the same time:
   Fp(i) and Fw(i).
4. Compute

   ```
   CEI = 1 - mean( (Fp - Fw) ./ (Fp - Fref) )
   ```

CEI = 1 when W is as extreme as P at every event (Fw = Fp) and CEI = 0
when Fw = Fref. A wet-only variant (Fp and Fw from time steps with P > 0)
is returned as `ceiWet`.

Kim et al. (2022) describe CEI as a comparison of the cumulative
distributions of EP and the coincident W, equal to one when the ranks of
the EP series match those of W and zero when there is no correspondence.
That reading corresponds to Fref = 0.5 (median). The original code differs
from it, as explained next.

### Reference level Fref (important)

The original code used `invprctile`, which returns percent (0 to 100), and
then subtracted 0.5. The anchor was therefore the 0.5th percentile,
Fref = 0.005, not the median. Consequences:

- CEI is close to mean(Fw ./ Fp), so an independent W gives CEI of about
  0.5, not 0.
- All stored `CIaall1` / `CIwall1` fields and the figures built from them
  (boxplots, AR6 regional curves, JT maps, Tau maps) use this scale.

The default `'Reference', 0.005` reproduces those results. Use
`'Reference', 0.5` for a median-anchored index, which matches the
"zero when there is no correspondence" description (independent W gives
about 0). Before reusing published numbers, check which form the equation
in each paper states and which scale its figures show; the choice should
be stated explicitly in any new manuscript.

Synthetic example (example 1, 20 years, 1 event per year):

| Case | CEI, Fref = 0.005 | CEI, Fref = 0.5 |
|---|---|---|
| coupled | 0.89 to 0.98 | 0.78 to 0.96 |
| seasonal cycle only | 0.69 to 0.80 | 0.38 to 0.59 |
| independent (permuted) | 0.46 to 0.52 | -0.08 to 0.05 |

(ranges over D = 3 h to 10 d)

## Files

| File | Purpose |
|---|---|
| `src/cei_compute.m` | CEI for one pair of series (main function) |
| `src/cei_grid.m` | CEI for every cell of NR x NC x NT arrays, with fill value, scale factor, mask, optional parfor |
| `src/cei_accumulate.m` | Moving or block D-step sums |
| `src/cei_select_events.m` | Largest n independent P peaks |
| `src/cei_findpeaks.m` | Toolbox-free equivalent of `findpeaks(y, 'MinPeakDistance', d)` |
| `src/cei_nonexceed.m` | Empirical non-exceedance probability, equal to `invprctile(x, q) / 100` |
| `src/cei_expfit.m` | Fit CEI(x) = a exp(b x) across durations (Tau maps) |
| `src/cei_jttrend.m` | Jonckheere-Terpstra trend test across ordered groups (D or N) |
| `examples/example1_single_series.m` | Synthetic coupled, seasonal-only and independent cases; CEI against D |
| `examples/example2_grid_duration_trend.m` | Synthetic grid: cei_grid, exponential fit, JT test |
| `examples/example3_era5_mswep.m` | Template for the global ERA5 / MSWEP run (data not included) |
| `tests/run_tests.m` | Unit and regression tests |
| `tests/legacy_cei_cell.m` | Original per-cell code, used only as the regression reference |

No toolbox is required. `cei_expfit` uses the Curve Fitting Toolbox if it
is installed and `fminsearch` otherwise.

## Verification

`tests/run_tests.m` in MATLAB R2025b (Signal Processing and Curve Fitting
Toolboxes installed), with the original folder on the path: 14 passed,
0 failed, 0 skipped.

- `cei_compute` against the original per-cell code (`legacy_cei_cell.m`,
  copied from `b1cal_Ex_R_PW_Prob.m`): 54 cases (3 synthetic series x
  N = 0.5, 1, 5 x D = 1 to 80), moving and block sums, all-step and
  wet-only CEI; maximum absolute difference 2.2e-16 and identical NaN
  patterns.
- `cei_findpeaks` equals `findpeaks(..., 'MinPeakDistance', d)` and
  `cei_nonexceed` equals `invprctile(...) / 100` on synthetic series.
- `cei_grid` equals cell-by-cell `cei_compute` with fill values, scaling
  and a mask; `cei_expfit` (fminsearch) agrees with `fit(..., 'exp1')`.

Not yet done: a run of `examples/example3_era5_mswep.m` on the full ERA5 /
MSWEP inputs and comparison with the stored `PW_R_Prob_ERA5_N*_D*.mat`.

## Quick start

```matlab
addpath('src')
% P, W: column vectors, 3-hourly, same length
[c, info] = cei_compute(P, W, 'Duration', 8, 'EventsPerYear', 1);

% Gridded uint16 inputs as in the original analysis
mask = false(180, 360); mask(31:150, :) = true;
out = cei_grid(P_all, TPW_all, 'Mask', mask, 'FillValue', 65535, ...
    'ScaleFactor', 10, 'Duration', 8, 'EventsPerYear', 1, 'NumYears', 38);
```

Run the tests (the second form also compares with the original code and
needs the Signal Processing Toolbox):

```matlab
cd tests
run_tests
run_tests('path/to/2021/06.TPW_3hourly')
```

## Options of cei_compute

| Name | Default | Meaning |
|---|---|---|
| `Duration` | 1 | D, accumulation window in time steps |
| `EventsPerYear` | 1 | N, extreme events per year |
| `NumYears` | record length | years used for n = floor(N x years) |
| `StepHours` | 3 | time step in hours |
| `MinSepDays` | 4.5 | minimum separation of P events |
| `Accumulation` | `'moving'` | `'moving'` (CIaall1) or `'block'` (CIaall2) |
| `Reference` | 0.005 | Fref in probability units, see above |

## Known issues in the original scripts

These are documented, not silently changed. The functions here reproduce
the original CEI exactly with the default options.

1. Fref = 0.005 instead of the median (see above).
2. Missing values are summed as zero (`movsum ... 'omitnan'`), which lowers
   accumulated values near gaps.
3. `jttrend_modified.m` reports U_ratio = U / (N^2 / 4). Under no trend the
   expected U is (N^2 - sum n_i^2) / 4, so the no-trend U_ratio is about
   0.83 for six equal groups, not 1. Maps coloured around 1 overstate
   decreasing trends. Its p-value is one-sided in the observed direction.
   `cei_jttrend` returns the corrected ratio U / E[U], a signed z and a
   two-sided p, together with the legacy values.
4. The "Tau" fields are the rate b of a exp(b x), not a time scale.
   `e1fit_TauD.m` used x = 3D - 3 hours and `d2plot_CEI_Trend_byD_AR6.m`
   used x = D, so b differs by a factor of 3 between them.
5. In `b1cal_Ex_R_PW_Prob.m` (co-occurrence probability, not CEI) the
   upper-bound clamp is applied to `idxW1` instead of `idxW2`, and the W
   peak separation for the moving sum uses 4.5 days / D instead of
   max(4.5 days, D).
6. In `d1plot_Box_Ovr_CEI.m` the tropical block loads `N10_D40` three times
   (D10 to D12); the N10 columns are not plotted at present.
