# Changelog

## Unreleased

- Updated Kalos to `aacaffdf` for faster sparse monthly Kalman whitening
  and narrow QR updates. X-11, X-13 and SEATS now attach dates directly
  to regular monthly and quarterly result vectors. SEATS updates the
  component column once per phase. These changes preserve result values
  and time-series attributes and do not cache fits.

- X-13 refresh now fits on the saved estimation period and adjusts the
  full revised series. A full-sample period grows with the release.
  Refit older objects if the period or gap count was lost.
- SEATS now reports the effective extraction model and separate flags for
  parameter clipping, Legacy approximation and noisy decomposition.
  The original TRAMO estimates remain available in `model`.
- `native_x13_refresh()` now preserves fully and partially fixed SARIMA
  coefficients. Earlier versions estimated all coefficients again, even
  with identical input. Refit older constrained models that lack the
  restriction record. Refresh also preserves selected trading-day groupings
  and rejects unsupported fixed regression effects and non-stock calendars.

- Added compact `print()`, `summary()` and `plot()` methods for estimated
  and automatic X-13 fits and TRAMO/SEATS fits. Summaries include model
  orders and diagnostic p-values. Plots retain the original time index.

- X-13 refresh now retains the fitted monthly temporary-change rate for
  both estimated and automatic models. Previously, a `control$tcrate`
  override could be lost on refresh, changing the adjusted series even
  when the observations were unchanged.

- Fixed outliers in TRAMO/SEATS and X-13 now use factor labels regardless
  of level order. A level shift supplied as a factor could previously
  produce an additive outlier in TRAMO/SEATS.
- Fixed temporary changes now use the same decay as estimated changes.
  TRAMO/SEATS applies the rate once per observation. X-13 applies a
  monthly rate, including the rate set in the automatic outlier module.

- `seats_extract_wk()` can estimate the innovation variance of a supplied
  monthly or quarterly model. Set `innovation_variance = 0` for estimation
  with Burman filters or Kalman smoothing.

- X-13 and TRAMO/SEATS now fit user and calendar regressors jointly
  with the ARIMA parameters. Both methods accept internal gaps, fixed
  and estimated coefficients, estimation windows and outlier settings.
- X-11 supports direct decomposition and custom filter and variance
  settings. SEATS adds Kalman smoothing and noisy approximation.
- Model outputs include regression covariance, coefficient inference
  and diagnostics used by Persephone3 without Java.

- Successful SEATS fits and supplied-model extractions now report native
  Wiener–Kolmogorov tests for seasonal and irregular variance and their
  cross-correlation in `diagnostics$seats_wk`.
- Fit capabilities now list monthly and quarterly frequencies and distinguish
  the calendar tests for all seven TRAMO–SEATS templates. Automatic X-13
  frequency errors identify both supported frequencies.
- The optimizer can certify convergence near a stationary AR(1) boundary
  using the analytic score when finite differences fail.

## 0.9.1

- Source builds use R's configured BLAS and LAPACK by default. The
  optional OpenBLAS build remains available. The BFGS convergence check
  now handles rounding differences with Apple Accelerate.

- macOS builds check for conflicting OpenMP runtimes and fall back to
  serial execution when necessary. Native exceptions now reach R as
  catchable errors when GCC and Rcpp use different C++ standard libraries.

- Fixed handling of non-log pseudo-additive X-13 components and protected
  reusable ARMA objective row maps during information calculations.

- Updated the bundled Kalos core to `34405b7`. Automatic X-13 fits now
  use packed QR for wide designs, evaluate independent optimizer probes
  in parallel and score groups of outlier candidates together. Sparse
  covariance calculations speed up forecast standard errors.

- Fixed intermittent corruption of X-13 decision records, nested differencing
  details and the restricted fit’s sigma policy when R collected temporary
  objects during scalar or batch result construction.

- Updated the bundled Kalos core to `d64423d`. Automatic X-13 fits with
  many regressors now apply QR reflectors to four columns at a time,
  preserving the order of arithmetic within each column.

## 0.1.1

The package now includes a worked seasonal-adjustment vignette and checks
floating-point rounding when configuring the C++17 compiler. The source
archive contains the reference inputs needed to run the regression suite
offline. Normal installations keep the native engine and the package-boundary
test. Install with `--install-tests` to rerun the full suite from R.

## Development versions

Version 0.1.0.9061 adds `fit_batch()` for independent X-13 and TRAMO-SEATS
requests. Automatic X-13 fits expose the candidate calendar scores and
selected calendar terms. `native_x13_structure()` extracts the selected
stock X-13 model structure and `native_x13_refresh()` re-estimates it on a
revised or extended monthly or quarterly series.

Version 0.1.0.9060 adds quarterly residual trading-day F-tests for X-13
and TRAMO-SEATS. The test counts weekdays over each full quarter and uses
the same six contrasts and nonseasonal MA error model as the monthly test.
The R package vendors Kalos `76b8198`.

Version 0.1.0.9058 vendors Kalos `70826de`, including workspace reuse,
parallel X-13 calendar and ARMA candidate fitting, and parallel scoring
for eligible X-13 and TRAMO outlier scans.

Version 0.1.0.9041 corrects the input series of the residual trading-day
F-tests attached to the X-13 fits: the attach now tests the observation-span
slice of X-11's raw d11 and d13 tables (the reference's own input, without
the fitted-outlier fold-back the delivered finalSA and finalIrregular carry),
selected by the new internal .x13_td_components() helper and anchored by the
effective_backcast echo. Outlier-free fits are unaffected bit for bit; on
fits where an outlier folds (for example RSA2c on AirPassengers) the attached
words move to the reference's values. The vendored core is unchanged at
3d49bcd.

Version 0.1.0.9040 re-pins the Kalos core to 3d49bcd and reports the numbers
of backcast and forecast months the SEATS kernel actually ran as
effective_backcast and effective_forecast on every TRAMO/SEATS fit and
fitted-model decomposition, matching the names and converted-month semantics
of the X-13 fit fields.

Version 0.1.0.9019 adds original-series forecast standard errors for the
selected monthly TR3 model on the level and log scales.

Version 0.1.0.9018 returns the monthly TR3 residual standard error,
model-adjusted Ljung–Box test and Doornik–Hansen test in both TR3 and RSA3 fits.

Version 0.1.0.9017 expands monthly TR3 and RSA3 fits to the seasonal
controller restart and a fourth estimation pass after the mean is removed.

Version 0.1.0.9016 adds dated original-series forecast standard errors
from the fitted RSA1 preprocessing model on the level and log scales.

Version 0.1.0.9015 adds monthly TR3 automatic identification and the
RSA3 decomposition for fits accepted by the first reference comparison
and the subsequent controllers without an automatic restart.

Version 0.1.0.9014 adds the public TR1 residual standard error,
Ljung--Box independence test and Doornik--Hansen normality test to
preprocessing and complete RSA1 seasonal adjustments.

Version 0.1.0.9013 restores stock monthly transitory changes in raw RSA1
and caller-supplied TRAMO fits on both level and log scales.

Version 0.1.0.9012 restores additive AO and LS effects to fitted and raw
monthly SEATS decompositions. The raw RSA1 fit now returns the public
products for the two level-scale outlier cases.

Version 0.1.0.9011 extends the raw monthly TRAMO–SEATS product fit to
RSA1, including its selected transformation, detected AO/LS effects
and dated final components and forecasts.

Version 0.1.0.9010 adds TR1 preprocessing from the original monthly
series, including automatic transformation and outliers, model and
likelihood estimates, and dated residuals.

Version 0.1.0.9009 adds the public RSA0 Doornik–Hansen residual
normality statistic and its chi-squared upper-tail probability.

Version 0.1.0.9008 supports two monthly legacy SEATS retries, including
the fitted mixed AO/LS decomposition at default and custom horizons.

Version 0.1.0.9007 adds the public RSA0 residual Ljung–Box statistic,
upper-tail probability, degrees of freedom and lag count.

Version 0.1.0.9006 exposes the dated RSA0 preprocessing residual series
and its scalar standard error.

Version 0.1.0.9005 adds dated preprocessing standard errors for RSA0
original-series forecasts, with a separate projection status.

Version 0.1.0.9004 adds native monthly RSA0 estimation and decomposition
from the observed series, including fitted likelihood, uncertainty and
dated product forecasts and backcasts.

Added deterministic-effects restoration and merged product components for
supplied full-span fitted monthly TRAMO model coefficients.

Added the pinned TRAMO first-round differencing decision for monthly and
quarterly series with standard module thresholds.

Version 0.1.0.9003 adds standard TRAMO template model preparation and
fixed-model SEATS component extraction with dated initial and final series
and their standard deviations.

Version 0.1.0.9002 exposes dated automatic X-13 forecast and backcast
tables, including raw series, adjusted series, trend and seasonal factors.

Added R interfaces for the TRAMO critical value, monthly seasonality detector,
and non-robust log/level decision against the pinned Kalos 23-B contract.

## 0.1.0 — initial repository split

Preserved the delivered Kalos numerical scope through 22b.2.
See IMPLEMENTATION_STATUS.md for repository-specific work and qualification.
