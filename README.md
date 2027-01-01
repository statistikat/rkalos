# rkalos

[![Codecov coverage](https://codecov.io/gh/statistikat/rkalos/branch/main/graph/badge.svg)](https://app.codecov.io/gh/statistikat/rkalos)

Coverage CI runs the R package tests and the matching Kalos C++ tests against the same instrumented core objects. The workflow summary shows their combined line coverage and the downloadable Cobertura report gives line-level results.

A lean R/Rcpp interface to [Kalos](https://github.com/statistikat/kalos), with
committed core sources and the LP64 BLAS and LAPACK configured by R. No Java is required.

Work through an AirPassengers fit, compare two ways to update it, and fit a
panel in [Seasonal adjustment with Kalos and rkalos](vignettes/kalos-and-rkalos.Rmd).
In R, open the installed guide with `vignette("kalos-and-rkalos", package = "rkalos")`.
When installing with `remotes::install_github()`, set `build_vignettes = TRUE`
to include the guide.

```r
rkalos::core_version()
y <- ts(100 + sin(seq_len(120)/3), start=c(2000,1), frequency=12)
prepared <- rkalos::prepare_inputs(y)
objective <- rkalos::arma_objective_setup(y, ar=NA_real_, initial=list(ar=0.2))
fit <- rkalos::arma_optimize(objective)
fit$status
rkalos::fixed_likelihood(y, ar=0.3)$likelihood
```

With this large level and small variation, the fitted AR coefficient is close
to one. The optimizer uses the analytic AR(1) score when a finite-difference
gradient cannot be certified near this boundary.

## Monthly and quarterly fits

Use `rkalos::capabilities()` to inspect fit requirements and diagnostics. The
`frequencies` field lists supported periods per year. The legacy `frequency`
field retains the monthly value of 12. Check the fit status before using
predictions. The default covariance policy is accurate. The package keeps
existing `persephone_native_*` class names so saved objects remain readable.

Use `native_x13_fit()` for fixed coefficients, one filter per quarter or
month, a fixed Henderson length and no extension. Use
`native_x13_fit_automatic()` for automatic model and filter selection.

For estimated or automatic X-13 and TRAMO/SEATS fits, `print()` shows the
status and selected model. Use `summary()` for the diagnostic p-values
and `plot()` to compare the input and adjusted values on their common
time span. The full numerical output remains available in the fit.

```r
air <- rkalos::native_x13_estimated_fit(AirPassengers, "RSA2c")
print(air)
summary(air)$p_values
if (air$status == "available") plot(air)
```

The model-based functions estimate internal `NA` values along with the
regression and ARIMA coefficients. Supply finite endpoints and an
estimation span that includes every gap. Use `td` and `user` for dated
external regressors. Extend these columns through the forecast horizon
to include known future effects. Otherwise the engine uses zeros outside
their span.

For example, estimate one moving-average coefficient while holding the
other fixed and adjust the entire series.

```r
fit <- native_x13_estimated_fit(AirPassengers, "RSA0",
  control = list(orders = c(0, 1, 1, 0, 1, 1),
                 fixed_coefficients = c(-0.4, NA)))
tail(fit$finalSA)
```

For later releases, save the original stock fit and pass it to
`native_x13_refresh()` until the next model selection. Refresh retains
the requested SARIMA restrictions and re-estimates each `NA` entry.
When `control$estimation` restricts the initial fit, refresh keeps both
one-based inclusive endpoints. An omitted or full-sample window grows with
the release. X-11 always decomposes the full series. Refit older objects
that lost a restricted estimation period or the number of missing observations.

```r
initial <- native_x13_estimated_fit(window(AirPassengers, end = c(1959, 12)), "RSA0",
  control = list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = c(-0.4, NA)))
updated <- native_x13_refresh(AirPassengers, initial)
updated$structure$fixed_coefficients
updated$arima
tail(updated$adjusted)
```

Refit older constrained models if the saved object lacks its restrictions.
Refit older estimated models that used a nondefault trading-day grouping
or leap adjustment if that choice was not saved. Different groupings can
have the same number of columns. Refresh supports stock models with free
regression terms. External regressors, fixed regression effects and
non-stock calendars require a new fit.

For TRAMO preprocessing, use `tramo_critical_value()` for the outlier threshold,
`tramo_seasonality()` for the monthly detector, and `tramo_transform_decision()`
for the non-robust log/level decision. For a complete monthly or quarterly series,
`native_tramoseats_fit()` estimates the RSA0 airline model and returns the
seasonally adjusted series, trend, seasonal and irregular components.
The `final` table includes component standard deviations and forecast
uncertainty. The `merged` table contains the final product forecasts.
For the preprocessing original-series forecast error (`y_ef`), use
`series_forecast_stdev` and its `series_forecast_stdev_status` field.
The fitted residuals and their standard error are available as
`fit$residuals$tsres` and `fit$residuals$ser`. The Ljung–Box test of residual
independence uses 24 monthly or 16 quarterly lags and is available as
`fit$residuals$lb`. The
Doornik–Hansen test of residual normality is available as
`fit$residuals$doornikhansen`. Each test reports its statistic,
upper-tail probability and degrees of freedom.

For TRAMO/SEATS, `fit$model` describes the preprocessing fit and
`fit$effective_model` describes the model used for extraction. Check
`parameters_cut_off` for coefficient clipping, `model_approximated` for a
Legacy replacement and `noisy_model_used` for a noisy decomposition.
`model_changed` records either replacement. Clipping alone leaves it false.

For each successful SEATS extraction, `fit$diagnostics$seats_wk` reports
Wiener–Kolmogorov tests of the seasonal variance, irregular variance and
their cross-correlation. The tests compare the observed component estimates
with the extraction model's predictions. Each result includes a sample size,
estimate, theoretical value, standard error, and two-sided p-value.
Check the test's `status` before using its p-value. For example, an absent
seasonal component makes the seasonal and correlation tests unavailable.

```r
fit <- rkalos::native_tramoseats_fit(AirPassengers, template = "RSA0")
fit$finalSA
vapply(fit$diagnostics$seats_wk, function(test) test$p_value, numeric(1))
fit$merged$values[[which(fit$merged$component == "Trend" &
                         fit$merged$information == "Forecast")]]
```

`capabilities()$tramo_seats_fit$templates` lists the qualified raw-series
templates. Use `seats_from_tramo()` to decompose supported fitted TRAMO
coefficients supplied by a caller. The monthly legacy SEATS retries cover
airline seasonal MA replacement and the mean-free (2,1,0)(1,1,0) seasonal
AR-to-MA refit, including the merged product series for fitted AO/LS effects.

For a supplied monthly or quarterly SARIMA model, use `seats_extract_wk()`.
A positive `innovation_variance` supplies the model scale. With
`innovation_variance = 0`, Kalos estimates it at the supplied coefficients.
Estimation needs at least three years of observations and positive residual
degrees of freedom. Both methods require complete finite inputs and
strictly positive observations for a log model.

```r
components <- rkalos::seats_extract_wk(
  AirPassengers, innovation_variance = 0, d = 1, bd = 1,
  theta = -0.3, btheta = -0.4, log = TRUE, mean_correction = FALSE
)
```

The seven TRAMO–SEATS templates work at both frequencies. The calendar
column lists candidate effects. The fit reports the selected terms in
`model$calendar` and their dated effects in `calendar_effect` and
`calendar_effect_forecast`.

| Template | Model and preprocessing | Calendar tests |
| --- | --- | --- |
| RSA0 | Airline model on levels | None |
| RSA1 | Airline with transformation and outlier selection | None |
| RSA2 | As RSA1 | Working days, leap year and Easter |
| RSA3 | As RSA1 with automatic SARIMA orders | None |
| RSA4 | As RSA3 | Working days, leap year and Easter |
| RSA5 | As RSA3 | Trading days, leap year and Easter |
| RSAfull | As RSA3 | Working or trading days, leap year and Easter |

Standalone preprocessing with `native_tramo_preprocess()` requires monthly
data and supports TR1, TR3 and TRfull. It returns fitted coefficients, dated
residuals and estimated effects. TR3 and TRfull support seasonal restarts
and model-selection retries.

Use `native_x13_estimated_fit(series, template)` with `"RSA0"`,
`"RSA1"` or `"RSA2c"` for stock monthly or quarterly X-13
fits with estimated airline coefficients and automatic X-11 filter
selection. RSA0 fits on the original scale. RSA1 selects the
transformation and outliers. RSA2c also tests working-day, leap-year
and Easter effects. All return their final components and
one year of forecasts with original-series standard errors.
The residual record includes the standard error, Ljung–Box and Doornik–Hansen tests.

TRAMO-SEATS and fixed, automatic and stock estimated X-13 fits return the combined SI
seasonality verdict in `fit$diagnostics$combined_seasonality$summary`.
The same object reports the stable-seasonality, moving-seasonality and
Kruskal–Wallis statistics and their upper-tail probabilities.

`monthly_adjusted_seasonality(series, differencing_order, mean)` computes
the public all-years Qs and seasonal F tests on the model-scale adjusted
observations. The fitted preprocessing model supplies the ordinary
difference count `d + bd` and its mean flag. Each test is reported
independently, or as absent when the stationary sample is too short.

## Ubuntu 24.04 binary for R 4.5.3

The Ubuntu amd64 binary uses system OpenBLAS and LAPACKE. For 0.9.1,
download and unzip the `rkalos-R-4.5.3-ubuntu-24.04-amd64` artifact from
the [R package workflow](https://github.com/statistikat/rkalos/actions/workflows/check.yml)
for the desired commit. Install the runtime libraries and Rcpp first.

```sh
sudo apt-get install libopenblas0-pthread liblapacke libgomp1
Rscript -e 'if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp", repos = "https://cloud.r-project.org")'
R CMD INSTALL rkalos_0.9.1_R-4.5.3_ubuntu-24.04_amd64.tar.gz
```

CI installs the binary into a fresh R library and fits AirPassengers before
uploading it. For versions after 0.9.0, publication to
[GitHub Releases](https://github.com/statistikat/rkalos/releases) requires
a tag matching `v<DESCRIPTION version>`.

## Source installation

C++17 and Rcpp are required. The default source build links using R’s
`LAPACK_LIBS`, `BLAS_LIBS` and `FLIBS`. The library paths that R reports
are available from `core_version()`. Configure probes OpenMP with the
batch scheduler’s dynamic loop and selects serial execution if the probe
fails. `KALOS_NUM_THREADS` takes precedence over `PERSEPHONE_NUM_THREADS`.

The build replaces `-O2` with `-O3` for `ssq_deviances.cpp` alone when
the compiler passes a separate multiply and add rounding check at that
level. Other optimization levels, including debug settings, are unchanged.
If the probe fails, this file uses the usual R flags.

### macOS runtime checks

When R ships `libomp.dylib`, configure tests the selected compiler against
that runtime. Loading a second copy from Homebrew can crash R during a fit.
If the compiler needs newer OpenMP symbols, the R BLAS build checks a
serial link. If that still loads two runtimes, installation stops. Check
`config.log` and remove conflicting OpenMP linker flags from your Makevars.
Run `sh tools/check-macos-openmp.sh` from the source checkout to test the
selected toolchain and the serial fallback. After installation,
`core_version()$parallel` reports the active mode.

GCC can use `libstdc++` while a prebuilt Rcpp uses `libc++`. When configure
cannot confirm a matching C++ runtime, it disables Rcpp's demangling of
exception type names and stack traces. In the tested mixed-runtime build,
invalid external regressors raised an R condition with the original message
and the `C++Error` class. The specific C++ type name was unavailable.

### OpenBLAS comparison build

Set `KALOS_BLAS_PROVIDER=openblas` to build against the standalone Kalos
provider. Existing `KALOS_OPENBLAS_*` overrides also select this build.
Set `KALOS_BLAS_PROVIDER=r` to use R’s libraries explicitly.

Install 32-bit-integer (LP64) OpenBLAS with CBLAS and LAPACKE. On macOS,
`brew install openblas` provides both interfaces. Ubuntu and Debian package
the LAPACKE headers and library separately. Install both development packages
before running `R CMD build` or `R CMD INSTALL`:

```sh
sudo apt-get install libopenblas-pthread-dev liblapacke-dev pkg-config
```

The installer probes OpenBLAS first. On Linux it also checks for a separate
`lapacke` library using `pkg-config` or the compiler's default paths.

Set `KALOS_OPENBLAS_ROOT` to select a specific installation, such as the
OpenBLAS 0.3.34 build used for qualification. For a custom layout, set
`KALOS_OPENBLAS_CPPFLAGS` and `KALOS_OPENBLAS_LINK` to the full compiler
and linker flags, including dependencies. These flags take precedence over
the root. Both overrides take precedence over discovery.

C++17 and Rcpp are required. Configure checks the actual compiler and
OpenMP runtime with the batch scheduler's dynamic loop. A failed check
selects serial Kalos execution. On macOS, a shared OpenBLAS must coexist
with R's OpenMP runtime. If it would load a second runtime, configure
tests the archive from the same installation against R's runtime. An
explicit `KALOS_OPENBLAS_LINK` stays authoritative. For an incompatible
provider, point `KALOS_OPENBLAS_ROOT` at the single-threaded build from
Kalos's `tools/build-openblas.py`.

On arm64 CRAN R 4.5, GCC 16 and Homebrew OpenBLAS 0.3.34 passed the
six-worker batch check with R's runtime. LLVM 23 requires a newer OpenMP
dispatch ABI and selects serial execution with this R runtime.
Automatic X-13 and native batch fits in this build temporarily use one OpenBLAS thread
and restore the previous count on return.

## Core synchronization

```sh
python3 tools/sync-core.py --core ../kalos --kind r --revision <commit>
python3 tools/sync-core.py --verify
```

Do not edit `src/kalos` or generated fixture snapshots. Change Kalos, commit it,
then refresh and review `core.lock.json`. Verification needs no Git/network.
The source archive includes the exact reference inputs used by the R regression
suite in `tests/fixtures.tar.xz`. `R CMD check` runs the full suite offline.
To repeat it from an installed package, install the source archive with
`R CMD INSTALL --install-tests` and call
`tools::testInstalledPackage("rkalos", types = "tests")`. A regular installation
includes the smaller package-boundary test for `tinytest::test_package("rkalos")`.

To reproduce the combined coverage report, set `KALOS_SOURCE` to a separate Kalos checkout
at the revision in `core.lock.json` and `KALOS_OPENBLAS_ROOT` to the provider prefix.
From the rkalos root, run `Rscript tools/coverage/package-coverage.R`.
Numerical contracts and canonical fixtures belong to Kalos; this repository owns
R conversion, result formatting and R test qualification.

See [implementation status](IMPLEMENTATION_STATUS.md).

### Reading the copied test fixtures

The [source lock](core.lock.json) preserves the Kalos fixture READMEs
byte for byte. Their relative links assume the directory layout in Kalos.
Use these links to read the reports and test at the matching revision.

| Fixture in rkalos | Source in Kalos |
|---|---|
| [Arithmetic performance](inst/tinytest/fixtures/native/arithmetic-contract-probe/README.md) | [Arithmetic performance report](https://github.com/statistikat/kalos/blob/75d7b8b907dd3e984164c703749be64eff65ece4/docs/arithmetic-contract-probe-2026-11-29.md) |
| [Calendar detection](inst/tinytest/fixtures/native/calendar-detection/README.md) | [Trading-day detection report](https://github.com/statistikat/kalos/blob/75d7b8b907dd3e984164c703749be64eff65ece4/docs/item21-calendar-detection-probe-2026-11-28.md) |
| [Stationary factorization](inst/tinytest/fixtures/native/k0-routing-probe/README.md) | [Comparison of the k = 0 algorithms](https://github.com/statistikat/kalos/blob/75d7b8b907dd3e984164c703749be64eff65ece4/docs/item30-k0-routing-probe-2026-11-28.md) |
| [Structural reference data](inst/tinytest/fixtures/native/k0-structural-goldens/README.md) | [Acceptance criteria](https://github.com/statistikat/kalos/blob/75d7b8b907dd3e984164c703749be64eff65ece4/docs/item30-k0-routing-probe-2026-11-28.md) and [C++ comparison test](https://github.com/statistikat/kalos/blob/75d7b8b907dd3e984164c703749be64eff65ece4/tests/test_diffuse_k0_goldens.cpp) |
