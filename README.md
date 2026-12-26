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
rkalos::fixed_likelihood(y, ar=0.3)$likelihood
```

`capabilities()` describes delivered numerical operations. Use the exported `native_x13_fit()` and `native_x13_fit_automatic()` for the restricted and automatic monthly X-13 routes described there. Use explicit status
fields when deciding whether inference or prediction results are available.
The accurate covariance policy is the default; legacy comparison modes remain
Java-free. Existing `persephone_native_*` result class names are retained for
serialization compatibility. Persephone consumes this package as a required
runtime dependency; its application objects stay in Persephone.

For TRAMO preprocessing, use `tramo_critical_value()` for the outlier threshold,
`tramo_seasonality()` for the monthly detector, and `tramo_transform_decision()`
for the non-robust log/level decision. For a complete monthly series,
`native_tramoseats_fit()` estimates the RSA0 airline model and returns the
seasonally adjusted series, trend, seasonal and irregular components.
The `final` table includes component standard deviations and forecast
uncertainty. The `merged` table contains the final product forecasts.
For the preprocessing original-series forecast error (`y_ef`), use
`series_forecast_stdev` and its `series_forecast_stdev_status` field.
The fitted residuals and their standard error are available as
`fit$residuals$tsres` and `fit$residuals$ser`. The 24-lag Ljung–Box
test of residual independence is available as `fit$residuals$lb`. The
Doornik–Hansen test of residual normality is available as
`fit$residuals$doornikhansen`. Each test reports its statistic,
upper-tail probability and degrees of freedom.

```r
fit <- rkalos::native_tramoseats_fit(AirPassengers, template = "RSA0")
fit$finalSA
fit$merged$values[[which(fit$merged$component == "Trend" &
                         fit$merged$information == "Forecast")]]
```

`capabilities()$tramo_seats_fit$templates` lists the qualified raw-series
templates. Use `seats_from_tramo()` to decompose supported fitted TRAMO
coefficients supplied by a caller. The monthly legacy SEATS retries cover
airline seasonal MA replacement and the mean-free (2,1,0)(1,1,0) seasonal
AR-to-MA refit, including the merged product series for fitted AO/LS effects.

Use `native_tramoseats_fit(series, "RSA1")` for monthly TR1 estimation
and SEATS extraction from the original observations. It restores detected
additive outliers, level shifts and transitory changes (monthly decay 0.7) in the final components. Its per-template capability
descriptor lists available residual diagnostics and forecast errors. The
dated standard errors in `series_forecast_stdev` describe the original series.

`native_tramo_preprocess(series, "TR1")` fits the stock monthly TR1
preprocessing model. Its result contains the selected transformation,
fitted airline parameters, dated residuals and estimated outlier effects.
The residual standard error and the Ljung–Box and Doornik–Hansen statistics
and probabilities are available on all four monthly templates. RSA3 and RSAfull use the
number of selected AR and MA parameters for its Ljung–Box degrees of freedom.

Use `native_tramo_preprocess(series, "TR3")` or
`native_tramoseats_fit(series, "RSA3")` for monthly automatic SARIMA
order selection. The fitted model exposes its orders, coefficients and dated
residuals. RSA3 also exposes SEATS components and original-series forecast
errors. Identification supports seasonal restarts, fourth-pass mean refits
and reference-comparison retries, including reduced outlier thresholds and
last-chance estimation.

Use `native_tramo_preprocess(series, "TRfull")` or
`native_tramoseats_fit(series, "RSAfull")` for automatic monthly stock
calendar selection. The fitted model reports the named calendar coefficients
separately from outliers. The complete fit also returns dated observed and
forecast calendar effects on the original series scale.

Use `native_x13_estimated_fit(series, template)` with `"RSA0"`,
`"RSA1"` or `"RSA2c"` for stock monthly X-13
fits with estimated airline coefficients and automatic X-11 filter
selection. RSA0 fits on the original scale. RSA1 selects the
transformation and outliers. RSA2c also tests working-day, leap-year
and Easter effects. All return their final components and
the stock twelve-month forecasts with their original-series standard errors.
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

On amd64, download the file ending in `_R-4.5.3_ubuntu-24.04_amd64.tar.gz`
from [GitHub Releases](https://github.com/statistikat/rkalos/releases).
Install the runtime libraries and Rcpp, then install the downloaded binary.

```sh
sudo apt-get install libopenblas0-pthread liblapacke libgomp1
Rscript -e 'if (!requireNamespace("Rcpp", quietly = TRUE)) install.packages("Rcpp", repos = "https://cloud.r-project.org")'
R CMD INSTALL rkalos_0.9.0_R-4.5.3_ubuntu-24.04_amd64.tar.gz
```

For a branch build, download the `rkalos-R-4.5.3-ubuntu-24.04-amd64`
artifact from the **R package** Actions run and unzip it first. CI installs
the binary into a fresh R library and fits AirPassengers before uploading it.
Version 0.9.0 publishes when the package checks pass on `main`. For later
versions, pushing a tag matching `v<DESCRIPTION version>` publishes the
verified binary.

## Source installation

C++17 and Rcpp are required. The default source build links using R’s
`LAPACK_LIBS`, `BLAS_LIBS` and `FLIBS`. The library paths that R reports
are available from `core_version()`. Configure probes OpenMP with the
batch scheduler’s dynamic loop and selects serial execution if the probe
fails. `KALOS_NUM_THREADS` takes precedence over `PERSEPHONE_NUM_THREADS`.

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
