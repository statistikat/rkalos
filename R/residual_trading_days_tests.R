# M7 (item 27 cutover gap): the public residual trading-day F-tests. The pure
# primitive native_residual_trading_days_tests() serves the four JVM dashboard
# scalars diagnostics.td-sa-all / td-sa-last / td-i-all / td-i-last from the
# seasonally-adjusted and irregular component series and their shared calendar
# domain start: nonseasonal ARIMA(0,1,1) over the six GenericTradingDays
# TD7 contrast columns (no mean), the pinned JointTest F(6, dim-7). The pinned
# capture option is flast = 0, so the "-all" and "-last" names of a component
# share one fit and agree bit for bit. Bit-exactness claim layering: the
# primitive is BIT-exact against the 24-case double-JVM oracle
# (fixtures/native/residual-trading-days/public-x86_64.txt) whenever the
# component inputs are the oracle's own bit-frozen series; product fits supply
# tolerance-qualified component series, so their td scalars are wiring-exact,
# not fixture-bit-exact (see test-native-residual-trading-days.R).
# .attach_td_tests() is the product-route surfacing: the fit routes attach
# diagnostics[["td.ftest.sa"]] / diagnostics[["td.ftest.i"]] (rjd3-side shape
# list(value, pvalue), the resolution target of Persephone's
# metric("diagnostics.td-sa-all", c("diagnostics","td.ftest.sa"))) on the
# success path only, feeding the primitive the SAME input series the JVM's
# GenericSaTests tests (reference parity, Persephone's M7 root cause
# 2026-11-24, input-series correction per the m31 dossier 2026-11-29): the
# test is linear-scale invariant but not log-invariant, and the reference
# machine reads X-11's RAW final tables restricted to the observed domain —
# X13Diagnostics.of() wires TsData.fitToDomain(X11Results.getD11()/getD13(),
# x11.getActualDomain()) into the lsa/lirr fields that
# residualTradingDaysTests().saTest(false)/irrTest(false) test. The X-13
# routes therefore hand the attach the observation-span slice of the fit's
# results$d11 / results$d13 (the .x13_td_components helper below — X-11's
# final tables WITHOUT the fitted-outlier fold-back the delivered
# finalSA/finalIrregular carry; the two coincide bit for bit on every
# outlier-free fit) together with log = TRUE when the fit's preadjustment
# log flag (the delivered envelope's preadjustment$log) is set — the tables
# are delivered back-transformed to the reported scale, so the flag recovers
# the working-scale input exactly (a no-op for additive fits, whose delivered
# tables are already on the working scale); the SEATS route feeds the initial
# decomposition's SeasonallyAdjusted / Irregular Value rows from output$initial
# — the working-scale stochastic block the bridge publishes, the SEATS
# counterpart of GenericSaTests' lsa / lirr. The surface is diagnostic, never
# a fit precondition: a route without one of the components — or with a
# component the pinned machine cannot test (at or below the core's
# eight-observation degrees-of-freedom guard, with no positive values where
# the working scale requires them, or with no usable residual variance, as
# for an identically-zero component) — omits the fields;
# never a fabricated component, domain or number.
.residual_td_whole_number <- function(value, name) {
  if (!is.numeric(value) || is.complex(value) || !is.null(dim(value)) || length(value) != 1L ||
      !is.finite(value) || value != floor(value) || abs(value) > .Machine$integer.max)
    stop(name, " must be a whole number in the native range.", call. = FALSE)
  as.integer(value)
}
#' Test for residual trading-day effects
#'
#' Test whether day-of-week composition explains variation remaining in the
#' seasonally adjusted and irregular components. Each component is tested
#' separately using six trading-day contrasts and ARIMA(0,1,1) errors, with
#' no mean term.
#'
#' @param sa,irregular Finite numeric vectors of monthly or quarterly seasonally adjusted
#'   and irregular values on the desired analysis scale, in chronological
#'   order. Both series must contain more than eight observations.
#' @param start_year Year of the first observation, from 1 to 9999. The two
#'   series start in the same month.
#' @param start_month First calendar month of the first observation. For
#'   quarterly data use 1, 4, 7 or 10.
#' @param frequency Observations per year, 12 (monthly) or 4 (quarterly).
#'   The six contrasts count weekdays across each entire observation period.
#' @return A named list of tests. Each test contains the F statistic
#'   (\code{value}) and its upper-tail p-value (\code{pvalue}). The reference
#'   distribution has 6 and \eqn{n - 8} degrees of freedom for a component
#'   of length \eqn{n}. The \code{td-sa-all} and \code{td-i-all} entries
#'   use the full supplied spans. \code{td-sa-last} and \code{td-i-last}
#'   duplicate those results. Invalid inputs or a component that cannot
#'   support the test raise an error.
#' @examples
#' fit <- native_x13_fit(AirPassengers, seasonal = rep("s3x3", 12),
#'   trend_length = 13L)
#' tests <- native_residual_trading_days_tests(as.numeric(fit$results$d11),
#'   as.numeric(fit$results$d13), 1949, 1)
#' tests[["td-sa-all"]]
native_residual_trading_days_tests <- function(sa, irregular, start_year, start_month, frequency = 12L) {
  finite_vector <- function(value, name) {
    if (!is.numeric(value) || is.complex(value) || !length(value) || any(!is.finite(as.numeric(value))))
      stop(name, " must be a nonempty finite numeric vector.", call. = FALSE)
    as.numeric(value)
  }
  year <- .residual_td_whole_number(start_year, "start_year")
  month <- .residual_td_whole_number(start_month, "start_month")
  frequency <- .residual_td_whole_number(frequency, "frequency")
  if (frequency == 12L && (year < 1L || year > 9999L || month < 1L || month > 12L))
    stop("the residual trading-day test requires a valid monthly domain (year 1-9999, month 1-12).",
         call. = FALSE)
  .native_residual_trading_days_tests(finite_vector(sa, "sa"), finite_vector(irregular, "irregular"),
                                      year, month, frequency)
}
# The product-route attach: both components must be present on their shared
# domain start and longer than the core's eight-observation
# positive-degrees-of-freedom guard; otherwise the attach is a no-op and the
# fields stay absent. log = TRUE (the X-13 routes' working-scale witness: the
# fit's preadjustment log flag) first applies log() to both components — the
# X-13 tables are delivered back-transformed to the reported scale, so this
# recovers the reference's working-scale input; a component without positive
# values then yields non-finite logs, which the primitive declines and the
# attach treats as a decline. When the pinned machine itself declines a
# present, long-enough component (the residual-variance and
# covariance-factorisation guards of the core fit — e.g. a component handed
# to the attach that is identically zero), the test is simply not computable
# and the attach likewise omits the fields rather than failing the delivered
# fit: the JVM dashboard collects these scalars as optional diagnostics, and
# absence is reported as absence, never as a fabricated number.
.attach_td_tests <- function(diagnostics, sa, irregular, start, log = FALSE, frequency = 12L) {
  if (is.null(sa) || is.null(irregular) || length(sa) <= 8L || length(irregular) <= 8L)
    return(diagnostics)
  if (log) {
    sa <- log(sa)
    irregular <- log(irregular)
  }
  # R's ts start is (year, period); the native calendar uses (year, month).
  month <- (start[2L] - 1L) * (12L %/% frequency) + 1L
  tests <- tryCatch(native_residual_trading_days_tests(sa, irregular, start[1L], month, frequency),
                    error = function(e) NULL)
  if (is.null(tests))
    return(diagnostics)
  diagnostics[["td.ftest.sa"]] <- tests[["td-sa-all"]]
  diagnostics[["td.ftest.i"]] <- tests[["td-i-all"]]
  diagnostics
}
# The X-13 routes' reference-parity selection (m31 defect fix, 0.1.0.9041):
# the reference tests X-11's RAW final tables, not the delivered components.
# X13Diagnostics.of() wires TsData.fitToDomain(X11Results.getD11()/getD13(),
# x11.getActualDomain()) into GenericSaTests' lsa/lirr fields, and
# residualTradingDaysTests().saTest(false)/irrTest(false) run
# TradingDaysTest.maTest on them (SaProtosUtility fills the published
# td_ftest_on_sa/td_ftest_on_irregular proto fields from exactly those test
# objects); the delivered finalSA/finalIrregular are d11final/d13final —
# those tables WITH the fitted-outlier (user-defined-effect) fold-back — so
# the delivered finals are NOT the reference input on any fit whose final
# decomposition carries an outlier. The helper returns the observation-span
# slice of the envelope's results$d11 / results$d13 — observations
# 1..length(finalSA) on the fit's observed calendar. Both X-13 decorations
# stamp those tables either at the observed start (observed-length table) or
# at the extended start, whose backcast prefix length the envelope's
# effective_backcast echo states (the estimated and automatic routes); the
# slice is therefore taken by calendar arithmetic on the stamped tsp,
# cross-checked against the echo — never by head(n). The restricted route
# refuses nonzero horizons and carries no echo (offset 0). A malformed
# envelope (missing table, missing or foreign calendar, echo inconsistent
# with the stamped start) yields NULL, and the attach's guard then declines
# the surface fail-soft — the fields stay absent, never a fabricated input.
.x13_td_components <- function(result) {
  tables <- result$results
  observed <- result$finalSA
  if (is.null(tables$d11) || is.null(tables$d13) || is.null(observed))
    return(NULL)
  n <- length(observed)
  obs_span <- stats::tsp(observed)
  if (n < 1L || length(obs_span) != 3L || !all(is.finite(obs_span)) || obs_span[3L] <= 0)
    return(NULL)
  back <- result$effective_backcast
  if (is.null(back)) back <- 0L # the restricted route: zero horizons by contract
  if (!is.numeric(back) || length(back) != 1L || !is.finite(back) || back < 0 ||
      back != floor(back) || back > .Machine$integer.max)
    return(NULL)
  back <- as.integer(back)
  slice <- function(table) {
    span <- stats::tsp(table)
    if (length(span) != 3L || !all(is.finite(span)) || span[3L] != obs_span[3L])
      return(NULL)
    offset <- round((obs_span[1L] - span[1L]) * obs_span[3L])
    if (!is.finite(offset) || offset < 0)
      return(NULL)
    if (length(table) == n) { # stamped at the observed start: the span is the table
      if (offset != 0L)
        return(NULL)
      return(as.numeric(table))
    }
    # extended table: the prefix must be exactly the echoed effective_backcast
    if (offset != back || back + n > length(table))
      return(NULL)
    as.numeric(table)[seq.int(back + 1L, back + n)]
  }
  sa <- slice(tables$d11)
  irregular <- slice(tables$d13)
  if (is.null(sa) || is.null(irregular))
    return(NULL)
  list(sa = sa, irregular = irregular)
}
# The SEATS route's reference-parity selection: the initial (stochastic)
# decomposition rows the bridge publishes on the model's working scale —
# GenericSaTests reads exactly these fields (TramoSeatsDiagnostics feeds
# seats.getInitialComponents() SeasonallyAdjusted/Irregular to lsa/lirr).
# A missing row yields NULL and the route declines the attach outright —
# the fields stay absent, never a fabricated component.
.seats_initial_td_components <- function(initial, component) {
  rows <- initial[initial$information == "Value" & initial$component == component, , drop = FALSE]
  if (nrow(rows) < 1L)
    return(NULL)
  values <- rows$values[[1L]]
  list(values = values, start = stats::start(values))
}

.attach_seats_td_tests <- function(diagnostics, initial, frequency) {
  sa <- .seats_initial_td_components(initial, "SeasonallyAdjusted")
  irregular <- .seats_initial_td_components(initial, "Irregular")
  if (is.null(sa) || is.null(irregular) || !identical(sa$start, irregular$start))
    return(diagnostics)
  .attach_td_tests(diagnostics, sa$values, irregular$values, sa$start, frequency = frequency)
}
