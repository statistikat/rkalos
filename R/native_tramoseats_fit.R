#' Seasonally adjust a monthly or quarterly series with TRAMO–SEATS
#'
#' Fit a TRAMO model to the observations, use SEATS to separate trend,
#' seasonal, and irregular variation, and restore estimated deterministic
#' effects to the appropriate components.
#'
#' @param series Univariate monthly or quarterly \code{ts}. \code{RSA0}
#'   requires enough observations to fit the airline model. The other
#'   templates require at least 24 monthly or 22 quarterly observations.
#'   All templates estimate internal \code{NA} values jointly with the model.
#'   The estimation span must include all gaps. The endpoints must be
#'   finite unless \code{control = list(allow_endpoint_gaps = TRUE)}
#'   retains boundary dates from a selected sample.
#' @param template RSA0 through RSA5 or RSAfull. The TR prefix is also accepted. Matching is case-insensitive.
#' @param forecast,backcast Numbers of observations to extend after and before
#'   the series. Negative counts denote years, so \code{forecast = -2L}
#'   requests two years of forecasts. Use zero for no extension.
#' @details
#' \code{RSA0} fits the airline model to levels. \code{RSA1} also selects
#' the transformation and outliers. \code{RSA2} adds working-day, leap-year,
#' and Easter tests to \code{RSA1}. \code{RSA3} adds automatic model orders
#' to \code{RSA1}. \code{RSA4} and \code{RSA5} extend \code{RSA3} with
#' leap-year and Easter tests and a working-day or trading-day test,
#' respectively. \code{RSAfull} considers both day groupings. Decomposition
#' is additive for level fits and multiplicative for log fits.
#'
#' The combined test for seasonality in the seasonal-irregular series is
#' in \code{diagnostics$combined_seasonality}. Its summary is
#' \code{"Present"}, \code{"ProbablyNone"}, or \code{"None"} when at least
#' three years are available. Residual trading-day results, when available,
#' are in \code{diagnostics[["td.ftest.sa"]]} and
#' \code{diagnostics[["td.ftest.i"]]}.
#' @param td,user Dated trading-day and other regression columns, supplied as a
#'   time series, a named multivariate time series or a named list of series.
#'   Each column must cover the observations. Supply future values for forecasts
#'   of components that include the corresponding effect.
#' @param td_test Trading-day selection. "None" retains all columns. X-13
#'   supports "Add" and "Remove" by AICc and TRAMO supports "Joint_F" or "Separate_T".
#' @param control A named list of optional overrides. Supply \code{orders}
#'   as six SARIMA orders (p,d,q,bp,bd,bq) to estimate their coefficients
#'   without selecting orders. This omits the mean unless \code{mean = TRUE}.
#'   Use \code{fixed_mean} to hold the drift coefficient at a given value.
#'   Set \code{estimation} to the one-based inclusive first and last positions
#'   for estimation. SEATS still decomposes the entire series. Outlier
#'   positions remain relative to the original series.
#'   Set \code{transform} to "auto", "log" or "none". Supply \code{outliers}
#'   as a data frame of \code{type} ("AO", "LS", "TC" or "SO") and one-based
#'   \code{position}. By default, coefficients are estimated on every fit.
#'   In the optional numeric \code{coefficient} column, a nonzero value fixes
#'   the effect on the modelling scale and zero requests estimation.
#'   Factor types are read by label, regardless of level order.
#'   Set \code{detection} to the inclusive first and last positions to search
#'   for additional outliers, or \code{integer(0)} to disable the search.
#'   \code{outlier_types} selects the types to search for, \code{critical_value}
#'   sets the detection threshold (zero selects it automatically), and
#'   \code{tcrate} sets per-observation TC decay for both fixed and estimated
#'   effects. The default 0.7 retains 70 percent of the effect in the next
#'   observation, including the next quarter for quarterly data.
#'   Use \code{robust_transform = TRUE} to scan for large AO and LS effects
#'   before comparing levels and logs. \code{fct} sets the log preference.
#'   \code{precision} and \code{unit_root_limit} control model estimation.
#'   Use \code{ami_compare = TRUE} to compare a failed automatic model
#'   against an airline alternative.
#'   Use \code{fixed_parameters} to hold individual ARIMA coefficients fixed,
#'   in regular AR, regular MA, seasonal AR, seasonal MA order. Use \code{NA}
#'   for each coefficient to estimate. For partially fixed models, optional
#'   \code{initial_parameters} gives finite starting values in the same order.
#'   \code{calendar} is a list of trading-day settings (\code{td}, \code{lp},
#'   \code{test}, \code{automatic}, \code{ptest}), period corrections
#'   (\code{adjust} and logical \code{auto_adjust}) and Easter settings
#'   (\code{easter}, \code{duration}, \code{julian}, \code{easter_test}).
#'   For example, \code{list(td = "TD3c", lp = "LeapYear", test = "Joint_F")}
#'   tests two trading-day contrasts together with a leap-year term.
#'   With \code{test = "None"} and automatic selection disabled, use
#'   \code{fixed_td} to fix a common coefficient or supply one per contrast
#'   with \code{NA} for free coefficients. Use \code{fixed_lp} for the period
#'   effect and \code{fixed_easter} with \code{easter_test = FALSE} for Easter.
#'   Fixed terms appear in \code{model$calendar$fixed} and are excluded
#'   from the regression covariance matrix.
#'   \code{criterion} selects "FTest", "Aic" (corrected AIC) or "Bic"
#'   for automatic trading-day selection. For a stock series, use
#'   \code{stock_day} to choose a day in the final month of each period.
#'   Use 31 for month end. Shorter months use their last day.
#'   \code{seats} takes \code{ma_boundary}, \code{trend_boundary},
#'   \code{seas_boundary}, \code{seas_boundary_unique}, \code{seas_tolerance},
#'   logical \code{bias}, \code{approximation} ("Legacy", "Noisy" or "None")
#'   and \code{algorithm} ("Burman" or "KalmanSmoother").
#'   To fit regressors jointly throughout model selection, supply
#'   \code{regressors} as a numeric matrix covering the backcasts, observed
#'   values and forecasts in chronological order. The fitted coefficients
#'   are in \code{model$regressor_coefficients}. The adjusted components
#'   exclude the effect of those regressors unless the corresponding entry
#'   of the logical vector \code{unallocated} is TRUE. Set
#'   \code{calendar$tested_td} to test that many leading columns jointly.
#'   Use \code{fixed_effect} for a fixed adjustment on the transformed
#'   scale. The part with no assigned component, \code{unallocated_effect},
#'   is restored before SEATS extraction. Each takes one finite value
#'   per observation. The \code{user_coefficients} and \code{user_effects}
#'   controls compute these adjustments from the \code{user} columns.
#'   The covariance matrix \code{regression_covariance} follows the order
#'   of fitted mean, regressors, calendar variables and outliers, omitting
#'   absent terms. To supply dated columns and restore their effects,
#'   use the \code{td} and \code{user} arguments instead.
#' @return An object of class \code{native_tramoseats_fit}. A successful
#'   fit has \code{status = "ok"} and returns \code{finalSA},
#'   \code{finalTrend}, \code{finalSeasonal}, and \code{finalIrregular}
#'   as series on the input calendar. \code{initial} and \code{final}
#'   contain dated SEATS component values, extensions, and standard
#'   deviations. \code{merged} contains the final component values and
#'   extensions on the original scale.
#'
#'   \code{diagnostics$seats_wk} contains the Wiener–Kolmogorov tests
#'   \code{seasonal_variance}, \code{irregular_variance}, and
#'   \code{cross_correlation}. They compare stationary estimates from
#'   the observed initial components with the model's predictions.
#'   Variances are relative to the final model's innovation variance.
#'   Each test returns \code{status}, sample size \code{n}, \code{estimate},
#'   \code{theory}, \code{standard_error}, and a two-sided \code{p_value}.
#'   Check for \code{status = "available"} before using the p-value.
#'   Missing numbers are \code{NA}. If both components are present and
#'   either has zero energy, the correlation estimate is \code{NA} and
#'   its p-value is zero, following JDemetra+.
#'
#'   \code{model} and \code{likelihood} describe the fitted model. With
#'   TRAMO overrides, \code{model$outliers$autoout} distinguishes detected
#'   outliers (TRUE) from prespecified ones (FALSE).
#'
#'   \code{effective_model} describes the model used for SEATS extraction,
#'   or is \code{NULL} on failure. It gives the period, SARIMA orders
#'   (\code{p}, \code{d}, \code{q}, \code{bp}, \code{bd}, \code{bq}),
#'   coefficients (\code{phi}, \code{theta}, \code{bphi}, \code{btheta})
#'   in the convention of \code{\link{seats_extract_wk}}, the
#'   \code{mean_correction} and \code{log} settings, and
#'   \code{innovation_variance}. The \code{noise_variance} field gives
#'   added white-noise variance per unit innovation variance, otherwise zero.
#'   \code{parameters_cut_off} records clipping during validation.
#'   \code{model_approximated} identifies a Legacy replacement and
#'   \code{noisy_model_used} a noisy decomposition. Either replacement
#'   sets \code{model_changed}. Clipping alone leaves it false.
#'
#'   \code{effective_backcast} and
#'   \code{effective_forecast} give the number of observations backcast
#'   and forecast by the SEATS kernel, with years converted to periods.
#'   Failed extractions report zero for both counts. \code{residuals} contains dated
#'   innovations (\code{tsres}), their standard error (\code{ser}), the
#'   Ljung–Box test (24 monthly or 16 quarterly lags, \code{lb}), and the Doornik–Hansen normality
#'   test (\code{doornikhansen}). The tests report \code{value},
#'   \code{pvalue}, and \code{df} when available. If
#'   \code{series_forecast_stdev_status} is \code{"available"},
#'   \code{series_forecast_stdev} gives dated standard errors for forecasts
#'   of the original series. A zero forecast horizon reports
#'   \code{"no_requested_predictions"}. Templates with calendar tests also return selected calendar
#'   terms in \code{model$calendar}, and their observed and future effects
#'   in \code{calendar_effect} and \code{calendar_effect_forecast}.
#' @seealso \code{\link{native_tramo_preprocess}}, \code{\link{seats_from_tramo}}
#' @details With supplied columns, the Kalos concentrated RegARIMA likelihood
#' estimates the regression and SARIMA coefficients. The returned
#' \code{external_regression} contains the coefficient table, covariance matrix,
#' joint trading-day test and regression-adjusted input. Forecast effects use
#' the supplied dated columns, with zeros outside their coverage.
#' @examples
#' fit <- native_tramoseats_fit(AirPassengers, forecast = 12)
#' fit$status
#' head(fit$finalSA)
native_tramoseats_fit <- function(series, template = "RSA0", forecast = -2L, backcast = 0L,
    td = NULL, user = NULL, td_test = "None", control = list()) {
  native_tramoseats_fit_product(series, template, forecast, backcast, td, user, td_test, control)
}

tramo_fit_control <- function(control, n, frequency = 12L) {
  supported <- c("orders", "transform", "mean", "outliers", "detection", "calendar", "seats", "regressors",
                 "unallocated", "unallocated_effect", "fixed_effect", "fixed_drift", "estimation",
                 "outlier_types", "critical_value", "tcrate", "precision", "unit_root_limit", "fct", "robust_transform",
                 "ml_outliers", "fixed_parameters", "initial_parameters", "ami_compare", "accept_airline", "pcr", "tsig", "reduce_va",
                 "cancel", "ub1", "ub2", "allow_endpoint_gaps")
  if (!is.list(control) || length(names(control)) != length(control) ||
      anyDuplicated(names(control)) || !all(names(control) %in% supported))
    stop("Unsupported TRAMO control.", call. = FALSE)
  control <- Filter(Negate(is.null), control)
  if ("allow_endpoint_gaps" %in% names(control) && !isTRUE(control$allow_endpoint_gaps) &&
      !identical(control$allow_endpoint_gaps, FALSE)) stop("allow_endpoint_gaps must be TRUE or FALSE.", call. = FALSE)
  for (field in intersect(c("fixed_effect", "unallocated_effect"), names(control))) {
    x <- control[[field]]
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n || any(!is.finite(x)))
      stop("TRAMO ", field, " requires one finite value per observation.", call. = FALSE)
  }
  if (!is.null(control$regressors)) {
    x <- control$regressors
    if (!is.matrix(x) || !is.numeric(x) || !ncol(x) || nrow(x) < n || any(!is.finite(x)))
      stop("TRAMO regressors must be a complete numeric matrix covering the series.", call. = FALSE)
    storage.mode(control$regressors) <- "double"
  }
  whole <- function(x, from, to) {
    is.numeric(x) && is.null(dim(x)) && all(is.finite(x) & x == floor(x) & x >= from & x <= to)
  }
  if (!is.null(control$orders)) {
    if (length(control$orders) != 6L || !whole(control$orders, 0, n - 1))
      stop("TRAMO orders must be six nonnegative integers smaller than the series length.", call. = FALSE)
    control$orders <- as.integer(control$orders)
  }
  if (!is.null(control$fixed_parameters)) {
    x <- control$fixed_parameters
    expected <- if (is.null(control$orders)) 2L else sum(control$orders[c(1, 3, 4, 6)])
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != expected || any(is.infinite(x) | is.nan(x)))
      stop("TRAMO fixed_parameters must contain one number or NA per ARIMA coefficient.", call. = FALSE)
    control$fixed_parameters <- as.numeric(x)
  }
  if (!is.null(control$initial_parameters)) {
    x <- control$initial_parameters
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x)) ||
        length(x) != length(control$fixed_parameters) || all(is.na(control$fixed_parameters)))
      stop("TRAMO initial_parameters must match fixed_parameters and be finite.", call. = FALSE)
    control$initial_parameters <- as.numeric(x)
  }
  for (key in intersect(c("mean", "ml_outliers", "ami_compare", "accept_airline", "robust_transform", "fixed_drift"), names(control)))
    native_regression_flag(control[[key]], key)
  validate_block <- function(values, keys, block) {
    if (!is.list(values) || length(names(values)) != length(values) ||
        anyDuplicated(names(values)) || !all(names(values) %in% keys))
      stop("Invalid TRAMO ", block, " options.", call. = FALSE)
  }
  scalar <- function(value, name, lo, hi) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < lo || value > hi)
      stop("Invalid TRAMO ", name, ".", call. = FALSE)
  }
  if (!is.null(control$calendar)) {
    calendar <- control$calendar
    options <- list(td = c("None", "WorkingDays", "TradingDays", "TD2c", "TD3", "TD3c", "TD4"),
                    lp = c("None", "LeapYear", "LengthOfPeriod"),
                    adjust = c("None", "LeapYear", "LengthOfPeriod"),
                    criterion = c("FTest", "Aic", "Bic"),
                    test = c("None", "Joint_F", "Separate_T"),
                    easter = c("Unused", "Standard", "IncludeEaster", "IncludeEasterMonday"))
    flags <- c("easter_test", "julian", "automatic", "auto_adjust")
    validate_block(calendar, c(names(options), flags, "duration", "ptest", "tested_td", "stock_day",
                               "fixed_td", "fixed_lp", "fixed_easter"), "calendar")
    if (!is.null(calendar$fixed_td)) {
      x <- calendar$fixed_td
      if (!is.numeric(x) || !is.null(dim(x)) || !length(x) %in% c(1L, 2L, 3L, 6L) ||
          any(is.infinite(x) | is.nan(x)))
        stop("TRAMO fixed_td requires a number or NA for each trading-day contrast.", call. = FALSE)
      if (all(is.na(x))) calendar$fixed_td <- NULL
    }
    for (key in intersect(c("fixed_lp", "fixed_easter"), names(calendar)))
      scalar(calendar[[key]], key, -Inf, Inf)
    if (!is.null(calendar$stock_day) && (length(calendar$stock_day) != 1L ||
        !whole(calendar$stock_day, 1, 31) || !is.null(calendar$tested_td)))
      stop("TRAMO stock_day must be an integer from 1 to 31 without external TD tests.", call. = FALSE)
    if (!is.null(calendar$tested_td) && (is.null(control$regressors) ||
        length(calendar$tested_td) != 1L || !whole(calendar$tested_td, 1, ncol(control$regressors))))
      stop("TRAMO tested_td requires that many leading columns in regressors.", call. = FALSE)
    for (key in intersect(names(options), names(calendar)))
      calendar[[key]] <- match.arg(calendar[[key]], options[[key]])
    for (key in intersect(flags, names(calendar))) native_regression_flag(calendar[[key]], key)
    if (!is.null(calendar$duration) && (length(calendar$duration) != 1L || !whole(calendar$duration, 1, 25)))
      stop("TRAMO Easter duration must be an integer from 1 to 25.", call. = FALSE)
    if (!is.null(calendar$ptest)) scalar(calendar$ptest, "ptest", 0, 1)
    control$calendar <- calendar
  }
  if (!is.null(control$seats)) {
    seats <- control$seats
    boundaries <- c("ma_boundary", "trend_boundary", "seas_boundary", "seas_boundary_unique")
    validate_block(seats, c(boundaries, "bias", "seas_tolerance", "approximation", "algorithm"), "SEATS")
    for (key in intersect(boundaries, names(seats))) scalar(seats[[key]], key, 0, 1)
    if (!is.null(seats$seas_tolerance)) scalar(seats$seas_tolerance, "seas_tolerance", 0, 10)
    if (!is.null(seats$bias)) native_regression_flag(seats$bias, "bias")
    if (!is.null(seats$approximation)) seats$approximation <- match.arg(seats$approximation, c("None", "Legacy", "Noisy"))
    if (!is.null(seats$algorithm)) seats$algorithm <- match.arg(seats$algorithm, c("Burman", "KalmanSmoother"))
    control$seats <- seats
  }
  for (key in intersect(c("unit_root_limit", "pcr", "reduce_va", "cancel", "ub1", "ub2"), names(control)))
    scalar(control[[key]], key, 0, 1)
  for (key in intersect(c("precision", "fct", "tsig"), names(control)))
    scalar(control[[key]], key, if (key == "precision") .Machine$double.xmin else 0, Inf)
  if (!is.null(control$transform)) control$transform <- match.arg(control$transform, c("auto", "none", "log"))
  supported_types <- c("AO", "LS", "TC", "SO")
  if (!is.null(control$outlier_types)) {
    x <- control$outlier_types
    if (!is.character(x) || !is.null(dim(x)) || anyDuplicated(x) || !all(x %in% supported_types))
      stop("TRAMO outlier_types must be unique AO, LS, TC or SO codes.", call. = FALSE)
  }
  if (!is.null(control$outliers)) {
    x <- control$outliers
    if (!is.data.frame(x) || !all(c("type", "position") %in% names(x)) ||
        !all(x$type %in% supported_types) || !whole(x$position, 1, n) ||
        anyDuplicated(x[c("type", "position")]))
      stop("TRAMO outliers must have unique AO, LS, TC or SO types and positions within the series.", call. = FALSE)
    control$outliers <- data.frame(type = as.character(x$type), position = as.integer(x$position))
  }
  if (!is.null(control$detection)) {
    span <- control$detection
    if (!whole(span, 1, n) || !length(span) %in% c(0L, 2L) || is.unsorted(span))
      stop("TRAMO detection must be an ordered pair of positions within the series or integer(0).", call. = FALSE)
    control$detection <- as.integer(span)
  }
  if (!is.null(control$estimation)) {
    span <- control$estimation
    minimum <- if (frequency == 4L) 22L else 24L
    if (length(span) != 2L || !whole(span, 1, n) || diff(span) < minimum - 1L)
      stop("TRAMO estimation requires two positions spanning at least ", minimum, " observations.", call. = FALSE)
    control$estimation <- as.integer(span)
    if (!is.null(control$outliers)) {
      pos <- control$outliers$position
      control$outliers <- control$outliers[pos >= span[1L] & pos <= span[2L], , drop = FALSE]
    }
  }
  for (key in c("tcrate", "critical_value")) {
    value <- control[[key]]
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0 || (key == "tcrate" && (value == 0 || value >= 1))))
      stop("Invalid TRAMO ", key, ".", call. = FALSE)
  }
  control
}

native_tramoseats_fit_product <- function(series, template = "RSA0", forecast = -2L, backcast = 0L,
    td = NULL, user = NULL, td_test = "None", control = list(), defer = FALSE) {
  templates <- c(RSA0 = "RSA0", TR0 = "RSA0", RSA1 = "RSA1", TR1 = "RSA1", RSA3 = "RSA3", TR3 = "RSA3",
                 RSA2 = "RSA2", TR2 = "RSA2", RSA4 = "RSA4", TR4 = "RSA4", RSA5 = "RSA5", TR5 = "RSA5",
                 RSAFULL = "RSAfull", TRFULL = "RSAfull")
  if (!is.character(template) || !is.null(dim(template)) || length(template) != 1L ||
      is.na(template) || !toupper(template) %in% names(templates))
    stop("The native TRAMO/SEATS fit supports RSA0 through RSA5 and RSAfull.", call. = FALSE)
  template <- unname(templates[[toupper(template)]])
  domain <- native_regular_domain(series)
  gaps <- !length(td) && !length(user) &&
    (isTRUE(control[["allow_endpoint_gaps"]]) || all(is.finite(series[c(1L, length(series))]))) &&
    !any(is.infinite(series))
  if (!domain$frequency %in% c(4L, 12L) || (!gaps && any(!is.finite(series))))
    stop("Native ", template, " requires complete finite monthly or quarterly observations.", call. = FALSE)
  if (abs(domain$start[1L]) > .Machine$integer.max)
    stop("The start year exceeds the supported native range.", call. = FALSE)
  months <- seats_validate_horizons(backcast, forecast, domain$frequency, length(series))
  if (length(td) || length(user) || has_fixed_terms(control) || "easter" %in% names(control)) {
    spec <- list(template = tolower(template), forecast = forecast, backcast = backcast)
    stock <- function(y, template, external_td, options) native_tramoseats_fit(y, template, forecast, backcast, control = options)
    return(native_external_fit(series, spec, "tramoseats", td, user, td_test, control, stock))
  }
  common <- list(as.numeric(series), domain$start[1L], domain$start[2L], months[1L], months[2L])
  control <- tramo_fit_control(control, length(series), domain$frequency)
  if (length(control)) {
    kernel <- .native_tramoseats_controlled
    common <- c(common, list(sub("RSA", "TR", template), control))
  } else if (template %in% c("RSA2", "RSA4", "RSA5")) {
    kernel <- .native_tramoseats_tested_calendar
    common <- c(common, list(sub("RSA", "TR", template)))
  } else {
    kernel <- switch(template, RSA0 = .native_tramoseats_rsa0, RSA1 = .native_tramoseats_rsa1,
                     RSA3 = .native_tramoseats_rsa3, RSAfull = .native_tramoseats_rsafull)
  }
  result <- do.call(kernel, c(common, list(frequency = domain$frequency, defer = defer)))
  finish <- function(result) {
    if (template != "RSA0" || length(control)) {
      end <- if (is.null(control$estimation)) length(series) else control$estimation[2L]
      result <- format_tramo_preprocessing(result, series, domain, end)
      if (length(result$model$regressor_coefficients) && !is.null(colnames(control$regressors))) {
        kept <- length(result$model$regressor_coefficients)
        names(result$model$regressor_coefficients) <- utils::tail(colnames(control$regressors), kept)
      }
      if (length(control)) {
        terms <- result$model$outliers
        # ModelDescription orders prespecified terms before detected ones.
        terms$autoout <- seq_len(nrow(terms)) > length(control$outliers$position)
        result$model$outliers <- terms
      }
    } else {
      result$residuals$tsres <- stats::ts(result$residuals$tsres, start = result$residuals$start,
                                         frequency = domain$frequency)
      result$residuals$start <- NULL
    }
    result <- seats_date_components(result, domain$frequency, c("initial", "final", "merged"))
    first <- domain$start_ordinal + length(series)
    future_start <- c(first %/% domain$frequency, first %% domain$frequency + 1)
    for (name in c("series_forecast_stdev", "calendar_effect_forecast")) {
      if (length(result[[name]]))
        result[[name]] <- stats::ts(result[[name]], start = future_start, frequency = domain$frequency)
    }
    if (length(result$calendar_effect)) attributes(result$calendar_effect) <- list(tsp = stats::tsp(series), class = "ts")
    result$template <- template
    result$method <- "tramoseats"
    result$mode <- if (isTRUE(result$model$log)) "multiplicative" else "additive"
    result$series <- series
    if (identical(result$status, "ok")) {
      components <- c(finalSA = "SeasonallyAdjusted", finalTrend = "Trend",
                 finalIrregular = "Irregular", finalSeasonal = "Seasonal")
      observed <- result$merged[result$merged$information == "Value", , drop = FALSE]
      for (key in names(components)) {
        value <- observed$values[[match(components[[key]], observed$component)]]
        attributes(value) <- list(tsp = stats::tsp(series), class = "ts")
        result[[key]] <- value
      }
      result$diagnostics <- .attach_seats_td_tests(result$diagnostics, result$initial, domain$frequency)
    }
    class(result) <- c("native_tramoseats_fit", "list")
    result
  }
  if (defer) list(task = result, finish = finish) else finish(result)
}
