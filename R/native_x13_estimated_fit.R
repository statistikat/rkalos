#' Seasonally adjust a monthly or quarterly series with a standard X-13 specification
#'
#' Estimate the regular and seasonal moving-average coefficients of the
#' airline model, then use X-11 to separate trend, seasonal, and irregular
#' variation. X-11 chooses the trend and seasonal filters automatically.
#'
#' @param series Univariate monthly or quarterly \code{ts} with start
#'   year from 1 to 9999.
#'   All templates estimate internal \code{NA} values jointly with the model.
#'   The estimation span must include all gaps. The endpoints must be
#'   finite unless \code{control = list(allow_endpoint_gaps = TRUE)}
#'   retains boundary dates from a selected sample.
#' @param template \code{"RSA0"}, \code{"RSA1"}, or \code{"RSA2c"},
#'   matched without regard to case.
#' @details
#' \code{RSA0} models the series in levels. \code{RSA1} also selects the
#' transformation and detects outliers. \code{RSA2c} also tests for
#' working-day, leap-year, and Easter effects. All three templates request
#' one year of forecasts and zero backcasts.
#' @param td,user Dated trading-day and other regression columns, supplied as a
#'   time series, a named multivariate time series or a named list of series.
#'   Each column must cover the observations. Supply future values for forecasts
#'   of components that include the corresponding effect.
#' @param td_test Trading-day selection. "None" retains all columns. X-13
#'   supports "Add" and "Remove" by AICc and TRAMO supports "Joint_F" or "Separate_T".
#' @param control Named list of optional overrides. Set \code{orders} to
#'   six SARIMA orders (p,d,q,bp,bd,bq). For these orders, a numeric
#'   \code{fixed_coefficients} vector holds regular AR, regular MA,
#'   seasonal AR and seasonal MA coefficients, with \code{NA} for free
#'   parameters. Other settings include \code{transform} ("auto", "log",
#'   "none"), \code{mean}, \code{easter}, \code{robust_transform} and
#'   \code{critical_value}. Supply one-based inclusive limits for
#'   \code{estimation} or outlier \code{detection}. A data frame of
#'   \code{outliers} has columns \code{type} ("AO", "LS", "TC" or "SO")
#'   and one-based \code{position}. By default, coefficients are estimated.
#'   In the optional numeric \code{coefficient} column, a nonzero value fixes
#'   the effect on the modelling scale and zero requests estimation.
#'   With this column, \code{type} can also be a factor. Its labels determine
#'   the effects regardless of level order.
#'   \code{tcrate} sets monthly TC decay (default 0.7). Quarterly fixed and
#'   estimated effects use the cube of the monthly rate.
#'   Set \code{preprocessing = FALSE} to run X-11 directly. The X-11
#'   controls include \code{mode}, \code{seasonal}, \code{trend_length},
#'   \code{lower_sigma}, \code{upper_sigma}, \code{calendar_sigma}
#'   and \code{bias}.
#' @return An object of class \code{native_x13_estimated_fit}. On
#'   \code{status = "available"}, \code{series}, \code{finalSA},
#'   \code{finalTrend}, and \code{finalIrregular} are dated series
#'   on the input calendar. \code{model} and \code{likelihood} describe the
#'   estimated model. \code{model$calendar} reports the selected calendar
#'   terms and coefficients for \code{RSA2c}. \code{residuals} contains
#'   the innovations, their standard error, and the Ljung–Box and
#'   Doornik–Hansen tests when available.
#'
#'   \code{preadjustment}, \code{selection}, \code{results}, and
#'   \code{finals} contain the X-11 tables, including the original-series
#'   forecasts in \code{preadjustment$tables$a1a}. When
#'   \code{series_forecast_stdev_status} is \code{"available"},
#'   \code{series_forecast_stdev} gives dated forecast standard errors.
#'   \code{x11_mstats} reports the X-11 diagnostic battery for an
#'   available fit: the published statistics \code{m1} to \code{m11},
#'   \code{q} and \code{qm2}, the quality grades \code{q_grade} and
#'   \code{qm2_grade}, and the battery's own \code{status}.
#'   \code{irregular_forecast} reports the published irregular-component
#'   forecast for an available fit, as the reference publishes it: the
#'   constant placeholder over the finals trend-forecast domain, as the
#'   pair \code{status} and \code{values} — 1.0 on multiplicative-domain
#'   fits (including log fits) and 0.0 on additive and pseudo-additive
#'   fits, with the zero-horizon status \code{"no_requested_predictions"}
#'   and an empty vector.
#'   \code{diagnostics} contains the combined seasonality and residual
#'   trading-day tests when available.
#' @seealso \code{\link{native_x13_fit}}, \code{\link{native_tramoseats_fit}}
#' @details With supplied columns, the Kalos concentrated RegARIMA likelihood
#' estimates the regression and SARIMA coefficients. The returned
#' \code{external_regression} contains the coefficient table, covariance matrix,
#' joint trading-day test and regression-adjusted input. Forecast effects use
#' the supplied dated columns, with zeros outside their coverage.
#' @examples
#' fit <- native_x13_estimated_fit(AirPassengers)
#' head(fit$finalSA)
native_x13_estimated_fit <- function(series, template = "RSA0",
    td = NULL, user = NULL, td_test = "None", control = list()) {
  native_x13_estimated_fit_product(series, template, td, user, td_test, control)
}

native_x13_estimated_fit_product <- function(series, template = "RSA0",
    td = NULL, user = NULL, td_test = "None", control = list(), defer = FALSE) {
  templates <- c(RSA0 = "RSA0", RSA1 = "RSA1", RSA2C = "RSA2c")
  if (!is.character(template) || length(template) != 1L || !is.null(dim(template)) ||
      is.na(template) || !toupper(template) %in% names(templates))
    stop("The supported stock estimated X-13 templates are RSA0, RSA1 and RSA2c.", call. = FALSE)
  domain <- native_regular_domain(series)
  gaps <- !identical(control[["preprocessing"]], FALSE) &&
    (isTRUE(control[["allow_endpoint_gaps"]]) || all(is.finite(series[c(1L, length(series))]))) &&
    !any(is.infinite(series))
  if (!domain$frequency %in% c(4L, 12L) || (!gaps && any(!is.finite(series))))
    stop("Stock estimated X-13 fits require complete finite monthly or quarterly observations.", call. = FALSE)
  if (domain$start[1L] < 1L || domain$start[1L] > 9999L)
    stop("Stock estimated X-13 fits require a start year between 1 and 9999.", call. = FALSE)
  if (length(td) || length(user) || has_fixed_terms(control)) {
    spec <- list(template = tolower(template), forecast = control$forecast %||% -1L, backcast = control$backcast %||% 0L)
    stock <- function(y, template, external_td, options) native_x13_estimated_fit(y, template, control = options)
    return(native_external_fit(series, spec, "x13", td, user, td_test, control, stock))
  }
  fit <- .native_x13_estimated_fit(as.numeric(series), domain$start[1L], domain$start[2L], templates[[toupper(template)]], domain$frequency, defer = defer, control = control)
  finish <- function(fit) {
    fit$sigma_provenance <- "stock_template"
    retain <- intersect(names(control), c(native_x11_refresh_options, "fixed_coefficients", "estimation",
      "td_clustering", "td_auto_adjust", "td_leap_year", "period_adjustment",
      "stock_day", "julian_easter", "td_length_of_period"))
    if (length(retain)) fit$request <- list(control = control[retain])
    fit <- date_estimated_x13_result(fit, series, domain$start, domain$frequency)
    if (anyNA(series) && identical(fit$status, "available"))
      fit$series <- fit$preadjustment$tables$a1
    if (length(fit$residuals$tsres)) {
      last <- if (length(control$estimation)) control$estimation[2L] else length(series)
      first <- domain$start_ordinal + last - length(fit$residuals$tsres)
      fit$residuals$tsres <- stats::ts(fit$residuals$tsres,
        start = c(first %/% domain$frequency, first %% domain$frequency + 1), frequency = domain$frequency)
    }
    if (identical(control$preprocessing, FALSE)) fit$model <- NULL
    structure(fit, class = c("native_x13_estimated_fit", "list"))
  }
  if (defer) list(task = fit, finish = finish) else finish(fit)
}
