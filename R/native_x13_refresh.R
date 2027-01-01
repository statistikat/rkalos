#' Re-estimate a selected native X-13 preprocessing model
#'
#' Keep the initial transformation, SARIMA orders, mean decision, selected
#' stock trading-day and Easter specification, leap treatment and dated
#' outlier effects. Retain the SARIMA restrictions in
#' \code{control$fixed_coefficients}, estimate the free parameters on the
#' new observations and repeat X-11 with the original filter settings.
#' A restricted \code{control$estimation} retains both endpoints, including
#' on extension. An omitted or full-sample window grows with the release.
#' X-11 always uses the entire revised series. Refit older objects missing
#' the estimation period or the number of originally missing observations.
#' Refit older constrained models that did not save their restrictions.
#' External regressors and fixed regression effects are unsupported.
#' The fitted model stores the effective monthly temporary-change rate in
#' \code{model$tcrate}. Quarterly refresh uses the cube of that rate.
#' For older fits, refresh uses a saved control override, then the outlier
#' module rate, then 0.7. Refit an older estimated model if its non-default
#' rate was not saved.
#' An automatic seasonal or trend filter setting can select a new length.
#' The fixed-design likelihood optimizer can land on slightly different
#' coefficient estimates when replaying the initial sample.
#'
#' @param series Complete monthly or quarterly time series covering the original
#'   calendar from the same start. Historical observations may have changed.
#' @param previous Successful native stock X-13 fit from
#'   \code{native_x13_estimated_fit()} or \code{native_x13_fit_automatic()}.
#'   Automatic fits need the selected calendar record supplied by this version.
#'   Reuse this fit at each update until the next full model selection.
#' @return A list with observed adjusted levels, fitted ARIMA and regression
#'   coefficients, and a description of the retained model structure.
#'   \code{native_x13_structure()} extracts that description from the selected
#'   fit. When restrictions apply, \code{fixed_coefficients} lists regular AR,
#'   regular MA, seasonal AR and seasonal MA terms with \code{NA} for free
#'   entries. For a restricted window, \code{estimation} gives the one-based,
#'   inclusive positions. Neither the refresh result nor the structure can
#'   serve as \code{previous}.
#' @examples
#' old <- window(AirPassengers, end = c(1959, 12))
#' fit <- native_x13_estimated_fit(old, "rsa0",
#'   control = list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = c(-0.5, NA)))
#' mid <- native_x13_refresh(window(AirPassengers, end = c(1960, 6)), fit)
#' revised <- native_x13_refresh(AirPassengers, fit)
#' c(mid$arima$ma, revised$arima$ma)
#' tail(revised$adjusted)
#' @export
native_x13_refresh <- function(series, previous) {
  input <- native_regular_domain(series)
  if (any(!is.finite(series)))
    stop("Refresh requires finite monthly or quarterly observations.", call. = FALSE)
  old <- previous$series
  if (!stats::is.ts(old) ||
      !identical(stats::start(old), stats::start(series)) ||
      stats::frequency(old) != input$frequency || length(old) > length(series))
    stop("Supply an available fit with the same start and frequency, up to the new end.", call. = FALSE)
  structure <- native_x13_structure(previous)
  # The stationary mean is a column of ones after differencing. Use the same
  # zero-initialised inverse differences across vintages with a common start.
  drift <- numeric()
  if (structure$mean) {
    drift <- rep(1, length(series) - structure$orders["d"] - structure$orders["bd"] * input$frequency)
    for (i in seq_len(structure$orders["d"])) drift <- stats::diffinv(drift)
    for (i in seq_len(structure$orders["bd"])) drift <- stats::diffinv(drift, lag = input$frequency)
  }
  result <- .native_x13_refresh(as.numeric(series), input$frequency, input$start[1], input$start[2],
    as.integer(structure$orders), structure, structure$calendar, structure$positions, structure$types,
    drift, structure$x11)
  result$adjusted <- stats::ts(result$adjusted, start = input$start, frequency = input$frequency)
  attr(result$adjusted, "tsp") <- stats::tsp(series)
  names(result$regression) <- make.unique(as.character(c(if (structure$mean) "mean",
    structure$calendar$terms, structure$outliers)))
  result$structure <- structure
  result
}

native_x11_refresh_options <- c("seasonal_component", "calendar_sigma", "sigma_groups", "exclude_forecasts", "bias")

native_x13_refresh_span <- function(previous, orders) {
  n <- length(previous$series)
  limits <- previous$request$control[["estimation"]] %||% c(1L, n)
  if (!is.numeric(limits) || !is.null(dim(limits)) || length(limits) != 2L ||
      any(!is.finite(limits)) || any(trunc(limits) != limits) || limits[1] < 1 ||
      limits[2] > n || limits[2] - limits[1] < 13)
    stop("Invalid saved X-13 estimation period.", call. = FALSE)
  # Older estimated fits omitted the window. Their effective sample size
  # reveals the lost observations, but cannot identify which end to trim.
  gaps <- previous[["n_missing"]] %||% 0L
  lost <- orders["d"] + stats::frequency(previous$series) * orders["bd"]
  if (!is.numeric(gaps) || length(gaps) != 1L || !is.finite(gaps) ||
      gaps < 0 || trunc(gaps) != gaps ||
      !isTRUE(previous$likelihood$effective == diff(limits) + 1 - lost - gaps))
    stop("Refit the original release to verify the X-13 estimation period and gaps.", call. = FALSE)
  if (limits[1] != 1 || limits[2] != n) as.integer(limits)
}

native_x13_refresh_constraints <- function(previous, orders) {
  fixed <- previous$request$control[["fixed_coefficients"]]
  count <- sum(orders[c("p", "q", "bp", "bq")])
  if (length(fixed)) {
    # c(NA, NA) is logical in R but represents an entirely free model.
    if (is.logical(fixed) && all(is.na(fixed))) fixed <- as.numeric(fixed)
    if (!is.numeric(fixed) || !is.null(dim(fixed)) || length(fixed) != count ||
        any(is.nan(fixed) | is.infinite(fixed)))
      stop("Invalid saved fixed_coefficients for these SARIMA orders.", call. = FALSE)
    held <- !is.na(fixed)
    if (any(held) && !identical(as.numeric(fixed[held]),
                                as.numeric(unlist(previous$model$coefficients)[held])))
      stop("Saved fixed_coefficients disagree with the fitted model.", call. = FALSE)
  }
  # Older stock fits discarded the mask. The likelihood counts variance,
  # free regression coefficients and free SARIMA parameters. Their total
  # can reveal lost restrictions, but cannot identify which terms were held.
  covariance <- previous$regression_covariance
  estimated <- 1 + nrow(covariance) + count - sum(!is.na(fixed))
  if (!is.matrix(covariance) || nrow(covariance) != ncol(covariance) ||
      !isTRUE(previous$likelihood$estimated == estimated))
    stop("Refit the original release to verify fixed_coefficients.", call. = FALSE)
  if (any(!is.na(fixed))) as.numeric(fixed)
}

native_x13_refresh_calendar <- function(previous, controls) {
  if (isTRUE(controls$julian_easter) || isTRUE(controls$td_length_of_period) ||
      (controls$stock_day %||% 0) != 0 || (controls$period_adjustment %||% 0) == 2)
    stop("Refresh requires a stock trading-day, leap-year and Gregorian Easter calendar.", call. = FALSE)
  model <- previous$model
  if (previous$scope == "automatic_spec_x13_fit_only") {
    calendar <- model$selected_calendar
    if (is.null(calendar)) stop("Refit the original release to obtain its selected calendar.", call. = FALSE)
  } else {
    stock <- model$calendar
    terms <- as.character(names(stock$coefficients))
    adjust <- if ("td" %in% terms) {
      !isFALSE(controls$td_leap_year) && !isFALSE(controls$td_auto_adjust)
    } else isTRUE(controls$period_adjustment == 1)
    calendar <- list(terms = terms, clustering = as.integer(controls$td_clustering %||% 0L),
      leap_column = "lp" %in% terms, leap_adjust = model$log && adjust,
      easter_duration = stock$easter_duration %||% 0L)
    # A calendar comparison can override the requested grouping. The last
    # such decision records the winning contrasts and the leap adjustment.
    for (step in previous$chain) {
      if ("clustering" %in% names(step$scalars)) {
        calendar$clustering <- as.integer(step$scalars[["clustering"]])
        calendar$leap_adjust <- step$scalars[["preadjust"]] == 1
      }
    }
  }
  if (!"td" %in% calendar$terms) calendar$clustering <- -1L
  calendar$leap_column <- "lp" %in% calendar$terms
  # Different groupings can have the same number of contrasts. Always use
  # the selected grouping, and reject incomplete or incompatible records.
  group <- calendar$clustering
  contrasts <- c(0L, 1L, 1L, 1L, 2L, 2L, 3L, 3L, 5L, 6L)
  if (!isTRUE(group %in% -1:8) ||
      !identical(calendar$terms, c(rep("td", contrasts[group + 2L]),
                                   if (calendar$leap_column) "lp",
                                   if (calendar$easter_duration > 0) "easter")))
    stop("Refit the original release to obtain a consistent stock calendar.", call. = FALSE)
  calendar[setdiff(names(calendar), "coefficients")]
}

#' @rdname native_x13_refresh
#' @export
native_x13_structure <- function(previous) {
  if (!identical(previous$status, "available")) stop("Supply an available native X-13 fit.", call. = FALSE)
  if (!(previous$scope %||% "") %in% c("stock_estimated_x13_fit", "automatic_spec_x13_fit_only") ||
      !is.null(previous$external_regression) ||
      length(previous$model$regressor_coefficients) || length(previous$external_td_coefficients) ||
      length(previous$model$calendar$fixed) ||
      !(previous$mode_effective %||% "") %in% c("additive", "multiplicative", "log_additive", "pseudo_additive"))
    stop("Refresh requires a stock native X-13 decomposition.", call. = FALSE)

  model <- previous$model
  expected_mode <- if (isTRUE(model$log)) "multiplicative" else "additive"
  if (!previous$mode_effective %in% c(expected_mode, "pseudo_additive", if (isTRUE(model$log)) "log_additive"))
    stop("The effective X-11 mode disagrees with the fitted transformation.", call. = FALSE)
  orders <- unlist(model[c("p", "d", "q", "bp", "bd", "bq")])
  if (length(orders) != 6L || anyNA(orders) || any(orders < 0))
    stop("The original fit has incomplete ARIMA orders.", call. = FALSE)
  x11 <- list(seasonal = previous$selection$requests, trend_length = previous$selection$requested_trend_length,
    sigma = previous$sigma, msr_policy = previous$selection$msr_policy,
    lower_sigma = previous$lower_sigma, upper_sigma = previous$upper_sigma,
    forecast = previous$effective_forecast, backcast = previous$effective_backcast)
  controls <- previous$request$control
  # Keep the monthly rate. The native refresh converts it to the observation
  # frequency once. Earlier automatic fits saved overrides in the request.
  tcrate <- model[["tcrate"]] %||% controls[["tcrate"]] %||% previous$request$outliers$tcrate %||% 0.7
  retain <- intersect(names(controls), native_x11_refresh_options)
  if (length(retain)) x11$control <- controls[retain]
  if (previous$mode_effective %in% c("log_additive", "pseudo_additive")) x11$mode <- previous$mode_effective
  result <- list(orders = orders, log = model$log, mean = model$mean,
    calendar = native_x13_refresh_calendar(previous, controls), outliers = model$variables$name,
    types = as.integer(model$variables$type_index), positions = as.integer(model$variables$position),
    tcrate = tcrate, x11 = x11)
  result$fixed_coefficients <- native_x13_refresh_constraints(previous, orders)
  result$estimation <- native_x13_refresh_span(previous, orders)
  result
}
