#' Re-estimate a selected native X-13 preprocessing model
#'
#' Keep the initial transformation, SARIMA orders, mean decision, selected
#' stock trading-day and Easter specification, leap treatment and dated
#' outlier effects. Re-estimate the free regression and stochastic parameters
#' on the new observations and repeat X-11 with the original filter settings.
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
#' @return A list with observed adjusted levels, fitted ARIMA and regression
#'   coefficients, and a description of the retained model structure.
#'   \code{native_x13_structure()} extracts the same coefficient-free description
#'   directly from the initial selection or any subsequent full reselection.
#' @examples
#' old <- window(AirPassengers, end = c(1959, 12))
#' fit <- native_x13_estimated_fit(old, "rsa1")
#' revised <- native_x13_refresh(AirPassengers, fit)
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

#' @rdname native_x13_refresh
#' @export
native_x13_structure <- function(previous) {
  if (!identical(previous$status, "available")) stop("Supply an available native X-13 fit.", call. = FALSE)
  if (!(previous$scope %||% "") %in% c("stock_estimated_x13_fit", "automatic_spec_x13_fit_only") ||
      !is.null(previous$external_regression) ||
      !(previous$mode_effective %||% "") %in% c("additive", "multiplicative", "log_additive", "pseudo_additive"))
    stop("Refresh requires a stock native X-13 decomposition.", call. = FALSE)

  model <- previous$model
  expected_mode <- if (isTRUE(model$log)) "multiplicative" else "additive"
  if (!previous$mode_effective %in% c(expected_mode, "pseudo_additive", if (isTRUE(model$log)) "log_additive"))
    stop("The effective X-11 mode disagrees with the fitted transformation.", call. = FALSE)
  orders <- unlist(model[c("p", "d", "q", "bp", "bd", "bq")])
  if (length(orders) != 6L || anyNA(orders) || any(orders < 0))
    stop("The original fit has incomplete ARIMA orders.", call. = FALSE)
  if (previous$scope == "automatic_spec_x13_fit_only") {
    calendar <- model$selected_calendar
    if (is.null(calendar)) stop("Refit the original release to obtain its selected calendar.", call. = FALSE)
  } else {
    stock <- model$calendar
    working_days <- isTRUE(stock$working_days)
    calendar <- list(terms = as.character(names(stock$coefficients)), clustering = 0L,
      leap_column = working_days && !model$log, leap_adjust = working_days && model$log,
      easter_duration = stock$easter_duration %||% 0L)
  }
  if (!"td" %in% calendar$terms) calendar$clustering <- -1L
  calendar$leap_column <- "lp" %in% calendar$terms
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
  list(orders = orders, log = model$log, mean = model$mean,
    calendar = calendar[setdiff(names(calendar), "coefficients")], outliers = model$variables$name,
    types = as.integer(model$variables$type_index), positions = as.integer(model$variables$position),
    tcrate = tcrate, x11 = x11)
}
