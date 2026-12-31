#' Inspect a native seasonal adjustment
#'
#' Print, summarize or plot results from [native_x13_estimated_fit()],
#' [native_x13_fit_automatic()] or [native_tramoseats_fit()]. The same
#' methods apply to successful fit objects returned in [fit_batch()].
#'
#' @param object,x A fitted result. The summary print method takes a summary.
#' @param ... For plots, additional graphical parameters for [stats::plot.ts()]
#'   with a single plotting region. Unused by print and summary methods.
#' @param digits Number of significant digits for displaying numerical results.
#' @param main,xlab,ylab Plot title and axis labels.
#' @param col,lty,lwd Line colors, types and widths for the input and adjustment.
#' @param key A legend location for [graphics::legend()] or `NULL` to omit it.
#' @details
#' The diagnostic p-values include residual tests, residual trading days in
#' the adjusted series and, for SEATS fits, the available Wiener-Kolmogorov
#' tests. They are reported without rounding in the returned summary.
#' Unavailable fits retain their status in the summary and cannot be plotted.
#' The plot compares the series stored in the fit (which may contain
#' interpolated observations) with its final adjustment on the original
#' scale, excluding forecasts and backcasts.
#' @return `summary()` returns an object of class `summary.rkalos_fit` with
#'   the method, template, status and, when available, the time span, model
#'   orders, mode, likelihood, forecast horizon and diagnostic p-values.
#'   `print()` returns its argument invisibly. `plot()` invisibly returns
#'   the two-column time series shown in the plot.
#' @examples
#' fit <- native_x13_estimated_fit(AirPassengers, "RSA2c")
#' print(fit)
#' summary(fit)
#' plot(fit)
#' gas <- native_tramoseats_fit(UKgas, "RSA0")
#' summary(gas)$p_values
#' @name native_fit_methods
#' @md
#' @aliases summary.native_tramoseats_fit summary.persephone_native_x13_automatic_fit
#' @aliases print.native_tramoseats_fit print.persephone_native_x13_automatic_fit
#' @aliases plot.native_tramoseats_fit plot.persephone_native_x13_automatic_fit
NULL

#' @rdname native_fit_methods
summary.native_x13_estimated_fit <- function(object, ...) {
  seats <- inherits(object, "native_tramoseats_fit")
  method <- if (seats) "TRAMO/SEATS" else if (inherits(object, "persephone_native_x13_automatic_fit"))
    "Automatic X-13" else "X-13"
  out <- structure(list(method = method, template = object$template, status = object$status),
                   class = "summary.rkalos_fit")
  if (!object$status %in% c("available", "ok")) return(out)

  y <- object$finalSA
  out$n <- length(y)
  out$start <- stats::start(y)
  out$end <- stats::end(y)
  out$frequency <- stats::frequency(y)
  out$mode <- if (seats) object$mode else object$mode_effective
  out$forecast <- object$effective_forecast
  model <- object$model
  if (length(model)) {
    out$orders <- if (seats) model$orders else unlist(model[c("p", "d", "q", "bp", "bd", "bq")])
    out$outliers <- if (seats) model$outliers$name else model$variables$name
    out$calendar <- model$selected_calendar$terms %||% names(model$calendar$coefficients)
    out$log_likelihood <- object$likelihood$log_likelihood
  }
  diagnostics <- object$diagnostics
  p <- c(`Ljung-Box` = object$residuals$lb$pvalue,
         `Doornik-Hansen` = object$residuals$doornikhansen$pvalue,
         `Trading days in adjustment` = diagnostics$td.ftest.sa$pvalue)
  wk <- diagnostics$seats_wk
  if (length(wk)) {
    prob <- function(test) if (identical(test$status, "available")) test$p_value else NA_real_
    p <- c(p, `WK seasonal variance` = prob(wk$seasonal_variance),
           `WK irregular variance` = prob(wk$irregular_variance),
           `WK cross-correlation` = prob(wk$cross_correlation))
  }
  out$p_values <- p[is.finite(p)]
  out
}

summary.native_tramoseats_fit <- summary.native_x13_estimated_fit
summary.persephone_native_x13_automatic_fit <- summary.native_x13_estimated_fit

native_fit_title <- function(x) {
  if (is.null(x$template)) x$method else paste0(x$method, " (", x$template, ")")
}

native_fit_header <- function(x) {
  cat(native_fit_title(x), "  ", x$status, "\n", sep = "")
  if (is.null(x$n)) return(invisible(NULL))
  quarterly <- x$frequency == 4L
  stamp <- function(date) {
    if (quarterly) paste0(date[1L], " Q", date[2L]) else sprintf("%d-%02d", date[1L], date[2L])
  }
  cat(x$n, if (quarterly) "quarterly" else "monthly", "observations from",
      stamp(x$start), "to", stamp(x$end), fill = TRUE)
  if (length(x$orders)) {
    cat(sprintf("ARIMA(%s)(%s)[%d]  ", paste(x$orders[1:3], collapse = ","),
                paste(x$orders[4:6], collapse = ","), x$frequency))
  }
  cat(x$mode, "decomposition\n")
}

#' @rdname native_fit_methods
print.native_x13_estimated_fit <- function(x, ...) {
  native_fit_header(summary(x))
  invisible(x)
}

print.native_tramoseats_fit <- print.native_x13_estimated_fit
print.persephone_native_x13_automatic_fit <- print.native_x13_estimated_fit

#' @rdname native_fit_methods
print.summary.rkalos_fit <- function(x, digits = 4L, ...) {
  native_fit_header(x)
  if (is.null(x$n)) return(invisible(x))
  if (length(x$orders)) {
    cat("Calendar terms", length(x$calendar), "  Outliers", length(x$outliers), fill = TRUE)
  }
  if (length(x$log_likelihood))
    cat("Log likelihood", format(x$log_likelihood, digits = digits), fill = TRUE)
  cat("Forecast periods", x$forecast, fill = TRUE)
  if (length(x$p_values))
    print(cbind(`p-value` = x$p_values), digits = digits)
  invisible(x)
}

#' @rdname native_fit_methods
plot.native_x13_estimated_fit <- function(x, ..., main = native_fit_title(summary(x)),
                                         xlab = "Year", ylab = "Level",
                                         col = c("grey55", "#006B75"), lty = c(2, 1),
                                         lwd = c(1, 2), key = "topleft") {
  if (!x$status %in% c("available", "ok"))
    stop("No adjustment to plot. Fit status: ", x$status, call. = FALSE)
  series <- cbind(Input = x$series, Adjusted = x$finalSA)
  # cbind.ts reconstructs the end date by repeated fractional increments.
  attr(series, "tsp") <- stats::tsp(x$finalSA)
  graphics::plot(series, plot.type = "single", main = main, xlab = xlab, ylab = ylab,
                 col = col, lty = lty, lwd = lwd, ...)
  if (!is.null(key))
    graphics::legend(key, legend = colnames(series), col = col, lty = lty, lwd = lwd, bty = "n")
  invisible(series)
}

plot.native_tramoseats_fit <- plot.native_x13_estimated_fit
plot.persephone_native_x13_automatic_fit <- plot.native_x13_estimated_fit
