#' Uncertainty of fitted seasonal ARIMA parameters
#'
#' @param fit A native X-13 or TRAMO/SEATS fit.
#' @return A list with the likelihood score and parameter covariance in
#'   regular AR, seasonal AR, regular MA, seasonal MA order. Returns
#'   \code{NULL} when inference is unavailable, including for previously saved
#'   fits without the required information and fits with fixed ARIMA terms.
#' @details Uses the same final derivative calculation as the selected
#'   estimation pathway. X-13 evaluates the derivative stencil on demand
#'   using the differenced, regression-adjusted estimation response.
#'   TRAMO retains the information from the last estimation.
#' @examples
#' fit <- native_x13_estimated_fit(AirPassengers)
#' fitted_arma_information(fit)$covariance
#' @export
fitted_arma_information <- function(fit) {
  input <- fit$likelihood$arma
  if (is.null(input)) return(NULL)
  if (length(input$response)) {
    coefficients <- fit$model$coefficients[c("ar", "sar", "ma", "sma")]
    input <- .fitted_arma_derivatives(input$response, lengths(coefficients),
      stats::frequency(fit$series), fit$likelihood$effective - fit$likelihood$estimated + 1,
      unlist(coefficients, use.names = FALSE))
  }
  n <- length(input$score)
  if (!n || length(input$covariance) != n * n ||
      any(!is.finite(input$covariance)) || any(!is.finite(input$score))) return(NULL)
  list(score = input$score, covariance = matrix(input$covariance, n, n, byrow = TRUE))
}
