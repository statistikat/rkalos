#' Test for seasonal spectral peaks
#'
#' Apply the autoregressive and Tukey spectral tests to values already on
#' their diagnostic scale. No transformation or differencing is applied.
#'
#' @param series Finite numeric observations in time order.
#' @param frequency Observations per year, 12 (monthly) or 4 (quarterly).
#'   Defaults to the frequency of a time series.
#' @return A single string with one pair per seasonal harmonic, separated by
#'   dots. The first character reports the autoregressive test and the second
#'   the Tukey test. Lowercase letters (\code{a}, \code{t}) denote a peak at the 90%
#'   level and uppercase letters (\code{A}, \code{T}) at the 99% level. A dash means
#'   no peak. Returns \code{NULL} if either test is unavailable, including for
#'   fewer than 80 monthly or 45 quarterly observations.
#' @examples
#' seasonal_spectral_peaks(diff(log(AirPassengers)))
#' @export
seasonal_spectral_peaks <- function(series, frequency = stats::frequency(series)) {
  if (!is.numeric(series) || !is.null(dim(series)) || any(!is.finite(series)))
    stop("series must contain finite numeric observations.", call. = FALSE)
  if (!is.numeric(frequency) || length(frequency) != 1L || !frequency %in% c(4, 12))
    stop("frequency must be 4 or 12.", call. = FALSE)
  .native_seasonal_spectral_peaks(as.numeric(series), as.integer(frequency))
}
