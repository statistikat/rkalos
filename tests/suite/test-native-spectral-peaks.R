# Reference strings from rjd3x13 3.9.0, RSA0, diagnostics.seas-res-spectralpeaks.
for (series in list(AirPassengers, UKgas)) {
  fit <- native_x13_estimated_fit(series, "RSA0")
  expected <- if (frequency(series) == 12) "At.At.--.--.--.--" else "-T.--"
  expect_identical(seasonal_spectral_peaks(fit$residuals$tsres), expected)
  expect_identical(seasonal_spectral_peaks(as.numeric(fit$residuals$tsres), frequency(series)), expected)
}
expect_null(seasonal_spectral_peaks(seq_len(79L), 12))
expect_null(seasonal_spectral_peaks(seq_len(44L), 4))
expect_error(seasonal_spectral_peaks(c(1, NA_real_), 12), "finite numeric")
expect_error(seasonal_spectral_peaks(matrix(1:20, 2), 4), "finite numeric")
expect_error(seasonal_spectral_peaks(1:48, 6), "frequency")
