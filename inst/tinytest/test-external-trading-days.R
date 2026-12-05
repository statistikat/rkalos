# Two exogenous effects of known magnitude on monthly and quarterly data.
set.seed(419)
for (freq in c(4L, 12L)) {
  n <- 14L * freq
  x <- ts(matrix(rnorm(2L * (n + 2L * freq)), ncol = 2L), start = 2000, frequency = freq)
  colnames(x) <- c("work", "holiday")
  campaign <- ts(rnorm(n + 2L * freq), start = 2000, frequency = freq)
  baseline <- 250 + seq_len(n) / freq + 10 * sin(2 * pi * seq_len(n) / freq)
  series <- ts(baseline + 16 * x[seq_len(n), 1] - 8 * x[seq_len(n), 2] +
    5 * campaign[seq_len(n)] + rnorm(n), start = 2000, frequency = freq)
  for (adjust in list(native_x13_estimated_fit, native_tramoseats_fit)) {
    fit <- adjust(series, "RSA0", td = x, user = list(campaign = campaign))
    expect_equal(fit$external_regression$table$type, c("TD", "TD", "USER"))
    expect_true(max(abs(fit$external_regression$table$value - c(16, -8, 5))) < 1)
    expect_equal(fit$external_regression$joint$df1, 2L)
    expect_equal(dim(fit$external_regression$covariance), c(3L, 3L))
    expect_true(all(diag(fit$external_regression$covariance) > 0))
    expect_identical(fit$series, series)
    expect_equal(fit$finalSA + (if (is.null(fit$finalSeasonal)) fit$finals$tables$d16 else fit$finalSeasonal), series,
                 tolerance = 1e-8)
  }
}
expect_error(native_tramoseats_fit(series, td = list(a = x[, 1], b = x[, 1])),
             "estimable|rank|estimation|singular")
