# Reference values from JDemetra+ 3.9 on monthly airline passengers.
positions <- c(13, 16, 19, 20, 30)
series <- replace(AirPassengers, positions, NA_real_)
x <- rkalos::native_x13_estimated_fit(series)
tr <- rkalos::native_tramoseats_fit(series)
expect_identical(x$status, "available")
expect_identical(tr$status, "ok")
expect_equal(x$likelihood$log_likelihood, -490.851575875006, tolerance = 2e-8)
expect_equal(tr$likelihood$log_likelihood, -490.818001280925, tolerance = 2e-8)
expect_equal(x$likelihood$effective, 126)
expect_equal(tr$likelihood$effective, 126)
expect_true(all(is.finite(x$series)))
expect_identical(tr$series, series)
expect_equal(x$finalSA[positions], c(134.13234747304, 134.113839125556, 135.803385059944,
                                   135.459556440394, 171.42058374309), tolerance = 2e-8)
expect_equal(tr$finalSA[positions], c(131.05522059977, 132.811744931574, 139.53765345593,
                                     142.571163199128, 171.060994980057), tolerance = 2e-8)
expect_equal(length(x$residuals$tsres), 126)
expect_equal(length(tr$residuals$tsres), 131)
for (fit in list(x, tr)) {
  expect_equal(stats::end(fit$residuals$tsres), stats::end(series))
  expect_identical(fit$series_forecast_stdev_status, "available")
  expect_true(all(is.finite(fit$series_forecast_stdev)))
}
for (fit in list(rkalos::native_x13_estimated_fit, rkalos::native_tramoseats_fit)) {
  expect_error(fit(replace(series, length(series), NA_real_)), "finite")
  expect_error(fit(replace(series, 32, Inf)), "finite")
  expect_error(fit(replace(series, 1, NA_real_), "RSA1"), "finite")
}

# The finite sample size determines the outlier threshold. Correcting
# the gaps before automatic differencing changes the RSA4 orders.
positions <- c(34L, 35L, 67L)
series <- replace(AirPassengers, positions, NA_real_)
tr1 <- rkalos::native_tramoseats_fit(series, "RSA1")
tr4 <- rkalos::native_tramoseats_fit(series, "RSA4")
expect_identical(as.character(tr1$model$outliers$type), rep("AO", 3))
expect_equal(tr1$model$outliers$position, c(29, 62, 135))
expect_equal(tr1$finalSA[positions], c(176.910417518331, 179.967361377495, 240.70281849023),
             tolerance = 2e-8)
expect_equal(tr4$finalSA[positions], c(174.976823804065, 177.831193394928, 241.295171973847),
             tolerance = 2e-8)
expect_equal(unname(tr4$model$orders), c(0, 1, 0, 0, 1, 1))
expect_equal(tr4$series_forecast_stdev[1], 12.2340548253932, tolerance = 2e-8)
expect_equal(rkalos::native_tramo_preprocess(series, "TR1")$residuals, tr1$residuals)
x2 <- rkalos::native_x13_estimated_fit(series, "RSA2c")
expect_equal(x2$finalSA[positions], c(173.003017152508, 174.941796066164, 241.19457526898),
             tolerance = 2e-8)
expect_equal(x2$series_forecast_stdev[1], 13.2035607097968, tolerance = 2e-8)
for (fit in list(tr1, tr4, x2)) {
  expect_equal(stats::end(fit$residuals$tsres), stats::end(series))
  expect_equal(stats::start(fit$residuals$tsres), c(1950, 2))
}

# The estimation sample starts and ends with gaps. Interpolate using
# observations on either side, and condition forecasts on the full history.
positions <- c(13L, 14L, 32L, 132L)
series <- replace(AirPassengers, positions, NA_real_)
control <- list(estimation = c(13L, 132L))
x <- rkalos::native_x13_estimated_fit(series, control = control)
tr <- rkalos::native_tramoseats_fit(series, control = control)
expect_equal(x$finalSA[positions], c(126.569215852399, 129.096472086506, 168.580564239365,
                                   445.51679918673), tolerance = 2e-8)
expect_equal(tr$finalSA[positions], c(126.880405380488, 128.042516900011, 173.168731215354,
                                     450.12853716135), tolerance = 2e-8)
expect_equal(x$series_forecast_stdev[c(1, 4, 8)], c(12.0048452134076, 18.8671816741475,
                                                     25.267426830378), tolerance = 2e-8)
expect_equal(tr$series_forecast_stdev[c(1, 4, 8)], c(12.1407376187781, 19.3421597623867,
                                                      26.3770449693295), tolerance = 2e-8)
expect_equal(stats::start(x$residuals$tsres), c(1951, 6))
expect_equal(stats::start(tr$residuals$tsres), c(1951, 2))
for (fit in list(rkalos::native_x13_estimated_fit, rkalos::native_tramoseats_fit)) {
  expect_error(fit(replace(series, 5L, NA_real_), control = control), "estimation span")
}

# The outlier warm start must profile the four gaps. A masked likelihood
# instead lands near a unit MA root and loses both additive outliers.
quarterly <- replace(UKgas, c(13L, 14L, 32L, 96L), NA_real_)
fit <- rkalos::native_tramoseats_fit(quarterly, "RSA1", control = list(estimation = c(13L, 96L)))
expect_equal(fit$model$outliers$position, c(43, 44))
expect_identical(as.character(fit$model$outliers$type), c("AO", "AO"))
expect_equal(fit$residuals$ser, 0.0816249638920581, tolerance = 2e-8)
expect_equal(fit$series_forecast_stdev[1], 104.534846302454, tolerance = 2e-8)

# Selecting a basic sample changes the observation and forecast domains.
# Retain a selected endpoint even if it falls in a missing run.
sample <- stats::window(series, start = c(1950, 1), end = c(1959, 12))
positions <- c(1L, 2L, 20L, 120L)
control <- list(allow_endpoint_gaps = TRUE)
x <- rkalos::native_x13_estimated_fit(sample, control = control)
tr <- rkalos::native_tramoseats_fit(sample, control = control)
expect_equal(x$finalSA[positions], c(126.735498869158, 131.408592084107, 165.889157700997,
                                   433.242786328639), tolerance = 2e-8)
expect_equal(tr$finalSA[positions], c(122.585980301157, 125.382170012196, 173.132537133035,
                                     450.138397371194), tolerance = 2e-8)
expect_equal(x$series_forecast_stdev[1], 13.7689216574789, tolerance = 2e-8)
expect_equal(tr$series_forecast_stdev[1], 13.9639910491544, tolerance = 2e-8)
expect_error(rkalos::native_x13_estimated_fit(sample), "finite")
expect_error(rkalos::native_tramoseats_fit(sample), "finite")
