# The UKgas AR/MA cancellation probes all three final coefficients. The
# seasonal cross term falls below the JD+ autocovariance cutoff on restart.
local({
  orders <- c(1L, 1L, 1L, 0L, 1L, 1L)
  fit <- native_x13_estimated_fit(UKgas, "RSA1", control = list(orders = orders))
  expect_identical(fit$status, "available")
  expect_identical(unname(unlist(fit$model$coefficients)),
                   c(-0.050460021201872464, -0.89971267755996476, -0.017262958571700068))
  expect_equal(as.numeric(fit$finalSA[c(1, 37, 48, 108)]),
    c(120.80299602338, 181.013886516879, 253.716400275246, 699.207405539119), tolerance = 1e-11)
  expect_identical(fit$model$variables$position, c(43L, 44L))
  expect_equal(sqrt(diag(fit$regression_covariance)), c(0.05283825, 0.05283825), tolerance = 1e-6)
  spec <- list(orders = orders, transform = "log",
               outliers = data.frame(type = "AO", position = 43L), detection = c(44L, 108L))
  manual <- native_x13_estimated_fit(UKgas, "RSA2c", control = spec)
  expect_identical(manual$model$variables$autoout, c(FALSE, TRUE))
  expect_identical(manual$model$variables$position, c(43L, 44L))
  expect_equal(as.numeric(manual$finalSA[c(1, 37, 48, 108)]),
    c(120.175917091812, 180.426666574288, 253.134131973211, 702.972430095909), tolerance = 1e-11)
  subclass <- spec
  class(subclass$outliers) <- c("outlier_table", "data.frame")
  expect_identical(native_x13_estimated_fit(UKgas, "RSA2c", control = subclass), manual)
  for (field in c("outliers", "fixed_outliers")) {
    invalid <- spec
    invalid[[field]] <- as.list(spec$outliers)
    expect_error(native_x13_estimated_fit(UKgas, "RSA2c", control = invalid),
                 pattern = "outliers must be a data frame")
  }
  fixed <- list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = c(-0.6, -0.4),
                detection = integer(), backcast = 3L, forecast = 6L)
  constrained <- native_x13_estimated_fit(AirPassengers, "RSA1", control = fixed)
  expect_identical(unname(unlist(constrained$model$coefficients)), c(-0.6, -0.4))
  expect_equal(constrained$likelihood$estimated, 1)
  expect_identical(constrained$effective_forecast, 6L)
  expect_identical(constrained$effective_backcast, 3L)
  batch <- fit_batch(list(list(method = "x13_estimated", series = UKgas, template = "RSA2c", control = spec),
                          list(method = "x13_estimated", series = AirPassengers, template = "RSA1", control = fixed)))
  expect_identical(batch[[1L]]$value, manual)
  expect_identical(batch[[2L]]$value, constrained)
  for (bad in list(list(orders = 1:5), list(transform = "guess"), list(detection = 3:2),
                   list(orders = orders, fixed_coefficients = .8), list(tcrate = 1),
                   list(outliers = data.frame(type = "AO", position = 0)),
                   list(outliers = data.frame(type = "LS", position = c(2, 2))))) {
    expect_error(native_x13_estimated_fit(UKgas, control = bad))
  }
})
