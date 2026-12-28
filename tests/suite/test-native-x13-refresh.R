local({
  for (control in list(list(calendar_sigma = "select", sigma_groups = rep(1:2, 6)),
                       list(seasonal_component = FALSE), list(exclude_forecasts = TRUE))) {
    x <- datasets::AirPassengers
    initial <- rkalos::native_x13_estimated_fit(x, "rsa0", control = control)
    refreshed <- rkalos::native_x13_refresh(x, initial)
    expect_identical(refreshed$structure$x11$control, control)
    expect_equal(refreshed$adjusted, initial$finalSA, tolerance = 1e-6)
  }
  old <- stats::window(datasets::AirPassengers, end = c(1959, 12))
  fit <- rkalos::native_x13_estimated_fit(old, "rsa2c")
  replay <- rkalos::native_x13_refresh(old, fit)
  # This fit includes a working-day contrast, leap correction and a dated AO.
  expect_true(fit$model$calendar$working_days)
  expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-6)
  expect_equal(unname(replay$regression), c(unname(fit$model$calendar$coefficients),
    fit$model$variables$coefficient), tolerance = 1e-6)
  expect_identical(replay$structure$outliers, fit$model$variables$name)
  inconsistent <- fit
  inconsistent$mode_effective <- "additive"
  expect_error(rkalos::native_x13_structure(inconsistent), "disagrees with the fitted transformation")

  updated <- rkalos::native_x13_refresh(datasets::AirPassengers, fit)
  expect_identical(updated$structure, replay$structure)
  expect_identical(stats::tsp(updated$adjusted), stats::tsp(datasets::AirPassengers))
  expect_true(any(abs(unlist(updated$arima) - unlist(replay$arima)) > 1e-4))
  expect_true(any(abs(updated$regression - replay$regression) > 1e-6))
  expect_error(rkalos::native_x13_refresh(stats::window(old, start = c(1950, 1)), fit), "same start")
  invalid <- datasets::AirPassengers
  invalid[length(invalid)] <- 0
  expect_error(rkalos::native_x13_refresh(invalid, fit), "locked transformation")

  # With a fixed airline structure and no deterministic terms, the two fits
  # agree with a newly estimated native template through its ordinary entry.
  q <- datasets::UKgas
  first <- rkalos::native_x13_estimated_fit(stats::window(q, end = c(1984, 4)), "rsa0")
  locked <- rkalos::native_x13_refresh(q, first)
  full <- rkalos::native_x13_estimated_fit(q, "rsa0")
  expect_equal(locked$adjusted, full$finalSA, tolerance = 1e-6)
  expect_equal(locked$arima, full$model$coefficients, tolerance = 1e-6)
})
