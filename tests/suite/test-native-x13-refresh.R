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

# An explicit monthly TC rate takes precedence over the outlier module.
# The same structure must survive serialization and deferred batch fitting.
local({
  modules <- list(
    transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = .97, ub2 = .88, cancel = .1,
      precision = 1e-7, models_count = 5L, max_p = 2L, max_q = 2L, max_bp = 1L,
      max_bq = 1L, balanced = FALSE, mixed = TRUE, accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c("AO", "LS", "TC"), max_round = 30L,
      max_outliers = 30L, tcrate = .8),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = .14286,
      ljung_box_limit = .95, check_mu = TRUE, accept_airline = FALSE, ur_limit = .95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1))
  for (x in list(datasets::AirPassengers, datasets::UKgas)) {
    for (rate in c(.5, .9)) {
      control <- list(outliers = data.frame(type = "TC", position = 40L), tcrate = rate)
      estimated <- list(series = x, template = "RSA0", control = control)
      automatic <- c(list(series = x, control = control), modules)
      scalar <- list(do.call(rkalos::native_x13_estimated_fit, estimated),
                     do.call(rkalos::native_x13_fit_automatic, automatic))
      batch <- rkalos::fit_batch(list(c(list(method = "x13_estimated"), estimated),
                                      c(list(method = "x13_automatic"), automatic)))
      for (i in seq_along(scalar)) {
        fit <- unserialize(serialize(scalar[[i]], NULL))
        expect_identical(fit$model$tcrate, rate)
        expect_identical(rkalos::native_x13_structure(batch[[i]]$value)$tcrate, rate)
        term <- which(fit$model$variables$type == "TC" & fit$model$variables$position == 40L)
        expect_equal(fit$model$variables$columns[[term]][41L], rate ^ (12 / stats::frequency(x)))
        replay <- rkalos::native_x13_refresh(x, fit)
        expect_identical(replay$structure$tcrate, rate)
        expect_true(is.null(replay$structure$x11$control$tcrate))
        expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-6)
      }
    }
  }

  # Earlier automatic objects retained the override separately from the
  # original outlier module. Older stock objects may have neither record.
  old <- scalar[[2L]]
  old$model$tcrate <- NULL
  expect_identical(rkalos::native_x13_structure(old)$tcrate, .9)
  old$request$control$tcrate <- NULL
  expect_identical(rkalos::native_x13_structure(old)$tcrate, .8)
  old <- scalar[[1L]]
  old$model$tcrate <- NULL
  expect_identical(rkalos::native_x13_structure(old)$tcrate, .7)
})
