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

# A replay used to silently estimate both MA terms. A reference fitted
# directly with the requested constraints catches changes to the adjusted
# series even when the reported coefficients appear correct.
local({
  x <- datasets::AirPassengers
  old <- stats::window(x, end = c(1959, 12))
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  for (fixed in list(c(-.5, -.5), c(-.5, NA), c(NA, 0))) {
    control <- list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = fixed)
    fit <- rkalos::native_x13_estimated_fit(old, "RSA0", control = control)
    batch <- rkalos::fit_batch(list(list(method = "x13_estimated", series = old,
                                         template = "RSA0", control = control)))
    expect_identical(batch[[1L]]$value, fit)
    saveRDS(fit, path)
    saved <- readRDS(path)
    full <- rkalos::native_x13_estimated_fit(x, "RSA0", control = control)
    held <- !is.na(fixed)
    for (reference in list(fit, full)) {
      update <- rkalos::native_x13_refresh(reference$series, saved)
      expect_identical(update$structure$fixed_coefficients, fixed)
      expect_identical(unname(unlist(update$arima))[held], fixed[held])
      expect_equal(update$arima, reference$model$coefficients, tolerance = 1e-7)
      expect_equal(update$adjusted, reference$finalSA, tolerance = 1e-7)
    }
    if (any(!held))
      expect_true(any(abs(unlist(update$arima) - unlist(fit$model$coefficients)) > 1e-4))
    expect_equal(rkalos::native_x13_refresh(x, full)$adjusted, full$finalSA, tolerance = 1e-7)
  }

  # Older estimated fits omitted the restrictions. Never infer them from
  # the fitted values or silently turn them into free coefficients.
  legacy <- fit
  legacy$request <- NULL
  expect_error(rkalos::native_x13_refresh(old, legacy), "Refit.*fixed_coefficients")
  incomplete <- legacy
  incomplete$regression_covariance <- NULL
  expect_error(rkalos::native_x13_structure(incomplete), "Refit.*fixed_coefficients")
  incomplete <- fit
  incomplete$likelihood$estimated <- 3
  expect_error(rkalos::native_x13_structure(incomplete), "Refit.*fixed_coefficients")
  for (bad in list(.1, c(NA, .5), c(NA, NaN), c(NA, Inf), c(NA, NA_real_))) {
    legacy$request$control$fixed_coefficients <- bad
    expect_error(rkalos::native_x13_structure(legacy), "fixed_coefficients")
  }
  control$fixed_coefficients <- c(NA_real_, NA_real_)
  free <- rkalos::native_x13_estimated_fit(old, "RSA0", control = control)
  expect_identical(rkalos::native_x13_structure(free)$fixed_coefficients, NULL)
  expect_equal(rkalos::native_x13_refresh(old, free)$adjusted, free$finalSA, tolerance = 1e-7)
  free <- rkalos::native_x13_estimated_fit(x, "RSA0", control = list(fixed_coefficients = c(NA, NA)))
  expect_identical(rkalos::native_x13_structure(free)$fixed_coefficients, NULL)
  expect_equal(rkalos::native_x13_refresh(x, free)$adjusted, free$finalSA, tolerance = 1e-7)
  free$request <- NULL
  expect_equal(rkalos::native_x13_refresh(x, free)$adjusted, free$finalSA, tolerance = 1e-7)

  # Groups 1 and 2 have one contrast each, but different weekday weights.
  # Group 3 has two. Both the actual grouping and the mask must survive.
  fixed <- list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = c(-.5, -.5))
  for (group in 1:3) {
    args <- c(fixed, list(retain_trading_days = TRUE, td_clustering = group))
    fit <- rkalos::native_x13_estimated_fit(x, "RSA0", control = args)
    replay <- rkalos::native_x13_refresh(x, unserialize(serialize(fit, NULL)))
    expect_identical(replay$structure$calendar$clustering, group)
    expect_identical(replay$structure$fixed_coefficients, fixed$fixed_coefficients)
    expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-7)
  }
  fit$request$control$td_clustering <- NULL
  expect_error(rkalos::native_x13_structure(fit), "consistent stock calendar")
  selected <- rkalos::native_x13_estimated_fit(x, "RSA0",
    control = c(fixed, list(calendar_test = "Aic", td_clustering = 3L)))
  replay <- rkalos::native_x13_refresh(x, selected)
  expect_identical(replay$structure$calendar$clustering, 4L)
  expect_equal(replay$adjusted, selected$finalSA, tolerance = 1e-7)

  # Exercise the AR signs, block order and joint regression estimation.
  control <- list(orders = rep(1, 6), fixed_coefficients = c(-.2, -.4, -.25, -.6),
                  mean = TRUE, outliers = data.frame(type = "AO", position = 40L))
  fit <- rkalos::native_x13_estimated_fit(datasets::UKgas, "RSA0", control = control)
  replay <- rkalos::native_x13_refresh(datasets::UKgas, fit)
  expect_identical(unname(unlist(replay$arima)), control$fixed_coefficients)
  expect_equal(unname(replay$regression),
               c(fit$model$mean_coefficient, fit$model$variables$coefficient), tolerance = 1e-6)
  expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-6)

  # Fixed calendar regressors cannot be treated as free stock terms.
  fixed_days <- rkalos::native_x13_estimated_fit(x, "RSA1", control = list(
    transform = "log", td_clustering = 3, retain_trading_days = TRUE,
    fixed_td = c(.01, NA), fixed_lp = .25, fixed_easter = -.04, easter_duration = 8))
  expect_error(rkalos::native_x13_refresh(x, fixed_days), "stock")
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

  # The automatic route also stores controls on the deferred batch path.
  x <- datasets::AirPassengers
  first <- stats::window(x, end = c(1959, 12))
  for (fixed in list(c(-.5, -.5), c(-.5, NA))) {
    control <- list(orders = c(0, 1, 1, 0, 1, 1), fixed_coefficients = fixed)
    args <- c(list(series = first, control = control), modules)
    fit <- do.call(rkalos::native_x13_fit_automatic, args)
    batch <- rkalos::fit_batch(list(c(list(method = "x13_automatic"), args)))
    expect_identical(rkalos::native_x13_structure(batch[[1L]]$value)$fixed_coefficients, fixed)
    replay <- rkalos::native_x13_refresh(first, fit)
    expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-6)
    update <- rkalos::native_x13_refresh(x, fit)
    expect_identical(unname(unlist(update$arima))[!is.na(fixed)], fixed[!is.na(fixed)])
    if (anyNA(fixed)) expect_true(abs(update$arima$sma - replay$arima$sma) > 1e-4)
  }

  # A non-full estimation window fixes both endpoints, even when it
  # originally ended on the last observation. X-11 still uses every release.
  for (series in list(datasets::AirPassengers, datasets::UKgas)) {
    old <- head(series, -12L)
    for (limits in list(c(13L, length(old)), c(7L, length(old) - 1L))) {
      control <- list(orders = c(0, 1, 1, 0, 1, 1), estimation = limits,
                      fixed_coefficients = c(-.5, NA))
      if (limits[1L] == 7L) {
        control$fixed_coefficients <- c(-.5, -.5)
        control$mean <- control$retain_trading_days <- TRUE
        control$outliers <- data.frame(type = "TC", position = 40L)
      }
      jobs <- list(list(method = "x13_estimated", series = old, template = "RSA0", control = control),
                   c(list(method = "x13_automatic", series = old, control = control), modules))
      batch <- rkalos::fit_batch(jobs)
      for (i in seq_along(jobs)) {
        fit <- unserialize(serialize(batch[[i]]$value, NULL))
        expect_identical(rkalos::native_x13_structure(fit)$estimation, limits)
        replay <- rkalos::native_x13_refresh(old, fit)
        expect_equal(replay$adjusted, fit$finalSA, tolerance = 1e-6)
        update <- rkalos::native_x13_refresh(series, fit)
        expect_identical(update$structure$estimation, limits)
        expect_identical(update$arima, replay$arima)
        expect_identical(update$regression, replay$regression)
        reference <- if (i == 1L) rkalos::native_x13_estimated_fit(series, "RSA0", control = control)
          else do.call(rkalos::native_x13_fit_automatic, c(list(series = series, control = control), modules))
        expect_identical(rkalos::native_x13_structure(reference)$estimation, limits)
        expect_equal(update$arima, reference$model$coefficients, tolerance = 1e-6)
        expect_equal(update$adjusted, reference$finalSA, tolerance = 1e-6)
      }
    }
  }
  # With both MA terms free, a revision outside the window changes the
  # adjustment but cannot affect estimation. One inside should affect both.
  fit <- rkalos::native_x13_estimated_fit(first, "RSA0", control = list(estimation = c(1L, 120L)))
  baseline <- rkalos::native_x13_refresh(x, fit)
  revised <- x
  revised[121L] <- revised[121L] + 10
  outside <- rkalos::native_x13_refresh(revised, fit)
  expect_identical(outside$arima, baseline$arima)
  expect_true(any(abs(outside$adjusted - baseline$adjusted) > 1e-4))
  revised[120L] <- revised[120L] + 10
  inside <- rkalos::native_x13_refresh(revised, fit)
  expect_true(any(abs(unlist(inside$arima) - unlist(outside$arima)) > 1e-4))
  expect_true(any(abs(inside$adjusted - outside$adjusted) > 1e-4))

  # Effective observation counts expose older estimated fits with a lost
  # window or a lost gap count.
  fit$request$control$estimation <- NULL
  expect_error(rkalos::native_x13_structure(fit), "estimation period and gaps")
  fit$request$control$estimation <- c(0L, 95L)
  expect_error(rkalos::native_x13_structure(fit), "Invalid saved X-13 estimation period")
  gapped <- first
  gapped[55] <- NA
  fit <- rkalos::native_x13_estimated_fit(gapped, "RSA0", control = list(estimation = c(13L, 120L)))
  expect_identical(fit$n_missing, 1L)
  expect_identical(rkalos::native_x13_refresh(x, fit)$structure$estimation, c(13L, 120L))
  fit$n_missing <- NULL
  expect_error(rkalos::native_x13_structure(fit), "estimation period and gaps")
  fit <- rkalos::native_x13_estimated_fit(first, "RSA0", control = list(estimation = c(1L, length(first))))
  expect_true(is.null(rkalos::native_x13_structure(fit)$estimation))
  expect_equal(rkalos::native_x13_refresh(x, fit)$adjusted,
               rkalos::native_x13_estimated_fit(x, "RSA0")$finalSA, tolerance = 1e-6)

  # These effects cannot be reproduced by the stock refresh design.
  for (override in list(list(julian_easter = TRUE, easter_duration = 8L),
                        list(retain_trading_days = TRUE, stock_day = 31L),
                        list(retain_trading_days = TRUE, td_length_of_period = TRUE))) {
    args <- c(list(series = x, control = override), modules)
    estimated <- rkalos::native_x13_estimated_fit(x, "RSA0", control = override)
    automatic <- do.call(rkalos::native_x13_fit_automatic, args)
    for (fit in list(estimated, automatic))
      expect_error(rkalos::native_x13_refresh(x, fit), "stock trading-day")
  }
})
