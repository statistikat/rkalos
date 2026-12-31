local({
  old <- stats::window(datasets::AirPassengers, end = c(1959, 12))
  x13 <- rkalos::native_x13_estimated_fit(old, "RSA2c")
  seats <- rkalos::native_tramoseats_fit(datasets::UKgas, "RSA0", forecast = 8L)
  auto_request <- list(
    method = "x13_automatic", series = old,
    transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = .97, ub2 = .88, cancel = .1,
      precision = 1e-7, models_count = 5L, max_p = 2L, max_q = 2L, max_bp = 1L,
      max_bq = 1L, balanced = FALSE, mixed = TRUE, accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c("AO", "LS", "TC"), max_round = 30L,
      max_outliers = 30L, tcrate = .7),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = .14286,
      ljung_box_limit = .95, check_mu = TRUE, accept_airline = FALSE, ur_limit = .95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1))
  batch <- rkalos::fit_batch(list(auto_request, c(auto_request, list(calendar = TRUE))))
  automatic <- batch[[1L]]$value
  expect_identical(automatic$status, "available")
  expect_identical(summary(automatic)$method, "Automatic X-13")
  expect_identical(summary(x13)$template, "RSA2c")
  expect_identical(summary(x13)$calendar, names(x13$model$calendar$coefficients))
  expect_identical(summary(x13)$outliers, x13$model$variables$name)
  expect_identical(summary(seats)$orders, seats$model$orders)
  expect_identical(summary(seats)$p_values[["WK seasonal variance"]],
                   seats$diagnostics$seats_wk$seasonal_variance$p_value)
  expect_equal(summary(seats)$forecast, 8)

  # Plotting must keep the original time span, excluding any extensions.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (fit in list(x13, automatic, seats)) {
    original <- serialize(fit, NULL)
    lines <- utils::capture.output(result <- withVisible(print(fit)))
    expect_false(result$visible)
    expect_identical(result$value, fit)
    expect_true(length(lines) <= 4L)
    expect_true(any(grepl("ARIMA", lines)))
    s <- summary(fit)
    expect_true(inherits(s, "summary.rkalos_fit"))
    expect_identical(s$start, stats::start(fit$series))
    expect_identical(s$end, stats::end(fit$series))
    expect_identical(s$n, length(fit$series))
    expect_identical(s$log_likelihood, fit$likelihood$log_likelihood)
    expect_identical(s$p_values[["Ljung-Box"]], fit$residuals$lb$pvalue)
    expect_true(length(utils::capture.output(print(s))) < 20L)
    drawn <- withVisible(graphics::plot(fit))
    expect_false(drawn$visible)
    expect_identical(stats::tsp(drawn$value), stats::tsp(fit$finalSA))
    expect_identical(as.numeric(drawn$value[, "Input"]), as.numeric(fit$series))
    expect_identical(as.numeric(drawn$value[, "Adjusted"]), as.numeric(fit$finalSA))
    expect_identical(serialize(fit, NULL), original)
    expect_identical(summary(unserialize(original)), s)
  }

  # Direct X-11 has no fitted ARIMA model. A refused fit has no adjustment.
  direct <- rkalos::native_x13_estimated_fit(old, "RSA0", control = list(preprocessing = FALSE))
  expect_true(is.null(summary(direct)$orders))
  expect_false(any(grepl("ARIMA", utils::capture.output(print(direct)))))
  expect_identical(stats::tsp(graphics::plot(direct, key = NULL, main = "Air")), stats::tsp(old))
  refusal <- batch[[2L]]$value
  expect_identical(batch[[2L]]$status, "refused")
  expect_identical(summary(refusal)$status, refusal$status)
  expect_match(utils::capture.output(print(summary(refusal))), "unsupported:")
  expect_error(graphics::plot(refusal), "No adjustment to plot")
})
