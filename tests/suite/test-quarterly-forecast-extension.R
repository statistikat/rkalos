local({
  # Eurostat namq_10_gdp, Luxembourg GDP, CLV20_MEUR, NSA, 2011 Q1 to 2025 Q4.
  x <- stats::ts(c(
    13206.2, 13312.9, 13092.3, 13430.6, 13310.5, 13471.3, 13198.5, 13936.7,
    13537.1, 14037.8, 13761.5, 14290.7, 13957.3, 14016.2, 14027.5, 15085.3,
    14298.0, 14678.3, 14370.1, 15034.7, 14816.2, 15323.0, 15184.9, 15963.4,
    14969.6, 15476.1, 15421.3, 16227.6, 15373.8, 15727.8, 15610.9, 16382.7,
    15594.3, 16259.3, 16116.0, 16860.3, 15939.1, 15234.1, 16297.3, 17028.7,
    16760.1, 17156.5, 17059.1, 17993.1, 16822.5, 17093.8, 16947.4, 17348.4,
    16775.8, 17203.0, 17041.0, 17260.0, 17316.4, 17544.0, 17044.2, 17784.3,
    17234.3, 17541.9, 17616.3, 18261.7
  ), start = c(2011, 1), frequency = 4)
  fit <- rkalos::native_x13_fit_automatic(
    x, forecast = -1L, trading_days = TRUE, td_clustering = 0L, easter = TRUE,
    transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = .97, ub2 = .88, cancel = .1,
                     precision = 1e-7, models_count = 5L, max_p = 2L, max_q = 2L,
                     max_bp = 1L, max_bq = 1L, balanced = FALSE, mixed = TRUE,
                     accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c("AO", "LS", "TC"), max_round = 30L,
                    max_outliers = 30L, tcrate = .7),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = .14286,
               ljung_box_limit = .95, check_mu = TRUE, accept_airline = FALSE,
               ur_limit = .95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1))
  expect_identical(fit$status, "available")
  expect_true(fit$model$mean && fit$model$log)
  expect_true(abs(fit$model$coefficients$sma + 1) < 1e-8)

  # JDemetra+ 3.9 RSA4, table A1a. The former mean correction moved
  # all four forecasts by more than 1e-8 in the original units.
  expected <- c(17577.739432662522, 17957.992226157563,
                17723.528346371688, 18463.154857619287)
  a1a <- fit$preadjustment$tables$a1a
  expect_identical(stats::tsp(a1a), c(2026, 2026.75, 4))
  expect_true(max(abs(as.numeric(a1a) - expected)) < 1e-9)
  expect_true(abs(fit$diagnostics$td.ftest.sa$pvalue - 0.07749577369875951) < 2e-8)
})
