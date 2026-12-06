local({
  test <- rkalos::native_residual_trading_days_tests
  i <- 0:63
  levels <- 200 + i / 4 + (17 * i + 3) %% 31 + (i * i + 13) %% 19
  irregular <- 100 + (7 * i + 9) %% 23 - (i * i + 1) %% 17
  starts <- seq(as.Date("2004-04-01"), by = "quarter", length.out = length(i) + 1L)
  # Count weekdays directly from Gregorian dates to generate a TD alternative.
  contrast <- vapply(seq_along(i), function(j) {
    weekday <- as.POSIXlt(seq(starts[j], starts[j + 1L] - 1L, by = "day"))$wday
    sum(weekday == 1L) - sum(weekday == 0L)
  }, integer(1))
  result <- test(levels + 9 * contrast, irregular, 2004L, 4L, frequency = 4L)

  # Reference values are from JDemetra+ 3.9.0 TradingDaysTest.maTest on
  # TsData beginning at 2004 Q2 (the R entry is td_f(x, model = "R011")).
  check <- function(key, f, p) {
    observed <- result[[key]]
    expect_true(abs(observed$value - f) < 2e-8 * (1 + f))
    expect_true(abs(observed$pvalue - p) < 2e-8)
    expect_true(abs(observed$pvalue - stats::pf(observed$value, 6, 56, lower.tail = FALSE)) < 2e-8)
  }
  check("td-sa-all", 3.0804831348360779, 0.011207847573105546)
  check("td-i-all", 0.87448793795002044, 0.51953479866100105)
  expect_identical(result[["td-sa-last"]], result[["td-sa-all"]])
  expect_identical(result[["td-i-last"]], result[["td-i-all"]])
  expect_error(test(levels, irregular, 2004L, 2L, 4L)) # February is inside Q1.
  expect_error(test(levels, irregular, 2004L, 4L, 6L))
  expect_error(test(levels[1:8], irregular, 2004L, 4L, 4L))
  expect_error(test(levels, replace(irregular, 3, Inf), 2004L, 4L, 4L))

  # A degenerate component has no testable residual variance; the
  # optional attachment must leave existing unrelated diagnostics intact.
  sentinel <- list(existing = "untouched")
  attach_tests <- getFromNamespace(".attach_td_tests", "rkalos")
  expect_identical(attach_tests(sentinel, levels, numeric(64), c(2004L, 2L), frequency = 4L),
                   sentinel)
  expect_identical(attach_tests(sentinel, NULL, irregular, c(2004L, 2L), frequency = 4L),
                   sentinel)
  expect_identical(test(levels, irregular, 2004L, 4L),
                   test(levels, irregular, 2004L, 4L, frequency = 12L))
})

local({
  test <- rkalos::native_residual_trading_days_tests
  x <- stats::window(stats::aggregate(datasets::AirPassengers, nfrequency = 4), start = c(1950, 2))
  check_pair <- function(fit, sa, irregular) {
    want <- test(as.numeric(sa), as.numeric(irregular), 1950L, 4L, 4L)
    for (field in c("td.ftest.sa", "td.ftest.i")) {
      key <- if (field == "td.ftest.sa") "td-sa-all" else "td-i-all"
      expect_identical(fit$diagnostics[[field]][c("value", "pvalue")], want[[key]])
    }
  }
  estimated <- rkalos::native_x13_estimated_fit(x, "RSA1")
  automatic <- rkalos::native_x13_fit_automatic(x, transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = .97, ub2 = .88, cancel = .1,
      precision = 1e-7, models_count = 5L, max_p = 2L, max_q = 2L, max_bp = 1L,
      max_bq = 1L, balanced = FALSE, mixed = TRUE, accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c("AO", "LS", "TC"), span = NULL,
                    max_round = 30L, max_outliers = 30L, tcrate = .7),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = .14286,
      ljung_box_limit = .95, check_mu = TRUE, accept_airline = FALSE, ur_limit = .95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1),
    backcast = 3L, forecast = 2L)
  expect_identical(automatic$effective_backcast, 3L)
  for (fit in list(estimated, automatic)) {
    expect_identical(fit$status, "available")
    observed <- function(z) stats::window(z, start = stats::start(x), end = stats::end(x))
    sa <- observed(fit$results$d11)
    irr <- observed(fit$results$d13)
    if (isTRUE(fit$preadjustment$log)) { sa <- log(sa); irr <- log(irr) }
    check_pair(fit, sa, irr)
  }
  seats <- rkalos::native_tramoseats_fit(x, "RSA0", backcast = 3L, forecast = 2L)
  expect_identical(seats$status, "ok")
  component <- function(name) {
    row <- subset(seats$initial, component == name & information == "Value")
    expect_equal(nrow(row), 1L)
    expect_equal(row$start_month, 4L)
    row$values[[1L]]
  }
  check_pair(seats, component("SeasonallyAdjusted"), component("Irregular"))
})
