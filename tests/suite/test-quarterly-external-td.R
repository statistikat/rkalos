# The fixed-control route estimates an external effect and restores it to
# final components. The diagnostic uses the decomposition before restoration.
local({
  gas <- window(datasets::UKgas, start = c(1960L, 2L))
  promotion <- gas * 0 + as.numeric(seq_along(gas) %% 9L == 1L)
  series <- gas * exp(0.2 * promotion)
  control <- list(transform = "log", orders = c(0L, 1L, 1L, 0L, 1L, 1L))
  check <- function(fit, sa, irregular) {
    expected <- rkalos::native_residual_trading_days_tests(sa, irregular, 1960L, 4L, 4L)
    expect_identical(fit$scope, "external_regarima")
    expect_identical(fit$diagnostics[["td.ftest.sa"]], expected[["td-sa-all"]])
    expect_identical(fit$diagnostics[["td.ftest.i"]], expected[["td-i-all"]])
  }

  x13 <- rkalos::native_x13_estimated_fit(series, user = list(promotion = promotion), control = control)
  raw <- x13$selection$d$tables
  # D11 and D13 include the forecast extension and are in original units.
  observed <- function(values) window(values, start = start(series), end = end(series))
  sa <- observed(raw$D11)
  expect_true(length(raw$D11) > length(series) && any(sa != x13$finalSA))
  check(x13, log(sa), log(observed(raw$D13)))
  expect_null(x13$diagnostics$seats_wk)

  seats <- rkalos::native_tramoseats_fit(series, user = list(promotion = promotion), control = control)
  initial <- seats$initial[seats$initial$information == "Value", ]
  component <- function(name) initial$values[[match(name, initial$component)]]
  check(seats, component("SeasonallyAdjusted"), component("Irregular"))
  wk <- seats$diagnostics$seats_wk
  expect_identical(names(wk), c("seasonal_variance", "irregular_variance", "cross_correlation"))
  expect_true(all(is.finite(vapply(wk, "[[", 0, "p_value"))))
})
