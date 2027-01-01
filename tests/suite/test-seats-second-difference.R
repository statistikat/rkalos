# The legacy approximation for a twice-differenced model has different
# replacement MA coefficients for monthly and quarterly data.
cases <- data.frame(
  period = c(12, 12, 12, 12, 4, 4),
  theta = c(0.6, 0.1, -0.4, -0.7, 0.6, -0.4),
  replacement_theta = c(0.5, 0.1, -0.55, -0.7, 0.4, -0.4),
  replacement_btheta = c(-0.9, -(4.95 + 0.4) / 7, 0.3, (1.15 - 0.7) / 2, 0.3, 0.3)
)
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  series <- ts(as.numeric(datasets::AirPassengers), start = c(2000, 2), frequency = case$period)
  extract <- function(theta, btheta, approximation) {
    rkalos::seats_extract_wk(series, innovation_variance = 1, d = 2L, bd = 1L,
                             theta = theta, btheta = btheta, approximation = approximation)
  }
  expect_true(endsWith(extract(case$theta, 0.8, "none")$status, "Invalid decomposition"))
  retried <- extract(case$theta, 0.8, "legacy")
  explicit <- extract(case$replacement_theta, case$replacement_btheta, "none")
  expect_identical(retried$status, "ok")
  # Only the retry has a substitution. It must give the same effective
  # model, components and diagnostics as fitting the replacement directly.
  flags <- c("model_approximated", "model_changed")
  expect_identical(unname(unlist(retried[flags])), c(TRUE, TRUE))
  expect_identical(unname(unlist(explicit[flags])), c(FALSE, FALSE))
  expect_identical(retried$effective_model$theta, case$replacement_theta)
  expect_identical(retried$effective_model$btheta, case$replacement_btheta)
  retried[flags] <- explicit[flags]
  expect_identical(retried, explicit, info = paste(case$period, case$theta))
}
