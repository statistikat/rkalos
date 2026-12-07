contract <- getFromNamespace("native_new_forecast_contract", "rkalos")
observed <- ts(1:12, start = c(2020, 3), frequency = 12)
future <- function(values) ts(values, start = c(2021, 3), frequency = 12)

points <- list(y = future(c(13, 14, 15)), t = future(c(NA, 14, 15)),
               i = future(rep(NA_real_, 3)))
errors <- list(y = future(c(0, 1)))
result <- contract(points, errors, observed, mode = "Multiplicative",
                   point_reasons = list(s = "seasonal component unavailable"))
expect_identical(result$points$y, points$y)
expect_identical(result$standard_errors$y, errors$y)
availability <- result$availability
expect_identical(availability$points, c("available", "partially_missing", "not_provided",
                                        "unavailable", "missing", "not_provided"))
expect_identical(availability$standard_errors[1], "partial_horizon")
expect_identical(availability$uncertainty_reason[1],
                 "Standard errors cover only the first 2 of 3 forecast periods.")
expect_identical(result$scales[["s"]], "factor")
expect_identical(contract(list()), NULL)

expect_error(contract(unname(points)), "named by forecast component")
expect_error(contract(list(y = 1:3)), "univariate numeric ts")
expect_error(contract(list(y = future(Inf))), "nonfinite values")
expect_error(contract(points, list(y = future(-1))), "invalid standard errors")
expect_error(contract(points, observed = ts(1:4, frequency = 4)), "frequency must match")
expect_error(contract(points, observed = window(observed, end = c(2020, 12))),
             "immediately after")
expect_error(contract(list(y = future(1), s = ts(1, frequency = 4))),
             "component frequencies must match")
for (invalid in list(list(sa = future(1)), list(y = future(1:4)),
                     list(y = ts(1, start = c(2021, 4), frequency = 12)))) {
  expect_error(contract(points, invalid), "aligned prefix")
}
expect_identical(contract(points, mode = NA_character_)$mode, "unknown")
