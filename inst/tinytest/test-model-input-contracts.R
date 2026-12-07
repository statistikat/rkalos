series <- datasets::AirPassengers
wk <- rkalos::seats_extract_wk
expect_error(wk(series, Inf), "innovation_variance must be a finite number")
expect_error(wk(series, -1), "Innovation variance must be nonnegative")
expect_error(wk(series, 1, method = "unknown"), "method must be one of")
expect_error(wk(series, 1, d = length(series)), "Differencing must leave observed data")

objective <- rkalos::arma_objective_setup(series)
newer <- objective
newer$schema_version <- 2L
expect_error(rkalos::arma_residuals(newer), "Unsupported ARMA objective contract")
expect_error(rkalos::arma_residuals(objective, reporting = "none"), "Residual reporting")
expect_error(rkalos::arma_forecasts(objective, method = "approximate"),
             "Unsupported prediction uncertainty method")
for (predict in list(rkalos::arma_forecasts, rkalos::interpolation_information)) {
  expect_error(predict(objective, control = 1), "control must be a list")
  expect_error(predict(objective, control = list(difference_step = 0.01)),
               "Derivative controls require delta_profile_ml")
  expect_error(predict(objective, method = "delta_profile_ml", scale = "residual_df"),
               "propagation requires ML scale")
}
expect_error(rkalos::fixed_likelihood(series, estimation_start = c(2^52, 1)),
             "exact integer range")

# Filter names identify calendar months even when supplied in reverse order.
x13 <- rkalos::native_x13_fit
filters <- rep(c("s3x3", "s3x5"), 6)
expected <- x13(series, seasonal = filters, trend_length = 13L)
named <- setNames(filters, 1:12)
actual <- x13(series, seasonal = rev(named), trend_length = 13L)
expect_identical(actual$finalSA, expected$finalSA)
expect_identical(actual$status, "available")
expect_equal(tsp(actual$finalSA), tsp(series))
column <- matrix(as.character(as.numeric(series)), ncol = 1)
plain <- x13(column, seasonal = filters, trend_length = 13L, frequency = 12L, start_period = 1L)
expect_equal(as.numeric(plain$results$d11), as.numeric(expected$results$d11))
expect_error(x13(series), "must be stated explicitly")
expect_error(x13(as.numeric(series), seasonal = filters, trend_length = 13L),
             "explicit frequency and start_period")
expect_error(x13(series, seasonal = named[-1], trend_length = 13L),
             "every calendar period exactly once")
expect_error(x13(series, variables = 1, seasonal = filters, trend_length = 13L),
             "list of variable specifications")

# Dates valid in an R ts can still overflow a native calendar.
far_future <- ts(as.numeric(series), start = 2^31, frequency = 12)
expect_error(wk(far_future, 1), "start year")
expect_error(rkalos::tramo_prepare_model(far_future), "native index range")
expect_error(rkalos::native_tramoseats_fit(far_future), "start year")
expect_error(rkalos::native_tramo_preprocess(far_future), "start year")
expect_error(rkalos::native_x13_estimated_fit(far_future), "start year")
expect_error(rkalos::tramo_prepare_model(series, template = NA_character_), "template name")
expect_error(rkalos::native_residual_trading_days_tests(series, series, 2000, 1.5),
             "start_month must be a whole number")
expect_error(rkalos::monthly_adjusted_seasonality(matrix(1:24), 1), "finite numeric vector")
expect_error(rkalos::prepare_inputs(series, regressors = ts(matrix("a", nrow = 12),
             frequency = 12)), "Regressors must be numeric")
expect_error(rkalos::regression_likelihood(series, mean = Inf), "mean must be a finite")
expect_error(rkalos::native_tramoseats_fit(series, template = "RSA9"), "supports RSA0")
expect_error(wk(replace(series, 1, NA_real_), 1), "complete and finite")
expect_error(rkalos::arma_residuals(objective, scale = "variance"), "Residual scale")
expect_error(rkalos::arma_forecasts(objective, scale = "variance"), "Prediction scale")
