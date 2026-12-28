# A fixed effect with no assigned component changes TRAMO estimation but
# stays in SEATS. JDemetra+ 3.9.0 reference, 1952-03 through 1953-08.
ramp <- stats::ts(pmax(-1, pmin(0, (seq_len(168) - 39) / 17 - 1)),
                  start = 1949, frequency = 12)
fixed <- list(user_coefficients = .03, user_effects = "Undefined")
level <- rkalos::native_tramoseats_fit(AirPassengers, "RSA0", user = list(rise = ramp),
                                       control = fixed)
expect_equal(level$model$theta, -0.309948437475245, tolerance = 2e-8)
expect_equal(level$model$btheta, -0.107870730366970, tolerance = 2e-8)
expect_equal(level$likelihood$ssq, 17726.807046894, tolerance = 2e-8)
expect_equal(level$finalSA[1], 125.0414, tolerance = 1e-6)
expect_identical(level$series, AirPassengers)
logfit <- rkalos::native_tramoseats_fit(AirPassengers, "RSA3", user = list(rise = ramp),
                                        control = fixed)
expect_true(logfit$model$log)
expect_equal(logfit$model$theta, -0.400470895794271, tolerance = 2e-8)
expect_equal(logfit$model$btheta, -0.555984313848519, tolerance = 2e-8)
expect_equal(logfit$likelihood$ssq, 0.176655642126408, tolerance = 2e-8)
expect_error(rkalos::native_tramoseats_fit(AirPassengers, control = list(fixed_effect = 1)),
             "one finite value")
expect_error(rkalos::native_tramoseats_fit(AirPassengers,
  control = list(unallocated_effect = rep(NA_real_, 144))), "one finite value")

# Outside a variable's supplied time span, JD3 uses zero contributions.
short <- stats::window(ramp, end = stats::end(AirPassengers))
historical <- rkalos::native_tramoseats_fit(AirPassengers, "RSA0",
  user = list(rise = short), control = fixed)
expect_equal(historical$merged, level$merged)
for (column in list(short, ramp)) {
  fit <- rkalos::native_x13_estimated_fit(AirPassengers, "RSA0",
    user = list(rise = column), control = fixed)
  expect_true(all(is.finite(fit$series_forecast_stdev)))
  if (length(column) == length(short)) historical <- fit
  else expect_equal(historical$finals$tables$d11a, fit$finals$tables$d11a)
}
