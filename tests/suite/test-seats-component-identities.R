# Mixed seasonal AR and MA factors exercise polynomial reduction and refitting.
# Observations and both extensions must recompose on their respective calendars.
models <- list(
  seasonal_ar_ma = list(d = 1, bd = 1, phi = 0.7, bphi = 0.5, theta = -0.4, btheta = -0.3),
  seasonal_ar = list(d = 1, bd = 1, phi = c(0.3, -0.05), bphi = 0.4),
  second_difference = list(d = 2, bd = 1, theta = c(-0.5, 0.15), btheta = -0.6),
  seasonal_ma = list(d = 1, bd = 1, theta = c(-0.5, 0.2), btheta = c(-0.35, 0.1))
)
for (period in c(4, 12)) {
  series <- ts(as.numeric(datasets::AirPassengers), start = c(1979, 2), frequency = period)
  for (model in names(models)) {
    fit <- do.call(rkalos::seats_extract_wk, c(models[[model]],
      list(series = series, innovation_variance = 1, mean_correction = FALSE,
           forecast = 3L, backcast = 2L)))
    expect_identical(fit$status, "ok", info = model)
    lengths <- c(Value = length(series), Forecast = 3L, Backcast = 2L)
    for (phase in names(lengths)) {
      rows <- fit$final[fit$final$information == phase, ]
      values <- setNames(rows$values, rows$component)
      label <- paste(period, model, phase)
      expect_identical(length(values$Series), lengths[[phase]], info = label)
      expect_equal(values$SeasonallyAdjusted + values$Seasonal, values$Series,
                   tolerance = 1e-10, info = label)
      expect_equal(values$Trend + values$Irregular, values$SeasonallyAdjusted,
                   tolerance = 1e-8, info = label)
      if (phase == "Value") expect_identical(values$Series, series, info = label)
    }
  }
}
