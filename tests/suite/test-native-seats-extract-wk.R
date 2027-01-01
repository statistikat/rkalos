source("helpers/fixtures.R", local = TRUE)
dir <- "fixtures/native/seats-wk-extraction"
read <- function(file) utils::read.csv(file.path(dir, file), colClasses = "character")
cases <- read("cases.csv")
inputs <- read("inputs.csv")
facts <- read("model-facts.csv")
count <- points <- 0L
for (i in seq_len(nrow(cases))) {
  ca <- cases[i, ]
  id <- ca$id
  records <- inputs$line[inputs$id == id]
  fields <- function(key) {
    prefix <- paste0(key, " ")
    line <- records[startsWith(records, prefix)]
    stopifnot(length(line) == 1L)
    strsplit(substring(line, nchar(prefix)+1L), " ", fixed = TRUE)[[1]]
  }
  order <- as.integer(fields("req spec"))
  data <- fields("req log")
  knobs <- fields("req knobs")
  series <- stats::ts(fixture_doubles(fields("values")), frequency = as.integer(ca$freq),
                      start = as.integer(strsplit(ca$start, " ", fixed=TRUE)[[1]]))
  invoke <- function() rkalos::seats_extract_wk(series,
    innovation_variance = fixture_doubles(data[5]), d = order[2], bd = order[5],
    phi = fixture_doubles(fields("req phi")), theta = fixture_doubles(fields("req theta")),
    bphi = fixture_doubles(fields("req bphi")), btheta = fixture_doubles(fields("req btheta")),
    log = data[1] == "1", mean_correction = data[3] == "1",
    xl = fixture_doubles(knobs[1]), epsphi = fixture_doubles(knobs[2]), rmod = fixture_doubles(knobs[3]),
    smod = fixture_doubles(knobs[4]), smod_pi = fixture_doubles(knobs[5]),
    approximation = tolower(knobs[6]), forecast = as.integer(knobs[7]), backcast = as.integer(knobs[8]),
    method = if (knobs[9] == "Burman") "burman" else "kalman_smoother", bias = tolower(knobs[10]))
  if (id == "x_srcE") {
    # Compare complete extractions with the JD+ scale for these coefficients.
    # The archived x_var0 case below separately checks the original JVM rows.
    quarterly <- stats::ts(as.numeric(series), start = c(2000L, 2L), frequency = 4L)
    extract <- function(x, variance, method) {
      rkalos::seats_extract_wk(x, variance, d = 1L, bd = 1L, theta = -0.45,
        btheta = -0.35, log = TRUE, method = method)
    }
    for (method in c("burman", "kalman_smoother")) {
      for (x in list(series, quarterly)) {
        # R can round the quarterly reference one ULP down on Apple Silicon.
        variance <- fixture_doubles(if (stats::frequency(x) == 12)
          "0.014082305813621347" else "0.024665442382255850")
        estimated <- extract(x, 0, method)
        expect_identical(estimated$status, "ok")
        expect_identical(estimated, extract(x, variance, method))
      }
      for (variance in c(0, 1)) {
        expect_error(extract(replace(series, 13L, 0), variance, method), "positive observations")
        expect_error(extract(replace(series, 13L, Inf), variance, method), "complete and finite")
      }
    }
    expect_error(extract(stats::ts(series[1:35], frequency = 12), 0, "burman"), "three years")
    expect_error(rkalos::seats_extract_wk(stats::ts(series[1:12], frequency = 4),
      0, d = 2L, bd = 2L, theta = -0.45, btheta = -0.35), "degrees of freedom")
    expect_error(extract(series, -1, "burman"), "nonnegative")
  }
  if (id == "x_airline") {
    thresholds <- utils::read.csv(file.path(dirname(dir), "seats-airline-approximation", "thresholds.csv"),
                                  colClasses = "character")
    expect_identical(nrow(thresholds), 8L)
    for (j in seq_len(nrow(thresholds))) {
      threshold <- lapply(thresholds[j, ], as.double)
      theta <- if (threshold$theta == 0) numeric() else threshold$theta
      actual <- rkalos::seats_extract_wk(series, 0.5, d = 1, bd = 1, theta = theta, btheta = 0.8)
      replacement <- rkalos::seats_extract_wk(series, 0.5, d = 1, bd = 1, theta = theta,
        btheta = threshold$replacement_btheta, approximation = "none")
      expect_identical(actual$status, "ok")
      expect_true(actual$model_changed && actual$model_approximated)
      expect_false(replacement$model_changed || replacement$model_approximated)
      expect_identical(actual$effective_model$btheta, threshold$replacement_btheta)
      stable <- setdiff(names(actual), c("model_changed", "model_approximated"))
      expect_identical(actual[stable], replacement[stable])
      adjusted <- actual$final$values[[which(actual$final$component == "SeasonallyAdjusted" &
                                             actual$final$information == "Value")]]
      expect_identical(writeBin(as.numeric(adjusted[c(1L, length(adjusted))]), raw()),
                       writeBin(c(threshold$first_adjusted, threshold$last_adjusted), raw()))
    }
  }
  result <- invoke()
  expected <- facts[facts$id == id, ]
  expect_identical(result$status, expected$value[expected$key == "status"], info = id)
  expect_identical(!is.null(result$effective_model), result$status == "ok", info = id)
  expect_identical(result$model_changed, result$model_approximated || result$noisy_model_used, info = id)
  if (result$status == "ok") {
    model <- result$effective_model
    expect_identical(model$period, as.integer(ca$freq), info = id)
    expect_identical(c(model$p, model$q, model$bp, model$bq),
                     lengths(list(model$phi, model$theta, model$bphi, model$btheta)), info = id)
    expect_identical(model$noise_variance > 0, result$noisy_model_used, info = id)
  }
  expect_identical(!is.null(result$diagnostics$seats_wk), result$status == "ok", info = id)
  for (phase in c("initial", "final")) {
    table <- result[[phase]]
    key <- if (phase == "initial") "init" else "final"
    rows <- if (result$status == "ok") expected$value[expected$key == key] else character()
    expect_identical(nrow(table), length(rows), info = paste(id, phase))
    for (j in seq_along(rows)) {
      tokens <- strsplit(rows[j], " ", fixed=TRUE)[[1]]
      n <- as.integer(tokens[4])
      start <- as.integer(tokens[6:7]) + c(0L, 1L)
      values <- table$values[[j]]
      expect_identical(table$component[j], tokens[1], info = id)
      expect_identical(table$information[j], tokens[2], info = id)
      expect_identical(as.integer(c(table$start_year[j], table$start_month[j])), c(start[1L], as.integer((start[2L]-1L) * 12 / as.integer(ca$freq) + 1L)), info = id)
      expect_identical(length(values), n, info = id)
      if (n > 0L) {
        expect_identical(as.integer(stats::start(values)), start, info = id)
        expect_identical(stats::frequency(values), as.double(ca$freq), info = id)
      }
      want <- fixture_doubles(tokens[-seq_len(8)])
      if (knobs[9] == "KalmanSmoother") {
        expect_true(all(abs(as.numeric(values) - want) < 1e-8), info = paste(id, key, j))
      } else {
        # Burman remains bit-for-bit, including signed zero.
        expect_identical(writeBin(as.numeric(values), raw()), writeBin(want, raw()), info = paste(id, key, j))
      }
      count <- count + 1L
      points <- points + n
    }
  }
}
expect_identical(nrow(cases), 36L)
expect_identical(count, 1230L)
expect_identical(points, 64948L)
expect_identical(rkalos::capabilities()$seats_approximation$frequency, 12L)
expect_true("seats_extract_wk" %in% rkalos::capabilities()$primitives)
expect_false(rkalos::capabilities()$fit)
expect_error(rkalos::seats_extract_wk(AirPassengers, 1, forecast = -.Machine$integer.max), "index range")
# Negative component spectral sum. JDemetra+ 3.9 replaces the aggregate
# MA polynomial and variance before applying the Burman filters.
noisy <- rkalos::seats_extract_wk(AirPassengers, 1, d = 1L, bd = 1L, phi = -0.4,
                                 theta = -0.9, btheta = 0.8, approximation = "noisy")
expect_identical(noisy$status, "ok")
expect_true(noisy$model_changed && noisy$noisy_model_used)
expect_false(noisy$model_approximated)
expect_true(abs(noisy$effective_model$noise_variance - 1.60302) < 1e-5)
both <- rkalos::seats_extract_wk(AirPassengers, 1, d = 1L, bd = 1L, theta = -.99, btheta = .8)
expect_true(both$parameters_cut_off && both$model_approximated && both$model_changed)
expect_false(both$noisy_model_used)
expect_identical(both$effective_model$theta, -.95)
expect_identical(both$effective_model$btheta, -.1)
index <- which(noisy$final$component == "SeasonallyAdjusted" & noisy$final$information == "Value")
expect_true(max(abs(noisy$final$values[[index]][c(1, 43, 51, 144)] -
  c(114.04529176932, 223.325135158932, 232.978535333326, 444.701573936444))) < 1e-8)
expect_error(rkalos::seats_extract_wk(AirPassengers, 1, phi = NA_real_), "finite numeric vector")
expect_error(rkalos::seats_extract_wk(AirPassengers, 1, d = 0.5), "integer")
expect_error(rkalos::seats_extract_wk(c(AirPassengers), 1), "univariate numeric ts")
expect_error(rkalos::seats_extract_wk(-AirPassengers, 1, log = TRUE), "positive observations")

# Missing observations before the series supply no extra information.
# For an integrated airline with a mean, JD 3.9's first trend uncertainty
# becomes unstable as backcasts are added. Use its no-backcast value.
first_trend_error <- function(nb) {
  fit <- rkalos::seats_extract_wk(AirPassengers, 13, d = 1L, bd = 1L,
    theta = -0.45, btheta = -0.35, mean_correction = TRUE,
    method = "kalman_smoother", backcast = nb)
  rows <- fit$initial
  rows$values[[which(rows$component == "Trend" & rows$information == "Stdev")]][1L]
}
errors <- vapply(c(0L, 12L, 24L, 48L), first_trend_error, numeric(1L))
expect_true(max(abs(errors - 1.8001376059895176)) < 1e-6)
expect_error(rkalos::seats_extract_wk(AirPassengers, 13, forecast = .Machine$integer.max,
  method = "kalman_smoother"), "index range")
