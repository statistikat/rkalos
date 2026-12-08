# A fixed pass consumes the preceding pass's serialized result. Check that
# the readers reject incompatible settings and damaged intermediate tables.
b_pass <- getFromNamespace("native_x11_b_pass", "rkalos")
c_pass <- getFromNamespace("native_x11_c_pass", "rkalos")
d_pass <- getFromNamespace("native_x11_d_pass", "rkalos")
settings <- list(series = datasets::AirPassengers, initial_filters = rep(5L, 12),
                 final_filters = rep(9L, 12), trend_length = 13L)
b <- do.call(b_pass, c(settings, list(policy = NULL)))
cp <- do.call(c_pass, c(settings, list(b = b)))

for (stage in c("C", "D")) {
  pass <- if (stage == "C") c_pass else d_pass
  companion <- if (stage == "C") b else cp
  key <- if (stage == "C") "b" else "c"
  first_table <- if (stage == "C") "B1" else "C1"
  run <- function(previous, args = settings) {
    args[[key]] <- previous
    do.call(pass, args)
  }
  expect_error(pass(settings$series), "must be stated explicitly")
  expect_error(run(list()), "requires a [BC]-pass result")
  expect_error(run(companion, c(settings, list(policy = "accurate"))),
               "inherits its sigma weight policy")
  expect_error(run(companion, c(settings, list(mode = "multiplicative"))),
               "inherits its decomposition mode")

  bad <- companion
  bad$tables[[first_table]] <- NULL
  expect_error(run(bad), paste0("missing '", first_table, "'"))
  bad$tables[[first_table]] <- "invalid"
  expect_error(run(bad), "must be a numeric vector")
  bad$tables[[first_table]] <- Inf
  expect_error(run(bad), "must be finite or missing")
  bad <- companion
  bad$initial_filters[1] <- -1
  expect_error(run(bad), "must contain nonnegative integer requests")

  # Older additive records have no mode echo.
  older <- companion
  older$mode <- NULL
  expect_identical(run(older)$tables, run(companion)$tables)
}

# Supplying the calendar explicitly also supports an undated column of numbers.
calendar <- list(frequency = 12L, start_period = 1L)
undated <- settings
undated$series <- matrix(as.character(as.numeric(settings$series)), ncol = 1)
for (stage in c("B", "C", "D")) {
  pass <- switch(stage, B = b_pass, C = c_pass, D = d_pass)
  previous <- switch(stage, B = list(), C = list(b = b), D = list(c = cp))
  args <- c(undated, previous)
  expect_error(do.call(pass, args), "explicit frequency and start_period")
  actual <- do.call(pass, c(args, calendar))
  expected <- do.call(pass, c(settings, previous))
  expect_identical(lapply(actual$tables, as.numeric), lapply(expected$tables, as.numeric))
  args$initial_filters <- setNames(args$initial_filters, rep("1", 12))
  expect_error(do.call(pass, c(args, calendar)), "every calendar period exactly once")
}

sigma <- getFromNamespace("native_x11_sigma_weights", "rkalos")
replacements <- getFromNamespace("native_x11_replacements", "rkalos")
weights <- sigma(settings$series)$weights
converted <- do.call(sigma, c(list(series = undated$series, policy = NULL), calendar))
expect_identical(converted$weights, weights)
expect_error(sigma(undated$series), "explicit frequency and start_period")
expect_error(replacements(undated$series, weights), "explicit frequency")
expect_identical(replacements(undated$series, weights, frequency = 12)$neighbor_positions,
                 replacements(settings$series, weights)$neighbor_positions)

select <- getFromNamespace("native_x11_selection_pass", "rkalos")
requests <- setNames(rep(c("s3x3", "s3x5"), 6), 1:12)
expect_error(select(settings$series), "must be stated explicitly")
expect_error(select(undated$series, requests, trend_length = 13L), "explicit frequency")
expect_error(select(settings$series, requests[-1L], trend_length = 13L),
             "every calendar period exactly once")
selected <- select(undated$series, rev(requests), trend_length = 13L, frequency = 12L,
                   start_period = 1L, policy = NULL)
dated <- select(settings$series, unname(requests), trend_length = 13L)
expect_identical(selected$status, "available")
expect_identical(as.numeric(selected$d$tables$D11), as.numeric(dated$d$tables$D11))
expect_identical(length(selected$d$tables$D11), length(settings$series))
