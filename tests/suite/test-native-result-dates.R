local({
  result_ts <- getFromNamespace(".native_result_ts", "rkalos")
  bytes <- function(x) serialize(x, NULL, version = 3L)
  opts <- options(ts.eps = 1e-5)
  on.exit(options(opts))

  # Include all start phases, fractional end dates and vector attributes.
  values <- list(1:24, -0.0, c(-0.0, NaN, Inf, NA_real_),
                 structure(c(a = 1, b = 2), units = "index"))
  for (f in c(4L, 12L)) for (period in seq_len(f)) {
    start <- c(year = 1999L, period = period)
    for (x in values) {
      expected <- stats::ts(x, start = start, frequency = f)
      expect_identical(bytes(result_ts(x, start, f)), bytes(expected))
    }
  }

  # Matrices, existing series and unusual calendars keep the stats::ts
  # rules, including column names, class and errors on invalid input.
  for (x in list(cbind(A = 1:10, B = 11:20), datasets::AirPassengers, 1:3)) {
    for (start in list(c(-10001, 4), c(2020, 0), 2018, c(2025, 2))) {
      for (f in list(4, c(freq = 12), 12 + 1e-7)) {
        expect_identical(bytes(result_ts(x, start, f)),
                         bytes(stats::ts(x, start = start, frequency = f)))
      }
    }
  }
  expect_error(result_ts(numeric(), c(2000, 1), 12))
  expect_error(result_ts(1:2, c(NA_real_, 1), 4))
  options(ts.eps = 1e-16)
  expect_error(stats::ts(1:2, start = c(2020, 1), frequency = 12))
  expect_error(result_ts(1:2, c(2020, 1), 12))
})

local({
  # SEATS dates a list column in one update. Preserve empty components,
  # phase-specific metadata, row names and the original undated record.
  date <- getFromNamespace("seats_date_components", "rkalos")
  table <- data.frame(start_year = c(1999L, 2000L, 2001L),
                      start_month = c(10L, 1L, 4L),
                      row.names = c("trend", "empty", "seasonal"))
  table$values <- I(list(1:6, numeric(), c(a = -0.0, b = NA_real_)))
  raw <- list(initial = table, final = table[0L, ])
  original <- serialize(raw, NULL)
  for (f in c(4, 12)) {
    expected <- raw
    expected$initial$values[[1L]] <- stats::ts(1:6, c(1999, if (f == 4) 4 else 10),
                                                frequency = f)
    expected$initial$values[[3L]] <- stats::ts(c(a = -0.0, b = NA_real_),
                                                c(2001, if (f == 4) 2 else 4),
                                                frequency = f)
    actual <- date(raw, f, c("initial", "final"))
    expect_identical(serialize(actual, NULL), serialize(expected, NULL))
    expect_identical(serialize(raw, NULL), original)
  }
})
