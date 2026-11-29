# Effective-horizon echo pair on the TRAMO fit envelopes (rkalos 0.1.0.9040,
# core 3d49bcd / kalos 9830ba3): every tramo-path result list carries the
# X-13-name integer pair effective_backcast/effective_forecast stating the
# converted month counts the SEATS kernel actually ran, fail-closed 0/0 when
# no extraction ran (the core defaults; the x13 template is
# src/rcpp_x13_automatic.cpp:287-288). Values captured live on the candidate
# lanes (tmp_opencode/m28-rkalos/out/echo-9040-serial.txt).
source("helpers/fixtures.R", local = TRUE)
x <- stats::ts(datasets::AirPassengers, start = c(1949, 1), frequency = 12)
converted <- function(h) if (h < 0L) -h * 12L else h

# Product routes: the R boundary converts negative counts before the native
# call, so the documented defaults (backcast = 0, forecast = -2) echo 0/24
# months and the 3-month/1-year override echoes 3/12 on every template.
for (template in c("RSA0", "RSA1", "RSA3", "RSAfull")) {
  fit <- rkalos::native_tramoseats_fit(x, template = template)
  expect_identical(fit$status, "ok", info = paste(template, "default"))
  expect_identical(c(fit$effective_backcast, fit$effective_forecast), c(0L, 24L),
                   info = paste(template, "default 0/24"))
  fit <- rkalos::native_tramoseats_fit(x, template = template, backcast = 3L, forecast = -1L)
  expect_identical(fit$status, "ok", info = paste(template, "override"))
  expect_identical(c(fit$effective_backcast, fit$effective_forecast), c(3L, 12L),
                   info = paste(template, "override 3/12"))
}

# Zero request: the kernel ran zero months on both sides. Positive requests
# pass through the boundary unchanged.
fit <- rkalos::native_tramoseats_fit(x, backcast = 0L, forecast = 0L)
expect_identical(c(fit$effective_backcast, fit$effective_forecast), c(0L, 0L),
                 info = "RSA0 zero horizon echoes 0/0")
fit <- rkalos::native_tramoseats_fit(x, backcast = 6L, forecast = 12L)
expect_identical(c(fit$effective_backcast, fit$effective_forecast), c(6L, 12L),
                 info = "RSA0 positive request echoes 6/12")

# Supplied-model bridge route: one echo per fixture merge case, equal to the
# fixture header horizons converted to months (fixture-derived, never typed).
dir <- system.file("tinytest/fixtures/native/tramo-seats-bridge", package = "rkalos")
cases <- function(file) {
  lines <- readLines(file.path(dir, file))
  split(lines, cumsum(startsWith(lines, "case ")))
}
fitted <- list()
for (lines in cases("bridge.txt")) {
  fields <- function(key) strsplit(lines[startsWith(lines, paste0(key, " "))], " ", fixed = TRUE)[[1L]]
  domain <- fields("interpolated")
  start <- as.integer(domain[2:3])
  model <- fields("model")
  likelihood <- fields("likelihood")
  request <- list(series = stats::ts(fixture_hex_doubles(domain[-seq_len(4)]), start = start, frequency = 12),
    ssq = fixture_hex_doubles(likelihood[3L]), effective = as.integer(likelihood[5L]),
    estimated = as.integer(likelihood[7L]), d = as.integer(model[9L]), bd = as.integer(model[11L]),
    mean_correction = model[5L] == "true", log = model[3L] == "true")
  for (name in c("phi", "bphi", "theta", "btheta")) {
    params <- fields(name)[-c(1L, 2L)]
    request[[name]] <- if (length(params)) fixture_hex_doubles(sub("/Fixed$", "", params)) else numeric()
  }
  for (line in lines[startsWith(lines, "variable AO ") | startsWith(lines, "variable LS ")]) {
    tokens <- strsplit(line, " ", fixed = TRUE)[[1L]]
    date <- as.integer(strsplit(gsub("[()]", "", tokens[3L]), "-", fixed = TRUE)[[1L]])
    row <- data.frame(type = tokens[2L], position = 1L + (date[1L] - start[1L]) * 12L + date[2L] - start[2L],
                      coefficient = fixture_hex_doubles(tail(tokens, 1L)))
    request$outliers <- rbind(request$outliers, row)
  }
  fitted[[fields("case")[2L]]] <- request
}
for (lines in cases("merge-x86_64.txt")) {
  header <- strsplit(lines[1L], " ", fixed = TRUE)[[1L]]
  id <- header[2L]
  request <- fitted[[id]]
  request$backcast <- as.integer(header[5L])
  request$forecast <- as.integer(header[7L])
  result <- do.call(rkalos::seats_from_tramo, request)
  expect_identical(result$status, "ok", info = paste(id, "bridge status"))
  expect_identical(c(result$effective_backcast, result$effective_forecast),
                   c(converted(request$backcast), converted(request$forecast)),
                   info = paste(id, "bridge echo", request$backcast, "/", request$forecast))
}

# Fail-closed echo: a supplied-model unit-root seasonal AR mirrors the JVM
# abort as a status row and the echo states 0/0 — the kernel ran nothing.
# Boundary refusals throw before any envelope exists (recording nothing
# beats fabricating one); the fit-matrix refusals are pinned in the sibling
# files. Strings and rows captured live on the candidate lane.
bad <- fitted[["fit_tr0_air"]]
bad$bphi <- c(1)
bad$backcast <- 0L
bad$forecast <- -2L
result <- do.call(rkalos::seats_from_tramo, bad)
expect_identical(result$status, "error:java.lang.RuntimeException",
                 info = "unit-root bphi answers the mirrored status row")
expect_identical(c(result$effective_backcast, result$effective_forecast), c(0L, 0L),
                 info = "the error row echoes fail-closed 0/0")
expect_identical(nrow(result$merged), 0L, info = "the error row carries no merged table")
expect_error(rkalos::native_tramoseats_fit(x, forecast = 1.5), "integer")
expect_error(rkalos::native_tramoseats_fit(
               stats::ts(rep(100, 120), start = c(1949, 1), frequency = 12)),
             "no likelihood point")
