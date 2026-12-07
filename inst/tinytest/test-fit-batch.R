quarterly <- stats::aggregate(AirPassengers, nfrequency = 4L)
x <- ts(sin(seq_len(length(AirPassengers) + 12L)), start = start(AirPassengers), frequency = 12L)
jobs <- list(seats = list(method = "tramoseats", series = AirPassengers, template = "RSA3"),
             invalid = list(method = "x13_estimated", series = quarterly, template = "unknown"),
             estimated = list(method = "x13_estimated", series = quarterly, template = "RSA2c"),
             custom = list(method = "x13_estimated", series = AirPassengers, user = list(campaign = x)),
             unknown = list(method = "unknown"))
out <- fit_batch(jobs)
expect_identical(names(out), names(jobs))
expect_identical(out$seats$value, native_tramoseats_fit(AirPassengers, "RSA3"))
expect_identical(out$estimated$value, native_x13_estimated_fit(quarterly, "RSA2c"))
expect_identical(out$custom$value, native_x13_estimated_fit(AirPassengers, user = list(campaign = x)))
expect_identical(unname(vapply(out, "[[", "", "status")), c("success", "error", "success", "success", "error"))
expect_true(nzchar(out$invalid$error) && nzchar(out$unknown$error))
expect_identical(out$invalid$value, NULL)
expect_identical(fit_batch(list()), list())
expect_error(fit_batch("invalid"), "list")
