# JDemetra+ 3.9.0 SeatsTests.wkDiagnostics() on R's unmodified datasets.
# Allow small fitting differences between BLAS providers in the numerical
# comparison. A model passed back to the same native kernel must match exactly.
local({
  tests <- c("seasonal_variance", "irregular_variance", "cross_correlation")
  fields <- c("status", "n", "estimate", "theory", "standard_error", "p_value")
  cap <- rkalos::capabilities()$seats_wk
  expect_identical(cap$tests, tests)
  expect_identical(cap$fields, fields)
  expect_identical(cap$frequencies, c(4L, 12L))

  fit <- rkalos::native_tramoseats_fit(AirPassengers)
  wk <- fit$diagnostics$seats_wk
  expect_identical(names(wk), tests)
  reference <- rbind(
    c(133, 0.9694695437975658, 0.8010740206690411, 0.24610311947629346, 0.4938186900967554),
    c(144, 0.04458188003082745, 0.04794881354477393, 0.00752227314368848, 0.6544453524272231),
    c(133, 0.05859514857580078, 0.06543144301125617, 0.05433033211206301, 0.8998678235142445))
  for (j in seq_along(tests)) {
    test <- wk[[j]]
    expect_identical(names(test), fields)
    expect_identical(test$status, "available")
    expect_identical(test$n, as.integer(reference[j, 1L]))
    expect_true(all(abs(unlist(test[-1L]) - reference[j, ]) < 1e-6), info = tests[j])
  }
  m <- fit$model
  lk <- fit$likelihood
  direct <- rkalos::seats_extract_wk(AirPassengers, m$innovation_variance,
    d = m$d, bd = m$bd, theta = m$theta, btheta = m$btheta, mean_correction = m$mean_correction)
  bridge <- rkalos::seats_from_tramo(AirPassengers, lk$ssq, lk$effective, lk$estimated,
    d = m$d, bd = m$bd, theta = m$theta, btheta = m$btheta, mean_correction = m$mean_correction)
  expect_identical(direct$diagnostics$seats_wk, wk)
  expect_identical(bridge$diagnostics$seats_wk, wk)
  expect_identical(direct$effective_model, fit$effective_model)
  expect_identical(bridge$effective_model, fit$effective_model)
  expect_identical(fit$effective_model$innovation_variance, m$innovation_variance)
  expect_identical(fit$effective_model$mean_correction, m$mean_correction)
  expect_identical(fit$effective_model$log, m$log)

  # Use a batch to exercise the deferred result collectors for every template.
  templates <- c("RSA0", "RSA1", "RSA2", "RSA3", "RSA4", "RSA5", "RSAfull")
  expect_identical(cap$tramo_seats_fit, templates)
  jobs <- lapply(templates, function(template)
    list(method = "tramoseats", series = UKgas, template = template))
  batch <- rkalos::fit_batch(jobs)
  expect_identical(unserialize(serialize(batch, NULL)), batch)
  for (j in seq_along(templates)) {
    result <- batch[[j]]$value
    wk <- result$diagnostics$seats_wk
    expect_identical(result$effective_model$period, 4L)
    expect_identical(result$model_changed, result$model_approximated || result$noisy_model_used)
    expected <- if (j == 1L) c(0.447178592129434, 0.865355261065795, 0.847920936944524)
      else if (j <= 3L) c(0.930762076506017, 0.572556582039337, 0.934596268248044)
      else c(0.855568097493039, 0.682969288351439, 0.747128551506655)
    expect_identical(names(wk), tests, info = templates[j])
    expect_identical(unname(vapply(wk, "[[", 0L, "n")), c(105L, 108L, 105L))
    expect_true(all(abs(vapply(wk, "[[", 0, "p_value") - expected) < 1e-6), info = templates[j])
  }
  # Validation clips the regular MA. The preprocessing estimate and the
  # legacy approximation flag keep their original interpretation.
  quarterly <- batch[[1L]]$value
  expect_true(quarterly$model$theta < -.95)
  expect_identical(quarterly$effective_model$theta, -.95)
  expect_identical(quarterly$effective_model$btheta, quarterly$model$btheta)
  expect_true(quarterly$parameters_cut_off)
  expect_false(quarterly$model_changed)

  # A missing seasonal component leaves the irregular variance test usable.
  absent <- rkalos::seats_extract_wk(AirPassengers, 1, d = 1L, theta = -0.3,
    mean_correction = FALSE)$diagnostics$seats_wk
  expect_identical(absent$irregular_variance$status, "available")
  for (key in c("seasonal_variance", "cross_correlation"))
    expect_identical(absent[[key]], list(status = "unavailable", n = 0L, estimate = NA_real_,
      theory = NA_real_, standard_error = NA_real_, p_value = NA_real_))

  # JD+ assigns p = 0 when both components exist but have zero energy.
  zero <- rkalos::seats_extract_wk(0 * AirPassengers, 1, d = 1L, bd = 1L, theta = -0.3,
    btheta = -0.8, mean_correction = FALSE)$diagnostics$seats_wk$cross_correlation
  expect_identical(zero$status, "available")
  expect_identical(zero$estimate, NA_real_)
  expect_identical(zero$p_value, 0)
})
