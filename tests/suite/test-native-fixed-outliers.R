# The same outlier labels must create the same regression columns and
# component allocations, even when the factor codes change.
local({
  types <- c("AO", "LS", "TC", "SO")
  terms <- data.frame(type = types, position = c(42L, 72L, 91L, 108L),
                      coefficient = c(5, 10, -5, 3))
  for (method in list(rkalos::native_tramoseats_fit, rkalos::native_x13_estimated_fit)) {
    fit <- function(x) method(AirPassengers, "RSA0", control = list(outliers = x))
    reference <- fit(terms)
    expect_identical(fit(transform(terms, type = factor(type, levels = rev(types)))), reference)
    expect_identical(fit(transform(terms, type = ordered(type, levels = c("unused", types)))), reference)

    # A level shift in a one-level factor has code 1, just like an AO.
    shift <- terms[2L, ]
    expect_identical(fit(transform(shift, type = factor(type))), fit(shift))

    # Zero coefficients request estimation. Their labels must also reach
    # the native fitter as strings after the fixed terms are split off.
    mixed <- transform(terms, coefficient = c(0, 10, -5, 0))
    expect_identical(fit(transform(mixed, type = factor(type))), fit(mixed))
    expect_error(fit(transform(shift, type = factor("unknown"))), "Invalid fixed outlier")
    expect_error(fit(transform(shift, type = factor(NA_character_))), "Invalid fixed outlier")
    expect_error(fit(transform(shift, type = 1L)), "Invalid fixed outlier")
  }
})

# JDemetra+ 3.9.0, RSA0, fixed TC of 30 at 1969 Q4. TRAMO decays once
# per quarter while X-13 applies three months of decay in each quarter.
local({
  control <- list(outliers = data.frame(type = "TC", position = 40L, coefficient = 30))
  check <- function(tramo, x13) {
    ts_fit <- rkalos::native_tramoseats_fit(UKgas, "RSA0", control = control)
    x13_fit <- rkalos::native_x13_estimated_fit(UKgas, "RSA0", control = control)
    expect_equal(ts_fit$finalSA[40:42], tramo, tolerance = 1e-8)
    expect_equal(x13_fit$finalSA[40:42], x13, tolerance = 1e-8)
  }
  check(c(201.458071749389, 191.252009384908, 197.952986311395),
        c(171.210520025851, 170.913749035265, 204.626948103003))
  control$tcrate <- 0.5
  check(c(203.574814471595, 189.605185774584, 196.682629085461),
        c(171.182095916213, 170.102681307224, 204.938534422605))
})
