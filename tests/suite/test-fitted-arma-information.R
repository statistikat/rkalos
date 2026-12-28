# Reference ML output from JD+ 3.9.0. TR0 uses the damped QR factor from
# the last accepted step, which matters for UKgas near the MA boundary.
x13 <- native_x13_estimated_fit(AirPassengers, "RSA0")
info <- fitted_arma_information(x13)
expect_equal(info$score, c(-0.00314800025035825, -0.0154272390541058), tolerance = 1e-6)
expect_equal(info$covariance, matrix(c(0.00803468735126424, -0.000948945496708313,
  -0.000948945496708313, 0.00696580456705531), 2), tolerance = 1e-7)
expect_identical(fitted_arma_information(unserialize(serialize(x13, NULL))), info)
legacy <- x13
legacy$likelihood$arma <- NULL
expect_null(fitted_arma_information(legacy))
invalid <- x13
invalid$likelihood$arma$response[1L] <- NA_real_
expect_error(fitted_arma_information(invalid), "Invalid ARMA response")
tr0 <- native_tramoseats_fit(UKgas, "RSA0")
info <- fitted_arma_information(tr0)
expect_equal(info$score, c(-0.0246828065582046, -0.0123368043480222), tolerance = 1e-6)
expect_equal(info$covariance, matrix(c(0.00076418430814282, -3.0071588603097e-08,
  -3.0071588603097e-08, 0.000712306087450398), 2), tolerance = 1e-7)
# The automatic controller can also select a model estimated by that path.
info <- fitted_arma_information(native_tramoseats_fit(AirPassengers, "RSA4"))
expect_equal(info$covariance, matrix(0.00796593918643373), tolerance = 1e-6)
