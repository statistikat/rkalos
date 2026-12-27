local({
  # The fixed-ar-nearlimit Kalos fixture. Hex literals preserve the input bits
  # across R versions and avoid a decimal parser changing the optimizer path.
  observations <- c(
    0x1.8b33333333333p+7, 0x1.8c670ff6b0774p+7, 0x1.8d51c9360af90p+7, 0x1.90c3f5fbe535ep+7,
    0x1.947b663fa1433p+7, 0x1.97bcc0ecb4122p+7, 0x1.970ca4cdb138cp+7, 0x1.963ae98c21434p+7,
    0x1.939bf349f2f4cp+7, 0x1.91f8868fed880p+7, 0x1.8f2945d29834ap+7, 0x1.8bfb570008c92p+7,
    0x1.8a18061985b3ep+7, 0x1.8978c51ccc417p+7, 0x1.8a239d2efe2aep+7, 0x1.8b5f24a556894p+7,
    0x1.8d10757b2b389p+7, 0x1.8de34fbba70f0p+7, 0x1.8cb5aaed0afb2p+7, 0x1.8abc0590bb841p+7,
    0x1.8879c04e02d78p+7, 0x1.8858ef17408d6p+7, 0x1.868dceb2e02cbp+7, 0x1.85cdde57c48a4p+7,
    0x1.866ef50c625b2p+7, 0x1.88f1471ee22c6p+7, 0x1.8999537ea6460p+7, 0x1.89b1eda946830p+7,
    0x1.88a316ca4a789p+7, 0x1.8a74ed76416e5p+7, 0x1.8b2ceb90d34aep+7, 0x1.8c1a59c6890c4p+7,
    0x1.8a221a4675acap+7, 0x1.88665b6785542p+7, 0x1.862fd15b678f3p+7, 0x1.851eb598bc054p+7,
    0x1.8493263d0a1a0p+7, 0x1.87f98d21de113p+7, 0x1.8927fec655276p+7, 0x1.8a244b9dc0a29p+7,
    0x1.8da0484a60b7ep+7, 0x1.8e23f9145ad28p+7, 0x1.8e6451d1e9425p+7, 0x1.8d093804e3596p+7,
    0x1.8c1b26666904ap+7, 0x1.8913e6a0a657ep+7, 0x1.866249dafcf38p+7, 0x1.86e2913d72f19p+7,
    0x1.8883367ebfbffp+7, 0x1.89305240b016ap+7, 0x1.8b4c4ba79e7dcp+7, 0x1.8fbf7747e1f02p+7,
    0x1.912246ebe4096p+7, 0x1.927f346638dd6p+7, 0x1.923db9dd0e34fp+7, 0x1.92b77849b74c2p+7,
    0x1.90495c00e776ep+7, 0x1.8d04901e8afeap+7, 0x1.8aa2898e37796p+7, 0x1.88bc2feb9112ap+7,
    0x1.87e82b9427530p+7, 0x1.881da838f710cp+7, 0x1.8aea776d25af0p+7, 0x1.8bdb4827e32f9p+7,
    0x1.8f830b00bb567p+7, 0x1.8f8f2b86c06e7p+7, 0x1.8f9a7e7e51080p+7, 0x1.8d66d3fe7f72cp+7,
    0x1.8b14a376ad966p+7, 0x1.893896bb5cfb2p+7, 0x1.899c0057acc2cp+7, 0x1.894b71a0bd461p+7,
    0x1.8a5c3b5d46ef8p+7, 0x1.8c92308690586p+7, 0x1.8e7c4cf6bd1c2p+7, 0x1.8f53fdd90d86cp+7,
    0x1.905aecc373648p+7, 0x1.93c406697266ap+7, 0x1.93ed8822e8f10p+7, 0x1.948d479db17a6p+7,
    0x1.91ea678e8cad1p+7, 0x1.8e2d0873b1688p+7, 0x1.8c699b0bbfb04p+7, 0x1.8ab50de288d27p+7,
    0x1.8afaee744ad2bp+7, 0x1.8ae9b399a722bp+7, 0x1.8eaaa92810cf0p+7, 0x1.9286384b6a11ep+7,
    0x1.95bca328302f2p+7, 0x1.97de14c274da0p+7, 0x1.9a3caebc46234p+7, 0x1.9ae7d0a91e5bep+7,
    0x1.990f675c4c9e8p+7, 0x1.99e12da0d839ap+7, 0x1.97a54d497f7cep+7, 0x1.95784d64dc04dp+7,
    0x1.933ea76bb90acp+7, 0x1.929eac213992ap+7, 0x1.940f02f9763a4p+7, 0x1.9818491d6a5c9p+7,
    0x1.964ebbceab410p+7, 0x1.99f90d275e906p+7, 0x1.9bd2410110a1ep+7, 0x1.9c5e92b4f6fa0p+7,
    0x1.9ad53ee0a5a82p+7, 0x1.99ae16470c02ap+7, 0x1.966dbf28195bfp+7, 0x1.94869e0b364a6p+7,
    0x1.93bd5b78c27d1p+7, 0x1.942d42dcbb2e0p+7, 0x1.93f541130413bp+7, 0x1.976141735beecp+7,
    0x1.99c4be2162b80p+7, 0x1.9c534ba28e243p+7, 0x1.9f863497d2c80p+7, 0x1.9ea4452630790p+7,
    0x1.9cb1c4d7a9590p+7, 0x1.9d5cff592522cp+7, 0x1.9a96b4212fa41p+7, 0x1.99640acfcb50ep+7,
    0x1.9930d8f341c9fp+7, 0x1.995e78e623b5cp+7, 0x1.9d68fa8448a66p+7, 0x1.9fc8ccf21d8f6p+7,
    0x1.a175f269f8950p+7, 0x1.a1f279fe407e0p+7, 0x1.a27e598c15ff0p+7, 0x1.a1be252f6e03ep+7,
    0x1.9f26558dd129ep+7, 0x1.9fd4a8012dd0ap+7, 0x1.9ba426ebf6955p+7, 0x1.98babcc70eec2p+7,
    0x1.98158e65c55d9p+7, 0x1.9ac9defe7dc4ep+7, 0x1.9dd3f9ed40d4cp+7, 0x1.a132bb64e1fb4p+7,
    0x1.a508789c5bad0p+7, 0x1.a7eae11b46428p+7, 0x1.a7a3625308bc5p+7, 0x1.a4d49ffa324e0p+7,
    0x1.a3bb45d10dcf6p+7, 0x1.a143764047548p+7, 0x1.a00e6f2abd8f0p+7, 0x1.9debbefcb7c24p+7,
    0x1.9e80823def044p+7, 0x1.9ebd02b00b878p+7, 0x1.a1c7f0dc8d4c0p+7, 0x1.a3058ca98a546p+7,
    0x1.a51ce6ab985f4p+7, 0x1.a657bbd396526p+7, 0x1.a6070bad35316p+7, 0x1.a48cfb6531632p+7,
    0x1.a2c19911db97ap+7, 0x1.9f9b17cab1a02p+7, 0x1.9d4c68cc9c8bap+7, 0x1.9d0ac99c4a718p+7,
    0x1.981e82b8ae562p+7, 0x1.98551b9bc6608p+7, 0x1.9a87e8d80ae98p+7, 0x1.9db3ead4d951ap+7,
    0x1.9eeee2aba6467p+7, 0x1.a11c7d317cc12p+7, 0x1.a2e5814171020p+7, 0x1.a24fc70b80b3cp+7,
    0x1.a061ddcd7eed9p+7, 0x1.9e8dc80b515e7p+7, 0x1.9b7dc3403cba0p+7, 0x1.99d70384e0f34p+7,
    0x1.986115907b870p+7, 0x1.99a3d875e1ad6p+7, 0x1.9bc4eacc437acp+7, 0x1.9ee4d4cb969bcp+7,
    0x1.a0432bfc9c5c0p+7, 0x1.9fbbb6f70004ap+7, 0x1.9e4563d233eafp+7, 0x1.9d6ff579bbf38p+7,
    0x1.9bbddfd1e2b11p+7, 0x1.9912e01ff5232p+7, 0x1.972674c40bae8p+7, 0x1.9612879ff2986p+7
  )
  series <- ts(observations, start = c(2000L, 1L), frequency = 12L)
  objective <- rkalos::arma_objective_setup(
    series, d = 1L, seasonal_d = 1L,
    ar = c(.9995, NA_real_), ma = NA_real_, seasonal_ma = NA_real_,
    initial = list(ar = c(.9995, 0), ma = 0, seasonal_ma = 0)
  )
  control <- list(max_iterations = 200L, max_evaluations = 4000L,
                  gradient_tolerance = 1e-5, step_tolerance = 1e-10,
                  function_tolerance = 1e-12)
  fit <- rkalos::arma_optimize(objective, control = control)

  # The same near-boundary fit can reach the small-step stall on some
  # numerical providers. Check the criteria for the reported termination.
  converged <- identical(fit$status, "converged_gradient")
  stalled <- identical(fit$status, "stalled")
  gradient_bound <- max(abs(fit$gradient) + fit$gradient_error)
  last <- fit$trace[nrow(fit$trace), ]
  expect_true(converged || stalled,
              info = sprintf("Termination %s, gradient bound %.17g", fit$status, gradient_bound))
  expect_identical(fit$converged, converged)
  expect_identical(fit$success, converged)
  expect_true(is.finite(gradient_bound))
  expect_identical(gradient_bound <= control$gradient_tolerance, converged)
  if (stalled) {
    step_limit <- control$step_tolerance * (1 + max(abs(fit$working_coordinates)))
    change_limit <- control$function_tolerance * (1 + abs(last[["value"]]))
    expect_true(last[["step_norm"]] > 0 && last[["step_norm"]] <= step_limit)
    expect_true(last[["function_change"]] >= 0 && last[["function_change"]] <= change_limit)
  }
  # Evaluate the pinned LM landing from Kalos's fixed-ar-nearlimit fixture
  # with the same provider as the tested fit, using the native test's bounds.
  pinned <- list(ar = c(.9995, -0x1.6422661610949p-4),
                 ma = -0x1.d32c79eb3e61cp-1, seasonal_ma = -0x1.fffffcab406f9p-1)
  reference <- rkalos::arma_objective_setup(
    series, d = 1L, seasonal_d = 1L,
    ar = pinned$ar, ma = pinned$ma, seasonal_ma = pinned$seasonal_ma
  )
  reference <- rkalos::arma_objective(reference)
  expect_identical(reference$status, "available")
  actual_ll <- fit$final$adjusted_log_likelihood
  reference_ll <- reference$adjusted_log_likelihood
  expect_true(abs(actual_ll - reference_ll) < 1e-4,
              info = sprintf("Termination %s, fit %.17g, pinned %.17g",
                             fit$status, actual_ll, reference_ll))
  coefficients <- fit$final$parameters$coefficients
  expect_identical(unname(coefficients$ar[1L]), .9995)
  for (field in names(pinned)) {
    actual <- unname(coefficients[[field]])
    expected <- pinned[[field]]
    expect_true(length(actual) == length(expected) &&
                  all(abs(actual - expected) < 1e-4 * (1 + abs(expected))),
                info = sprintf("%s fit [%s], pinned [%s]", field,
                               paste(format(actual, digits = 17), collapse = ", "),
                               paste(format(expected, digits = 17), collapse = ", ")))
  }
  expect_true(all(diff(fit$trace[, "value"]) <= 0))
  expect_true(fit$evaluations <= 4000L)
})

local({
  # The public example places the optimum closer to one than a difference step.
  y <- ts(100 + sin(seq_len(120) / 3), start = c(2000, 1), frequency = 12)
  objective <- rkalos::arma_objective_setup(y, ar = NA_real_, initial = list(ar = 0.2))
  fit <- rkalos::arma_optimize(objective)
  expect_identical(fit$status, "converged_gradient")
  expect_true(fit$converged && fit$success)
  expect_true(abs(fit$final$parameters$coefficients$ar - 0.9999973335004856) < 1e-12)
  expect_identical(unname(fit$difference_schemes), "analytic_ar1")
  expect_true(abs(fit$gradient) + fit$gradient_error <= fit$control$gradient_tolerance)
  expect_true(fit$final$value < fit$initial$value)
})
