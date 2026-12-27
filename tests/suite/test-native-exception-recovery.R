# The generated Rcpp entry points have distinct handlers for Rcpp::stop and
# std::exception. With a binary Rcpp and a GCC build on macOS, demangling
# either exception across C++ runtimes could abort R before tryCatch ran.
domain <- getFromNamespace(".native_time_domain", "rkalos")
regression <- getFromNamespace(".native_external_regarima", "rkalos")
for (i in seq_len(3L)) {
  bad_design <- tryCatch(
    regression(seq_len(24L), matrix(0, 24L, 1L), c(0L, 0L), 12L, 0L, 0L),
    error = identity
  )
  expect_inherits(bad_design, "C++Error")
  expect_identical(conditionMessage(bad_design), "Invalid RegARIMA design, period or horizon.")

  bad_year <- tryCatch(domain(2001.5, 1, 12, 24), error = identity)
  expect_inherits(bad_year, "C++Error")
  expect_identical(conditionMessage(bad_year), "year must be a finite exact integer")

  # A subsequent successful call must still work in the same R session.
  expect_identical(domain(2001, 1, 12, 24)$end, c(2002, 12))
}
