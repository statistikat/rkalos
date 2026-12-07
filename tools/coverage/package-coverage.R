# Run from the rkalos root with the locked Kalos checkout available.
# covr executes 'code' after R CMD INSTALL and the package tests, before
# collecting counters and cleaning its instrumented objects.
Sys.setenv(RKALOS_SOURCE = normalizePath("."))
coverage <- withCallingHandlers(
  covr::package_coverage(
    type = "tests", quiet = FALSE,
    code = c(
      'script <- file.path(Sys.getenv("RKALOS_SOURCE"), "tools/coverage/run-core-tests.sh")',
      'openmp <- if (rkalos::core_version()$parallel$compiled) "ON" else "OFF"',
      'stopifnot(system2("bash", c(shQuote(script), openmp)) == 0L)'
    )
  ),
  error = function(err) {
    # covr abbreviates subprocess errors, including the failing CTest output.
    if (length(err$output)) writeLines(err$output)
  }
)
cat(sprintf("rkalos line coverage %.2f%%\n", covr::percent_coverage(coverage)))
