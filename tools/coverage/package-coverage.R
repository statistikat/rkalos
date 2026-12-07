# Run from the rkalos root with the locked Kalos checkout available.
# covr executes 'code' after R CMD INSTALL and the package tests, before
# collecting counters and cleaning its instrumented objects.
Sys.setenv(RKALOS_SOURCE = normalizePath("."))
coverage <- covr::package_coverage(
  type = "tests", quiet = FALSE,
  code = c(
    'script <- file.path(Sys.getenv("RKALOS_SOURCE"), "tools/coverage/run-core-tests.sh")',
    'stopifnot(system2("bash", shQuote(script)) == 0L)'
  )
)
cat(sprintf("rkalos line coverage %.2f%%\n", covr::percent_coverage(coverage)))
