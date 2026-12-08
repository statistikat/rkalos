if (requireNamespace("tinytest", quietly = TRUE)) {
  # Stage the test inputs in a writable directory, including when rerunning
  # the suite from a read-only installation made with --install-tests.
  work <- tempfile("rkalos-tests-")
  dir.create(work)
  stopifnot(file.copy("suite", work, recursive = TRUE))
  suite <- file.path(work, "suite")
  boundary <- system.file("tinytest", "test-package-boundary.R",
                          package = "rkalos", mustWork = TRUE)
  stopifnot(file.copy(boundary, suite))
  utils::untar("fixtures.tar.xz", exdir = suite)
  # Restore large CSVs from column-wise text without parsing or rounding
  # any values. The binary connection keeps the captured LF bytes on Windows.
  packed <- list.files(suite, pattern = "[.]csv[.]columns$", recursive = TRUE,
                       full.names = TRUE)
  for (path in packed) {
    columns <- strsplit(readLines(path), ",", fixed = TRUE)
    target <- file(sub("[.]columns$", "", path), "wb")
    tryCatch(writeLines(do.call(paste, c(columns, sep = ",")), target, useBytes = TRUE),
             finally = close(target))
    unlink(path)
  }
  checksums <- read.table(file.path(suite, "fixture-checksums.txt"), colClasses = "character")
  stopifnot(identical(unname(tools::md5sum(file.path(suite, checksums$V2))), checksums$V1))
  tinytest::test_package("rkalos", testdir = suite, verbose = 1)
  unlink(work, recursive = TRUE)
}
