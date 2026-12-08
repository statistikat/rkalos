source("helpers/fixtures.R", local = TRUE)
# The seasonal profile requires the robust factorization of the Burman
# error-variance filter. Check the delivered components against the JVM capture.
capture <- readLines("fixtures/native/seats-wk-factorizer-tiers/wk-x86_64.txt")
tokens <- function(rows) strsplit(rows, " ", fixed = TRUE)
input <- tokens(capture[startsWith(capture, "input ")])[[1L]]
series <- ts(fixture_hex_doubles(input[-seq_len(4L)]), start = as.integer(input[2:3]),
             frequency = 12)
blocks <- split(capture, cumsum(startsWith(capture, "== spec ")))
expect_identical(length(blocks), 3L)
for (block in blocks[-1L]) {
  template <- sub("^== spec ", "", block[1L])
  fit <- rkalos::native_tramoseats_fit(series, template)
  expect_identical(fit$status, "ok", info = template)
  for (kind in c("wk", "merged")) {
    table <- if (kind == "wk") fit$final else fit$merged
    rows <- tokens(block[startsWith(block, paste0(kind, " "))])
    expect_identical(length(rows), if (kind == "wk") 19L else 10L)
    for (row in rows) {
      label <- paste(template, kind, row[2L], row[3L])
      idx <- which(table$component == row[2L] & table$information == row[3L])
      expect_identical(length(idx), 1L, info = label)
      value <- table$values[[idx]]
      expect_identical(as.integer(start(value)), as.integer(row[4:5]), info = label)
      expect_identical(length(value), as.integer(row[6L]), info = label)
      expect_identical(as.numeric(value), fixture_hex_doubles(row[-seq_len(6L)]), info = label)
    }
  }
}
