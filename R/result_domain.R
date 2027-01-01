# R-only result formatting, migrated from Persephone 8450d6e R/result_schema.R.
native_result_domain <- function(series) {
  if (is.null(series)) return(NULL)
  if (!stats::is.ts(series)) stop("A normalized series must have a time domain.", call. = FALSE)
  list(start = stats::start(series), end = stats::end(series),
       frequency = stats::frequency(series), length = length(series),
       missing = is.na(series))
}

# The native result tables contain whole, regular months or quarters. For
# these short calendar spans the default ts.eps allows the roundoff in the
# end date, so stats::ts() would neither resize the vector nor change its
# frequency. Keep its arithmetic and attribute order for serialization.
.native_result_ts <- function(data, start, frequency) {
  if (is.object(data) || !is.numeric(data) || !is.null(dim(data)) || !length(data) ||
      is.object(start) || !is.numeric(start) || length(start) != 2L ||
      !all(is.finite(start)) || abs(start[1L]) > 10000 ||
      !is.null(attributes(frequency)) || !is.numeric(frequency) ||
      length(frequency) != 1L || !frequency %in% c(4, 12) ||
      start[2L] < 1 || start[2L] > frequency ||
      !identical(getOption("ts.eps"), 1e-5))
    return(stats::ts(data, start = start, frequency = frequency))

  start <- as.numeric(start)
  first <- start[1L] + (start[2L] - 1) / frequency
  attr(data, "tsp") <- c(first, first + (length(data) - 1) / frequency, frequency)
  attr(data, "class") <- "ts"
  data
}

