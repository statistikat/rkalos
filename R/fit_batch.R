#' Fit independent native seasonal adjustment requests in a batch
#'
#' @param requests List of requests, each with a string `method` and named
#'   arguments for the matching scalar entry point. Supported methods are
#'   `"x13_estimated"` ([native_x13_estimated_fit()]), `"x13_automatic"`
#'   ([native_x13_fit_automatic()]) and `"tramoseats"` ([native_tramoseats_fit()]).
#' @return Named or unnamed list in input order. Each entry contains
#'   `status` ("success", "refused" or "error"), `value` (the ordinary fit
#'   including a numerical refusal, or NULL) and `error` (a message if the
#'   request raised an error, otherwise NULL).
#' @details Kalos schedules independent stock fits with the configured
#'   `KALOS_NUM_THREADS` and uses one BLAS thread while fitting. External
#'   regressors and fixed-order controls retain their scalar estimation path.
#' @md
#' @examples
#' jobs <- list(air = list(method = "tramoseats", series = AirPassengers))
#' fit_batch(jobs)$air$value$status
#' @export
fit_batch <- function(requests) {
  if (!is.list(requests) || is.data.frame(requests)) stop("requests must be a list.")
  methods <- list(x13_estimated = native_x13_estimated_fit_product,
                  x13_automatic = native_x13_fit_automatic_product,
                  tramoseats = native_tramoseats_fit_product)
  outcome <- function(value) {
    status <- if (value$status %in% c("available", "ok")) "success" else "refused"
    list(status = status, value = value, error = NULL)
  }
  failure <- function(e) list(status = "error", value = NULL, error = conditionMessage(e))
  prepare <- function(request) {
    if (!is.list(request) || is.data.frame(request) || is.null(names(request)) ||
        anyNA(names(request)) || any(!nzchar(names(request))) || anyDuplicated(names(request)) ||
        !is.character(request[["method"]]) || length(request[["method"]]) != 1L ||
        !request[["method"]] %in% names(methods) || "defer" %in% names(request))
      stop("Each request needs a supported method and uniquely named fit arguments.")
    method <- methods[[request[["method"]]]]
    request$method <- NULL
    if (!all(names(request) %in% names(formals(method)))) stop("Unknown fit argument.")
    fit <- do.call(method, c(request, list(defer = TRUE)))
    if (is.null(fit$task)) outcome(fit) else fit
  }
  results <- lapply(requests, function(request) tryCatch(prepare(request), error = failure))
  queued <- which(vapply(results, function(x) !is.null(x$task), logical(1)))
  if (length(queued)) {
    raw <- .native_fit_batch(lapply(results[queued], "[[", "task"))
    for (j in seq_along(queued)) {
      i <- queued[j]
      results[[i]] <- if (is.null(raw[[j]]$error)) {
        tryCatch(outcome(results[[i]]$finish(raw[[j]]$value)), error = failure)
      } else list(status = "error", value = NULL, error = raw[[j]]$error)
    }
  }
  results
}
