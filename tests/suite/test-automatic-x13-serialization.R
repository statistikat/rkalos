# Automatic X-13 builds decision payloads before allocating their parent
# lists. Force collections during construction, while those lists are live.
local({
  request <- list(
    series = AirPassengers,
    transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = .97, ub2 = .88, cancel = .1,
                    precision = 1e-7, models_count = 5L, max_p = 2L, max_q = 2L,
                    max_bp = 1L, max_bq = 1L, balanced = FALSE, mixed = TRUE,
                    accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c("AO", "LS", "TC"), max_round = 30L,
                    max_outliers = 30L, tcrate = .7),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = .14286,
               ljung_box_limit = .95, check_mu = TRUE, accept_airline = FALSE,
               ur_limit = .95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1))

  under_gc <- function(expr, step = 96L) {
    previous <- gctorture2(step)
    on.exit(gctorture2(previous))
    force(expr)
  }
  bytes <- function(x) serialize(x, NULL, version = 3L)

  # The restricted fit echoes its sigma policy even when a guard refuses
  # the fit. Use the raw entry to also cover an explicitly absent policy.
  fixed <- getFromNamespace(".native_x13_fit", "rkalos")
  refused <- function(sigma) {
    fixed(as.numeric(AirPassengers), list(), FALSE, 12L, 1L, rep("stable", 12L),
          0L, sigma, 1.5, 2.5, "jdplus", "additive", 0L, 0L)
  }
  for (policy in list("accurate", "legacy", NULL)) {
    record <- under_gc(refused(policy), 4L)
    expect_identical(record$sigma_set, !is.null(policy))
    expect_identical(record$sigma, policy)
  }

  scaled <- request
  scaled$series <- 2 * AirPassengers
  reference <- do.call(native_x13_fit_automatic, request)
  other <- do.call(native_x13_fit_automatic, scaled)
  expect_identical(reference$status, "available")
  expect_identical(other$status, "available")

  # Verify that this input exercises both levels of optional payloads.
  chain <- reference$chain
  names(chain) <- vapply(chain, "[[", "", "stage")
  expect_true(chain$transformation$transformation$log_chosen)
  expect_identical(chain$transformation$refine, NULL)
  diff <- chain$round1.refine$refine$differencing
  expect_identical(diff$d, 1L)
  expect_identical(diff$seasonal_d, 1L)
  expect_true(is.finite(diff$t_mean))

  # A recycled list can contain a self-reference. Check its structure
  # against the ordinary fit before asking serialize() to traverse it.
  matches <- function(x, expected) {
    identical(x, expected) && identical(bytes(x), bytes(expected))
  }
  scalar <- under_gc(do.call(native_x13_fit_automatic, request))
  gc()
  ok <- matches(scalar, reference)
  expect_true(ok, info = "automatic decision payloads survive GC")

  # Only enter the batch serializer after checking the scalar serializer
  # it shares. Traversing corrupt records again can overflow R's stack.
  if (ok) {
    job <- function(x) c(list(method = "x13_automatic"), x)
    jobs <- list(air = job(request), scaled = job(scaled))
    batch <- under_gc(fit_batch(jobs))
    gc()
    expect_identical(batch$air$status, "success")
    expect_identical(batch$scaled$status, "success")
    expect_true(matches(batch$air$value, reference))
    expect_true(matches(batch$scaled$value, other))
  }
})
