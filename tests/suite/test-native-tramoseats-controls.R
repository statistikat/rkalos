# Reference estimates and components from JDemetra+ 3.9.0. No Java runtime
# is needed to exercise the stock templates, their overrides or batch fits.
close_to <- function(actual, reference, tolerance = 1e-8) {
  expect_true(length(actual) == length(reference) &&
                max(abs(as.numeric(actual) - reference)) < tolerance)
}
air <- AirPassengers
air[c(51, 141)] <- c(550, 1000)
controls <- list(orders = c(0, 1, 1, 0, 1, 1), detection = c(133L, 144L),
                 outliers = data.frame(type = "AO", position = 51L))
recent <- native_tramoseats_fit(air, "rsa4", control = controls)
expect_identical(recent$status, "ok")
expect_identical(recent$model$outliers$position, c(51L, 141L))
expect_identical(recent$model$outliers$autoout, c(FALSE, TRUE))
expect_identical(recent$model$mean_correction, FALSE)
close_to(recent$model$parameters, c(-0.408698531315739, -0.560309739295388))
close_to(recent$model$outliers$coefficient, c(0.863930971349607, 0.663603255079406))
close_to(recent$finalSA[c(1, 43, 51, 144)],
         c(123.809638728074, 193.481453094255, 532.23992109376, 490.862736729889))

# Freezing only outliers leaves the order search and calendar tests active.
fixed <- list(detection = integer(0), outliers = recent$model$outliers[2:1, c("type", "position")])
automatic <- native_tramoseats_fit(air, "RSA4", control = fixed)
expect_identical(automatic$model$outliers$autoout, c(FALSE, FALSE))
expect_identical(automatic$model$outliers$position, c(51L, 141L))
close_to(automatic$model$parameters, c(-0.22781964614862, -0.546009606347226))
close_to(automatic$finalSA[c(1, 43, 51, 144)],
         c(122.871361322923, 195.145161650397, 527.893757452591, 488.126309643737))
request <- list(method = "tramoseats", series = air, template = "RSA4", control = controls)
auto_request <- request
auto_request$control <- fixed
batch <- fit_batch(list(recent = request, automatic = auto_request))
expect_identical(batch$recent$value, recent)
expect_identical(batch$automatic$value, automatic)

# Quarterly TC regressors use the same per-observation decay in the scan,
# final regression and component reconstruction. Manual AO is retained even
# when the search is limited to TC and LS.
custom <- list(tcrate = 0.8, critical_value = 3.9, outlier_types = c("TC", "LS"),
               outliers = data.frame(type = c("TC", "LS", "AO"), position = c(37, 18, 51)))
quarterly <- native_tramoseats_fit(UKgas, "RSA3", control = custom)
expect_identical(quarterly$model$outliers$type, c("LS", "TC", "AO", "LS", "TC"))
expect_identical(quarterly$model$outliers$autoout, c(FALSE, FALSE, FALSE, TRUE, TRUE))
close_to(quarterly$model$outliers$coefficient,
         c(-0.0342980625855042, 0.0393587882986256, -0.0127262417990376,
           0.417125632924441, -0.54271338710743))
close_to(quarterly$finalSA[c(1, 43, 51, 108)],
         c(127.363261481172, 300.561483771441, 266.586696472462, 722.135312725311))
levels <- native_tramoseats_fit(UKgas, "RSA1", control = list(transform = "none"))
expect_identical(nrow(levels$model$outliers), 0L)
close_to(levels$model$parameters, c(-0.999994411442572, 0.00864838704523016))

# RSA5 removes the initial Easter term before scanning a second time.
repeat_scan <- native_tramoseats_fit(AirPassengers, "RSA5", control = list(orders = c(1, 0, 1, 0, 1, 1)))
expect_identical(repeat_scan$model$outliers$position, c(29L, 135L))
close_to(repeat_scan$model$parameters, c(-0.99479582198952, -0.301813290386241, -0.519564540414263))

# A mixed ARMA model needs the final cancellation pass. The second series
# enters the quasi-unit-root test with a cubic regular AR polynomial.
mixed <- native_tramoseats_fit(ldeaths, "RSA3", control = list(orders = c(2, 0, 3, 0, 1, 1)))
close_to(mixed$model$parameters, c(-1.05311406861606, 0.0531333274648452, -0.715270995195948,
                                  -0.533390474526564, 0.26074468183901, -0.81647106406014))
cubic <- native_tramoseats_fit(fdeaths, "RSA3")
close_to(cubic$model$parameters, c(-0.198374380690132, 0.182558252435881, -0.120716729209504,
                                  -0.537530429732933))

# Calendar selection, fixed ARIMA coefficients and deterministic seasonal
# outliers are independent switches. The covariance counts free terms only.
calendar <- native_tramoseats_fit(AirPassengers, "RSA4", control = list(calendar = list(td = "TD3c")))
expect_identical(calendar$model$calendar$trading_days, "td3c")
close_to(calendar$model$calendar$coefficients, c(-0.00392718340663582, 0.00378788069099397,
                                                 0.0382952867692225, 0.0160205291945254))
fully_fixed <- list(orders = c(0, 1, 1, 0, 1, 1), fixed_parameters = c(-0.42, -0.6))
constrained <- native_tramoseats_fit(AirPassengers, "RSAfull", control = fully_fixed)
expect_identical(constrained$model$parameters, fully_fixed$fixed_parameters)
expect_identical(constrained$likelihood$estimated, 4L)
close_to(constrained$finalSA[c(1, 43, 51, 144)],
         c(122.479716534737, 194.512594612315, 227.247994994349, 487.883630779919))
partial <- fully_fixed
partial$fixed_parameters[2] <- NA_real_
mixed_fixed <- native_tramoseats_fit(AirPassengers, "RSA1", control = partial)
close_to(mixed_fixed$model$parameters, c(-0.42, -0.555303437284215))
expect_identical(mixed_fixed$likelihood$estimated, 2L)
so <- native_tramoseats_fit(AirPassengers, "RSA3",
                            control = list(outliers = data.frame(type = "SO", position = 37)))
close_to(so$model$outliers$coefficient, -0.0243448864276356)
close_to(so$finalSA[c(1, 43, 51, 144)],
         c(124.501613163888, 193.497843410031, 227.715969981566, 490.469875562685))
unbiased <- native_tramoseats_fit(AirPassengers, "RSA1", control = list(seats = list(bias = FALSE)))
close_to(unbiased$finalSA[c(1, 43, 51, 144)],
         c(122.714286049028, 191.878530429917, 225.506660001403, 486.19869876609))

# User regressors cover a year before and two years after AirPassengers.
# These coefficients and covariance diagonals are from a single joint fit.
i <- seq_len(180)
x <- cbind(sine = sin(i * 1.14), cos = cos(i * 1.27))
fit_users <- function(template, columns = x)
  native_tramoseats_fit(AirPassengers, template, backcast = 12L, forecast = 24L,
                        control = list(regressors = columns))
u0 <- fit_users("RSA0")
expect_identical(names(u0$model$regressor_coefficients), colnames(x))
close_to(u0$model$regressor_coefficients, c(0.116230288091266, 0.0934288768324708))
close_to(diag(u0$regression_covariance), c(0.419048606509638, 1.29049187946689, 0.438000352700401))
u4 <- fit_users("RSA4")
close_to(u4$model$regressor_coefficients, c(-0.00327975389195565, 0.00166184371888142))
close_to(diag(u4$regression_covariance), c(8.64914560848116e-06, 5.38704081919346e-06,
  2.2778894291065e-07, 0.000136866202571803, 4.5220479562384e-05, 0.00036281201069157,
  0.000356890481817167), tolerance = 1e-10)
expect_error(fit_users("RSA3", x[-1, ]), "backcasts")

# The promotion regressor changes the level/log decision. Joint rejection
# of the two leading columns must retain the promo's allocation and name.
# Replay the exact input used by JDemetra+ 3.9.0 (set.seed(419), rnorm(180)
# on R 4.5.2 arm64 macOS). Last-bit differences in regenerated normal draws
# can move the optimized adjustment by more than the absolute tolerance.
source("helpers/fixtures.R", local = TRUE)
promotion <- read_numeric_fixture("helpers/tramo-promo.csv", c("promo", "sa"))
promo <- promotion$promo
promoted <- AirPassengers + 15 * promo[13:156]
selection <- list(regressors = cbind(x, promo = promo), unallocated = c(FALSE, FALSE, TRUE),
                  calendar = list(tested_td = 2L, test = "Joint_F"))
with_promo <- native_tramoseats_fit(promoted, "RSA1", backcast = 12L, forecast = 24L,
                                    control = selection)
expect_false(with_promo$model$log)
expect_identical(names(with_promo$model$regressor_coefficients), "promo")
close_to(with_promo$model$regressor_coefficients, 15.7509433839439)
expect_identical(with_promo$model$outliers$position, 135L)
promo_only <- native_tramoseats_fit(promoted, "RSA1", backcast = 12L, forecast = 24L,
    control = list(regressors = cbind(promo = promo), unallocated = TRUE))
expect_identical(with_promo$finalSA, promo_only$finalSA)
promo_error <- max(abs(as.numeric(with_promo$finalSA) - promotion$sa[13:156]))
expect_true(promo_error < 1e-8, info = sprintf("Maximum promotion adjustment error %.12g", promo_error))
adjusted <- native_tramoseats_fit(UKgas, "RSA3", control = list(calendar = list(adjust = "LeapYear")))
close_to(adjusted$finalSA[c(1, 43, 51, 108)],
         c(126.623740438542, 305.879519318615, 267.798022825384, 720.734366668902))
close_to(adjusted$finalSA * adjusted$finalSeasonal, as.numeric(UKgas))

# The fitted stationary seasonal MA is inadmissible for decomposition.
# The SEATS approximation exchanges it for a seasonal AR and refits.
stock <- native_tramoseats_fit(ldeaths, "RSA3", control = list(calendar = list(stock_day = 3L)))
expect_identical(stock$status, "ok")
expect_true(stock$model_changed)
expect_true(stock$model_approximated)
expect_false(stock$noisy_model_used)
expect_identical(unname(stock$model$orders[c("bp", "bq")]), c(0L, 1L))
expect_identical(c(stock$effective_model$bp, stock$effective_model$bq), c(1L, 0L))
expect_identical(length(stock$effective_model$bphi), 1L)
expect_identical(stock$effective_model$btheta, numeric())
close_to(stock$finalSA[c(1, 43, 51, 72)],
         c(2284.93236194343, 1951.06928377492, 2036.88337807201, 1909.06629047038))

# The estimation period changes the fitted ARMA parameters and dates of
# the residuals. SEATS and forecasts still use the full series.
span <- native_tramoseats_fit(AirPassengers, "RSA3", forecast = 12L,
                               control = list(estimation = c(13L, 132L)))
close_to(span$model$parameters, c(-0.312700602132073, -0.442748881834328))
expect_identical(span$model$outliers$position, 29L)
expect_equal(start(span$residuals$tsres), c(1951, 2))
expect_equal(end(span$residuals$tsres), c(1959, 12))
expect_equal(tsp(span$finalSA), tsp(AirPassengers))
close_to(span$finalSA[c(1, 43, 51, 144)],
         c(123.989818342484, 194.534055458289, 226.469308609229, 490.845411767523))
close_to(span$series_forecast_stdev[1:3], c(16.2502987988332, 18.5935849675782, 23.8350974757825))
span_q <- native_tramoseats_fit(UKgas, "RSA5", control = list(estimation = c(5, 104)))
close_to(span_q$model$parameters, 0.162344847233262)
close_to(span_q$finalSA[c(1, 43, 51, 108)],
         c(126.98983487271, 305.632627902645, 267.705700467336, 719.91787052612))

# Removing and then restoring a fixed mean by a log-scale round trip used
# to perturb this stationary model at the fifth decimal place.
drift <- native_tramoseats_fit(AirPassengers, "RSA1",
  control = list(orders = c(1, 0, 0, 0, 0, 1), fixed_mean = 0.2))
expect_identical(drift$model$fixed_mean, 0.2)
close_to(drift$finalSA[c(1, 43, 51, 144)],
         c(125.880588473786, 210.574767118489, 219.556612524479, 484.027128114819))

# The benchmark comparison precedes the second under-differencing tests.
benchmark <- native_tramoseats_fit(ldeaths, "RSA3", control = list(ami_compare = TRUE))
close_to(benchmark$finalSA[c(1, 43, 51, 72)],
         c(2147.27396333484, 1961.7024122958, 2006.06317235975, 1595.12245924892))

partial <- native_tramoseats_fit(AirPassengers, "RSA3",
  control = list(calendar = list(td = "TD3", test = "None", fixed_td = c(NA_real_, -0.01))))
expect_identical(partial$model$calendar$fixed, c(FALSE, TRUE))
expect_identical(dim(partial$regression_covariance), c(1L, 1L))
close_to(partial$model$calendar$coefficients, c(-0.00110736000353234, -0.01))
close_to(partial$series_forecast_stdev[1:3], c(17.4925305242448, 18.8205077783897, 23.386636524897))
fixed_cal <- list(td = "WorkingDays", lp = "LeapYear", test = "None", fixed_td = 0.02,
                  fixed_lp = 0.04, easter = "Standard", easter_test = FALSE, fixed_easter = 0.1)
for (item in list(list(ldeaths, "RSA3", -0.582366841150531),
                  list(UKgas, "RSA0", c(-0.999954468493457, 0.00832028387234263)))) {
  model <- native_tramoseats_fit(item[[1L]], item[[2L]], control = list(calendar = fixed_cal))
  expect_identical(model$model$calendar$fixed, rep(TRUE, 3L))
  close_to(model$model$parameters, item[[3L]])
}

for (bad in list(list(orders = c(1, 0, 1)), list(detection = c(80, 2)), list(tcrate = 1),
                 list(estimation = c(0, 132)), list(estimation = c(13, 35)), list(fixed_mean = Inf),
                 list(fixed_parameters = 1), list(seats = list(ma_boundary = 1.1)),
                 list(calendar = list(td = "Bad")), list(calendar = list(duration = 0)),
                 list(calendar = list(td = "TD4", fixed_td = c(0.1, 0.2))),
                 list(calendar = list(fixed_easter = Inf)),
                 list(calendar = list(stock_day = 32L)), list(calendar = list(criterion = "Invalid")),
                 list(calendar = list(tested_td = 2), regressors = x[, 1, drop = FALSE]),
                 list(outlier_types = "UNKNOWN"), list(critical_value = -2), list(mean = NA),
                 list(outliers = data.frame(type = "AO", position = c(4, 4))),
                 list(outliers = data.frame(type = "TC", position = 145)))) {
  expect_error(native_tramoseats_fit(air, "RSA3", control = bad))
}

# A non-default estimator must be preserved through template dispatch.
kalman <- native_tramoseats_fit(AirPassengers, "RSA0",
  control = list(seats = list(algorithm = "KalmanSmoother")))
close_to(kalman$finalSA[c(1, 43, 51, 144)],
         c(125.041381385253, 196.890547173525, 224.245124769869, 488.754932469809))
