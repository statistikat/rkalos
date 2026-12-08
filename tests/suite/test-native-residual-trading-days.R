# M7 (item 27 cutover gap): the residual trading-day F-tests at the R
# boundary. The BIT-claim layering is the honest line, in two halves.
# (1) The primitive native_residual_trading_days_tests() is replayed BIT-EXACT
# against the 24-case double-JVM dashboard oracle
# (fixtures/native/residual-trading-days/public-x86_64.txt, synced through
# tools/sync-core.py; the kalos C++ tier replays the same panel in
# tests/test_residual_trading_days.cpp, 192 doubles) on each case's own
# bit-frozen component series: every case feeds the fixture's embedded sa and
# i domains and observations — the inputs are bit-defined, so all four public
# names are compared as raw binary64 words, the convention of the native pin
# tests. The oracle was captured under the bridge flag profile (capture-domain
# note). The primitive's input convention is unchanged by the attach's
# reference-parity switch below: it tests exactly the series it is handed
# (the oracle panel's own inputs are on the working scale, so its log-template
# cases are frozen working-scale series). (2) The PRODUCT fit routes surface
# diagnostics[["td.ftest.sa"]] / diagnostics[["td.ftest.i"]] on the reference's
# OWN input series — the input convention of the JVM's GenericSaTests, the
# machine behind the reference field (Persephone's M7 root cause, dossier
# tmp_opencode/m7-c-persephone/td-ftest-classification-2026-11-24.md: the F
# statistic is linear-scale invariant but NOT log-invariant; input-series
# correction per the m31/m32 defect fix of 2026-11-29, dossier
# tmp_opencode/m31-tdftest/m31-tdftest-REPORT.md: X13Diagnostics.of() wires
# TsData.fitToDomain(X11Results.getD11()/getD13(), x11.getActualDomain()) into
# the lsa/lirr that residualTradingDaysTests().saTest(false)/irrTest(false)
# test — X-11's RAW final tables WITHOUT the fitted-outlier fold-back the
# delivered finalSA/finalIrregular carry). The X-13 routes therefore feed
# log() of the observation-span slice of the fit's results$d11/results$d13
# (the .x13_td_components helper, calendar-anchored via the effective_backcast
# echo) when the fit's preadjustment log flag is set — additive fits stay on
# the delivered levels — and the SEATS route feeds the initial decomposition's
# working-scale Value rows (GenericSaTests reads exactly those fields). On
# outlier-free fits (rsa0/rsa1/rsa3, every existing parity pin) the slice IS
# the delivered finals bit for bit — pinned structurally below, so the swap is
# a zero-delta by construction there; rsa2c's automatic AO(1951-05-01), folded
# into observation 29 of both delivered finals and nowhere else, is the
# discriminating template. Their component series are products of qualified but
# tolerance-qualified compositions (estimation decisions, filters and
# extraction chains pinned at bands, not bit-frozen like this fixture's
# inputs), so NO fixture-bit claim is made for product-fit scalars — the route
# wiring is pinned identical (bit-identical doubles) to applying the primitive
# to the same independent re-execution of the route's selection, plus
# finiteness, consistency, and reference-parity pins against the dossier's
# MEASURED live JVM values (measurements from the classified root cause, not
# fixtures; the rkalos suite is Java-free). The pinned capture option is
# flast = 0: -all and -last share one fit.
source("helpers/fixtures.R", local = TRUE)
local({
  # (1) The bit-exact primitive replay: all 24 cases, all four names.
  primitive <- getFromNamespace('native_residual_trading_days_tests', 'rkalos')
  tokens <- function(line) strsplit(line, " ", fixed = TRUE)[[1L]]
  panel <- fixture_named_rsa0_cases('fixtures/native/residual-trading-days/public-x86_64.txt')
  expect_identical(length(panel), 24L, info = '24-case oracle panel complete')
  words <- 0L
  for (id in names(panel)) {
    block <- panel[[id]]
    line <- function(prefix) tokens(block[startsWith(block, paste0(prefix, " "))])
    # Each component domain: year, one-based month and the monthly frequency,
    # followed by the bit-frozen observations of that component. The
    # parameters/likelihood/coefficients witness lines are never fed back.
    component <- function(tag) {
      at <- which(startsWith(block, paste0("domain ", tag, " ")))
      stopifnot(length(at) == 1L)
      domain <- tokens(block[at])
      observations <- tokens(block[at + 1L])
      stopifnot(observations[1L] == "observations")
      list(year = as.integer(domain[3L]), month = as.integer(domain[4L]),
           frequency = as.integer(domain[5L]), values = fixture_hex_doubles(observations[-1L]))
    }
    sa <- component("sa"); ir <- component("i")
    expect_identical(c(sa$year, sa$month, sa$frequency, ir$year, ir$month, ir$frequency),
      c(ir$year, ir$month, 12L, ir$year, ir$month, 12L), info = paste(id, 'shared monthly domain'))
    res <- primitive(sa$values, ir$values, sa$year, sa$month)
    expect_identical(names(res), c('td-sa-all', 'td-sa-last', 'td-i-all', 'td-i-last'),
      info = paste(id, 'four public names'))
    for (name in names(res)) {
      reference <- line(name)
      expect_identical(names(res[[name]]), c('value', 'pvalue'), info = paste(id, name, 'shape'))
      expect_identical(writeBin(c(res[[name]]$value, res[[name]]$pvalue), raw()),
        writeBin(fixture_hex_doubles(reference[2:3]), raw()), info = paste(id, name, 'bit'))
      words <- words + 2L
    }
    # flast = 0: the JVM publishes the one fit under both names of a component.
    expect_identical(res[['td-sa-last']], res[['td-sa-all']], info = paste(id, 'sa -last = -all'))
    expect_identical(res[['td-i-last']], res[['td-i-all']], info = paste(id, 'i -last = -all'))
  }
  expect_identical(words, 192L, info = 'all 192 oracle doubles replayed bit-exact')
  # The primitive rides the capability surface.
  caps <- rkalos::capabilities()
  expect_true('residual_trading_days_tests' %in% caps$primitives)
  expect_identical(caps$td_tests$fields, c('td.ftest.sa', 'td.ftest.i'))
  expect_identical(caps$td_tests$names, c('td-sa-all', 'td-sa-last', 'td-i-all', 'td-i-last'))
  # Fail-closed guards (never a fallback): at or below the eight-observation
  # degrees-of-freedom bound, non-finite data, and an invalid month.
  expect_error(primitive(rep(1, 8), rep(1, 8), 1949, 1), 'degrees of freedom')
  expect_error(primitive(c(1, NA_real_), c(1, 2), 1949, 1), 'finite')
  expect_error(primitive(as.numeric(AirPassengers), as.numeric(AirPassengers),
                         1949, 13), 'monthly domain')
})
local({
  # (2) Product-route wiring: the attached pair equals the primitive applied
  # to the components the route selects under the reference convention — the
  # observation-span RAW D11/D13 slice (log()ed for X-13 fits whose
  # preadjustment log flag is set, kept on the delivered levels for additive
  # X-13 fits), the initial decomposition's Value rows for SEATS. On the
  # outlier-free fits exercised here the slice is additionally pinned
  # IDENTICAL to the delivered finals, so these routes' pre-9041 words carry
  # over unchanged by construction. Bit-exactness of the
  # scalars against the fixture is NOT claimed here: the product composition
  # inputs (the fitted decomposition) are tolerance-qualified, not the
  # bit-frozen series this fixture embeds — only the wiring is pinned,
  # against this test's own independent re-execution of the selection.
  primitive <- getFromNamespace('native_residual_trading_days_tests', 'rkalos')
  td_components <- getFromNamespace('.x13_td_components', 'rkalos')
  air <- AirPassengers
  initial_pick <- function(fit, component) {
    rows <- fit$initial[fit$initial$information == 'Value' &
                          fit$initial$component == component, , drop = FALSE]
    stopifnot(nrow(rows) == 1L)
    list(values = rows$values[[1L]], start = c(rows$start_year[1L], rows$start_month[1L]))
  }
  check_route <- function(fit, label, scale, calendar_free = TRUE) {
    expect_identical(names(fit$diagnostics), c('combined_seasonality', 'td.ftest.sa', 'td.ftest.i'),
      info = paste(label, 'fields attached'))
    if (scale == 'initial') {
      sa <- initial_pick(fit, 'SeasonallyAdjusted')
      ir <- initial_pick(fit, 'Irregular')
      expect_identical(sa$start, ir$start, info = paste(label, 'shared initial domain start'))
      start <- sa$start
      components <- list(sa = sa$values, irregular = ir$values)
    } else {
      start <- as.integer(stats::start(fit$finalSA))
      td <- td_components(fit)
      stopifnot(!is.null(td)) # the reference-convention selection must exist here
      components <- if (scale == 'log')
        list(sa = log(td$sa), irregular = log(td$irregular))
      else list(sa = td$sa, irregular = td$irregular)
      if (calendar_free) {
        # Zero-delta-by-construction structural pin: on an outlier-free fit the
        # observation-span RAW D11/D13 slice IS the delivered component, bit
        # for bit (nothing folds back), so the reference convention and the
        # pre-9041 delivered-input convention feed the primitive the identical
        # doubles and every pre-existing word on these routes carries over.
        expect_identical(td$sa, as.numeric(fit$finalSA),
          info = paste(label, 'd11 slice identical to finalSA (no outlier fold)'))
        expect_identical(td$irregular, as.numeric(fit$finalIrregular),
          info = paste(label, 'd13 slice identical to finalIrregular (no outlier fold)'))
      }
    }
    expect_identical(as.integer(start), as.integer(stats::start(air)),
      info = paste(label, 'component domain'))
    expected <- primitive(components$sa, components$irregular,
                          as.integer(start[1L]), as.integer(start[2L]))
    for (pair in list(c('td.ftest.sa', 'td-sa-all'), c('td.ftest.i', 'td-i-all'))) {
      attached <- fit$diagnostics[[pair[1L]]]
      reference <- expected[[pair[2L]]]
      expect_identical(attached[c('value', 'pvalue')], reference,
        info = paste(label, pair[1L], 'wiring identical'))
      expect_true(is.finite(attached$value) && attached$value >= 0 &&
                    is.finite(attached$pvalue) && attached$pvalue >= 0 && attached$pvalue <= 1,
        info = paste(label, pair[1L], 'finite and consistent'))
    }
  }
  x13 <- rkalos::native_x13_estimated_fit(air, 'RSA0')
  expect_identical(x13$status, 'available')
  expect_false(isTRUE(x13$preadjustment$log))
  check_route(x13, 'x13_estimated_rsa0', 'levels')  # additive: the selection is unchanged
  full <- rkalos::native_tramoseats_fit(air, 'RSAfull')
  expect_identical(full$status, 'ok')
  check_route(full, 'tramoseats_rsafull', 'initial')
  restricted <- rkalos::native_x13_fit(air, seasonal = rep('s3x5', 12L), trend_length = 13L)
  expect_identical(restricted$status, 'available')
  expect_false(isTRUE(restricted$preadjustment$log))
  check_route(restricted, 'x13_restricted', 'levels')
  # The log-transform half of the attach convention, restricted route: with
  # the fit's preadjustment log flag set the attach tests log(finalSA /
  # finalIrregular) — the delivered levels are the back-transformed
  # working-scale components, so this check pins the transform-aware selection
  # bit for bit on both names.
  restricted_log <- rkalos::native_x13_fit(air, log = TRUE, seasonal = rep('s3x5', 12L),
                                           trend_length = 13L)
  expect_identical(restricted_log$status, 'available')
  expect_true(isTRUE(restricted_log$preadjustment$log))
  check_route(restricted_log, 'x13_restricted_log', 'log')
  # The automatic route on the dossier's RSA3 request — the template the
  # product's default maps to, effective mode multiplicative (the request is
  # the pinned auto-decode table Persephone's native backend sends: transform
  # aicc -2, the pinned automodel/AMI/regression module states, AO-LS-TC
  # outlier detection, sigma legacy 1.5-2.5, no horizons).
  rsa3 <- rkalos::native_x13_fit_automatic(series = air,
    transform = list(aicc = -2),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = 1 / 1.0309278350515465,
      ub2 = 1 / 1.1363636363636365, cancel = 0.1, precision = 1e-7, models_count = 5L,
      max_p = 2L, max_q = 2L, max_bp = 1L, max_bq = 1L, balanced = FALSE, mixed = TRUE,
      accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = TRUE, types = c('AO', 'LS', 'TC'), span = NULL,
      max_round = 30L, max_outliers = 30L, tcrate = 0.7),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0, reduce_va = 0.14286,
      ljung_box_limit = 0.95, check_mu = TRUE, accept_airline = FALSE, ur_limit = 0.95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1),
    lower_sigma = 1.5, upper_sigma = 2.5, msr_policy = 'jdplus', mode = 'additive',
    backcast = 0L, forecast = 0L)
  expect_identical(rsa3$status, 'available')
  expect_identical(rsa3$mode_effective, 'multiplicative')
  expect_true(isTRUE(rsa3$preadjustment$log))
  check_route(rsa3, 'x13_automatic_rsa3', 'log')
  # Reference-parity pins against the live JVM values MEASURED by the
  # classified root cause (dossier tmp_opencode/m7-c-persephone/
  # td-ftest-classification-2026-11-24.md, rjd3 3.9.0 / JDK 21 captures):
  # these are measurements from that classification, not fixtures — the
  # rkalos suite stays Java-free, so no live run happens here; the native
  # fits reproduce them within the documented input tolerance. X-13: the
  # tolerance-qualified automatic-rsa3 components landed at rel 1e-12 on
  # capture; 1e-6 (scaled) already covers the documented amplification with
  # orders to spare. SEATS: the initial rows are tolerance-BANDED series
  # (~1e-11 against the live stochastic block) that the test amplifies
  # ~1000-fold into F (~1e-8) — the dossier's BY-CONSTRUCTION tolerance
  # 2e-8 * (1 + |ref|) against the measured rel 3.05e-08 (sa) / 6.6e-10 (i)
  # is the tested expectation, stated here rather than a false bit claim.
  within <- function(attached, value, label, tol = 1e-6)
    expect_true(abs(attached$value - value) <= tol * (1 + abs(value)),
                info = paste(label, 'reference parity with the dossier-measured live value'))
  within(rsa3$diagnostics$td.ftest.sa, 2.91929946792, 'x13_automatic_rsa3 td-sa-all')
  within(rsa3$diagnostics$td.ftest.i, 2.61868801941, 'x13_automatic_rsa3 td-i-all')
  expect_true(abs(rsa3$diagnostics$td.ftest.sa$pvalue - 0.0103902093362) <=
                1e-6 * (1 + 0.0103902093362),
              info = 'x13_automatic_rsa3 pvalue parity with the dossier-measured live value')
  within(full$diagnostics$td.ftest.sa, 1.57867658409, 'tramoseats_rsafull td-sa-all', tol = 2e-8)
  within(full$diagnostics$td.ftest.i, 1.93578513503, 'tramoseats_rsafull td-i-all', tol = 2e-8)
  # Structural pin, estimated rsa1 (identity class): the RSA1 product fit is a
  # JVM-parity carrier in the cross-backend lane; the zero-delta identity of
  # the reference selection (no outlier folds — the slice IS the delivered
  # finals, bit for bit) is asserted here for the Java-free lane.
  rsa1 <- rkalos::native_x13_estimated_fit(air, 'RSA1')
  expect_identical(rsa1$status, 'available')
  expect_identical(td_components(rsa1)$sa, as.numeric(rsa1$finalSA),
    info = 'x13_estimated_rsa1 d11 slice identical to finalSA (no outlier fold)')
  expect_identical(td_components(rsa1)$irregular, as.numeric(rsa1$finalIrregular),
    info = 'x13_estimated_rsa1 d13 slice identical to finalIrregular (no outlier fold)')
  # Non-vacuity controls: replaying the superseded scale selection (delivered
  # levels on the log fits, final merged rows for SEATS — the 5e1ddca attach)
  # lands 2.19e-01 / 5.75e-01 away from the live values, far outside every
  # tolerance above; the parity pins therefore discriminate. (The OTHER
  # superseded convention — the pre-9041 delivered-finals input SELECTION — is
  # controlled by its own distance pins in the rsa2c block below, where the
  # two selections differ.)
  stale_rsa3 <- primitive(as.numeric(rsa3$finalSA), as.numeric(rsa3$finalIrregular),
                          1949L, 1L)
  expect_true(abs(stale_rsa3[['td-sa-all']]$value - 2.91929946792) > 0.1,
              info = 'the superseded levels selection fails the rsa3 parity pin')
  stale_full <- primitive(as.numeric(full$finalSA), as.numeric(full$finalIrregular),
                          1949L, 1L)
  expect_true(abs(stale_full[['td-sa-all']]$value - 1.57867658409) > 0.1,
              info = 'the superseded merged selection fails the rsafull parity pin')
  # The refusal half: a non-available status never carries the surface. The
  # documented 21-I calendar deferral stays provenance-only (the same golden
  # request shape test-native-x13-automatic-diagnostics.R drives).
  facts <- read.csv('fixtures/native/x13-automatic/oracle-facts.csv', colClasses = 'character')
  line <- strsplit(facts$value[facts$id == 'ao' & facts$key == 'req'][1L], ' ', fixed = TRUE)[[1L]]
  req <- as.list(line[seq(2, length(line), 2)]); names(req) <- line[seq(1, length(line) - 1, 2)]
  refusal <- rkalos::native_x13_fit_automatic(series = air,
    transform = list(aicc = as.numeric(req$aicdiff)),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = 1 / as.numeric(req$ub1),
      ub2 = 1 / as.numeric(req$ub2), cancel = as.numeric(req$cancel), precision = 1e-7,
      models_count = 5L, max_p = 2L, max_q = 2L, max_bp = 1L, max_bq = 1L,
      balanced = identical(req$balanced, 'true'), mixed = identical(req$mixed, 'true'),
      accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = identical(req$outliers, 'on'),
      types = if (identical(req$outliers, 'on')) c('AO', 'LS', 'TC', 'SO') else NULL,
      span = NULL, max_round = as.integer(req$maxiter), max_outliers = 30L,
      tcrate = as.numeric(req$tcrate)),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0,
      reduce_va = as.numeric(req$predcv), ljung_box_limit = as.numeric(req$lblimit),
      check_mu = TRUE, accept_airline = FALSE, ur_limit = 0.95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1),
    calendar = TRUE)
  expect_identical(refusal$status,
    'unsupported:x13 automatic fit defers calendar/easter/TD/user detection (21-I)')
  expect_false(refusal$fitted)
  expect_null(refusal$diagnostics)
})
local({
  # The m31/m32 defect fix (0.1.0.9041): the X-13 attach tests the reference's
  # input series — the observation-span slice of X-11's RAW results$d11/
  # results$d13 (X13Diagnostics.of's TsData.fitToDomain(X11Results.getD11()/
  # getD13(), x11.getActualDomain())), NOT the delivered finalSA/
  # finalIrregular with the fitted-outlier fold-back. RSA2c on AirPassengers
  # is the discriminating template: its automatic AO(1951-05-01) contributes
  # exactly log +0.10015618899535607 at observation 29 of both delivered
  # finals and nowhere else (m31 dossier §4; the one-swap closure grid §5:
  # either machine on the D11 slice lands master's 1.3898/0.9162, either
  # machine on the delivered finals lands the defect's 0.3508/0.4223).
  primitive <- getFromNamespace('native_residual_trading_days_tests', 'rkalos')
  td_components <- getFromNamespace('.x13_td_components', 'rkalos')
  fit <- rkalos::native_x13_estimated_fit(datasets::AirPassengers, 'RSA2C')
  expect_identical(fit$status, 'available')
  expect_true(isTRUE(fit$preadjustment$log))
  td <- td_components(fit)
  stopifnot(!is.null(td))
  # Structural witness of the fold (the pin below cannot be vacuous): the RAW
  # slice differs from the delivered finals at exactly one point per
  # component, observation 29, by exactly the AO's log contribution.
  expect_identical(which(td$sa != as.numeric(fit$finalSA)), 29L,
    info = 'the AO(1951-05-01) folds at observation 29 of the delivered sa')
  expect_identical(which(td$irregular != as.numeric(fit$finalIrregular)), 29L,
    info = 'the AO(1951-05-01) folds at observation 29 of the delivered irregular')
  expect_true(abs(log(td$sa[29]) - log(as.numeric(fit$finalSA)[29]) +
                  0.10015618899535607) < 1e-12,
              info = 'the fold at observation 29 is the measured AO log contribution')
  # Wiring: the attach equals the primitive on the RAW slice, bit for bit.
  expected <- primitive(log(td$sa), log(td$irregular), 1949L, 1L)
  expect_identical(fit$diagnostics$td.ftest.sa[c('value', 'pvalue')], expected[['td-sa-all']],
    info = 'rsa2c td.ftest.sa wiring identical to the primitive on the D11/D13 slice')
  expect_identical(fit$diagnostics$td.ftest.i[c('value', 'pvalue')], expected[['td-i-all']],
    info = 'rsa2c td.ftest.i wiring identical to the primitive on the D11/D13 slice')
  # CLASS-2 TUPLE pin (measured values, not a convention floor): the attach
  # lands the words measured for this input on the 9040 lane (m32 native
  # capture, serial and OMP BIT-IDENTICAL, md5-equal dumps). The budget here
  # is headroom over the measured cross-lane zero, not a tolerance to hide in.
  expect_true(abs(fit$diagnostics$td.ftest.sa$value - 1.3898107886997033) <=
                1e-12 * (1 + 1.3898107886997033), info = 'rsa2c td-sa F tuple')
  expect_true(abs(fit$diagnostics$td.ftest.sa$pvalue - 0.22304479360698168) <=
                1e-12 * (1 + 0.22304479360698168), info = 'rsa2c td-sa p tuple')
  expect_true(abs(fit$diagnostics$td.ftest.i$value - 0.91624132500260125) <=
                1e-12 * (1 + 0.91624132500260125), info = 'rsa2c td-i F tuple')
  expect_true(abs(fit$diagnostics$td.ftest.i$pvalue - 0.48535056939981425) <=
                1e-12 * (1 + 0.48535056939981425), info = 'rsa2c td-i p tuple')
  # Reference parity at the MEASURED class-2 margins against the live JVM
  # bridge-domain capture of 2026-11-29 (rjd3 3.9.0 / JDK 21, the full 12-row
  # td.ftest family; td-sa-all/-last and td-i-all/-last share the published
  # pair at flast = 0): sa 1.3898108243501468 / 0.2230447794069747,
  # i 0.9162413250026421 / 0.48535056939978694. Measured attach-vs-JVM
  # distances 3.57e-08 / 1.42e-08 / 4.09e-14 / 2.73e-14 — the sa pair is the
  # documented input-conditioning class (maTest's F amplifies the engines'
  # 5.7e-13 table noise ~10^8; the sa F sits at 74% of the 2e-8*(1+|ref|)
  # convention, which is WHY this is a measured tuple and not a floor), the
  # i pair is at the ulp class.
  expect_true(abs(fit$diagnostics$td.ftest.sa$value - 1.3898108243501468) <= 4e-8,
              info = 'rsa2c td-sa F within the measured JVM class margin')
  expect_true(abs(fit$diagnostics$td.ftest.sa$pvalue - 0.2230447794069747) <= 1.5e-8,
              info = 'rsa2c td-sa p within the measured JVM class margin')
  expect_true(abs(fit$diagnostics$td.ftest.i$value - 0.9162413250026421) <= 5e-14,
              info = 'rsa2c td-i F within the measured JVM class margin')
  expect_true(abs(fit$diagnostics$td.ftest.i$pvalue - 0.48535056939978694) <= 4e-14,
              info = 'rsa2c td-i p within the measured JVM class margin')
  # Defect non-vacuity: the superseded delivered-finals input lands at the
  # defect-class words 0.35075430246518402 / 0.42233068738463631 (reproduced
  # bit for bit by this machine on log(finalSA/finalIrregular)) — the attach
  # words above are nowhere near them.
  expect_true(abs(fit$diagnostics$td.ftest.sa$value - 0.35075430246518402) > 0.1,
              info = 'the fixed attach is not the defect-class sa word')
  expect_true(abs(fit$diagnostics$td.ftest.i$value - 0.42233068738463631) > 0.1,
              info = 'the fixed attach is not the defect-class i word')
  # Negative control (demonstrated here, discarded with this local block,
  # nothing stored): a ONE-POINT perturbation of the attach input — folding
  # the AO back into observation 29 of the RAW slice, the defect's exact
  # input — flips the pinned tuple: sa 1.3898 -> 0.3508, i 0.9162 -> 0.4223.
  folded_sa <- td$sa
  folded_sa[29] <- as.numeric(fit$finalSA)[29]
  flip_sa <- primitive(log(folded_sa), log(td$irregular), 1949L, 1L)
  expect_true(abs(flip_sa[['td-sa-all']]$value - 1.3898107886997033) > 0.1,
              info = 'the one-point AO fold-back flips the sa tuple pin (input sensitivity proven)')
  folded_ir <- td$irregular
  folded_ir[29] <- as.numeric(fit$finalIrregular)[29]
  flip_ir <- primitive(log(td$sa), log(folded_ir), 1949L, 1L)
  expect_true(abs(flip_ir[['td-i-all']]$value - 0.91624132500260125) > 0.1,
              info = 'the one-point AO fold-back flips the i tuple pin (input sensitivity proven)')
  # The helper's calendar arithmetic on the backcast-prefixed envelope shape
  # (the automatic route stamps results$d11/d13 at the extended start; the
  # slice must land on observations 1..n, never head(n)). Synthetic envelope
  # with a position witness: value == position, so a wrong offset shows up
  # as a wrong value.
  obs <- as.numeric(datasets::AirPassengers)
  n <- length(obs)
  envelope <- function(back, fc, echo = TRUE, stamp_back = back, len = back + n + fc) {
    first <- 1949L * 12L + 1L - stamp_back
    tab <- seq_len(len)
    list(finalSA = stats::ts(obs, start = c(1949L, 1L), frequency = 12),
         effective_backcast = if (echo) as.integer(back) else NULL,
         results = list(d11 = stats::ts(tab, start = c(first %/% 12L, first %% 12L), frequency = 12),
                        d13 = stats::ts(tab + 1000, start = c(first %/% 12L, first %% 12L),
                                        frequency = 12)))
  }
  ok3 <- td_components(envelope(3L, 12L))
  expect_identical(ok3$sa, as.numeric(4L:(n + 3L)),
    info = 'a backcast-3 table is sliced at the effective_backcast offset, not head(n)')
  expect_identical(ok3$irregular, as.numeric(1004L:(1000L + n + 3L)),
    info = 'the d13 slice rides the same offset')
  expect_null(td_components(envelope(3L, 0L, stamp_back = 0L)),
              info = 'a stamp contradicting the effective_backcast echo declines (calendar check)')
  expect_null(td_components(envelope(3L, 0L, len = 3L + n - 5L)),
              info = 'a table shorter than backcast+observations declines')
  bad_echo <- envelope(3L, 0L)
  bad_echo$effective_backcast <- 3.5
  expect_null(td_components(bad_echo), info = 'a non-integer echo declines')
  expect_identical(td_components(envelope(0L, 0L, echo = FALSE))$sa, as.numeric(seq_len(n)),
    info = 'the restricted-route no-echo zero-horizon table is the full observation span')
})
local({
  # The input-selection half, zero-composition corner (consequence of the
  # m31/m32 correction): the 'quick' golden request under mode
  # 'pseudo_additive' delivers an available fit whose published ADDITIVE
  # composition collapses — identically-zero finalSA and finalIrregular (the
  # route's own published finals, witnessed by the D8 panel of
  # test-native-x13-automatic.R). The pre-9041 attach read exactly those
  # collapsed finals, the pinned machine declined the zero component, and the
  # fields stayed absent. The reference reads X-11's RAW d11/d13 tables, which
  # for this request are a real decomposition, so the fields now compute —
  # from the observation-span slice of the RAW tables (wiring and captured
  # words pinned below). This is the documented D8 collapse of the DELIVERED
  # composition, not a defect of the raw tables; the attach's own decline
  # path for genuinely untestable inputs stays in the first half above.
  primitive <- getFromNamespace('native_residual_trading_days_tests', 'rkalos')
  td_components <- getFromNamespace('.x13_td_components', 'rkalos')
  attach <- getFromNamespace('.attach_td_tests', 'rkalos')
  zero <- stats::ts(rep(0, 96), start = c(1990, 1), frequency = 12)
  expect_identical(attach(list(a = 1), zero, zero, c(1990L, 1L)), list(a = 1),
    info = 'declined components leave the diagnostics untouched')
  # The working-scale guard: a log-flagged attach on components without
  # positive values has no working-scale image — log() turns them non-finite,
  # the primitive declines, the fields stay absent (same fail-soft line).
  expect_identical(attach(list(a = 1), zero, zero, c(1990L, 1L), log = TRUE), list(a = 1),
    info = 'log-flagged attach on non-positive components omits the fields')
  short <- stats::ts(as.numeric(AirPassengers)[1:8], start = c(1949, 1), frequency = 12)
  expect_identical(attach(list(a = 1), short, short, c(1949L, 1L)), list(a = 1),
    info = 'components inside the degrees-of-freedom guard omit the fields')
  facts <- read.csv('fixtures/native/x13-automatic/oracle-facts.csv', colClasses = 'character')
  inputs <- read.csv('fixtures/native/x13-automatic/inputs.csv', colClasses = 'character')
  line <- strsplit(facts$value[facts$id == 'quick' & facts$key == 'req'][1L], ' ', fixed = TRUE)[[1L]]
  req <- as.list(line[seq(2, length(line), 2)]); names(req) <- line[seq(1, length(line) - 1, 2)]
  iline <- inputs$line[inputs$id == 'quick']
  inp <- stats::setNames(as.list(sub('^[^ ]* ', '', iline)), sub(' .*', '', iline))
  start <- as.integer(strsplit(req$start, ':', fixed = TRUE)[[1]])
  fit <- rkalos::native_x13_fit_automatic(series = fixture_doubles(strsplit(inp$values, ';',
    fixed = TRUE)[[1]][nchar(strsplit(inp$values, ';', fixed = TRUE)[[1]]) > 0]),
    transform = list(aicc = as.numeric(req$aicdiff)),
    automodel = list(max_d = 2L, max_bd = 1L, ub1 = 1 / as.numeric(req$ub1),
      ub2 = 1 / as.numeric(req$ub2), cancel = as.numeric(req$cancel), precision = 1e-7,
      models_count = 5L, max_p = 2L, max_q = 2L, max_bp = 1L, max_bq = 1L,
      balanced = identical(req$balanced, 'true'), mixed = identical(req$mixed, 'true'),
      accept_white_noise = FALSE, eps = 1e-7),
    outliers = list(used = identical(req$outliers, 'on'),
      types = if (identical(req$outliers, 'on')) c('AO', 'LS', 'TC', 'SO') else NULL,
      span = NULL, max_round = as.integer(req$maxiter), max_outliers = 30L,
      tcrate = as.numeric(req$tcrate)),
    ami = list(precision = 1e-7, mean_precision = 1e-5, va = 0,
      reduce_va = as.numeric(req$predcv), ljung_box_limit = as.numeric(req$lblimit),
      check_mu = TRUE, accept_airline = FALSE, ur_limit = 0.95),
    regression = list(mean_test_initial = 1.96, mean_test_final = 1, tsig = 1),
    mode = 'pseudo_additive', frequency = 12L, start_period = start[2L], first_year = start[1L])
  expect_identical(fit$status, 'available', info = 'the zero-composition fit is still delivered')
  expect_true(all(as.numeric(fit$finalSA) == 0) && all(as.numeric(fit$finalIrregular) == 0),
    info = 'the route publishes the collapsed additive composition')
  expect_false(is.null(fit$diagnostics$td.ftest.sa),
    info = 'the RAW-table input is testable even where the delivered composition collapsed')
  expect_false(is.null(fit$diagnostics$td.ftest.i), info = 'both td names attach here')
  quick_td <- td_components(fit)
  stopifnot(!is.null(quick_td))
  quick_expected <- primitive(quick_td$sa, quick_td$irregular,
                             as.integer(stats::start(fit$finalSA)[1L]),
                             as.integer(stats::start(fit$finalSA)[2L]))
  expect_identical(fit$diagnostics$td.ftest.sa[c('value', 'pvalue')], quick_expected[['td-sa-all']],
    info = 'zero-composition td.ftest.sa wiring identical to the primitive on the RAW slice')
  expect_identical(fit$diagnostics$td.ftest.i[c('value', 'pvalue')], quick_expected[['td-i-all']],
    info = 'zero-composition td.ftest.i wiring identical to the primitive on the RAW slice')
  # Captured words of this corner (m32 native capture on the 9040 lane,
  # levels input — the fit's preadjustment log flag is FALSE).
  expect_true(abs(fit$diagnostics$td.ftest.sa$value - 1.4013874070094325) <=
                1e-12 * (1 + 1.4013874070094325), info = 'zero-composition td-sa F tuple')
  expect_true(abs(fit$diagnostics$td.ftest.i$value - 1.7872141165946491) <=
                1e-12 * (1 + 1.7872141165946491), info = 'zero-composition td-i F tuple')
})

# Optional diagnostics must ignore tables from a different domain, including
# plausible-looking values at the wrong dates after deserialization.
slice_td <- getFromNamespace(".x13_td_components", "rkalos")
observed <- ts(1:24, start = c(2020, 1), frequency = 12)
fit <- list(finalSA = observed, results = list(d11 = observed, d13 = observed))
for (bad in list(NULL, as.numeric(observed), ts(1:24, frequency = 4),
                 ts(1:24, start = c(2020, 2), frequency = 12),
                 ts(1:24, start = c(2019, 12), frequency = 12))) {
  malformed <- fit
  malformed$results$d13 <- bad
  expect_identical(slice_td(malformed), NULL)
}
fit$effective_backcast <- 1.5
expect_identical(slice_td(fit), NULL)
fit$finalSA <- as.numeric(observed)
expect_identical(slice_td(fit), NULL)
