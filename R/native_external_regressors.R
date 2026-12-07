`%||%` <- function(x, fallback) if (is.null(x)) fallback else x

# Fit the external columns, mean and outliers in a single RegARIMA model
# using the transformation and model orders selected by the native pilot.
native_external_profile <- function(ts, columns, model) {
  d <- model$d %||% model$orders[["d"]]
  bd <- model$bd %||% model$orders[["bd"]]
  f <- stats::frequency(ts)
  design <- prepare_inputs(ts, regressors = columns)$regressors
  x <- design
  if (isTRUE(model$mean %||% model$mean_correction)) {
    drift <- rep(1, length(ts) - d - bd * f)
    for (i in seq_len(d)) drift <- stats::diffinv(drift)
    for (i in seq_len(bd)) drift <- stats::diffinv(drift, lag = f)
    x <- cbind(x, drift)
  }
  outliers <- model$variables %||% model$outliers
  for (i in seq_along(outliers$position)) {
    lag <- seq_along(ts) - outliers$position[i]
    column <- if (length(outliers$columns)) outliers$columns[[i]] else
      switch(outliers$type[i], AO = as.numeric(lag == 0), LS = as.numeric(lag >= 0),
             TC = ifelse(lag >= 0, 0.7 ^ pmax(lag, 0), 0))
    if (length(column) == length(ts)) x <- cbind(x, column)
  }
  orders <- model$orders %||% unlist(model[c("p", "d", "q", "bp", "bd", "bq")])
  y <- if (isTRUE(model$log)) log(ts) else ts
  fit <- .native_external_regarima(y, x, as.integer(orders), f, 0L, 0L)
  idx <- seq_along(columns)
  beta <- setNames(fit$beta[idx], names(columns))
  covariance <- fit$covariance[idx, idx, drop = FALSE]
  dimnames(covariance) <- list(names(columns), names(columns))
  list(beta = beta, covariance = covariance, df = fit$df, effect = drop(design %*% beta))
}

# Calendar profiles used by the stock Kalos Easter detectors. In each year
# the days before Easter are allocated between March and April.
native_easter_design <- function(series, spec, method, duration) {
  f <- stats::frequency(series)
  count <- function(n) if (n < 0L) -n * f else n
  first <- floor(stats::tsp(series)[1] - count(spec$backcast) / f + 1e-8)
  last <- floor(stats::tsp(series)[2] + count(spec$forecast) / f + 1e-8)
  values <- .native_external_easter(first, f, (last - first + 1L) * f, duration, method == "x13")
  stats::ts(values, start = first, frequency = f)
}

# Compare the nested TD designs at the fitted SARIMA covariance. The Wald
# quadratic is the increase in residual sum of squares when the block is
# removed. Count the innovation variance in both AICc penalties.
native_td_aicc_selection <- function(external, model, series) {
  d <- model$d %||% model$orders[["d"]]
  bd <- model$bd %||% model$orders[["bd"]]
  n <- length(series) - d - stats::frequency(series) * bd
  k <- n - external$df
  q <- external$joint$df1
  penalty <- function(p) if (n <= p + 1L) Inf else 2 * p * n / (n - p - 1L)
  gain <- n * log1p(q * external$joint$value / (external$df + 1L))
  extra_penalty <- penalty(k) - penalty(k - q)
  list(selected = isTRUE(gain > extra_penalty), aicc_gain = unname(gain - extra_penalty))
}

# Re-run template selection on the corrected series so transformation,
# outliers and SARIMA orders can adapt to the supplied regression effects.
native_external_fit <- function(ts, spec, method, td, user, test, control, stock_fit) {
  as_columns <- function(x, label) {
    if (stats::is.ts(x) && is.null(dim(x))) return(setNames(list(x), label))
    native_regressor_columns(x)
  }
  td <- as_columns(td, "TD")
  user <- as_columns(user, "USER")
  columns <- c(td, user)
  prepare_inputs(ts, regressors = columns)
  td_names <- names(td)
  allowed <- if (method == "x13") c("None", "Add", "Remove", "Joint_F") else c("None", "Separate_T", "Joint_F")
  if (!is.character(test) || !length(test) || anyNA(test) || !all(test %in% allowed) ||
      anyDuplicated(test) || (method == "tramoseats" && length(test) != 1L) ||
      (method == "x13" && sum(test != "Joint_F") != 1L))
    stop("Invalid trading-day test for ", method, ".", call. = FALSE)
  if (!is.list(control) || length(names(control)) != length(control) || anyDuplicated(names(control)) ||
      !all(names(control) %in% c("orders", "transform", "easter")))
    stop("Unsupported external regression control.", call. = FALSE)
  if (!is.null(control$orders)) {
    orders <- control$orders
    if (!is.numeric(orders) || length(orders) != 6L || any(!is.finite(orders)) ||
        any(orders != trunc(orders)) || any(orders < 0 | orders > 16))
      stop("orders must contain six nonnegative SARIMA orders.", call. = FALSE)
    control$orders <- setNames(as.integer(orders), c("p", "d", "q", "bp", "bd", "bq"))
  }
  if (!is.null(control$transform)) control$transform <- match.arg(control$transform, c("auto", "none", "log"))
  if (!is.null(control$easter)) native_regression_flag(control$easter, "easter")
  # A supplied trading-day design replaces the template weekday design.
  # Stock presets with inseparable calendar selection use the corresponding
  # no-calendar preset (fixed airline or automatic ARIMA identification).
  pilot_spec <- spec
  if (length(td_names)) {
    if (spec$template %in% c("rsa2c", "rsa2")) pilot_spec$template <- "rsa1"
    if (method == "tramoseats" && spec$template %in% c("rsa4", "rsa5", "rsafull"))
      pilot_spec$template <- "rsa3"
  }
  checked_fit <- function(y, template, external_td) {
    fit <- stock_fit(y, template, external_td)
    expected <- if (method == "x13") "available" else "ok"
    if (!identical(fit$status, expected)) stop("Native ", method, " fit: ", fit$status, call. = FALSE)
    fit
  }
  plain_fit <- function(y) checked_fit(y, pilot_spec$template, length(td_names) > 0L)
  # For presets with bundled calendar detection, carry the selected Easter
  # profile into the replacement design, separately from the weekday test.
  easter_name <- NULL
  fixed_controls <- length(control) > 0L
  if (!identical(spec$template, pilot_spec$template) || isTRUE(control$easter) ||
      (fixed_controls && spec$template %in% c("rsa4", "rsa5c"))) {
    duration <- 0L
    if (!identical(control$easter, FALSE)) {
      stock <- checked_fit(ts, spec$template, FALSE)
      calendar <- stock$model$calendar
      duration <- if (method == "x13") calendar$easter_duration %||% 0L else if (isTRUE(calendar$easter)) 6L else 0L
      if (isTRUE(control$easter) && !duration) duration <- if (method == "x13") 8L else 6L
    }
    if (duration > 0L) {
      easter_name <- utils::tail(make.unique(c(names(columns), "Easter")), 1L)
      columns[[easter_name]] <- native_easter_design(ts, spec, method, duration)
    }
  }
  fit <- plain_fit(ts)
  fit_with <- function(columns, fit) {
    if (length(control))
      return(native_regarima_fit(ts, spec, method, columns, td_names, control, fit))
    previous <- rep(0, length(columns))
    for (iteration in seq_len(30L)) {
      model <- fit$model
      use_log <- isTRUE(model$log)
      regression <- native_external_profile(ts, columns, model)
      beta <- regression$beta
      effect <- regression$effect
      adjusted <- if (use_log) ts / exp(effect) else ts - effect
      fit <- plain_fit(adjusted)
      if (identical(use_log, isTRUE(fit$model$log)) &&
          max(abs(beta - previous) / (1 + abs(beta))) < 1e-6) break
      if (iteration == 30L)
        return(native_regarima_fit(ts, spec, method, columns, td_names, list(), fit))
      previous <- beta
    }
    covariance <- regression$covariance
    fit$external_regression <- native_external_record(beta, covariance, regression$df - 1L,
      columns, td_names, adjusted, use_log)
    fit
  }
  fit <- fit_with(columns, fit)
  external <- fit$external_regression
  td_selection <- NULL
  if (length(td_names) && !"None" %in% test) {
    drop_td <- if (method == "x13") {
      td_selection <- native_td_aicc_selection(external, fit$model, ts)
      if (td_selection$selected) character() else td_names
    } else if ("Separate_T" %in% test) {
      with(external$table, name[type == "TD" & pvalue >= 0.05])
    } else if (external$joint$pvalue >= 0.05) td_names else character()
    if (length(drop_td)) {
      columns[drop_td] <- NULL
      if (length(drop_td) == length(td_names))
        warning("None of the requested trading-day regressors survived the estimation.", call. = FALSE)
      fit <- if (length(columns)) fit_with(columns, fit) else if (length(control)) fit_with(list(), fit) else plain_fit(ts)
    }
  }
  if (!is.null(td_selection)) fit$external_td_selection <- td_selection
  if (is.null(fit$external_regression)) return(fit)
  if (length(easter_name)) {
    table <- fit$external_regression$table
    table$type[table$name == easter_name] <- "EASTER"
    fit$external_regression$table <- table
  }
  native_restore_external(fit, ts)
}

native_restore_external <- function(output, ts) {
  external <- output$external_regression
  table <- external$table
  # A regressor need only cover the observed span. Forecasts depending on
  # unavailable future values are missing on those dates.
  restore <- function(series, types) {
    if (!length(series)) return(series)
    idx <- which(table$type %in% types)
    effect <- numeric(length(series))
    for (i in idx) {
      x <- external$columns[[table$name[i]]]
      values <- stats::window(x, start = stats::start(series), end = stats::end(series), extend = TRUE)
      effect <- effect + as.numeric(values) * table$value[i]
    }
    if (external$log) series * exp(effect) else series + effect
  }
  # Preserve the linearized fit in the X-11 passes and the stochastic
  # SEATS tables. Restore deterministic effects only on final series.
  output$series <- ts
  output$finalSA <- restore(output$finalSA, "USER")
  output$finalIrregular <- restore(output$finalIrregular, "USER")
  output$model$external_regression <- table
  output$diagnostics$td_regression <- external$joint
  if (external$log && length(output$series_forecast_stdev))
    output$series_forecast_stdev <- restore(output$series_forecast_stdev, c("TD", "EASTER", "USER"))
  if (inherits(output, "native_tramoseats_fit")) {
    output$finalSeasonal <- restore(output$finalSeasonal, c("TD", "EASTER"))
    for (i in seq_len(nrow(output$merged))) {
      component <- output$merged$component[i]
      types <- switch(component, Series = c("TD", "EASTER", "USER"), Seasonal = c("TD", "EASTER"),
        SeasonallyAdjusted = "USER", Irregular = "USER")
      if (length(types)) output$merged$values[[i]] <- restore(output$merged$values[[i]], types)
    }
    output$calendar_effect <- restore(output$calendar_effect %||% (ts * 0 + as.integer(external$log)), c("TD", "EASTER"))
    future <- which(output$merged$component == "Series" & output$merged$information == "Forecast")
    if (length(future)) {
      dates <- output$merged$values[[future]]
      neutral <- stats::ts(rep(as.integer(external$log), length(dates)), start = stats::start(dates), frequency = stats::frequency(ts))
      output$calendar_effect_forecast <- restore(output$calendar_effect_forecast %||% neutral, c("TD", "EASTER"))
    }
  } else {
    tables <- output$finals$tables
    for (name in intersect(c("d16", "d16a", "d16b", "d18", "d18a", "d18b"), names(tables)))
      tables[[name]] <- restore(tables[[name]], c("TD", "EASTER"))
    for (name in intersect(c("d11final", "d11a", "d11b", "d13final"), names(tables)))
      tables[[name]] <- restore(tables[[name]], "USER")
    output$finals$tables <- tables
    output$preadjustment$tables$a1 <- ts
    for (name in intersect(c("a1a", "a1b"), names(output$preadjustment$tables)))
      output$preadjustment$tables[[name]] <- restore(output$preadjustment$tables[[name]], c("TD", "EASTER", "USER"))
    if (identical(output$irregular_forecast$status, "available") && length(tables$d12a)) {
      future <- tables$d12a
      future[] <- output$irregular_forecast$values
      output$irregular_forecast$values <- as.numeric(restore(future, "USER"))
    }
  }
  output
}

native_external_record <- function(beta, covariance, df, columns, td_names, adjusted, use_log) {
  se <- sqrt(diag(covariance))
  t <- beta / se
  table <- data.frame(name = names(beta), type = ifelse(names(beta) %in% td_names, "TD", "USER"),
    value = unname(beta), stde = unname(se), t = unname(t), pvalue = 2 * stats::pt(-abs(t), df),
    row.names = NULL)
  td <- intersect(td_names, names(beta))
  joint <- NULL
  if (length(td)) {
    value <- drop(crossprod(beta[td], solve(covariance[td, td, drop = FALSE], beta[td]))) / length(td)
    joint <- data.frame(group = "Trading days", value = value, df1 = length(td), df2 = df,
                        pvalue = stats::pf(value, length(td), df, lower.tail = FALSE))
  }
  list(table = table, covariance = covariance, df = df, joint = joint,
    columns = columns, adjusted_input = adjusted, log = use_log)
}

# A fixed order or transformation can be supplied along with external inputs.
# Fit that RegARIMA model jointly, then pass the linearized series and the
# fitted model to the Kalos decomposition kernels.
native_regarima_fit <- function(series, spec, method, columns, td_names, control, pilot) {
  f <- stats::frequency(series)
  model <- pilot$model
  orders <- control$orders %||% model$orders %||%
    unlist(model[c("p", "d", "q", "bp", "bd", "bq")])
  use_log <- switch(control$transform %||% "auto", none = FALSE, log = TRUE, auto = isTRUE(model$log))
  if (use_log && any(series <= 0)) stop("Log transformation requires positive observations.", call. = FALSE)
  design <- prepare_inputs(series, regressors = columns)$regressors
  transformed <- if (use_log) log(series) else series
  count <- function(n) as.integer(if (n < 0) -n * f else n)
  nf <- count(spec$forecast)
  nb <- count(spec$backcast)
  fit <- .native_external_regarima(transformed, design, as.integer(orders), f,
                                   if (method == "x13") nb else 0L, if (method == "x13") nf else 0L)
  beta <- setNames(fit$beta, names(columns))
  effect <- if (length(columns)) drop(design %*% beta) else 0
  adjusted <- if (use_log) series / exp(effect) else series - effect
  mode <- if (use_log) "multiplicative" else "additive"
  parameters <- fit$parameters
  model <- c(as.list(orders), list(orders = orders, log = use_log, mean_correction = FALSE,
    mean_coefficient = NA_real_, coefficients = parameters, phi = parameters$ar,
    theta = parameters$ma, bphi = parameters$sar, btheta = parameters$sma))
  innovations <- stats::ts(fit$residuals, end = stats::end(series), frequency = f)
  residuals <- list(tsres = innovations, ser = sqrt(fit$ssq / fit$nobs))
  likelihood <- list(log_likelihood = fit$loglik, effective_observations = fit$nobs)
  neutral <- function(y) y * 0 + as.integer(use_log)
  if (method == "tramoseats") {
    output <- seats_from_tramo(adjusted, ssq = fit$ssq,
      effective = fit$nobs, estimated = fit$nobs - fit$df, d = orders["d"], bd = orders["bd"],
      phi = parameters$ar, theta = parameters$ma, bphi = parameters$sar, btheta = parameters$sma,
      log = use_log, mean_correction = FALSE, forecast = nf, backcast = nb)
    if (!identical(output$status, "ok")) stop("Native SEATS decomposition: ", output$status, call. = FALSE)
    observed <- output$merged[output$merged$information == "Value", ]
    get_value <- function(key) observed$values[[match(key, observed$component)]]
    output$finalTrend <- get_value("Trend")
    output$finalSA <- get_value("SeasonallyAdjusted")
    output$finalSeasonal <- get_value("Seasonal")
    output$finalIrregular <- get_value("Irregular")
    output$calendar_effect <- neutral(series)
    future <- output$merged[output$merged$information == "Forecast" & output$merged$component == "Series", ]
    if (nrow(future)) output$calendar_effect_forecast <- neutral(future$values[[1]])
    class(output) <- c("native_tramoseats_fit", "list")
    if (f == 4L)
      output$diagnostics <- .attach_seats_td_tests(output$diagnostics, output$initial, f)
  } else {
    future <- if (use_log) exp(fit$forecast) else fit$forecast
    past <- if (use_log) exp(fit$backcast) else fit$backcast
    extended <- stats::ts(c(past, adjusted, future), start = stats::tsp(series)[1] - nb/f, frequency = f)
    selection <- native_x11_selection_pass(extended,
      requests = rep("x11default", f), policy = spec$sigma_policy %||% "legacy",
      msr_policy = spec$msr_policy %||% "jdplus", lower_sigma = spec$lower_sigma %||% 1.5,
      upper_sigma = spec$upper_sigma %||% 2.5, trend_length = 0L, forecast = nf, backcast = nb, mode = mode)
    if (!identical(selection$status, "available")) stop("Native X-11 decomposition: ", selection$status, call. = FALSE)
    d <- selection$d$tables
    obs <- function(x) stats::window(x, start = stats::start(series), end = stats::end(series))
    fc <- function(x) if (nf) stats::window(x, start = stats::tsp(series)[2] + 1/f)
    tables <- list(d11final = obs(d$D11), d12final = obs(d$D12), d13final = obs(d$D13),
      d16 = obs(d$D10), d18 = neutral(series), d11a = fc(d$D11), d12a = fc(d$D12),
      d16a = fc(d$D10), d18a = if (nf) neutral(fc(d$D10)))
    output <- list(status = "available", mode_effective = mode, effective_backcast = nb,
      effective_forecast = nf, template = spec$template, selection = selection,
      preadjustment = list(tables = list(a1 = adjusted, a1a = fc(extended))),
      finals = list(tables = tables), results = list(d10 = d$D10),
      finalTrend = tables$d12final, finalSA = tables$d11final, finalIrregular = tables$d13final,
      irregular_forecast = if (nf) list(status = "available", values = as.numeric(fc(d$D13))))
    class(output) <- c("persephone_native_x13_automatic_fit", "list")
    # These are observed raw D11/D13, before native_restore_external()
    # restores user effects to the delivered final series.
    if (f == 4L)
      output$diagnostics <- .attach_td_tests(output$diagnostics, tables$d11final,
        tables$d13final, stats::start(series), log = use_log, frequency = f)
  }
  output$scope <- "external_regarima"
  output$series <- adjusted
  output$mode <- mode
  output$model <- model
  output$residuals <- residuals
  output$likelihood <- likelihood
  df <- fit$df
  covariance <- fit$covariance
  dimnames(covariance) <- list(names(columns), names(columns))
  output$external_regression <- native_external_record(beta, covariance, df - 1L, columns,
    td_names, adjusted, use_log)
  output
}
