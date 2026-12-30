`%||%` <- function(x, fallback) if (is.null(x)) fallback else x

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
  if (!is.list(control) || length(names(control)) != length(control) || anyDuplicated(names(control)))
    stop("Expected uniquely named external regression controls.", call. = FALSE)
  if (length(control$regressors)) stop("Supply regressors only once.", call. = FALSE)
  if (length(td_names)) {
    if (method == "x13") {
      control$trading_days <- !"None" %in% test
      control$retain_trading_days <- !control$trading_days
      control$td_leap_year <- control$td_auto_adjust <- FALSE
    } else {
      control$calendar$td <- control$calendar$lp <- "None"
      control$calendar$automatic <- FALSE
      if (!"None" %in% test) {
        control$calendar$tested_td <- length(td)
        control$calendar$test <- test
      }
    }
  }
  if (method == "tramoseats" && "easter" %in% names(control)) {
    native_regression_flag(control$easter, "easter")
    control$calendar$easter <- if (control$easter) "Standard" else "Unused"
    control$easter <- NULL
  }
  coefs <- control$user_coefficients %||% numeric(length(user))
  effects <- control$user_effects %||% rep("Irregular", length(user))
  if (!is.numeric(coefs) || length(coefs) != length(user) || any(!is.finite(coefs)) ||
      length(effects) != length(user) || !all(effects %in% native_effect_names))
    stop("Supply one finite coefficient and valid effect per user variable.", call. = FALSE)
  control$user_coefficients <- control$user_effects <- NULL
  native_joint_regression(ts, spec, method, td, user, coefs, effects, control,
    function(y, options) stock_fit(y, spec$template, length(td_names) > 0L, options))
}

# These indices follow kalos::X13Component.
native_effect_names <- c("Undefined", "Series", "Trend", "Seasonal", "SeasonallyAdjusted",
                         "Irregular", "CalendarEffect")

has_fixed_outliers <- function(control) {
  is.list(control) && is.data.frame(control[["outliers"]]) && !is.null(control[["outliers"]]$coefficient)
}

has_fixed_terms <- function(control) {
  has_fixed_outliers(control) || (is.list(control) && !is.null(control[["fixed_mean"]]))
}

# TrendConstant integrates a column of ones over the model's differencing
# orders, with its zero history anchored at the first estimated observation.
native_fixed_drift <- function(orders, n, f, nb, nf) {
  o <- orders %||% c(0, 1, 1, 0, 1, 1)
  if (!is.numeric(o) || length(o) != 6L || any(!is.finite(o) | o < 0 | o != floor(o)) ||
      o[2L] + f * o[5L] >= n)
    stop("Invalid orders for a fixed mean.", call. = FALSE)
  lags <- c(rep(1L, o[2L]), rep(f, o[5L]))
  if (!length(lags)) return(rep(1, nb + n + nf))
  x <- rep(1, n + nf - sum(lags))
  for (lag in lags) x <- stats::diffinv(x, lag = lag)
  c(numeric(nb), as.numeric(x))
}

native_fixed_terms <- function(terms, n, nb, nf, frequency, rate) {
  if (!all(c("type", "position", "coefficient") %in% names(terms)) ||
      !(is.character(terms$type) || is.factor(terms$type)) || !is.null(dim(terms$type)) ||
      !all(terms$type %in% c("AO", "LS", "TC", "SO")) ||
      !is.numeric(terms$coefficient) || any(!is.finite(terms$coefficient)) ||
      !is.numeric(terms$position) || !all(terms$position %in% seq_len(n)) ||
      anyDuplicated(terms[c("position", "type")]))
    stop("Invalid fixed outlier coefficients or positions.", call. = FALSE)
  # Both switch() and named indexing would use the integer codes of a factor.
  # Convert before separating the fixed and estimated rows sent to the model.
  if (is.factor(terms$type)) terms$type <- as.character(terms$type)
  fixed <- terms[terms$coefficient != 0, , drop = FALSE]
  time <- seq_len(nb + n + nf) - nb
  columns <- lapply(seq_len(nrow(fixed)), function(j) {
    k <- time - fixed$position[j]
    switch(fixed$type[j],
      AO = as.numeric(k == 0),
      LS = -as.numeric(k < 0),
      TC = {
        values <- ifelse(k < 0, 0, rate ^ pmax(k, 0))
        values[values < 1e-15] <- 0
        values
      },
      SO = ifelse(k >= 0, 0, ifelse(k %% frequency == 0, 1, -1 / (frequency - 1))))
  })
  list(terms = fixed, columns = columns, free = terms[terms$coefficient == 0, c("type", "position")],
       effects = unname(c(AO = "Irregular", LS = "Trend", TC = "Irregular", SO = "Seasonal")[fixed$type]))
}

# Fit free columns in the same likelihood as calendar, mean and outlier
# effects. Keep prespecified effects on the transformed modelling scale.
native_joint_regression <- function(ts, spec, method, td, user, coefs, effects, control, fit) {
  f <- stats::frequency(ts)
  horizon <- function(n) if (n < 0) -n * f else n
  nb <- horizon(spec$backcast)
  nf <- horizon(spec$forecast)
  obs <- nb + seq_along(ts)
  columns <- c(td, user)
  values <- lapply(columns, function(x) as.numeric(stats::window(x, start = stats::tsp(ts)[1] - nb/f,
    end = stats::tsp(ts)[2] + nf/f, extend = TRUE)))
  fixed <- NULL
  if (has_fixed_outliers(control)) {
    # TRAMO specifies decay per observation. X-13 specifies a monthly rate.
    rate <- control$tcrate %||% spec$tcrate %||% 0.7
    if (method == "x13") rate <- rate ^ (12 / f)
    fixed <- native_fixed_terms(control[["outliers"]], length(ts), nb, nf, f, rate)
    control$outliers <- if (nrow(fixed$free)) fixed$free
    if (method == "x13" && nrow(fixed$terms)) control$fixed_outliers <- fixed$terms[c("type", "position")]
    values <- c(values, fixed$columns)
  }
  drift <- control[["fixed_mean"]]
  if (!is.null(drift)) {
    if (!is.numeric(drift) || length(drift) != 1L || !is.finite(drift))
      stop("fixed_mean must be a finite coefficient.", call. = FALSE)
    begin <- control[["estimation"]][1L] %||% 1L
    if (!is.numeric(begin) || !is.finite(begin) || begin != floor(begin) ||
        begin < 1L || begin > length(ts))
      stop("Invalid estimation start for a fixed mean.", call. = FALSE)
    skip <- as.integer(begin) - 1L
    values <- c(values, list(native_fixed_drift(control$orders, length(ts) - skip, f, nb + skip, nf)))
    control$fixed_mean <- NULL
    control$fixed_drift <- TRUE
    control$mean <- FALSE
  }
  if (!length(values)) return(fit(ts, control))
  design <- do.call(cbind, values)
  # The JD3 variable factory writes zero outside the supplied domain.
  # prepare_inputs already required finite coverage of every observation.
  design[is.na(design)] <- 0
  effects <- c(rep("CalendarEffect", length(td)), effects, fixed$effects, if (length(drift)) "Undefined")
  beta <- c(numeric(length(td)), coefs, fixed$terms$coefficient, drift)
  free <- beta == 0
  if (length(drift)) free[length(free)] <- FALSE
  if (sum(free) && qr(design[obs, free, drop = FALSE])$rank < sum(free))
    stop("Regression design is rank deficient.", call. = FALSE)
  # JD3 places free user columns before its weekday contrasts. Preserve
  # the public td/user ordering in returned estimates and covariance.
  user_first <- method == "x13" || is.null(control$calendar$tested_td)
  permutation <- if (user_first) order(seq_len(sum(free)) <= length(td)) else seq_len(sum(free))
  if (method == "x13") {
    classes <- c(rep(1L, length(td)), rep(3L, length(user)), rep(0L, length(fixed$columns)),
                 if (length(drift)) 3L)
    control$regressors <- lapply(seq_along(values), function(i) {
      reg <- list(values = design[, i], class = classes[i], effect = match(effects[i], native_effect_names) - 1L)
      if (!free[i]) reg$fixed <- beta[i]
      reg
    })
    output <- fit(ts, control)
    if (output$status != "available") stop("Native X-13 estimation failed: ", output$status, call. = FALSE)
    dropped <- length(td) && !length(output$external_td_coefficients)
    beta <- c(output$external_td_coefficients, output$model$regressor_coefficients)
    if (length(output$external_td_coefficients)) {
      # Report user-supplied calendar terms once, with their original labels.
      for (key in c("calendar", "selected_calendar")) {
        calendar <- output$model[[key]]
        if (is.null(calendar)) next
        other <- seq_along(calendar$coefficients) > length(td)
        calendar$coefficients <- calendar$coefficients[other]
        if (length(calendar$terms)) calendar$terms <- calendar$terms[other]
        calendar$working_days <- FALSE
        output$model[[key]] <- calendar
      }
    }
    offset <- as.integer(isTRUE(output$model$mean))
  } else {
    if (any(free)) {
      control$regressors <- design[, which(free)[permutation], drop = FALSE]
      control$unallocated <- effects[free][permutation] == "Undefined"
    }
    if (any(!free)) {
      # Undefined fixed effects contribute to TRAMO preadjustment but stay
      # in the series passed to SEATS, just like unallocated free effects.
      retain <- !free & effects == "Undefined"
      if (any(retain))
        control$unallocated_effect <- drop(design[obs, retain, drop = FALSE] %*% beta[retain])
      control$fixed_effect <- drop(design[obs, , drop = FALSE] %*% beta)
    }
    output <- fit(ts, control)
    if (output$status != "ok") stop("Native TRAMO estimation failed: ", output$status, call. = FALSE)
    dropped <- length(td) && length(output$model$regressor_coefficients) == sum(free) - length(td)
    if (dropped) {
      beta <- beta[-seq_along(td)]
      permutation <- seq_len(sum(free) - length(td))
    }
    if (length(output$model$regressor_coefficients))
      beta[which(free)[permutation]] <- output$model$regressor_coefficients
    offset <- as.integer(isTRUE(output$model$mean_correction))
  }
  if (dropped) {
    warning("None of the requested trading-day regressors survived the estimation.", call. = FALSE)
    permutation <- seq_len(sum(coefs == 0))
    remove <- seq_along(td)
    columns <- user
    td <- list()
    if (!length(columns) && !length(fixed$columns) && !length(drift)) return(output)
    design <- design[, -remove, drop = FALSE]
    effects <- effects[-remove]
    free <- free[-remove]
  }
  if (method == "tramoseats")
    output <- native_restore_tramo(output, ts, design, effects, beta, obs)
  if (length(drift)) output$model$fixed_mean <- drift
  output$scope <- "external_regarima"
  output$series <- ts
  if (length(fixed$columns)) output <- native_attach_fixed(output, ts, fixed, obs, method)
  if (length(columns)) {
    covariance <- output$regression_covariance
    idx <- offset + order(permutation)
    keep <- setdiff(seq_len(nrow(covariance)), idx)
    output$regression_covariance <- covariance[keep, keep, drop = FALSE]
    names <- names(columns)
    block <- matrix(NA_real_, length(names), length(names), dimnames = list(names, names))
    estimated <- which(free)
    block[estimated, estimated] <- covariance[idx, idx, drop = FALSE]
    use_log <- isTRUE(output$model$log)
    effect <- drop(design[obs, , drop = FALSE] %*% beta)
    adjusted <- if (use_log) ts / exp(effect) else ts - effect
    df <- output$likelihood$effective - output$likelihood$estimated
    external <- native_external_record(setNames(beta[seq_along(columns)], names), block, df,
      columns, names(td), adjusted, use_log)
    external$effects <- effects[seq_along(columns)]
    output$external_regression <- external
    output$model$external_regression <- external$table
    output$diagnostics$td_regression <- external$joint
  }
  output
}

native_attach_fixed <- function(output, ts, fixed, obs, method) {
  terms <- fixed$terms
  indices <- round(as.numeric(stats::time(ts)[terms$position]) * stats::frequency(ts))
  month <- 1 + (indices %% stats::frequency(ts)) * 12 / stats::frequency(ts)
  dates <- sprintf("%04d-%02d-01", indices %/% stats::frequency(ts), month)
  added <- data.frame(name = sprintf("%s (%s)", terms$type, dates), type = terms$type,
    position = as.integer(terms$position), coefficient = terms$coefficient, autoout = FALSE)
  key <- if (method == "x13") "variables" else "outliers"
  v <- output$model[[key]]
  n <- length(v$position)
  if (method == "x13") {
    added$type_index <- match(terms$type, c("AO", "LS", "TC", "SO")) - 1L
    added$regeffect <- fixed$effects
    added <- as.list(added)
    added$columns <- lapply(fixed$columns, function(x) x[obs])
    if (is.null(v$autoout)) v$autoout <- rep(TRUE, n)
    for (field in names(added)) v[[field]] <- c(added[[field]], v[[field]])
  } else v <- rbind(added, v)
  v$fixed <- c(rep(TRUE, nrow(terms)), rep(FALSE, n))
  output$model[[key]] <- v
  output
}

# The SEATS decomposition was fitted to the regression-adjusted input.
# Allocate deterministic effects on each dated segment of the merged output.
native_restore_tramo <- function(output, ts, design, effects, beta, obs) {
  log <- isTRUE(output$model$log)
  restore <- function(series, component) {
    if (!length(series)) return(series)
    idx <- switch(component, Series = effects != "Undefined", Trend = effects == "Trend",
      Seasonal = effects %in% c("Seasonal", "CalendarEffect"), Calendar = effects == "CalendarEffect",
      SeasonallyAdjusted = effects %in% c("Trend", "Irregular", "SeasonallyAdjusted"),
      Irregular = effects == "Irregular")
    if (!any(idx)) return(series)
    pos <- round((as.numeric(stats::time(series)) - stats::tsp(ts)[1]) * stats::frequency(ts)) + obs[1]
    effect <- drop(design[pos, idx, drop = FALSE] %*% beta[idx])
    if (log) series * exp(effect) else series + effect
  }
  for (i in seq_len(nrow(output$merged))) {
    component <- output$merged$component[i]
    if (component == "Series" && output$merged$information[i] == "Value")
      output$merged$values[[i]] <- ts
    else if (output$merged$information[i] %in% c("Value", "Forecast", "Backcast"))
      output$merged$values[[i]] <- restore(output$merged$values[[i]], component)
  }
  output$finalSA <- restore(output$finalSA, "SeasonallyAdjusted")
  output$finalTrend <- restore(output$finalTrend, "Trend")
  output$finalIrregular <- restore(output$finalIrregular, "Irregular")
  output$finalSeasonal <- restore(output$finalSeasonal, "Seasonal")
  output$calendar_effect <- restore(output$calendar_effect %||% (ts * 0 + as.integer(log)), "Calendar")
  future <- which(output$merged$component == "Series" & output$merged$information == "Forecast")
  if (length(future)) {
    dates <- output$merged$values[[future]]
    output$calendar_effect_forecast <- restore(output$calendar_effect_forecast %||%
      (dates * 0 + as.integer(log)), "Calendar")
    # RegSarimaModel reports y_ef before restoration of fixed effects.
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
