# Item 21-H M4: the automatic-spec X-13 fit — the qualified stage-Z pipeline
# (docs/contracts/x13-automatic-pipeline-contract.md) at the R boundary. The
# request arrives as the decoder-equivalent module state in the rsa-template
# shape (transform / automodel / outliers / ami / regression; the X-11 block
# keeps the flat fit conventions). NOTHING is promoted to a default except the
# maintainer sigma-rule default: every module scalar is required request data
# (the core applies no defaults either), a missing or malformed entry is
# refused with an explicit error before anything runs, and the raw entry
# answers the pinned fail-closed statuses verbatim. The X-11 block is the
# decoder automatic surface: one "msr" request per calendar period and the
# automatic Henderson length 0 are the pinned G4 facts, not user options. The
# X-11 horizons (item 21-H.4) are R-qualified over the horizon envelope: month
# counts, a negative count meaning |h| annual frequencies (the core normalizes);
# the initialStep route extends the downstream composition (out, d10..c17) on the
# calendar shifted by the backcast, while the decision chain, the landing model
# and the preadjustment inputs stay horizon-invariant
# (capabilities()$automatic_fit$horizon_envelope). Sigma: NULL (or omitted) receives the
# maintainer default "legacy" — the decision of 2026-11-17, applied here at
# the interface while the core keeps its explicitness contract and the raw
# entry still answers the pinned "unsupported:x13 fit requires an explicit
# sigma policy" for a missing policy; the $sigma_provenance echo reports
# "legacy (default)" against an explicitly stated policy ("legacy (explicit)"
# / "accurate (explicit)"), the schema-v2 restricted_fit semantics extended to
# this surface. Calendar and user-variable detection are deferred to
# 21-I: their flags are exposed and the core answers the explicit unsupported
# status. Automatic trading-days detection runs the core's pinned ATD machine
# at the requested clustering and the core's default estimation tolerance (the
# td_clustering pass-through of the 21-I stage-3 envelope amendment: the
# maintainer ruling (c) of 2026-11-28 promotes td_clustering alone, 0 = td2 ...
# 8 = td7, default 0 = the header default that every pre-amendment request
# carried), and easter detection runs the core's pinned EasterDetectionModule
# battery at the decoder's default candidate durations and estimation tolerance
# (21-I stages 1-2; the automatic spec promotes no other td_* or easter_*
# option). There is NO silent
# fallback anywhere: outside the scope envelope the result carries the pinned
# unsupported:/failed: status with the complete provenance echo, never a
# restricted fit. capabilities()$automatic_fit reports the envelope.
.auto_required_entry <- function(module, name, kind, value) {
  label<-paste0("automatic spec ",module,"$",name)
  if(is.null(value))
    stop(label," is required request data (the automatic spec promotes no defaults).",call.=FALSE)
  if(!is.null(dim(value)) || length(value)!=1L || is.na(value)) stop(label," must be a single non-NA value.",call.=FALSE)
  if(identical(kind,"num")) {
    if(!is.numeric(value) || !is.finite(value)) stop(label," must be a number.",call.=FALSE)
    return(as.numeric(value))
  }
  if(identical(kind,"int")) {
    if(!is.numeric(value) || !is.finite(value) || abs(value) > .Machine$integer.max || value!=floor(value))
      stop(label," must be a whole number.",call.=FALSE)
    return(as.integer(value))
  }
  if(identical(kind,"lgl")) {
    if(!is.logical(value)) stop(label," must be TRUE or FALSE.",call.=FALSE)
    return(value)
  }
  if(identical(kind,"str")) {
    if(!is.character(value)) stop(label," must be a character string.",call.=FALSE)
    return(value)
  }
  stop("internal: unknown entry kind ",kind,call.=FALSE)
}
.auto_module <- function(spec, module, shape) {
  if(!is.null(spec) && !is.list(spec))
    stop("automatic spec ",module," must be a named list of module options.",call.=FALSE)
  if(is.null(spec))spec<-list()
  nms<-names(spec)
  if(length(spec)>0L && (is.null(nms) || any(nms=="")))
    stop("automatic spec ",module," entries must be named (",
      paste(names(shape),collapse=", "),").",call.=FALSE)
  unknown<-setdiff(nms,names(shape))
  if(length(unknown))
    stop("automatic spec ",module," has no option(s): ",paste(unknown,collapse=", "),".",call.=FALSE)
  out<-lapply(names(shape),function(name)
    .auto_required_entry(module,name,shape[[name]],spec[[name]]))
  names(out)<-names(shape)
  out
}
#' @rdname native_x13_fit
native_x13_fit_automatic <- function(series,transform,automodel,outliers,ami,regression,
    sigma=NULL,lower_sigma=1.5,upper_sigma=2.5,msr_policy="jdplus",mode="additive",
    backcast=0,forecast=0,frequency=NULL,start_period=NULL,first_year=NULL,
    calendar=FALSE,easter=FALSE,trading_days=FALSE,user_variables=FALSE,td_clustering=0,
    td = NULL, user = NULL, td_test = "None", control = list()) {
  native_x13_fit_automatic_product(series, transform, automodel, outliers, ami, regression, sigma,
  lower_sigma, upper_sigma, msr_policy, mode, backcast, forecast, frequency, start_period,
  first_year, calendar, easter, trading_days, user_variables, td_clustering, td, user, td_test,
  control)
}

native_x13_fit_automatic_product <- function(series,transform,automodel,outliers,ami,regression,
    sigma=NULL,lower_sigma=1.5,upper_sigma=2.5,msr_policy="jdplus",mode="additive",
    backcast=0,forecast=0,frequency=NULL,start_period=NULL,first_year=NULL,
    calendar=FALSE,easter=FALSE,trading_days=FALSE,user_variables=FALSE,td_clustering=0,
    td = NULL, user = NULL, td_test = "None", control = list(), defer = FALSE) {
  # The rsa-template module blocks; every listed entry is required (the
  # decoder hands the module state as request data — nothing is promoted).
  tr<-.auto_module(transform,"transform",list(aicc="num"))
  am<-.auto_module(automodel,"automodel",list(max_d="int",max_bd="int",ub1="num",ub2="num",
    cancel="num",precision="num",models_count="int",max_p="int",max_q="int",
    max_bp="int",max_bq="int",balanced="lgl",mixed="lgl",accept_white_noise="lgl",eps="num"))
  # types and span are validated below as a set and a window (not scalars);
  # everything else in the module is scalar request data.
  ou_spec<-outliers[setdiff(names(outliers),c('types','span'))]
  ou<-.auto_module(ou_spec,"outliers",list(used="lgl",max_round="int",
    max_outliers="int",tcrate="num"))
  if(!is.null(outliers[["span"]])) {
    sp<-outliers$span
    if(!is.numeric(sp) || !is.null(dim(sp)) || length(sp)!=2L || any(!is.finite(sp)) ||
       any(sp!=floor(sp)) || sp[1L]<1 || sp[2L]<sp[1L] || sp[2L]>length(series))
      stop("automatic spec outliers$span must be NULL or a length-2 integer vector.",call.=FALSE)
  } else sp<-NULL
  types<-outliers[["types"]]
  if(!ou$used && is.null(types)) types<-character(0)
  if(!is.character(types))
    stop("automatic spec outliers$types must be a character vector of AO, LS, TC, SO.",call.=FALSE)
  mi<-.auto_module(ami,"ami",list(precision="num",mean_precision="num",va="num",
    reduce_va="num",ljung_box_limit="num",check_mu="lgl",accept_airline="lgl",ur_limit="num"))
  rg<-.auto_module(regression,"regression",list(mean_test_initial="num",
    mean_test_final="num",tsig="num"))
  sigma_defaulted<-is.null(sigma)
  if(sigma_defaulted) sigma<-"legacy" # the maintainer 2026-11-17 product default
  if(!is.character(sigma)||length(sigma)!=1L||is.na(sigma))
    stop('The sigma weight policy must be "legacy" or "accurate" (or NULL for the maintainer default).',call.=FALSE)
  provenance<-if(sigma_defaulted) "legacy (default)" else paste0(sigma," (explicit)")
  if (!is.numeric(series) || !is.null(dim(series)) || !length(series))
    stop("series must be a nonempty univariate numeric vector or ts.", call.=FALSE)
  calendar_int <- function(value, name) .auto_required_entry("calendar", name, "int", value)
  if (stats::is.ts(series)) {
    series_frequency <- stats::frequency(series)
    ordinal <- round(stats::tsp(series)[1L] * series_frequency)
    if (abs(stats::tsp(series)[1L] * series_frequency - ordinal) > 1e-6)
      stop("series must start on an exact calendar period.", call.=FALSE)
    calendar_value <- function(value, expected, name) {
      if (!is.null(value) && calendar_int(value, name) != expected)
        stop(name, " disagrees with the ts calendar.", call.=FALSE)
      calendar_int(expected, name)
    }
    frequency <- calendar_value(frequency, series_frequency, "frequency")
    start_period <- calendar_value(start_period, ordinal %% frequency + 1, "start_period")
    first_year <- calendar_value(first_year, floor(ordinal / frequency), "first_year")
  } else {
    frequency <- calendar_int(frequency, "frequency")
    start_period <- calendar_int(start_period, "start_period")
    first_year <- calendar_int(first_year, "first_year")
  }
  f <- frequency
  start <- c(first_year, start_period)
  backcast <- calendar_int(backcast, "backcast")
  forecast <- calendar_int(forecast, "forecast")
  if (length(td) || length(user) || has_fixed_terms(control)) {
    stock_arguments <- setdiff(names(formals(native_x13_fit_automatic)), c("td", "user", "td_test", "control"))
    args <- mget(stock_arguments, envir = environment(), inherits = FALSE)
    if (sigma_defaulted) args$sigma <- NULL
    if (!stats::is.ts(series)) series <- stats::ts(series, start = start, frequency = f)
    template <- if (!trading_days) "rsa3" else if (td_clustering == 8L) "rsa5c" else "rsa4"
    spec <- list(template = template, forecast = forecast, backcast = backcast, tcrate = ou$tcrate, sigma_policy = sigma,
                 lower_sigma = lower_sigma, upper_sigma = upper_sigma, msr_policy = msr_policy)
    stock <- function(y, template, external_td, options) {
      args$series <- y
      args$control <- options
      if (external_td) {
        args$trading_days <- FALSE
        args$td_clustering <- 0L
      }
      do.call(native_x13_fit_automatic, args)
    }
    return(native_external_fit(series, spec, "x13", td, user, td_test, control, stock))
  }
  y <- as.numeric(series)
  # Provide a nonempty filter vector even for unsupported frequencies.
  # The core checks frequency before it checks the filter count.
  seasonal <- rep("msr", if (f == 4L) 4L else 12L)
  result<-.native_x13_fit_automatic(y,f,start_period,first_year,
    tr$aicc,am$max_d,am$max_bd,am$ub1,am$ub2,am$cancel,am$precision,am$models_count,
    am$max_p,am$max_q,am$max_bp,am$max_bq,am$balanced,am$mixed,am$accept_white_noise,am$eps,
    ou$used,types,sp,ou$max_round,ou$max_outliers,
    ou$tcrate,mi$precision,mi$mean_precision,mi$va,mi$reduce_va,mi$ljung_box_limit,
    mi$check_mu,mi$accept_airline,mi$ur_limit,rg$mean_test_initial,rg$mean_test_final,
    rg$tsig,calendar,easter,trading_days,user_variables,td_clustering,seasonal,sigma,lower_sigma,
    upper_sigma,msr_policy,mode,as.integer(backcast),as.integer(forecast), defer = defer, control = control)
  finish <- function(result) {
    result$sigma_provenance<-provenance
    result <- date_estimated_x13_result(result, series, start, f)
    if (length(result$residuals$tsres)) { # the estimated route's dating convention (native_x13_estimated_fit.R)
      last <- if (length(control$estimation)) control$estimation[2L] else length(series)
      first <- as.double(start[1L]) * f + start[2L] - 1L + last - length(result$residuals$tsres)
      result$residuals$tsres <- stats::ts(result$residuals$tsres,
        start = c(first %/% f, first %% f + 1), frequency = f)
    }
    if (identical(control$preprocessing, FALSE)) result$model <- NULL
    structure(result, class = "persephone_native_x13_automatic_fit")
  }
  if (defer) list(task = result, finish = finish) else finish(result)
}

date_estimated_x13_result <- function(result, series, start, f) {
  specified <- result$model$specified_calendar
  if (length(specified$terms)) {
    calendar <- result$model$calendar
    selected <- result$model$selected_calendar
    fitted <- calendar$coefficients
    if (length(selected$terms)) fitted <- setNames(selected$coefficients, selected$terms)
    # Free specified columns precede selected variables in the covariance.
    # Fixed entries do not consume a covariance row.
    terms <- c(specified$terms, names(fitted))
    fixed <- c(specified$fixed, rep(FALSE, length(fitted)))
    coefficients <- c(specified$coefficients, unname(fitted))
    order <- if (all(specified$fixed)) order(match(terms, c("td", "lp", "easter"))) else seq_along(terms)
    calendar$coefficients <- setNames(coefficients[order], terms[order])
    calendar$fixed <- fixed[order]
    result$model$calendar <- calendar
    result$model$specified_calendar <- result$model$selected_calendar <- NULL
  }
  y <- as.numeric(series)
  ordinal <- as.double(start[1L]) * f + start[2L] - 1L
  extended_ordinal <- ordinal - result$effective_backcast
  extended_length <- length(y) + result$effective_backcast + result$effective_forecast
  ext_start <- if (result$effective_backcast > 0L)
    c(floor(extended_ordinal / f), extended_ordinal %% f + 1L) else start
  observed_ts <- function(x) {
    out <- .native_result_ts(x, start = start, frequency = f)
    if (stats::is.ts(series)) attr(out, "tsp") <- stats::tsp(series)
    out
  }
  forecast_ordinal <- ordinal + length(y)
  forecast_start <- c(floor(forecast_ordinal / f), forecast_ordinal %% f + 1)
  if (length(result$series_forecast_stdev))
    result$series_forecast_stdev <- .native_result_ts(result$series_forecast_stdev, start = forecast_start, frequency = f)
  if(!is.null(result[["preadjustment"]])) { # past the fail-closed guards
    basis<-list();avail<-list()
    for(name in names(result$preadjustment$tables)) {
      tab<-result$preadjustment$tables[[name]]
      table_start <- switch(name, a1a = forecast_start, a1b = ext_start,
                            if (length(tab) == length(y)) start else ext_start)
      result$preadjustment$tables[[name]] <- if (!name %in% c("a1a", "a1b") && length(tab) == length(y))
        observed_ts(tab) else .native_result_ts(tab, start = table_start, frequency = f)
      basis[[name]]<-seq_along(tab)
      avail[[name]]<-seq_along(tab)[!is.na(tab)]
    }
    result$preadjustment$row_basis<-basis
    result$preadjustment$available_rows<-avail
  }
  if(!is.null(result[["selection"]])) { # the same record the selection wrapper delivers
    result$selection<-.x11_decorate_selection_record(result$selection,extended_ordinal,f,extended_length)
  }
  if(identical(result$status,"available")) {
    for(name in c("d10","d11","d12","d13","c17"))
      result$results[[name]] <- if (length(result$results[[name]]) == length(y))
        observed_ts(result$results[[name]]) else .native_result_ts(result$results[[name]], start = ext_start, frequency = f)
    for (name in names(result$finals$tables)) {
      table_start <- if (endsWith(name, "a")) forecast_start else if (endsWith(name, "b")) ext_start else start
      tab <- result$finals$tables[[name]]
      result$finals$tables[[name]] <- if (endsWith(name, "a") || endsWith(name, "b"))
        .native_result_ts(tab, start = table_start, frequency = f) else observed_ts(tab)
    }
    for(name in c("finalSA","finalTrend","finalIrregular"))
      result[[name]] <- observed_ts(result[[name]])
    # Public residual trading-day F-tests (M7 cutover; input-series correction
    # per the m31 dossier): computed on the reference's own input — the
    # observation-span slice of the RAW X-11 results$d11/results$d13 tables
    # from .x13_td_components (master feeds TsData.fitToDomain(X11Results
    # .getD11()/getD13(), x11.getActualDomain()) to GenericSaTests'
    # residualTradingDaysTests().saTest(false)/irrTest(false), the bytecode-
    # pinned path SaProtosUtility -> GenericSaTests -> TradingDaysTest.maTest)
    # — NOT the delivered finalSA/finalIrregular, whose fitted-outlier
    # fold-back is exactly what the reference does not test (the rsa2c
    # AO(1951-05-01) is the measured witness; outlier-free fits coincide bit
    # for bit). The tables carry the backcast prefix the effective_backcast
    # echo states, so the slice is calendar-anchored, never head(n). The
    # attach lands on the shared observed domain start (the automatic and
    # estimated routes both land here on their success path; refusals keep
    # the provenance echo and never carry the surface) — on the reference
    # working scale: the fit's preadjustment log flag (the delivered
    # envelope's preadjustment$log) makes the attach log() the tables for log
    # fits (the automatic transform decision lands on log for multiplicative
    # fits; the tables are delivered back-transformed to the reported scale)
    # and leaves additive fits on the delivered levels (no-op).
    td <- .x13_td_components(result)
    result$diagnostics <- .attach_td_tests(result$diagnostics, td$sa, td$irregular, start,
                                           isTRUE(result$preadjustment$log), frequency = f)
    if (anyNA(y)) result$n_missing <- sum(is.na(y))
    result$series <- if (anyNA(y)) result$preadjustment$tables$a1 else observed_ts(y)
  } else {
    result$records_only<-if(grepl("^failed:",result$status))
      "the machine threw inside the pinned calc body; the decision chain kept "
    else "the provenance echo is complete; the pinned fail-closed matrix refuses the request"
  }
  result$fitted<-identical(result$status,"available")
  result
}
