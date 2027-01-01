#include "batch_job.hpp"
#include "rcpp_tramo_fit.hpp"
#include "rcpp_combined_seasonality.hpp"
#include <kalos/tramo_seats_pipeline.hpp>
#include <kalos/calendar_generation.hpp>
#include <cmath>

namespace {
Rcpp::List wrap_wk_test(const kalos::seats_wk_test& test) {
    const auto number = [](double x) { return std::isfinite(x) ? x : NA_REAL; };
    return Rcpp::List::create(Rcpp::_["status"] = test.status, Rcpp::_["n"] = test.n,
        Rcpp::_["estimate"] = number(test.estimate), Rcpp::_["theory"] = number(test.theory),
        Rcpp::_["standard_error"] = number(test.standard_error), Rcpp::_["p_value"] = number(test.p_value));
}

Rcpp::List wrap_wk_diagnostics(const kalos::seats_wk_diagnostics& wk) {
    return Rcpp::List::create(Rcpp::_["seasonal_variance"] = wrap_wk_test(wk.seasonal_variance),
        Rcpp::_["irregular_variance"] = wrap_wk_test(wk.irregular_variance),
        Rcpp::_["cross_correlation"] = wrap_wk_test(wk.cross_correlation));
}

void attach_extraction_model(Rcpp::List& output, const kalos::seats_extract_wk_result& extraction) {
    output["parameters_cut_off"] = extraction.parameters_cut_off;
    output["model_approximated"] = extraction.model_approximated;
    output["noisy_model_used"] = extraction.noisy_model_used;
    output["model_changed"] = extraction.model_changed;
    if (!extraction.effective_model) {
        output["effective_model"] = R_NilValue;
        return;
    }
    const auto& model = *extraction.effective_model;
    const auto orders = model.orders();
    output["effective_model"] = Rcpp::List::create(
        Rcpp::_["period"] = model.period,
        Rcpp::_["p"] = orders[0], Rcpp::_["d"] = orders[1], Rcpp::_["q"] = orders[2],
        Rcpp::_["bp"] = orders[3], Rcpp::_["bd"] = orders[4], Rcpp::_["bq"] = orders[5],
        Rcpp::_["phi"] = model.phi, Rcpp::_["bphi"] = model.bphi,
        Rcpp::_["theta"] = model.theta, Rcpp::_["btheta"] = model.btheta,
        Rcpp::_["mean_correction"] = model.mean_correction, Rcpp::_["log"] = model.log,
        Rcpp::_["innovation_variance"] = model.innovation_variance,
        Rcpp::_["noise_variance"] = model.noise_variance);
}

void attach_wk_diagnostics(Rcpp::List& output, const kalos::seats_extract_wk_result& extraction) {
    attach_extraction_model(output, extraction);
    if (extraction.fact("status") == "ok")
        output["diagnostics"] = Rcpp::List::create(Rcpp::_["seats_wk"] = wrap_wk_diagnostics(extraction.wk_diagnostics));
}

Rcpp::List stock_seats_diagnostics(const kalos::seats_extract_wk_result& extraction, int frequency, bool log) {
    auto diagnostics = wrap_si_diagnostics(kalos::seats_si_seasonality(extraction.final_components(), frequency, log));
    if (extraction.fact("status") == "ok")
        diagnostics["seats_wk"] = wrap_wk_diagnostics(extraction.wk_diagnostics);
    return diagnostics;
}

Rcpp::DataFrame component_table(const std::vector<kalos::seats_component_series>& rows) {
    const char* components[] = {"Series", "Trend", "Seasonal", "SeasonallyAdjusted", "Irregular", "CalendarEffect"};
    const char* information[] = {"Value", "Stdev", "Forecast", "StdevForecast", "Backcast", "StdevBackcast"};
    Rcpp::CharacterVector type(rows.size()), info(rows.size());
    Rcpp::NumericVector year(rows.size());
    Rcpp::IntegerVector month(rows.size());
    Rcpp::List values(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        type[i] = components[static_cast<int>(row.component)];
        info[i] = information[static_cast<int>(row.information)];
        year[i] = static_cast<double>(row.start_year);
        month[i] = row.start_month;
        values[i] = row.values;
    }
    values.attr("class") = "AsIs";
    return Rcpp::DataFrame::create(Rcpp::_["component"] = type, Rcpp::_["information"] = info,
        Rcpp::_["start_year"] = year, Rcpp::_["start_month"] = month, Rcpp::_["values"] = values);
}
}

// [[Rcpp::export(name = ".native_seats_extract_wk", rng = false)]]
Rcpp::List native_seats_extract_wk(const Rcpp::List& spec, const Rcpp::List& calendar,
        std::vector<double> series) {
    kalos::tramo_seats_model_request r;
    r.series.swap(series);
    const Rcpp::NumericVector start = calendar["start"];
    r.frequency = r.period = Rcpp::as<int>(calendar["frequency"]);
    r.start_year = start[0];
    if (r.frequency != 4 && r.frequency != 12) Rcpp::stop("expected quarterly or monthly data");
    r.start_month = (static_cast<int>(start[1]) - 1) * (12 / r.frequency) + 1;
    r.phi = Rcpp::as<std::vector<double>>(spec["phi"]);
    r.theta = Rcpp::as<std::vector<double>>(spec["theta"]);
    r.bphi = Rcpp::as<std::vector<double>>(spec["bphi"]);
    r.btheta = Rcpp::as<std::vector<double>>(spec["btheta"]);
    r.d = spec["d"];
    r.bd = spec["bd"];
    r.log = spec["log"];
    r.mean_correction = spec["mean_correction"];
    r.innovation_variance = spec["innovation_variance"];
    r.forecast_count = spec["forecast"];
    r.backcast_count = spec["backcast"];
    r.xl = spec["xl"];
    r.epsphi = spec["epsphi"];
    r.rmod = spec["rmod"];
    r.smod = spec["smod"];
    r.smod_pi = spec["smod_pi"];
    const std::string mode = spec["approximation"];
    r.mode = mode == "legacy" ? kalos::seats_approx_mode::legacy :
             mode == "none" ? kalos::seats_approx_mode::none : kalos::seats_approx_mode::noisy;
    r.components_method = Rcpp::as<std::string>(spec["method"]) == "burman" ?
        kalos::seats_components_method::burman : kalos::seats_components_method::kalman_smoother;
    r.bias = Rcpp::as<std::string>(spec["bias"]) == "legacy" ?
        kalos::seats_bias_correction::legacy : kalos::seats_bias_correction::none;
    const auto result = kalos::seats_extract_wk(r);
    auto output = Rcpp::List::create(Rcpp::_["status"] = result.fact("status"),
        Rcpp::_["initial"] = component_table(result.initial_components()),
        Rcpp::_["final"] = component_table(result.final_components()));
    attach_wk_diagnostics(output, result);
    return output;
}

namespace {
kalos::TramoOutlierKind tramo_outlier_kind(const std::string& code) {
    if (code == "AO") return kalos::TramoOutlierKind::Ao;
    if (code == "LS") return kalos::TramoOutlierKind::Ls;
    if (code == "TC") return kalos::TramoOutlierKind::Tc;
    if (code == "SO") return kalos::TramoOutlierKind::So;
    Rcpp::stop("Unknown fitted outlier type.");
}
}

// [[Rcpp::export(name = ".native_seats_from_tramo", rng = false)]]
Rcpp::List native_seats_from_tramo(const Rcpp::List& spec, const Rcpp::List& calendar,
        std::vector<double> series, Rcpp::DataFrame outliers) {
    kalos::TramoFitResult fit;
    fit.status = "available";
    auto& builder = fit.builder;
    const Rcpp::NumericVector start = calendar["start"];
    builder.annual_frequency = Rcpp::as<int>(calendar["frequency"]);
    builder.domain_year = builder.estimation_year = static_cast<int>(start[0]);
    builder.domain_position = builder.estimation_position = static_cast<int>(start[1]) - 1;
    builder.domain_length = builder.estimation_length = static_cast<int>(series.size());
    builder.interpolated.swap(series);
    fit.orders.d = spec["d"];
    fit.orders.bd = spec["bd"];
    auto append = [&](const char* name, int& order) {
        const auto values = Rcpp::as<std::vector<double>>(spec[name]);
        order = static_cast<int>(values.size());
        fit.parameters.insert(fit.parameters.end(), values.begin(), values.end());
    };
    append("phi", fit.orders.p);
    append("bphi", fit.orders.bp);
    append("theta", fit.orders.q);
    append("btheta", fit.orders.bq);
    fit.log = spec["log"];
    fit.mean = spec["mean_correction"];
    fit.ls_ssq = spec["ssq"];
    fit.ls_eff = spec["effective"];
    fit.ls_npar = spec["estimated"];
    const Rcpp::CharacterVector types = outliers["type"];
    const Rcpp::IntegerVector positions = outliers["position"];
    const Rcpp::NumericVector coefficients = outliers["coefficient"];
    for (R_xlen_t i = 0; i < types.size(); ++i) {
        kalos::TramoFitVariable variable;
        variable.type = tramo_outlier_kind(Rcpp::as<std::string>(types[i]));
        variable.position = positions[i] - 1;
        variable.coefficient = coefficients[i];
        fit.variables.push_back(variable);
    }
    const auto result = kalos::run_tramo_seats_pipeline(fit, spec["backcast"], spec["forecast"]);
    auto output = Rcpp::List::create(Rcpp::_["status"] = result.extraction.fact("status"),
        // Effective-horizon echo pair, mirroring the X-13 automatic envelope
        // (src/rcpp_x13_automatic.cpp:287-288): the converted month counts the
        // SEATS kernel actually ran; fail-closed 0/0 whenever no extraction ran.
        Rcpp::_["effective_backcast"] = result.effective_backcast,
        Rcpp::_["effective_forecast"] = result.effective_forecast,
        Rcpp::_["initial"] = component_table(result.extraction.initial_components()),
        Rcpp::_["final"] = component_table(result.extraction.final_components()),
        Rcpp::_["merged"] = component_table(result.finals));
    attach_wk_diagnostics(output, result.extraction);
    return output;
}

namespace {
Rcpp::List collect_rsa0(const kalos::tramo_seats_rsa0_result& result, int forecast, int frequency) {
    const auto& fitted = result.preprocessing;
    const auto& model = fitted.model;
    const auto& decomposition = result.decomposition;
    // Both projections receive the month counts normalized at the R boundary.
    const auto errors = kalos::tramo_tr0_forecast_errors(fitted, forecast);
    auto residuals = wrap_monthly_tramo_residuals(fitted.residuals.values, fitted.residuals.standard_error, 2, frequency);
    residuals["start"] = Rcpp::NumericVector::create(
        static_cast<double>(fitted.residuals.start_year), fitted.residuals.start_month);
    Rcpp::NumericMatrix covariance(1, 1);
    covariance(0, 0) = fitted.mean_variance;
    auto output = Rcpp::List::create(
        Rcpp::_["regression_covariance"] = covariance,
        Rcpp::_["status"] = decomposition.extraction.fact("status"),
        // Effective-horizon echo pair (see .native_seats_from_tramo): the
        // decomposition pipeline's own month counts, fail-closed 0/0.
        Rcpp::_["effective_backcast"] = decomposition.effective_backcast,
        Rcpp::_["effective_forecast"] = decomposition.effective_forecast,
        Rcpp::_["residuals"] = residuals,
        Rcpp::_["diagnostics"] = stock_seats_diagnostics(decomposition.extraction, frequency, model.log),
        Rcpp::_["series_forecast_stdev_status"] = errors.status,
        Rcpp::_["series_forecast_stdev"] = errors.standard_errors,
        Rcpp::_["model"] = Rcpp::List::create(
            Rcpp::_["d"] = model.d, Rcpp::_["bd"] = model.bd,
            Rcpp::_["orders"] = Rcpp::IntegerVector::create(
                Rcpp::_["p"] = static_cast<int>(model.phi.size()), Rcpp::_["d"] = model.d,
                Rcpp::_["q"] = static_cast<int>(model.theta.size()), Rcpp::_["bp"] = static_cast<int>(model.bphi.size()),
                Rcpp::_["bd"] = model.bd, Rcpp::_["bq"] = static_cast<int>(model.btheta.size())),
            Rcpp::_["phi"] = model.phi, Rcpp::_["bphi"] = model.bphi,
            Rcpp::_["theta"] = model.theta, Rcpp::_["btheta"] = model.btheta,
            Rcpp::_["log"] = model.log, Rcpp::_["mean_correction"] = model.mean_correction,
            Rcpp::_["mean_coefficient"] = fitted.mean_coefficient,
            Rcpp::_["innovation_variance"] = model.innovation_variance),
        Rcpp::_["likelihood"] = Rcpp::List::create(
            Rcpp::_["log_likelihood"] = fitted.log_likelihood, Rcpp::_["ssq"] = fitted.residual_ssq,
            Rcpp::_["effective"] = fitted.effective_observations, Rcpp::_["estimated"] = fitted.estimated_parameters,
            Rcpp::_["arma"] = Rcpp::List::create(
                Rcpp::_["score"] = fitted.arma_score, Rcpp::_["covariance"] = fitted.arma_covariance)),
        Rcpp::_["initial"] = component_table(decomposition.extraction.initial_components()),
        Rcpp::_["final"] = component_table(decomposition.extraction.final_components()),
        Rcpp::_["merged"] = component_table(decomposition.finals));
    attach_extraction_model(output, decomposition.extraction);
    return output;
}
} // namespace

// [[Rcpp::export(name = ".native_tramoseats_rsa0", rng = false)]]
SEXP native_tramoseats_rsa0(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, int frequency = 12, bool defer = false) {
    return rkalos_batch::submit(defer, [=] {
        return kalos::run_tramo_seats_rsa0_at_frequency(series, year, month, backcast, forecast, frequency);
    }, [=](const auto& result) {
        return collect_rsa0(result, forecast, frequency);
    });
}

namespace {
Rcpp::List wrap_automatic_seats(const kalos::tramo_seats_automatic_result& fit,
        const kalos::tramo_tr0_forecast_errors_result& errors) {
    const auto& decomposition = fit.decomposition;
    auto result = wrap_tramo_preprocessing(fit.preprocessing);
    result["diagnostics"] = stock_seats_diagnostics(decomposition.extraction,
        fit.preprocessing.builder.annual_frequency, fit.preprocessing.log);
    result["series_forecast_stdev_status"] = errors.status;
    result["series_forecast_stdev"] = errors.standard_errors;
    result["status"] = decomposition.extraction.fact("status");
    // Effective-horizon echo pair (see .native_seats_from_tramo): the
    // decomposition pipeline's own month counts, fail-closed 0/0; served on
    // the RSA1/RSA3/RSAfull envelopes from this shared wrapper.
    result["effective_backcast"] = decomposition.effective_backcast;
    result["effective_forecast"] = decomposition.effective_forecast;
    attach_extraction_model(result, decomposition.extraction);
    result["initial"] = component_table(decomposition.extraction.initial_components());
    result["final"] = component_table(decomposition.extraction.final_components());
    result["merged"] = component_table(decomposition.finals);
    return result;
}
}  // namespace

// [[Rcpp::export(name = ".native_tramoseats_rsa1", rng = false)]]
SEXP native_tramoseats_rsa1(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, int frequency = 12, bool defer = false) {
    return rkalos_batch::submit(defer, [=] {
        return kalos::run_tramo_seats_rsa1_at_frequency(series, year, month, backcast, forecast, frequency);
    }, [forecast](const auto& fit) {
        return wrap_automatic_seats(fit, kalos::tramo_tr1_forecast_errors(fit.preprocessing, forecast));
    });
}

// [[Rcpp::export(name = ".native_tramoseats_rsa3", rng = false)]]
SEXP native_tramoseats_rsa3(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, int frequency = 12, bool defer = false) {
    return rkalos_batch::submit(defer, [=] {
        return kalos::run_tramo_seats_rsa3_at_frequency(series, year, month, backcast, forecast, frequency);
    }, [forecast](const auto& fit) {
        return wrap_automatic_seats(fit, kalos::tramo_tr3_forecast_errors(fit.preprocessing, forecast));
    });
}

namespace {
Rcpp::List wrap_calendar_fit(const kalos::tramo_seats_automatic_result& fit, int forecast) {
    const auto& model = fit.preprocessing;
    auto result = wrap_automatic_seats(fit, kalos::tramo_selected_forecast_errors(model, forecast));
    attach_tramo_calendar(result, model.calendar);
    result["calendar_effect_forecast"] = Rcpp::NumericVector(0);
    for (const auto& row : fit.decomposition.finals) {
        if (row.component != kalos::seats_component::series ||
            (row.information != kalos::seats_information::value &&
             row.information != kalos::seats_information::forecast)) continue;
        kalos::calendar_domain domain{static_cast<int>(row.start_year), row.start_month, model.builder.annual_frequency,
                                      static_cast<int>(row.values.size())};
        const char* key = row.information == kalos::seats_information::value ? "calendar_effect" : "calendar_effect_forecast";
        result[key] = kalos::tramo_stock_calendar_effect_original_scale(model.calendar, domain, model.log);
    }
    return result;
}
}

// [[Rcpp::export(name = ".native_tramoseats_rsafull", rng = false)]]
SEXP native_tramoseats_rsafull(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, int frequency = 12, bool defer = false) {
    return rkalos_batch::submit(defer, [=] {
        return kalos::run_tramo_seats_rsafull_at_frequency(series, year, month, backcast, forecast, frequency);
    }, [forecast](const auto& fit) {
        return wrap_calendar_fit(fit, forecast);
    });
}

// [[Rcpp::export(name = ".native_tramoseats_tested_calendar", rng = false)]]
SEXP native_tramoseats_tested_calendar(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, const std::string& preset, int frequency = 12, bool defer = false) {
    return rkalos_batch::submit(defer, [=] {
        auto fit = kalos::estimate_tramo_tested_calendar(series, year, month, preset, frequency);
        auto decomposition = kalos::run_tramo_seats_pipeline(fit, backcast, forecast);
        return kalos::tramo_seats_automatic_result{std::move(fit), std::move(decomposition)};
    }, [forecast](const auto& fit) { return wrap_calendar_fit(fit, forecast); });
}

namespace {
template<class T>
void read_option(const Rcpp::List& options, const char* name, T& value) {
    if (options.containsElementNamed(name)) value = Rcpp::as<T>(options[name]);
}

kalos::TramoCalendarControl read_calendar(const Rcpp::List& options, const std::string& preset) {
    auto result = kalos::tramo_template_calendar(preset);
    auto& terms = result.terms;
    using TD = kalos::TramoTradingDays;
    if (options.containsElementNamed("td")) {
        const auto td = Rcpp::as<std::string>(options["td"]);
        if (td == "None") terms.trading_days = TD::None;
        else if (td == "WorkingDays") terms.trading_days = TD::WorkingDays;
        else if (td == "TradingDays") terms.trading_days = TD::TradingDays;
        else if (td == "TD2c") terms.trading_days = TD::TD2c;
        else if (td == "TD3") terms.trading_days = TD::TD3;
        else if (td == "TD3c") terms.trading_days = TD::TD3c;
        else if (td == "TD4") terms.trading_days = TD::TD4;
        else Rcpp::stop("Unknown trading-day grouping.");
    }
    if (options.containsElementNamed("test")) {
        const auto test = Rcpp::as<std::string>(options["test"]);
        terms.test_days = test != "None";
        result.joint_test = test == "Joint_F";
    }
    read_option(options, "automatic", result.automatic);
    if (options.containsElementNamed("criterion")) {
        const auto method = Rcpp::as<std::string>(options["criterion"]);
        using Selection = kalos::TramoCalendarControl::Selection;
        result.selection = method == "Aic" ? Selection::Aicc :
            method == "Bic" ? Selection::Bic : Selection::FTest;
        result.automatic = true;
    }
    read_option(options, "tested_td", terms.tested_td);
    if (terms.tested_td) {
        result.automatic = false;
        terms.trading_days = TD::None;
    }
    read_option(options, "auto_adjust", result.auto_adjust);
    if (options.containsElementNamed("adjust")) {
        const auto adjust = Rcpp::as<std::string>(options["adjust"]);
        terms.preadjustment = adjust == "LeapYear" ? kalos::tramo_lop::leap_year :
            adjust == "LengthOfPeriod" ? kalos::tramo_lop::length_of_period : kalos::tramo_lop::none;
    }
    read_option(options, "ptest", result.significance);
    if (result.automatic) terms.test_days = true;
    if (options.containsElementNamed("lp")) {
        const auto lp = Rcpp::as<std::string>(options["lp"]);
        terms.leap_year = lp != "None";
        terms.length_of_period = lp == "LengthOfPeriod";
    }
    if (terms.trading_days == TD::None && !result.automatic) terms.leap_year = false;
    read_option(options, "stock_day", terms.stock_day);
    if (terms.stock_day) {
        if (result.automatic && !options.containsElementNamed("test")) terms.test_days = false;
        result.automatic = false;
        terms.trading_days = TD::TradingDays;
        terms.leap_year = false;
    }
    if (options.containsElementNamed("easter")) {
        const auto easter = Rcpp::as<std::string>(options["easter"]);
        terms.easter = easter != "Unused";
        terms.easter_end_position = easter == "IncludeEasterMonday" ? 1 : easter == "IncludeEaster" ? 0 : -1;
    }
    read_option(options, "easter_test", terms.test_easter);
    read_option(options, "duration", terms.easter_duration);
    read_option(options, "julian", terms.julian);
    return result;
}

kalos::TramoSeatsControl read_seats(const Rcpp::List& options) {
    kalos::TramoSeatsControl result;
    read_option(options, "ma_boundary", result.xl);
    read_option(options, "trend_boundary", result.rmod);
    read_option(options, "seas_boundary", result.smod);
    read_option(options, "seas_boundary_unique", result.smod_pi);
    read_option(options, "seas_tolerance", result.epsphi);
    if (options.containsElementNamed("bias") && !Rcpp::as<bool>(options["bias"]))
        result.bias = kalos::seats_bias_correction::none;
    if (options.containsElementNamed("algorithm") && Rcpp::as<std::string>(options["algorithm"]) == "KalmanSmoother")
        result.method = kalos::seats_components_method::kalman_smoother;
    if (options.containsElementNamed("approximation")) {
        const auto mode = Rcpp::as<std::string>(options["approximation"]);
        if (mode == "None") result.mode = kalos::seats_approx_mode::none;
        if (mode == "Noisy") result.mode = kalos::seats_approx_mode::noisy;
    }
    return result;
}
}

// [[Rcpp::export(name = ".native_tramoseats_controlled", rng = false)]]
SEXP native_tramoseats_controlled(const std::vector<double>& series, int year, int month,
        int backcast, int forecast, const std::string& preset, const Rcpp::List& control,
        int frequency = 12, bool defer = false) {
    // Convert to value types before submitting work to the batch thread.
    kalos::TramoFitControl options;
    kalos::TramoSeatsControl seats;
    if (control.containsElementNamed("calendar")) {
        const auto calendar = Rcpp::as<Rcpp::List>(control["calendar"]);
        options.calendar = read_calendar(calendar, preset);
        read_option(calendar, "fixed_td", options.fixed_td);
        if (calendar.containsElementNamed("fixed_lp")) options.fixed_lp = Rcpp::as<double>(calendar["fixed_lp"]);
        if (calendar.containsElementNamed("fixed_easter")) options.fixed_easter = Rcpp::as<double>(calendar["fixed_easter"]);
    }
    if (control.containsElementNamed("regressors")) {
        const auto matrix = Rcpp::as<Rcpp::NumericMatrix>(control["regressors"]);
        if (matrix.nrow() != static_cast<long long>(series.size()) + backcast + forecast)
            Rcpp::stop("TRAMO regression rows must cover backcasts, observations and forecasts.");
        auto x = std::make_shared<kalos::TramoRegressors>();
        x->first_period = 1LL * year * frequency + month - 1 - backcast;
        for (int j = 0; j < matrix.ncol(); ++j) {
            const auto column = matrix.column(j);
            x->columns.emplace_back(column.begin(), column.end());
        }
        if (control.containsElementNamed("unallocated")) {
            x->unallocated = Rcpp::as<std::vector<bool>>(control["unallocated"]);
            if (x->unallocated.size() != x->columns.size())
                Rcpp::stop("Expected an allocation flag per TRAMO regressor.");
        }
        if (!options.calendar) options.calendar = kalos::tramo_template_calendar(preset);
        options.calendar->terms.regressors = std::move(x);
    }
    if (control.containsElementNamed("seats")) seats = read_seats(control["seats"]);
    read_option(control, "fixed_drift", seats.fixed_drift);
    read_option(control, "fixed_effect", options.fixed_effect);
    if (control.containsElementNamed("unallocated_effect")) {
        const auto retain = Rcpp::as<std::vector<double>>(control["unallocated_effect"]);
        if (retain.size() != series.size() || (!options.fixed_effect.empty() && options.fixed_effect.size() != series.size()))
            Rcpp::stop("Fixed effects must match the observation domain.");
        // Avoid undoing a log-scale preadjustment by multiplying by the
        // same factor. Even one ULP can change a near-unit-root SEATS fit.
        seats.original_series = series;
        seats.allocated_effect = options.fixed_effect;
        if (seats.allocated_effect.empty()) seats.allocated_effect.resize(series.size());
        for (std::size_t i = 0; i < series.size(); ++i) seats.allocated_effect[i] -= retain[i];
    }
    read_option(control, "fixed_parameters", options.fixed_parameters);
    read_option(control, "initial_parameters", options.initial_parameters);
    read_option(control, "precision", options.precision);
    read_option(control, "unit_root_limit", options.unit_root_limit);
    read_option(control, "fct", options.fct);
    read_option(control, "ml_outliers", options.outliers_ml);
    read_option(control, "robust_transform", options.transform_outliers);
    read_option(control, "ami_compare", options.ami_compare);
    read_option(control, "accept_airline", options.accept_airline);
    read_option(control, "pcr", options.pcr);
    read_option(control, "tsig", options.tsig);
    read_option(control, "reduce_va", options.reduce_va);
    read_option(control, "cancel", options.cancel);
    read_option(control, "ub1", options.ub1);
    read_option(control, "ub2", options.ub2);
    if (control.containsElementNamed("orders")) {
        const auto o = Rcpp::as<std::vector<int>>(control["orders"]);
        options.orders = kalos::TramoOrders{o.at(0), o.at(1), o.at(2), o.at(3), o.at(4), o.at(5)};
    }
    if (control.containsElementNamed("mean")) options.mean = Rcpp::as<bool>(control["mean"]);
    if (control.containsElementNamed("transform")) {
        const auto fn = Rcpp::as<std::string>(control["transform"]);
        if (fn == "auto") options.transform = kalos::tramo_transform_function::automatic;
        else if (fn == "log") options.transform = kalos::tramo_transform_function::log;
        else if (fn == "none") options.transform = kalos::tramo_transform_function::none;
        else Rcpp::stop("Unknown TRAMO transformation.");
    }
    if (control.containsElementNamed("critical_value")) options.critical_value = control["critical_value"];
    if (control.containsElementNamed("tcrate")) options.tcrate = control["tcrate"];
    if (control.containsElementNamed("outlier_types")) {
        options.outlier_types.emplace();
        for (const auto& type : Rcpp::as<std::vector<std::string>>(control["outlier_types"]))
            options.outlier_types->push_back(tramo_outlier_kind(type));
    }
    if (control.containsElementNamed("outliers")) {
        const auto terms = Rcpp::as<Rcpp::DataFrame>(control["outliers"]);
        const auto positions = Rcpp::as<std::vector<int>>(terms["position"]);
        const auto types = Rcpp::as<std::vector<std::string>>(terms["type"]);
        for (std::size_t i = 0; i < positions.size(); ++i) {
            if (positions[i] < 1) Rcpp::stop("Outlier positions must be positive.");
            options.outliers.emplace_back(positions[i] - 1, tramo_outlier_kind(types.at(i)));
        }
    }
    if (control.containsElementNamed("allow_endpoint_gaps"))
        options.allow_endpoint_gaps = Rcpp::as<bool>(control["allow_endpoint_gaps"]);
    if (control.containsElementNamed("estimation")) {
        const auto span = Rcpp::as<std::vector<int>>(control["estimation"]);
        if (span.size() != 2 || span.front() < 1) Rcpp::stop("Invalid TRAMO estimation span.");
        options.estimation_begin = span.front() - 1;
        options.estimation_end = span.back();
    }
    if (control.containsElementNamed("detection")) {
        const auto span = Rcpp::as<std::vector<int>>(control["detection"]);
        if (span.empty()) options.detection_end = 0;
        else {
            if (span.front() < 1) Rcpp::stop("Outlier detection must start within the series.");
            options.detection_begin = span.front() - 1;
            options.detection_end = span.at(1);
        }
    }
    const bool calendar = options.calendar || preset == "TR2" || preset == "TR4" || preset == "TR5" || preset == "TRfull";
    return rkalos_batch::submit(defer, [=] {
        auto fit = kalos::estimate_tramo_controlled(series, year, month, preset, frequency, options);
        auto decomposition = kalos::run_tramo_seats_pipeline(fit, backcast, forecast, seats);
        return kalos::tramo_seats_automatic_result{std::move(fit), std::move(decomposition)};
    }, [forecast, calendar](const auto& fit) {
        if (calendar) return wrap_calendar_fit(fit, forecast);
        return wrap_automatic_seats(fit, kalos::tramo_selected_forecast_errors(fit.preprocessing, forecast));
    });
}
