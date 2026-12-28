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

void attach_wk_diagnostics(Rcpp::List& output, const kalos::seats_extract_wk_result& extraction) {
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
        if (types[i] == "AO") variable.type = kalos::TramoOutlierKind::Ao;
        else if (types[i] == "LS") variable.type = kalos::TramoOutlierKind::Ls;
        else if (types[i] == "TC") variable.type = kalos::TramoOutlierKind::Tc;
        else Rcpp::stop("Unknown fitted outlier type.");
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
    return Rcpp::List::create(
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
            Rcpp::_["effective"] = fitted.effective_observations, Rcpp::_["estimated"] = fitted.estimated_parameters),
        Rcpp::_["initial"] = component_table(decomposition.extraction.initial_components()),
        Rcpp::_["final"] = component_table(decomposition.extraction.final_components()),
        Rcpp::_["merged"] = component_table(decomposition.finals));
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
    result["model_changed"] = decomposition.extraction.model_changed;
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
