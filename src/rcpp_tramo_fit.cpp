#include "rcpp_tramo_fit.hpp"
#include "rcpp_monthly_residuals.hpp"

Rcpp::List wrap_monthly_tramo_residuals(const std::vector<double>& values, double standard_error, int arma_parameters, int frequency) {
    const int lags = frequency == 4 ? 16 : 24;
    const auto lb = kalos::tramo_residual_ljung_box(values, arma_parameters, lags);
    const auto normality = kalos::tramo_residual_normality(values);
    return wrap_monthly_residuals(values, standard_error, lb, normality, lags);
}


Rcpp::List wrap_tramo_preprocessing(const kalos::TramoFitResult& fit) {
    const auto& o = fit.orders;
    auto residuals = wrap_monthly_tramo_residuals(fit.full_residuals,
        kalos::tramo_residual_standard_error(fit.ls_ssq, fit.ls_eff, fit.ls_npar),
        o.p + o.q + o.bp + o.bq - static_cast<int>(fit.fixed_arma_parameters), fit.builder.annual_frequency);
    const auto n = fit.variables.size();
    Rcpp::CharacterVector names(n), types(n);
    Rcpp::IntegerVector positions(n);
    Rcpp::NumericVector estimates(n);
    const char* outlier_types[] = {"AO", "LS", "TC", "SO"};
    for (std::size_t i = 0; i < n; ++i) {
        const auto& variable = fit.variables[i];
        names[i] = variable.name;
        types[i] = outlier_types[static_cast<int>(variable.type)];
        positions[i] = variable.position + 1;
        estimates[i] = variable.coefficient;
    }
    const int dim = static_cast<int>(fit.covariance.n);
    Rcpp::NumericMatrix covariance(dim, dim);
    for (int i = 0; i < dim; ++i)
        for (int j = 0; j < dim; ++j)
            covariance(i, j) = fit.covariance.covariance.at(i * dim + j);
    return Rcpp::List::create(
        Rcpp::_["regression_covariance"] = covariance,
        Rcpp::_["status"] = fit.status,
        Rcpp::_["model"] = Rcpp::List::create(
            Rcpp::_["orders"] = Rcpp::IntegerVector::create(Rcpp::_["p"] = o.p, Rcpp::_["d"] = o.d,
                Rcpp::_["q"] = o.q, Rcpp::_["bp"] = o.bp, Rcpp::_["bd"] = o.bd, Rcpp::_["bq"] = o.bq),
            Rcpp::_["parameters"] = fit.parameters, Rcpp::_["log"] = fit.log,
            Rcpp::_["mean_correction"] = fit.mean,
            Rcpp::_["mean_coefficient"] = fit.mean ? fit.regression_coefficients.at(0) : NA_REAL,
            Rcpp::_["outliers"] = Rcpp::DataFrame::create(Rcpp::_["name"] = names, Rcpp::_["type"] = types,
                Rcpp::_["position"] = positions, Rcpp::_["coefficient"] = estimates)),
        Rcpp::_["likelihood"] = Rcpp::List::create(
            Rcpp::_["log_likelihood"] = fit.ls_ll,
            Rcpp::_["transformation_adjustment"] = fit.ls_tadj, Rcpp::_["adjusted_log_likelihood"] = fit.ls_all,
            Rcpp::_["ssq"] = fit.ls_ssq, Rcpp::_["effective"] = fit.ls_eff, Rcpp::_["estimated"] = fit.ls_npar,
            Rcpp::_["arma"] = Rcpp::List::create(
                Rcpp::_["score"] = fit.arma_score, Rcpp::_["covariance"] = fit.arma_covariance)),
        Rcpp::_["residuals"] = residuals);
}

// [[Rcpp::export(name = ".native_tramo_tr1", rng = false)]]
Rcpp::List native_tramo_tr1(const std::vector<double>& series, int year, int month) {
    return wrap_tramo_preprocessing(kalos::estimate_tramo_tr1(series, year, month));
}

// [[Rcpp::export(name = ".native_tramo_tr3", rng = false)]]
Rcpp::List native_tramo_tr3(const std::vector<double>& series, int year, int month) {
    return wrap_tramo_preprocessing(kalos::estimate_tramo_tr3(series, year, month));
}

void attach_tramo_calendar(Rcpp::List& result, const kalos::TramoFittedCalendar& calendar) {
    const auto& selection = calendar.selection;
    std::string days = "none";
    std::vector<std::string> labels;
    if (selection.trading_days == kalos::TramoTradingDays::WorkingDays) {
        days = "working_days";
        labels.push_back("td");
    } else if (selection.trading_days != kalos::TramoTradingDays::None) {
        using TD = kalos::TramoTradingDays;
        switch (selection.trading_days) {
        case TD::TD2c: days = "td2c"; break;
        case TD::TD3: days = "td3"; break;
        case TD::TD3c: days = "td3c"; break;
        case TD::TD4: days = "td4"; break;
        default: days = "trading_days"; break;
        }
        const int dimension = kalos::tramo_trading_days_dimension(selection.trading_days);
        for (int i = 0; i < dimension; ++i)
            labels.push_back(dimension == 1 ? "td" : "td[" + std::to_string(i) + "]");
    }
    if (selection.leap_year) labels.push_back("lp");
    if (selection.easter) labels.push_back("easter");
    const auto split = calendar.coefficients.begin() + selection.regressor_count();
    Rcpp::NumericVector coefficients(split, calendar.coefficients.end());
    coefficients.attr("names") = labels;
    Rcpp::List model = result["model"];
    if (selection.regressor_count())
        model["regressor_coefficients"] = Rcpp::NumericVector(calendar.coefficients.begin(), split);
    auto details = Rcpp::List::create(Rcpp::_["trading_days"] = days,
        Rcpp::_["leap_year"] = selection.leap_year, Rcpp::_["easter"] = selection.easter,
        Rcpp::_["coefficients"] = coefficients);
    if (!calendar.fixed.empty()) {
        Rcpp::LogicalVector flags(coefficients.size());
        for (R_xlen_t j = 0; j < flags.size(); ++j) flags[j] = calendar.fixed.at(selection.regressor_count() + j);
        details["fixed"] = flags;
    }
    model["calendar"] = details;
    result["model"] = model;
}

// [[Rcpp::export(name = ".native_tramo_trfull", rng = false)]]
Rcpp::List native_tramo_trfull(const std::vector<double>& series, int year, int month) {
    const auto fit = kalos::estimate_tramo_trfull(series, year, month);
    auto result = wrap_tramo_preprocessing(fit);
    attach_tramo_calendar(result, fit.calendar);
    return result;
}
