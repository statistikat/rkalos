#include "rcpp_x11_selection_records.hpp"
#include "rcpp_external_regarima.hpp"
#include "kalos/outlier_scoring.hpp"
#include "kalos/x13_allocation.hpp"
#include "kalos/x13_automatic.hpp"
#include "kalos/x13_estimated_calendar.hpp"
#include <algorithm>
#include <cmath>

kalos::X11Options rkalos_x11_refresh_options(int frequency, SEXP controls);

// [[Rcpp::export(name = ".native_x13_refresh")]]
Rcpp::List x13_refresh(std::vector<double> y, int frequency, int year, int period,
                       Rcpp::IntegerVector orders, Rcpp::List spec, Rcpp::List calendar,
                       Rcpp::IntegerVector position, Rcpp::IntegerVector type,
                       Rcpp::NumericVector drift, Rcpp::List x11) {
    using namespace kalos;
    const int n = static_cast<int>(y.size());
    const int nb = Rcpp::as<int>(x11["backcast"]), nf = Rcpp::as<int>(x11["forecast"]);
    if ((frequency != 4 && frequency != 12) || period < 1 || period > frequency ||
        orders.size() != 6 || nb < 0 || nf < 0 || n < 1 || position.size() != type.size())
        Rcpp::stop("Invalid locked X-13 domain or model.");
    const int start = period - 1 - nb, first = (start % frequency + frequency) % frequency;
    const calendar_domain domain{year + (start - first) / frequency, first * (12 / frequency) + 1,
                                 frequency, n + nb + nf};
    X13PreadjustInput pre;
    pre.input = y;
    pre.backcast = nb;
    pre.forecast = nf;
    pre.log = Rcpp::as<bool>(spec["log"]);
    auto column = [&](X13VariableClass cls, X13Component effect, std::vector<double> values) {
        pre.variables.push_back({cls, effect, {}, {std::move(values)}});
    };
    const int clustering = Rcpp::as<int>(calendar["clustering"]);
    if (clustering >= 0) {
        if (clustering > static_cast<int>(day_clustering::td7)) Rcpp::stop("Invalid TD clustering.");
        for (auto& td : trading_days_contrast(static_cast<day_clustering>(clustering), domain))
            column(X13VariableClass::days_related, X13Component::calendar_effect, std::move(td));
    }
    if (Rcpp::as<bool>(calendar["leap_column"]))
        column(X13VariableClass::days_related, X13Component::calendar_effect,
               length_of_period_column(calendar_lop::leap_year, domain));
    const int easter = Rcpp::as<int>(calendar["easter_duration"]);
    if (easter)
        column(X13VariableClass::moving_holiday, X13Component::calendar_effect,
               easter_column(easter, easter_correction::pre_computed, -1, domain));
    if (Rcpp::as<bool>(calendar["leap_adjust"])) {
        pre.leap_forward = x13_rsa2c_leap_factors(domain, false);
        pre.leap_reverse = x13_rsa2c_leap_factors(domain, true);
        for (int i = 0; i < n; ++i) y[i] *= pre.leap_forward[nb+i];
    }
    const double tc = transitory_change_rate(frequency, Rcpp::as<double>(spec["tcrate"]));
    for (R_xlen_t i = 0; i < position.size(); ++i) {
        if (position[i] < 1 || position[i] > n || type[i] < 0 || type[i] > 3)
            Rcpp::stop("Locked outlier outside the refresh domain or unsupported type.");
        auto kind = static_cast<OutlierType>(type[i]);
        std::vector<double> values(domain.length, 0.);
        fill_outlier_column(kind, nb + position[i] - 1, frequency, tc, values);
        auto effect = kind == OutlierType::LevelShift ? X13Component::trend :
            kind == OutlierType::SeasonalOutlier ? X13Component::seasonal : X13Component::irregular;
        column(X13VariableClass::outlier, effect, std::move(values));
    }
    const bool mean = Rcpp::as<bool>(spec["mean"]);
    if (mean && drift.size() != n) Rcpp::stop("The mean regressor must span the fitted series.");
    // Keep dates, deterministic effects and the decomposition on the full
    // domain. Restrict both sides of the regression before differencing.
    int begin = 0, end = n;
    if (spec.containsElementNamed("estimation")) {
        const Rcpp::IntegerVector window = spec["estimation"];
        if (window.size() != 2 || window[0] < 1 || window[1] < window[0] || window[1] > n)
            Rcpp::stop("Invalid locked estimation period.");
        begin = window[0] - 1;
        end = window[1];
    }
    Rcpp::NumericMatrix design(end - begin, pre.variables.size() + mean);
    if (mean) std::copy(drift.begin() + begin, drift.begin() + end, design.begin());
    for (size_t j = 0; j < pre.variables.size(); ++j) {
        const auto& v = pre.variables[j].columns[0];
        for (int i = begin; i < end; ++i) design(i - begin, j + mean) = v[i+nb];
    }
    for (auto& value : y) {
        if (!std::isfinite(value) || (pre.log && value <= 0))
            Rcpp::stop("The release has invalid observations for the locked transformation.");
        if (pre.log) value = std::log(value);
    }
    if (begin != 0 || end != n) {
        y.resize(end);
        y.erase(y.begin(), y.begin() + begin);
    }
    auto fixed = spec.containsElementNamed("fixed_coefficients")
        ? Rcpp::as<Rcpp::NumericVector>(spec["fixed_coefficients"]) : Rcpp::NumericVector();
    Rcpp::List estimate = fit_regarima(std::move(y), design, orders, frequency, 0, 0, fixed);
    Rcpp::NumericVector beta = estimate["beta"];
    for (size_t j = 0; j < pre.variables.size(); ++j)
        pre.variables[j].coefficient = {beta[j+mean]};
    Rcpp::List parameters = estimate["parameters"];
    auto block = [&](const char* name) { return Rcpp::as<std::vector<double>>(parameters[name]); };
    pre.arima = ArimaForecastModel{frequency, orders[0], orders[1], orders[2], orders[3],
        orders[4], orders[5], block("ar"), block("sar"), block("ma"), block("sma"), mean};

    // Keep the original decomposition options and normal deterministic-effect
    // allocations, including returning AO/TC/LS effects to published SA.
    auto adjusted = x13_preadjust(pre);
    if (adjusted.status != "available") Rcpp::stop(adjusted.status);
    const auto mode = x11.containsElementNamed("mode")
        ? kalos_x11_rcpp::parse_mode(x11["mode"], "mode")
        : pre.log ? X11DecompositionMode::multiplicative : X11DecompositionMode::additive;
    MaskedSeries series;
    series.values = adjusted.out;
    series.missing.resize(series.values.size());
    X11Options options;
    if (x11.containsElementNamed("control"))
        options = rkalos_x11_refresh_options(frequency, x11["control"]);
    auto selection = x11_selection_pass(series, frequency, first + 1, kalos_x11_rcpp::requests(x11["seasonal"]),
        Rcpp::as<int>(x11["trend_length"]), kalos_x11_rcpp::parse_policy(Rcpp::as<std::string>(x11["sigma"]), "refresh"),
        kalos_x11_rcpp::parse_msr_policy(Rcpp::as<std::string>(x11["msr_policy"])),
        Rcpp::as<double>(x11["lower_sigma"]), Rcpp::as<double>(x11["upper_sigma"]), nb, nf, mode, {}, options);
    if (selection.status != "available") Rcpp::stop(selection.status);
    X13RestoreInput restore;
    restore.pre = std::move(adjusted);
    restore.mode = mode;
    restore.backcast = nb;
    restore.forecast = nf;
    restore.c17 = std::move(selection.c.c17.values);
    if (mode == X11DecompositionMode::log_additive) {
        kalos::detail::x13_log_additive_results(selection, options, frequency, first+1, restore.pre.out,
                                                 restore.d10, restore.d11, restore.d12, restore.d13);
    } else {
        restore.d10 = std::move(selection.d.d10.values);
        restore.d11 = std::move(selection.d.d11.values);
        restore.d12 = std::move(selection.d.d12.values);
        restore.d13 = std::move(selection.d.d13.values);
    }
    auto finals = x13_restore(restore);
    if (finals.status != "available") Rcpp::stop(finals.status);
    return Rcpp::List::create(Rcpp::_["adjusted"] = finals.d11final,
        Rcpp::_["arima"] = parameters, Rcpp::_["regression"] = beta);
}
