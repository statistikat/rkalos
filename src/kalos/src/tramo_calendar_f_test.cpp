#include "kalos/tramo_calendar_f_test.hpp"
#include "kalos/calendar_generation.hpp"
#include "kalos/linear_algebra.hpp"
#include "kalos/detail/calendar_airline_likelihood.hpp"
#include "kalos/detail/fdlibm.hpp"
#include "kalos/tramo_regression_tests.hpp"
#include "kalos/detail/special_functions.hpp"
#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/estimation_control.hpp"
#include "kalos/hannan_rissanen.hpp"
#include "kalos/outlier_scoring.hpp"
#include "kalos/tramo_outlier_rounds.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace kalos {
namespace {
using Columns = std::vector<std::vector<double>>;

RegressionDesign make_design(const Columns& columns) {
    RegressionDesign design{};
    design.columns = columns.size();
    design.fixed.resize(columns.size());
    design.coefficients.resize(columns.size());
    for (const auto& column : columns)
        design.values.insert(design.values.end(), column.begin(), column.end());
    return design;
}

struct CalendarLikelihood {
    std::vector<double> ma;
    detail::PinnedMachinePoint point;
    detail::PinnedRegressionDiagnostics regression;
    std::vector<double> covariance_diagonal;
    int dimension;
    int fixed_count = 0;

    std::vector<double> tstats() const {
        return tramo_test_tstats({point.b, covariance_diagonal, point.ssq_err, dimension,
                                  static_cast<int>(ma.size()) - fixed_count}, true);
    }
};

// RegArimaUtility.processor(true, precision): Hannan–Rissanen on the
// differenced linear model, then one warm LM pass. The final likelihood uses
// DEFAULT_COMPUTER, whose QR layout differs from the optimization objective.
CalendarLikelihood fit_calendar_likelihood(const std::vector<double>& series,
    const std::vector<double>& differences, const std::vector<double>& filter, Columns columns,
    bool mean, double precision, bool collect_diagnostics, bool seasonal = true,
    int period = 12, detail::CalendarAirlineProcessor processor = detail::CalendarAirlineProcessor::gls,
    const TramoOrders* fixed = nullptr, const std::vector<double>& coefficients = {},
    const std::vector<int>& missing = {}) {
    const auto o = fixed ? *fixed : TramoOrders{0, 1, 1, 0, seasonal, seasonal};
    Columns filtered;
    if (mean) filtered.emplace_back(differences.size(), 1.0);
    for (const auto& column : columns)
        filtered.push_back(detail::pinned_backfilter_apply(filter, column));

    SarimaEstimationRequest request{};
    request.series.values = series;
    request.series.missing.resize(series.size());
    request.period = period;
    request.d = o.d;
    request.seasonal_d = o.bd;
    if (mean) columns.insert(columns.begin(), std::vector<double>(series.size(), 1.0));
    for (auto it = missing.rbegin(); it != missing.rend(); ++it) {
        std::vector<double> indicator(series.size());
        indicator.at(*it) = 1.;
        filtered.insert(filtered.begin(), detail::pinned_backfilter_apply(filter, indicator));
        columns.insert(columns.begin(), std::move(indicator));
    }
    request.missing_columns = missing.size();
    request.design = make_design(columns);
    const int sizes[] = {o.p, o.q, o.bp, o.bq};
    int fixed_count = 0;
    std::size_t position = 0;
    for (int block = 0; block < 4; ++block) {
        request.blocks[block].initial.resize(sizes[block]);
        request.blocks[block].fixed.resize(sizes[block]);
        if (coefficients.empty()) continue;
        for (int i = 0; i < sizes[block]; ++i) {
            const double value = coefficients.at(position++);
            if (!std::isfinite(value)) continue;
            ++fixed_count;
            request.blocks[block].fixed[i] = 1;
            request.blocks[block].initial[i] = block == 0 || block == 2 ? -value : value;
        }
    }
    request.control = {precision, 1e-4, true, false, true, true,
        EstimationStartingPoint::HannanRissanen, EstimationSolver::PinnedLevenbergMarquardt};
    const auto fit = [&] {
        // With no free ARMA coefficients the concentrated regression
        // likelihood below is the whole calculation. In particular a drift
        // is constant only after differencing.
        if (fixed_count == o.p + o.bp + o.q + o.bq) {
            SarimaEstimationResult result{};
            for (std::size_t i = 0; i < 4; ++i) result.coefficients[i] = request.blocks[i].initial;
            result.status = "likelihood_only";
            return result;
        }
        if (processor == detail::CalendarAirlineProcessor::reg_sarima) {
            request.series.values = differences;
            request.series.missing.assign(differences.size(), 0);
            request.design = make_design(filtered);
            request.spec_d = request.d;
            request.spec_bd = request.seasonal_d;
            request.d = request.seasonal_d = 0;
            request.control.starting_point = EstimationStartingPoint::Multiple;
            return estimate_sarima_fixed(request);
        }
        const auto hr = hannan_rissanen_start(differences, make_design(filtered), {o.p, o.bp, o.q, o.bq, period});
        std::array<std::vector<double>, 4> start{{hr.coefficients[0], hr.coefficients[2], hr.coefficients[1], hr.coefficients[3]}};
        return optimize_sarima_from(request, start);
    }();
    if (!std::isfinite(fit.log_likelihood))
        throw std::runtime_error("TRAMO calendar F-test candidate estimation failed");
    std::vector<double> ma;
    for (int block : {0, 2})
        for (double coefficient : fit.coefficients[block]) ma.push_back(-coefficient);
    ma.insert(ma.end(), fit.coefficients[1].begin(), fit.coefficients[1].end());
    ma.insert(ma.end(), fit.coefficients[3].begin(), fit.coefficients[3].end());
    detail::PinnedRegressionDiagnostics diagnostics;
    detail::PinnedDeviancesWorkspace workspace;
    auto likelihood = filtered.empty() && !collect_diagnostics
        ? detail::pinned_deviances_evaluate(differences, o.p, o.bp, o.q, o.bq, period, {}, ma)
        : workspace.evaluate(differences, o.p, o.bp, o.q, o.bq, period,
            filtered, ma, detail::PinnedComputerShape::Fixed, collect_diagnostics ? &diagnostics : nullptr,
            missing.size());
    if (!likelihood || !(likelihood->ssq_err > 0.0))
        throw std::runtime_error("TRAMO calendar candidate has no usable residual variance");
    const auto m = missing.size();
    if (m) {
        likelihood->b.erase(likelihood->b.begin(), likelihood->b.begin() + m);
        if (collect_diagnostics) {
            const auto covariance = std::move(diagnostics.unscaled_covariance);
            diagnostics.unscaled_covariance.clear();
            for (std::size_t i = m; i < filtered.size(); ++i)
                for (std::size_t j = m; j < filtered.size(); ++j)
                    diagnostics.unscaled_covariance.push_back(covariance[i * filtered.size() + j]);
        }
    }
    std::vector<double> diagonal;
    if (collect_diagnostics) {
        const std::size_t columns_count = filtered.size() - m;
        for (std::size_t j = 0; j < columns_count; ++j)
            diagonal.push_back(diagnostics.unscaled_covariance.at(j * columns_count + j));
    }
    return {std::move(ma), std::move(*likelihood), std::move(diagnostics), std::move(diagonal),
            static_cast<int>(differences.size() - m), fixed_count};
}

TramoCalendarAirlineFit controller_fit(CalendarLikelihood fit, int observations, bool mean, bool working_days,
    std::vector<std::array<int, 2>> outliers) {
    const auto t = fit.tstats();
    TramoModelStatisticsRequest stats;
    stats.residuals = std::move(fit.regression.qr_residuals);
    stats.coefficients = std::move(fit.point.b);
    stats.cov_diagonal = std::move(fit.covariance_diagonal);
    stats.ssq = fit.point.ssq_err;
    stats.dim = fit.dimension;
    stats.degrees_of_freedom = stats.dim - static_cast<int>(stats.coefficients.size());
    stats.sigma2 = stats.ssq / stats.dim;
    stats.free_parameters = 2;
    stats.estimation_domain = observations;
    stats.ami_outliers = static_cast<int>(outliers.size());
    const auto panel = tramo_model_comparison_panel(stats);
    if (!panel) throw std::runtime_error("TRAMO calendar candidate has no comparison panel");
    return {mean, working_days, std::move(fit.ma), std::move(stats.coefficients), std::move(stats.residuals),
            stats.ssq, mean ? std::optional<double>(t.front()) : std::nullopt, *panel, std::move(outliers)};
}

TramoCalendarFCandidate compare(double base, double residual_ssq, int df, int contrasts, int fitted_parameters) {
    const int denominator_df = df - fitted_parameters;
    const double mean_square = residual_ssq / denominator_df;
    const double f = (base - residual_ssq) / (mean_square * contrasts);
    const double probability = f <= 0.0 ? 0.0 : 1.0 - detail::f_upper_p(f, contrasts, denominator_df);
    if (!std::isfinite(probability))
        throw std::runtime_error("TRAMO calendar F-test probability is undefined");
    return {residual_ssq, df, mean_square, probability};
}
TramoCalendarFTestResult compare_calendar_models(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision,
    std::vector<double>* selected_tstats, bool seasonal = true, int period = 12,
    const TramoOrders* fixed = nullptr, const Columns& manual = {},
    const TramoStockCalendar* terms = nullptr, const std::vector<double>& coefficients = {},
    const std::vector<int>& missing = {}) {
    const auto o = fixed ? *fixed : TramoOrders{0, 1, 1, 0, seasonal, seasonal};
    const int fitted = o.p + o.bp + o.q + o.bq - static_cast<int>(std::count_if(coefficients.begin(),
        coefficients.end(), [](double v) { return std::isfinite(v); }));
    const bool full = selected_tstats != nullptr;
    const bool include_easter = full && (!terms || terms->easter);
    const bool include_lp = full && (!terms || terms->leap_year);
    const auto users = terms ? terms->regressor_count() : 0;
    if (!(significance >= 0 && significance <= 1) || !(precision > 0) || !std::isfinite(precision))
        throw std::invalid_argument("TRAMO calendar F-test requires a probability and positive finite precision");
    // The largest candidate includes six TD contrasts, any mean, and in
    // TRfull a leap-year and Easter term in addition to the fixed design.
    if (series.size() <= users + manual.size() + missing.size() + 6 + o.d + period * o.bd + fitted + mean + include_easter + include_lp ||
        series.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("TRAMO calendar F-test requires positive residual degrees of freedom");
    const calendar_domain domain{start_year, start_month, period, static_cast<int>(series.size())};
    const auto working = trading_days_contrast(day_clustering::td2, domain);
    const auto trading = trading_days_contrast(day_clustering::td7, domain);
    const auto filter = detail::pinned_differencing_polynomial(period, o.d, o.bd);
    const auto differences = detail::pinned_backfilter_apply(filter, series);
    TramoStockCalendar holiday = terms ? *terms : TramoStockCalendar{};
    holiday.trading_days = TramoTradingDays::None;
    holiday.leap_year = false;
    holiday.easter = include_easter;
    const auto easter = tramo_stock_calendar_columns(holiday, domain);
    auto estimate = [&](Columns columns, std::vector<double>* stats = nullptr) {
        columns.insert(columns.begin(), easter.begin(), easter.begin() + users);
        if (include_easter) columns.push_back(easter.back());
        columns.insert(columns.end(), manual.begin(), manual.end());
        const auto fit = fit_calendar_likelihood(series, differences, filter, std::move(columns),
            mean, precision, stats != nullptr, seasonal, period, detail::CalendarAirlineProcessor::gls,
            fixed, coefficients, missing);
        if (stats) {
            *stats = fit.tstats();
            stats->resize(stats->size() - manual.size());
        }
        return fit.point.ssq_err;
    };
    const int df = static_cast<int>(differences.size() - missing.size()) - mean - include_easter - static_cast<int>(users + manual.size());
    const double base = estimate({}, selected_tstats);
    const auto one = compare(base, estimate(working), df-1, 1, fitted);
    const auto six = compare(base, estimate(trading), df-6, 6, fitted);
    const double threshold = 1.0 - significance;
    TramoTradingDays selected = TramoTradingDays::None;
    if (six.lower_probability > one.lower_probability && six.lower_probability > threshold)
        selected = TramoTradingDays::TradingDays;
    else if (one.lower_probability >= threshold)
        selected = TramoTradingDays::WorkingDays;
    if (full && selected != TramoTradingDays::None) {
        auto columns = selected == TramoTradingDays::WorkingDays ? working : trading;
        if (include_lp)
            columns.push_back(length_of_period_column(terms && terms->length_of_period ?
                calendar_lop::length_of_period : calendar_lop::leap_year, domain));
        estimate(std::move(columns), selected_tstats);
    }
    return {base, one, six, selected};
}
} // namespace

detail::CalendarAirlineLikelihood detail::fit_calendar_airline(const std::vector<double>& series,
        const std::vector<std::vector<double>>& columns, double precision, CalendarAirlineProcessor processor,
        bool with_diagnostics, bool seasonal, int period) {
    const auto filter = pinned_differencing_polynomial(period, 1, seasonal ? 1 : 0);
    auto fit = fit_calendar_likelihood(series, pinned_backfilter_apply(filter, series), filter,
                                       columns, false, precision, with_diagnostics, seasonal, period, processor);
    CalendarAirlineLikelihood result;
    result.log_likelihood = fit.point.log_likelihood;
    result.ssq = fit.point.ssq_err;
    result.ma = std::move(fit.ma);
    result.dimension = fit.dimension;
    if (with_diagnostics) {
        result.coefficients = std::move(fit.point.b);
        result.unscaled_covariance = std::move(fit.regression.unscaled_covariance);
    }
    return result;
}

int tramo_trading_days_dimension(TramoTradingDays days) {
    switch (days) {
    case TramoTradingDays::None: return 0;
    case TramoTradingDays::WorkingDays:
    case TramoTradingDays::TD2c: return 1;
    case TramoTradingDays::TD3:
    case TramoTradingDays::TD3c: return 2;
    case TramoTradingDays::TD4: return 3;
    case TramoTradingDays::TradingDays: return 6;
    }
    throw std::invalid_argument("unknown TRAMO trading-days grouping");
}

void TramoStockCalendar::remove_trading_days() {
    trading_days = TramoTradingDays::None;
    if (!tested_td) return;
    if (!regressors || tested_td < 0 || static_cast<std::size_t>(tested_td) > regressor_count())
        throw std::invalid_argument("invalid TRAMO trading-day regressor count");
    auto other = std::make_shared<TramoRegressors>();
    other->first_period = regressors->first_period;
    other->columns.assign(regressors->columns.begin() + tested_td, regressors->columns.end());
    if (!regressors->unallocated.empty()) {
        if (regressors->unallocated.size() != regressor_count())
            throw std::invalid_argument("invalid TRAMO regressor allocation count");
        other->unallocated.assign(regressors->unallocated.begin() + tested_td, regressors->unallocated.end());
    }
    regressors = other->columns.empty() ? nullptr : std::move(other);
    tested_td = 0;
}

TramoCalendarControl tramo_template_calendar(const std::string& name) {
    TramoCalendarControl control;
    control.automatic = name == "TRfull";
    if (name == "TR2" || name == "TR4" || name == "TR5" || control.automatic) {
        const auto td = name == "TR5" || control.automatic ?
            TramoTradingDays::TradingDays : TramoTradingDays::WorkingDays;
        control.terms = {td, true, true, control.automatic ? 0 : -1};
    } else {
        control.terms.test_days = control.terms.test_easter = false;
        control.terms.easter_end_position = -1;
    }
    return control;
}

std::vector<double> tramo_period_factors(tramo_lop type, const calendar_domain& domain) {
    if (type == tramo_lop::none) return {};
    auto differences = length_of_period_column(calendar_lop::length_of_period, domain);
    const double average = 365.25 / domain.frequency;
    const int first = (domain.month - 1) * domain.frequency / 12;
    for (std::size_t i = 0; i < differences.size(); ++i) {
        double& difference = differences[i];
        const auto days = std::round(difference + average);
        if (type == tramo_lop::length_of_period) difference = average / days;
        else if (domain.frequency == 12 && days <= 29) difference = 28.25 / days;
        else if (domain.frequency == 4 && (first + i) % 4 == 0) difference = 90.25 / days;
        else difference = 1;
    }
    return differences;
}

std::vector<std::vector<double>> tramo_stock_calendar_columns(const TramoStockCalendar& selection,
    const calendar_domain& domain) {
    Columns columns;
    switch (selection.trading_days) {
    case TramoTradingDays::None: break;
    case TramoTradingDays::WorkingDays: columns = trading_days_contrast(day_clustering::td2, domain); break;
    case TramoTradingDays::TD2c: columns = trading_days_contrast(day_clustering::td2c, domain); break;
    case TramoTradingDays::TD3: columns = trading_days_contrast(day_clustering::td3, domain); break;
    case TramoTradingDays::TD3c: columns = trading_days_contrast(day_clustering::td3c, domain); break;
    case TramoTradingDays::TD4: columns = trading_days_contrast(day_clustering::td4, domain); break;
    case TramoTradingDays::TradingDays:
        columns = selection.stock_day ? stock_trading_days(selection.stock_day, domain) :
                                        trading_days_contrast(day_clustering::td7, domain);
        break;
    default: throw std::invalid_argument("unknown TRAMO trading-days selection");
    }
    if (selection.leap_year)
        columns.push_back(length_of_period_column(selection.length_of_period ?
            calendar_lop::length_of_period : calendar_lop::leap_year, domain));
    if (selection.easter)
        columns.push_back(selection.julian ? julian_easter_column(selection.easter_duration, true, domain) :
            easter_column(selection.easter_duration, easter_correction::simple, selection.easter_end_position, domain));
    if (selection.regressors) {
        const auto& design = *selection.regressors;
        const auto first = 1LL * domain.year * domain.frequency + (domain.month - 1) * domain.frequency / 12;
        const auto offset = first - design.first_period;
        columns.insert(columns.begin(), design.columns.size(), {});
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const auto& x = design.columns[j];
            if (offset < 0 || domain.length < 0 || offset + domain.length > static_cast<long long>(x.size()))
                throw std::invalid_argument("TRAMO regressors do not cover the requested domain");
            columns[j].assign(x.begin() + offset, x.begin() + offset + domain.length);
        }
    }
    return columns;
}

TramoTestedCalendar tramo_test_initial_calendar(const std::vector<double>& series, int year, int month,
        TramoTradingDays trading_days, bool seasonal, bool test_mean, bool mean, int period) {
    return tramo_test_initial_calendar(series, year, month, {{trading_days, true, true, -1}},
        {0, 1, 1, 0, seasonal, seasonal}, test_mean, mean, period, {});
}

TramoTestedCalendar tramo_test_initial_calendar(const std::vector<double>& series, int year, int month,
        const TramoCalendarControl& control, const TramoOrders& orders, bool test_mean, bool mean, int period,
        const Columns& manual, const std::vector<int>& missing) {
    auto calendar = control.terms;
    if (control.automatic && control.selection != TramoCalendarControl::Selection::FTest) {
        // TradingDaysRegressionComparator uses a seasonal airline with
        // a drift for every candidate, even under a non-airline template.
        const calendar_domain domain{year, month, period, static_cast<int>(series.size())};
        const auto filter = detail::pinned_differencing_polynomial(period, 1, 1);
        const auto differences = detail::pinned_backfilter_apply(filter, series);
        const auto estimate = [&](const TramoStockCalendar& terms, bool diagnostics) {
            auto columns = tramo_stock_calendar_columns(terms, domain);
            columns.insert(columns.end(), manual.begin(), manual.end());
            return fit_calendar_likelihood(series, differences, filter, std::move(columns), true, 1e-5,
                                           diagnostics, true, period, detail::CalendarAirlineProcessor::gls,
                                           nullptr, {}, missing);
        };
        auto candidate = calendar;
        if (candidate.test_easter) candidate.easter = false;
        const bool lp = candidate.leap_year && candidate.preadjustment == tramo_lop::none;
        double minimum = std::numeric_limits<double>::infinity();
        const auto score = [&](TramoTradingDays td, bool leap_year) {
            candidate.trading_days = td;
            candidate.leap_year = leap_year;
            const auto fit = estimate(candidate, false);
            const double n = fit.dimension;
            const double k = 3 + fit.point.b.size(); // two MA coefficients and innovation variance
            const double penalty = control.selection == TramoCalendarControl::Selection::Bic ?
                k * detail::fdlibm_log(n) : 2 * n * k / (n - k - 1);
            const double criterion = -2 * fit.point.log_likelihood + penalty;
            if (criterion < minimum) {
                calendar.trading_days = td;
                calendar.leap_year = leap_year;
                minimum = criterion;
            }
        };
        using TD = TramoTradingDays;
        score(TD::None, false);
        if (lp) score(TD::None, true);
        for (auto td : {TD::WorkingDays, TD::TD2c, TD::TD3, TD::TD3c, TD::TD4, TD::TradingDays}) score(td, lp);
        const auto t = estimate(calendar, true).tstats();
        const int position = 1 + static_cast<int>(calendar.regressor_count()) +
                             tramo_trading_days_dimension(calendar.trading_days);
        if (calendar.easter && calendar.test_easter)
            calendar.easter = std::abs(t.at(position + calendar.leap_year)) > 2.2;
        if (calendar.leap_year) {
            calendar.leap_year = std::abs(t.at(position)) > 2;
            if (control.auto_adjust && t.at(position) > 2) {
                calendar.preadjustment = calendar.length_of_period ? tramo_lop::length_of_period : tramo_lop::leap_year;
                calendar.leap_year = false;
            }
        }
        return {calendar, test_mean ? std::abs(t.front()) > 1.96 : mean};
    }
    if (control.automatic) {
        std::vector<double> t;
        calendar.trading_days = compare_calendar_models(series, year, month, mean, control.significance, 1e-5,
            &t, orders.bd, period, &orders, manual, &calendar, control.fixed_parameters, missing).selected;
        const int lp = mean + static_cast<int>(calendar.regressor_count()) + tramo_trading_days_dimension(calendar.trading_days);
        calendar.leap_year = calendar.leap_year && calendar.trading_days != TramoTradingDays::None &&
            std::abs(t.at(lp)) > 2.0;
        if (control.auto_adjust && calendar.leap_year && t.at(lp) > 0) {
            calendar.preadjustment = calendar.length_of_period ? tramo_lop::length_of_period : tramo_lop::leap_year;
            calendar.leap_year = false;
        }
        if (calendar.easter && calendar.test_easter) calendar.easter = std::abs(t.back()) > 2.2;
        return {calendar, mean && (!test_mean || std::abs(t.front()) > 1.96)};
    }
    if (!calendar.test_days && !calendar.test_easter && !(mean && test_mean))
        return {calendar, mean};
    auto columns = tramo_stock_calendar_columns(calendar, {year, month, period, static_cast<int>(series.size())});
    columns.insert(columns.end(), manual.begin(), manual.end());
    const auto filter = detail::pinned_differencing_polynomial(period, orders.d, orders.bd);
    const int first = mean + (calendar.tested_td ? 0 : static_cast<int>(calendar.regressor_count()));
    const auto fit = fit_calendar_likelihood(series, detail::pinned_backfilter_apply(filter, series),
        filter, columns, mean, 1e-5, true, orders.bd, period, detail::CalendarAirlineProcessor::gls, &orders,
        control.fixed_parameters, missing);
    const TramoTestStatistics stats{fit.point.b, fit.covariance_diagonal, fit.point.ssq_err,
                                   fit.dimension, static_cast<int>(fit.ma.size()) - fit.fixed_count};
    const int dim = calendar.tested_td ? calendar.tested_td : tramo_trading_days_dimension(calendar.trading_days);
    const auto accept = [&](int pos, double threshold) {
        return tramo_t_accepts(stats, pos, 1, threshold, threshold, 1).accepted;
    };
    if (calendar.easter && calendar.test_easter)
        calendar.easter = accept(static_cast<int>(columns.size() - manual.size() - 1) + mean, 1.96);
    if (dim && calendar.test_days) {
        bool td;
        if (dim == 1) td = accept(first, 2.2);
        else if (control.joint_test) {
            DenseMatrix cov(dim, dim), beta(dim, 1);
            const int nx = static_cast<int>(stats.coefficients.size());
            for (int i = 0; i < dim; ++i) {
                beta(i, 0) = stats.coefficients.at(first + i);
                for (int j = 0; j < dim; ++j)
                    cov(i, j) = fit.regression.unscaled_covariance.at((i + first) * nx + j + first);
            }
            const auto solved = cholesky_solve(cholesky_factor(cov), beta);
            double quadratic = 0;
            for (int i = 0; i < dim; ++i) quadratic += beta(i, 0) * solved(i, 0);
            const int df = fit.dimension - nx - stats.free_parameters;
            td = detail::f_upper_p(quadratic / (fit.point.ssq_err / df * dim), dim, df) < 0.05;
        } else td = tramo_t_accepts(stats, first, dim, 2.0, 2.6, 2).accepted;
        if (!td) calendar.remove_trading_days();
        calendar.leap_year = td && calendar.leap_year && accept(first + dim, 2.0);
        if (control.auto_adjust && calendar.leap_year && fit.point.b.at(first + dim) > 0) {
            calendar.preadjustment = calendar.length_of_period ? tramo_lop::length_of_period : tramo_lop::leap_year;
            calendar.leap_year = false;
        }
    }
    return {calendar, mean && (!test_mean || accept(0, 1.96))};
}

std::vector<double> tramo_stock_calendar_effect(const TramoFittedCalendar& fit, const calendar_domain& domain,
        bool include_regressors) {
    const auto columns = tramo_stock_calendar_columns(fit.selection, domain);
    if (columns.size() != fit.coefficients.size() || domain.length < 0)
        throw std::invalid_argument("TRAMO calendar coefficient count or domain is invalid");
    std::vector<double> effect(domain.length, 0.0);
    for (std::size_t j = include_regressors ? 0 : fit.selection.regressor_count(); j < columns.size(); ++j) {
        if (j < fit.selection.regressor_count()) {
            const auto& unallocated = fit.selection.regressors->unallocated;
            if (!unallocated.empty() && unallocated.at(j)) continue;
        }
        const double coefficient = fit.coefficients[j];
        if (!std::isfinite(coefficient)) throw std::invalid_argument("non-finite calendar coefficient");
        for (std::size_t i = 0; i < effect.size(); ++i)
            effect[i] += coefficient * columns[j][i];
    }
    return effect;
}

std::vector<double> tramo_user_effect(const TramoFittedCalendar& fit, const calendar_domain& domain) {
    if (fit.coefficients.size() < fit.selection.regressor_count())
        throw std::invalid_argument("TRAMO user regressor coefficient count is invalid");
    TramoFittedCalendar users;
    users.selection.regressors = fit.selection.regressors;
    users.coefficients.assign(fit.coefficients.begin(), fit.coefficients.begin() + fit.selection.regressor_count());
    return tramo_stock_calendar_effect(users, domain, true);
}

std::vector<double> tramo_stock_calendar_effect_original_scale(const TramoFittedCalendar& fit,
    const calendar_domain& domain, bool log) {
    auto effect = tramo_stock_calendar_effect(fit, domain);
    if (log) {
        for (double& value : effect) value = detail::fdlibm_exp(value);
        const auto factors = tramo_period_factors(fit.selection.preadjustment, domain);
        for (std::size_t i = 0; i < factors.size(); ++i) effect[i] /= factors[i];
    }
    return effect;
}

TramoCalendarFTestResult tramo_calendar_f_test(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision) {
    return compare_calendar_models(series, start_year, start_month, mean, significance, precision, nullptr);
}

TramoFullCalendarResult tramo_full_initial_calendar(const std::vector<double>& series,
    int start_year, int start_month, bool log) {
    return tramo_full_initial_calendar(series, start_year, start_month, log, true);
}

TramoFullCalendarResult tramo_full_initial_calendar(const std::vector<double>& series,
    int start_year, int start_month, bool log, bool seasonal, int period) {
    auto estimation_series = series;
    if (log) {
        for (auto& value : estimation_series) {
            if (!(value > 0.0)) throw std::invalid_argument("TRfull log transform requires positive observations");
            value = detail::fdlibm_log(value);
        }
    }
    std::vector<double> tstats;
    const auto comparison = compare_calendar_models(estimation_series, start_year, start_month,
                                                     true, 0.01, 1e-5, &tstats, seasonal, period);
    // Test-model columns are mean, any TD contrasts, LP (when TD selected), Easter.
    const auto lp = comparison.selected == TramoTradingDays::None ? std::nullopt :
        std::optional<double>(tstats.at(tstats.size() - 2));
    return {comparison, tstats.front(), lp, tstats.back(), std::abs(tstats.front()) > 1.96,
            lp && std::abs(*lp) > 2.0, std::abs(tstats.back()) > 2.2};
}
std::optional<TramoResidualTradingDays> tramo_residual_trading_days(
    const std::vector<double>& residuals, int estimation_start_year, int estimation_start_month,
    int estimation_length, double significance, int period) {
    if ((period != 4 && period != 12) || estimation_start_month < 1 || estimation_start_month > 12 ||
        (estimation_start_month - 1) % (12 / period) != 0 ||
        estimation_start_year < 1 || estimation_start_year > 9999 ||
        estimation_length < 0 || residuals.size() > static_cast<std::size_t>(estimation_length))
        throw std::invalid_argument("TRAMO residual trading-day test requires a valid monthly or quarterly estimation domain");
    if (!(significance >= 0 && significance <= 1))
        throw std::invalid_argument("TRAMO residual trading-day significance must be in [0,1]");
    if (residuals.size() < 2) return std::nullopt;
    const int width = 12 / period;
    const TimeDomain estimation(estimation_start_year, (estimation_start_month - 1) / width + 1, period, estimation_length);
    const auto [year, first_period] = estimation.at(estimation_length - static_cast<int>(residuals.size()));
    const calendar_domain domain{static_cast<int>(year), (first_period - 1) * width + 1,
                                 period, static_cast<int>(residuals.size())};
    const auto columns = trading_days_contrast(day_clustering::td2, domain);
    double total_ssq = 0.0;
    for (const double value : residuals) {
        if (!std::isfinite(value))
            throw std::invalid_argument("TRAMO residual trading-day test requires finite residuals");
        total_ssq += value * value;
    }
    const auto fit = detail::pinned_ols_fit(residuals, columns);
    if (!fit || fit->rank != 1) return std::nullopt;
    const double error_ssq = std::min(fit->residual_ssq, total_ssq);
    const double error_df = static_cast<double>(residuals.size() - 1);
    const double statistic = (total_ssq - error_ssq) / (error_ssq / error_df);
    const double p = detail::f_upper_p(statistic, 1.0, error_df);
    return TramoResidualTradingDays{statistic, p, p < significance};
}

TramoTradingDaysControllerResult tramo_airline_trading_days_controller(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision,
    std::optional<double> outlier_critical_value) {
    if (!(significance >= 0 && significance <= 1) || !(precision > 0) || !std::isfinite(precision))
        throw std::invalid_argument("TRAMO trading-day controller requires a probability and positive precision");
    if (series.size() < 20 || series.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("TRAMO airline controller requires at least 20 monthly observations");
    if (outlier_critical_value && (!std::isfinite(*outlier_critical_value) || *outlier_critical_value <= 0.0))
        throw std::invalid_argument("TRAMO outlier detection requires a positive finite critical value");
    const calendar_domain domain{start_year, start_month, 12, static_cast<int>(series.size())};
    const auto td = trading_days_contrast(day_clustering::td2, domain);
    const auto filter = detail::pinned_differencing_polynomial(12, 1, 1);
    const auto differences = detail::pinned_backfilter_apply(filter, series);
    auto estimate = [&](bool fit_mean, Columns columns) {
        const bool working_days = !columns.empty();
        std::vector<std::array<int, 2>> outliers;
        if (outlier_critical_value) {
            TramoOutlierScanRequest scan{};
            scan.y = series; // already on the estimation scale
            scan.frequency = 12;
            scan.mean = fit_mean;
            scan.d = scan.bd = scan.q = scan.bq = 1;
            scan.ao = scan.ls = scan.tc = true;
            scan.tc_rate = 0.7;
            scan.precision = precision;
            scan.cv = *outlier_critical_value;
            scan.max_round = 30;
            scan.max_outliers = 50;
            scan.upper_bound = domain.length;
            scan.calendar_regressors = columns;
            const auto detected = tramo_outlier_rounds(scan);
            // ModelEstimator runs calc() even when the detector reports Failed.
            if (detected.status == TramoOutlierRoundsResult::Status::Ok) outliers = detected.outliers;
            std::stable_sort(outliers.begin(), outliers.end(),
                [](const auto& a, const auto& b) { return a[0] < b[0]; });
            for (const auto& found : outliers) {
                columns.emplace_back(series.size(), 0.0);
                fill_outlier_column(static_cast<OutlierType>(found[1]), found[0], 12, scan.tc_rate, columns.back());
            }
        }
        auto fit = fit_calendar_likelihood(series, differences, filter, columns, fit_mean, precision, true);
        return controller_fit(std::move(fit), domain.length, fit_mean, working_days, std::move(outliers));
    };
    TramoTradingDaysControllerResult result{};
    result.original = estimate(mean, {});
    result.residual_test = tramo_residual_trading_days(result.original.residuals, start_year,
        start_month, domain.length, significance);
    if (!result.residual_test || !result.residual_test->needs_processing) return result;
    result.candidates.push_back(estimate(mean, td));
    const auto t = result.candidates.front().mean_t;
    if (t && !(std::abs(*t) >= 1.96))
        result.candidates.push_back(estimate(false, td));
    result.changed = tramo_candidate_preferred(result.original.statistics, result.candidates.back().statistics);
    return result;
}
TramoTradingDaysControllerResult tramo_airline_trading_days_controller(const std::vector<double>& series,
    int start_year, int start_month, bool mean, double significance, double precision) {
    return tramo_airline_trading_days_controller(series, start_year, start_month, mean,
        significance, precision, std::nullopt);
}
} // namespace kalos
