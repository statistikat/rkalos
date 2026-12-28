// Implementation of the TRAMO automatic-fit assembly (item 23-F F.4): the
// TramoKernel.process composition of the landed units - the 23-A builder
// mirror and the 23-B transform mirror run LIVE and are cross-checked
// against the captured pre-stage facts, the F.3 round driver runs verbatim,
// the differencing/arma seams re-run their landed stage units live where
// the stage envelope qualifies (header "witness tiers"), and the final
// surface recomputes the D9 regression-block covariance
// V = unscaledCovariance * (ssq / (dim - nx - k)) - the
// ConcentratedLikelihood.covariance(k, true) chain, javap-pinned
// (RegSarimaModel.of passes getArimaSpec().freeParametersCount() and
// iconst_1 for the scaling flag; the chain computes s = ssq / (double)
// (dim - nx - k) once, then FastMatrix.mul(s) elementwise; nx == 0 answers
// FastMatrix.EMPTY) - against the captured coefficientsCovariance upper
// bits. Decoded tables: tmp_opencode/kalos-m5-pinning.md SECTION 32 with
// the header-dated amendments; corpus:
// validation/evidence/native/tramo-fit (Scratch23f, fit-capture-1/2/witness
// byte-identical, 34 identity all-1 rows + the pinned fit_const crash
// witness, which enters no test case).

#include <kalos/tramo_fit.hpp>
#include <kalos/arma_diagnostics.hpp>

#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/missing_airline.hpp"
#include "kalos/detail/special_functions.hpp"
#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/outlier_scoring.hpp"
#include "kalos/calendar_generation.hpp"
#include "mlj_engine.hpp"

#include <kalos/tramo_arma_selection.hpp>
#include <kalos/tramo_differencing_battery.hpp>
#include <kalos/tramo_differencing_decision.hpp>
#include <kalos/tramo_final_estimation.hpp>
#include <kalos/tramo_outlier_rounds.hpp>
#include <kalos/tramo_regression_tests.hpp>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace kalos {
namespace {

void require(bool condition, const std::string& what) {
    if (!condition)
        throw std::invalid_argument("tramo_fit: " + what);
}

bool bit_equal(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

std::vector<double> differenced_response(std::vector<double> y, bool log, int period, int d, int bd) {
    if (log) {
        for (double& v : y) {
            require(v > 0.0, "non-positive value under the log channel");
            v = detail::fdlibm_log(v);
        }
    }
    auto filter = mlj::differencing_filter(period, d, bd);
    if (filter.size() <= 1) return y;
    std::reverse(filter.begin(), filter.end());
    require(y.size() >= filter.size(), "series too short for the differencing filter");
    std::vector<double> result(y.size() - filter.size() + 1);
    mlj::apply_backfilter(filter, y, 0, result);
    return result;
}

std::vector<double> arma_residuals(const tramo_build_result& built, bool log,
                                    const TramoFitSeamInputs& in, double delta_tc,
                                    const std::vector<std::vector<double>>& calendar_columns = {}) {
    const int period = built.annual_frequency;
    const int d = in.entry_orders.d, bd = in.entry_orders.bd;
    auto y = differenced_response(built.interpolated, log, period, d, bd);
    std::vector<std::vector<double>> columns;
    for (auto index : built.missing) {
        std::vector<double> indicator(built.interpolated.size());
        indicator[index] = 1.;
        columns.push_back(differenced_response(std::move(indicator), false, period, d, bd));
    }
    if (in.entry_mean) columns.emplace_back(y.size(), 1.0);
    for (const auto& column : calendar_columns)
        columns.push_back(differenced_response(column, false, period, d, bd));
    require(in.entry_variables.size() == in.entry_outliers.size(), "incomplete ARMA entry design");
    for (std::size_t j = 0; j < in.entry_variables.size(); ++j) {
        const auto& var = in.entry_variables[j];
        require(var.name == in.entry_outliers[j] && var.position >= 0 &&
                    static_cast<std::size_t>(var.position) < built.interpolated.size(),
                "invalid ARMA entry outlier name or position");
        std::vector<double> column(built.interpolated.size());
        const auto type = static_cast<OutlierType>(var.type);
        fill_outlier_column(type, var.position, period, delta_tc, column);
        require(var.column.empty() || var.column == column, "ARMA outlier column disagrees with factory");
        columns.push_back(differenced_response(std::move(column), false, period, d, bd));
    }
    if (columns.empty()) return y;
    const auto beta = detail::pinned_ols_coefficients(y, columns);
    require(beta && beta->size() == columns.size(), "ARMA input regression failed");
    for (std::size_t j = 0; j < columns.size(); ++j)
        for (std::size_t i = 0; i < y.size(); ++i)
            y[i] += -(*beta)[j] * columns[j][i];
    return y;
}

std::string stage_word(TramoKernelStageResult r) {
    switch (r) {
        case TramoKernelStageResult::changed: return "Changed";
        case TramoKernelStageResult::unchanged: return "Unchanged";
        case TramoKernelStageResult::unprocessed: return "Unprocessed";
        case TramoKernelStageResult::failed: return "Failed";
    }
    return "?";
}

std::string orders_word(const TramoOrders& o) {
    return std::to_string(o.p) + "," + std::to_string(o.d) + "," +
           std::to_string(o.q) + "," + std::to_string(o.bp) + "," +
           std::to_string(o.bd) + "," + std::to_string(o.bq);
}

bool orders_equal(const TramoOrders& a, const TramoOrders& b) {
    return orders_word(a) == orders_word(b);
}

struct DetectedOutlier {
    OutlierType type;
    int position;
    std::string name;
};

struct OutlierScanSelection {
    TramoKernelStageResult outcome;
    std::vector<std::string> names;
    std::vector<DetectedOutlier> variables;
};

std::optional<OutlierScanSelection> run_scan(const TramoFitSpec& spec, const tramo_build_result& built,
                                             bool log, const TramoOrders& o, bool mean, double critical_value,
                                             const std::vector<std::vector<double>>& calendar_columns = {}) {
    if (!spec.outliers_used) return OutlierScanSelection{TramoKernelStageResult::unchanged, {}, {}};
    TramoOutlierScanRequest request{};
    request.y = built.interpolated;
    request.interpolate = !built.missing.empty();
    for (auto index : built.missing) request.y[index] = std::numeric_limits<double>::quiet_NaN();
    request.calendar_regressors = calendar_columns;
    std::vector<std::pair<int, TramoOutlierKind>> excluded;
    for (const auto& var : spec.manual_outliers) {
        request.calendar_regressors.push_back(var.column);
        excluded.emplace_back(var.position, var.type);
    }
    request.frequency = built.annual_frequency;
    request.mean = mean;
    request.log = log;
    request.p = o.p;
    request.d = o.d;
    request.q = o.q;
    request.bp = o.bp;
    request.bd = o.bd;
    request.bq = o.bq;
    request.ao = spec.ao;
    request.ls = spec.ls;
    request.tc = spec.tc;
    request.so = spec.so;
    request.tc_rate = spec.delta_tc;
    request.precision = spec.intermediate_precision;
    request.maximum_likelihood = spec.outliers_ml;
    // The pinned builder stores its two default caps in crossed fields.
    request.max_round = 30;
    request.max_outliers = 50;
    request.cv = critical_value;
    request.lower_bound = spec.detection_begin;
    request.upper_bound = spec.detection_end < 0 ? built.estimation_length : spec.detection_end;
    if (o.d == 0 && o.bd == 0 && !tramo_stationary_scan_supported(request)) return std::nullopt;
    const auto scan = tramo_outlier_rounds(request, excluded, built.interpolated);
    const auto outcome = scan.status == TramoOutlierRoundsResult::Status::Failed ? TramoKernelStageResult::failed :
        scan.outliers.empty() ? TramoKernelStageResult::unchanged : TramoKernelStageResult::changed;
    std::vector<OutlierType> factories;
    if (spec.ao) factories.push_back(OutlierType::Additive);
    if (spec.ls) factories.push_back(OutlierType::LevelShift);
    if (spec.tc) factories.push_back(OutlierType::TransitoryChange);
    if (spec.so) factories.push_back(OutlierType::SeasonalOutlier);
    std::vector<std::string> names;
    std::vector<DetectedOutlier> variables;
    for (const auto& selected : scan.outliers) {
        const auto type = factories.at(selected[1]);
        names.push_back(monthly_outlier_name(type, (selected[0] + built.domain_position) * (12 / built.annual_frequency), built.domain_year, 1));
        variables.push_back({type, selected[0], names.back()});
    }
    // ModelDescription.sortVariables stably orders automatic outliers by date
    // before estimating the regression. The scan witness uses detection order.
    std::stable_sort(variables.begin(), variables.end(),
                     [](const auto& a, const auto& b) { return a.position < b.position; });
    return OutlierScanSelection{outcome, std::move(names), std::move(variables)};
}

std::optional<std::vector<DetectedOutlier>> check_scan(const TramoFitSpec& spec, const tramo_build_result& built, bool log,
                const TramoFitSeamInputs& in, const TramoKernelSeam& expected) {
    auto scan = run_scan(spec, built, log, in.entry_orders, in.entry_mean, expected.critical_value);
    if (!scan) return std::nullopt;
    require(scan->outcome == expected.result, "live scan outcome disagrees with the module witness");
    require(scan->names == expected.outliers, "live scan selection disagrees with the ordered outlier witness");
    require(orders_equal(in.entry_orders, expected.orders) && expected.mean == in.entry_mean,
            "live scan description disagrees with the module witness");
    return std::move(scan->variables);
}

struct EstimationEntry {
    TramoOrders orders;
    bool mean;
    std::vector<DetectedOutlier> variables;
    TramoStockCalendar calendar{};
    std::vector<std::vector<double>> calendar_columns{};
    std::vector<double> initial_parameters{};
};

struct FittedOutlierEffects {
    TramoOrders orders;
    bool mean;
    std::vector<double> parameters;
    std::vector<std::string> names;
    std::vector<double> corrected_response;
    TramoFinalEstimatorRunResult fit;
    std::vector<TramoFitVariable> variables;
    TramoFittedCalendar calendar{};
    std::vector<std::vector<double>> calendar_columns{};
    std::size_t manual_count = 0;
    int fixed_count = 0;
    int automatic_count() const { return static_cast<int>(names.size() - manual_count); }
};

TramoTestStatistics fitted_test_statistics(const FittedOutlierEffects& effects) {
    const auto& fit = effects.fit;
    TramoTestStatistics test;
    test.coefficients = fit.cl_coefs;
    const auto nx = test.coefficients.size();
    require(fit.cl_unscaled_covariance.size() == nx * nx, "invalid fitted regression covariance");
    for (std::size_t i = 0; i < nx; ++i)
        test.cov_diagonal.push_back(fit.cl_unscaled_covariance[i * nx + i]);
    test.ssq = fit.cl_ssq;
    test.dim = fit.cl_dim;
    test.free_parameters = static_cast<int>(effects.parameters.size()) - effects.fixed_count;
    return test;
}

TramoModelStatisticsRequest model_statistics_input(const FittedOutlierEffects& effects, int frequency, int n) {
    auto test = fitted_test_statistics(effects);
    TramoModelStatisticsRequest request;
    request.residuals = effects.fit.cl_residuals;
    request.coefficients = std::move(test.coefficients);
    request.cov_diagonal = std::move(test.cov_diagonal);
    request.ssq = test.ssq;
    request.dim = test.dim;
    request.sigma2 = test.ssq / test.dim;
    request.degrees_of_freedom = test.dim - static_cast<int>(request.coefficients.size());
    request.annual_frequency = frequency;
    request.estimation_domain = n;
    request.ami_outliers = effects.automatic_count();
    request.free_parameters = test.free_parameters;
    return request;
}

void check_round_statistics(const FittedOutlierEffects& effects, const TramoKernelStatsRow& row,
                            int frequency, int n, std::size_t seam) {
    const auto request = model_statistics_input(effects, frequency, n);
    const auto stats = tramo_model_statistics(request);
    const std::string stage = " at kernel seam " + std::to_string(seam);
    require(std::equal(row.residuals.begin(), row.residuals.end(), request.residuals.begin(),
                       request.residuals.end(), bit_equal), "fitted likelihood residuals disagree" + stage);
    require(stats.built && row.dim == request.dim && row.free_parameters == request.free_parameters &&
            row.observations == stats.observations_count && row.outliers_count == stats.outliers_count &&
            row.effective_observations == stats.effective_observations_count, "fitted statistics counts disagree" + stage);
    require(bit_equal(row.ljung_box, stats.ljung_box) && bit_equal(row.ljung_box_pvalue, stats.ljung_box_pvalue),
            "fitted Ljung-Box statistics disagree" + stage);
    require(bit_equal(row.bic, stats.bic), "fitted BIC disagrees" + stage);
    require(bit_equal(row.se, stats.se), "fitted standard error disagrees" + stage);
}

bool check_regression_test(const FittedOutlierEffects& effects, bool test_mean,
                           const TramoKernelSeam& seam) {
    TramoRegressionTestRequest request;
    request.mean = effects.mean;
    request.test_mean = test_mean;
    request.mean_threshold = seam.tsig;
    request.statistics = fitted_test_statistics(effects);
    const auto decision = run_tramo_regression_tests(request);
    const auto stage = decision.estimation_cleared ? TramoKernelStageResult::changed
                                                   : TramoKernelStageResult::unchanged;
    require(seam.result == stage && seam.mean == decision.mean, "fitted regression test decision disagrees");
    // The probe asks for tstats after the test: clearing the model also clears its likelihood.
    const auto t = decision.estimation_cleared ? std::vector<double>{}
                                               : tramo_test_tstats(request.statistics, true);
    require(std::equal(t.begin(), t.end(), seam.tstats.begin(), seam.tstats.end(), bit_equal),
            "fitted regression t-statistics disagree");
    return decision.estimation_cleared;
}

FittedOutlierEffects fit_estimation(const TramoFitSpec& spec, const std::vector<double>& y,
                                   EstimationEntry& entry, int pass, bool controller = false) {
    TramoFinalEstimatorRunRequest options;
    const auto& o = entry.orders;
    options.period = spec.annual_frequency;
    options.orders = {o.p, o.d, o.q, o.bp, o.bd, o.bq};
    options.mean = entry.mean;
    options.eps = spec.precision;
    options.ur = spec.final_unit_root_threshold;
    options.pass = pass;
    options.ami = spec.using_auto_model;
    options.outliers = spec.outliers_used;
    options.fixed_parameters = spec.fixed_parameters;
    options.initial_parameters = entry.initial_parameters;
    options.missing = spec.missing;
    options.use_lm_information = controller;
    auto columns = entry.calendar_columns;
    std::vector<std::string> names;
    for (const auto& var : spec.manual_outliers) {
        names.push_back(var.name);
        columns.push_back(var.column);
    }
    for (const auto& var : entry.variables) {
        names.push_back(var.name);
        columns.emplace_back(y.size());
        fill_outlier_column(var.type, var.position, spec.annual_frequency, spec.delta_tc, columns.back());
    }
    auto estimate = tramo_final_estimator_run(options, y, columns);
    const auto& t = estimate.orders_after;
    entry.orders = {t.p, t.d, t.q, t.bp, t.bd, t.bq};
    entry.mean = estimate.mean_out;
    FittedOutlierEffects effects{entry.orders, entry.mean, estimate.parameters_after, std::move(names), {}, {}, {}};
    effects.manual_count = spec.manual_outliers.size();
    effects.fixed_count = static_cast<int>(std::count_if(spec.fixed_parameters.begin(), spec.fixed_parameters.end(),
        [](double value) { return std::isfinite(value); }));
    if ((!entry.variables.empty() || !spec.missing.empty()) &&
            estimate.cl_coefs.size() == columns.size() + static_cast<std::size_t>(entry.mean) &&
            estimate.missing_corrections.size() == spec.missing.size()) {
        // DifferencingModule starts with likelihood-corrected interpolations
        // and subtracts only the automatic outliers. Keep calendar terms and
        // prespecified effects in its response.
        std::vector<double> total(y.size(), 0.0);
        for (std::size_t j = entry.calendar_columns.size() + effects.manual_count; j < columns.size(); ++j)
            for (std::size_t i = 0; i < y.size(); ++i)
                total[i] += estimate.cl_coefs[j + entry.mean] * columns[j][i];
        effects.corrected_response = y;
        for (std::size_t j = 0; j < spec.missing.size(); ++j)
            effects.corrected_response[spec.missing[j]] -= estimate.missing_corrections[j];
        for (std::size_t i = 0; i < y.size(); ++i) effects.corrected_response[i] -= total[i];
    }
    if (estimate.cl_state != 0) {
        const auto ncalendar = entry.calendar_columns.size();
        effects.calendar.selection = entry.calendar;
        effects.calendar_columns = entry.calendar_columns;
        for (std::size_t i = 0; i < ncalendar; ++i)
            effects.calendar.coefficients.push_back(estimate.cl_coefs.at(i + entry.mean));
        effects.variables = spec.manual_outliers;
        for (std::size_t i = 0; i < effects.manual_count; ++i)
            effects.variables[i].coefficient = estimate.cl_coefs.at(ncalendar + i + entry.mean);
        const auto first_automatic = ncalendar + effects.manual_count;
        for (std::size_t i = first_automatic; i < columns.size(); ++i) {
            const auto& var = entry.variables[i - first_automatic];
            effects.variables.push_back({var.name, static_cast<TramoOutlierKind>(var.type), var.position,
                estimate.cl_coefs.at(i + entry.mean), std::move(columns[i])});
        }
    }
    effects.fit = std::move(estimate);
    return effects;
}

FittedOutlierEffects check_final_estimation(const TramoFitSpec& spec, const std::vector<double>& y,
                                            EstimationEntry& entry, const TramoKernelSeam& expected) {
    auto effects = fit_estimation(spec, y, entry, expected.pass_at_call);
    const auto& estimate = effects.fit;
    require(estimate.returned == (expected.returned != 0) && estimate.nnsig == expected.nnsig,
            "live final estimation decision disagrees with the module witness");
    require(orders_equal(entry.orders, expected.orders) &&
            effects.names == expected.outliers, "live final estimation specification disagrees with the witness");
    require(std::equal(estimate.parameters_after.begin(), estimate.parameters_after.end(),
                       expected.parameters.begin(), expected.parameters.end(), bit_equal),
            "live final estimation parameters disagree with the module witness");
    return effects;
}

TramoRegressionTestDecision initial_mean_test(const TramoFitSpec& spec, const std::vector<double>& y,
                                              const TramoOrders& orders, bool mean) {
    TramoRegressionTestRequest test;
    test.kind = TramoRegressionTestKind::def;
    test.test_mean = tramo_ami_check_mu(spec.using_auto_model, spec.mean_is_test);
    test.mean = mean;
    if (test.test_mean && mean) {
        // DefaultRegressionTest estimates its own copy with the intermediate
        // precision. The description is still in its post-seasonality orders.
        auto options = spec;
        options.precision = spec.intermediate_precision;
        options.using_auto_model = false;
        EstimationEntry trial{orders, mean, {}};
        auto fit = fit_estimation(options, y, trial, 0);
        require(fit.fit.returned && fit.fit.cl_state != 0, "initial mean-test likelihood unavailable");
        test.statistics = fitted_test_statistics(fit);
    }
    return run_tramo_regression_tests(test);
}

void set_calendar_test_positions(TramoRegressionTestRequest& test, const TramoStockCalendar& calendar) {
    int position = test.mean + static_cast<int>(calendar.regressor_count());
    if (calendar.tested_td) {
        test.auto_trading_days = calendar.test_days;
        test.trading_days_position = test.mean;
        test.trading_days_dimension = calendar.tested_td;
    } else if (calendar.trading_days != TramoTradingDays::None) {
        test.auto_trading_days = calendar.test_days;
        test.trading_days_position = position;
        test.trading_days_dimension = tramo_trading_days_dimension(calendar.trading_days);
        position += test.trading_days_dimension;
    }
    if (calendar.leap_year) {
        test.auto_length_of_period = calendar.test_days;
        test.length_of_period_position = position++;
    }
    if (calendar.easter) {
        test.auto_easter = calendar.test_easter;
        test.easter_position = position;
    }
}

void apply_calendar_decision(EstimationEntry& entry, const TramoRegressionTestDecision& decision,
                             const calendar_domain& domain) {
    if (decision.removed_trading_days) entry.calendar.remove_trading_days();
    if (decision.removed_length_of_period) entry.calendar.leap_year = false;
    if (decision.removed_easter) entry.calendar.easter = false;
    entry.calendar_columns = tramo_stock_calendar_columns(entry.calendar, domain);
}

// Compute the first reference model from the dated description. Only
// estimateModel(pass=0) repeats the fast mean test and the model fit.
std::optional<FittedOutlierEffects> fit_reference(const TramoFitSpec& spec, const tramo_build_result& built,
                                                   bool log, const std::vector<double>& y, EstimationEntry entry) {
    if (spec.outliers_used) {
        // Interpolated observations have a regression column, but do not
        // count towards the automatic detection threshold.
        const double cv = spec.critical_value == 0.0
            ? tramo_critical_value(built.estimation_length - built.missing.size()) : spec.critical_value;
        auto selection = run_scan(spec, built, log, entry.orders, entry.mean, cv, entry.calendar_columns);
        if (!selection) return std::nullopt;
        entry.variables = std::move(selection->variables);
        if (!entry.variables.empty()) entry.initial_parameters.clear();
    }
    // TramoKernel.iterate estimates at intermediate precision before
    // FinalEstimator. With partially fixed coefficients the final pass
    // starts from that fit unless detection changed the design.
    if (!spec.fixed_parameters.empty() && entry.variables.empty() &&
            (spec.outliers_used || spec.transform_function == tramo_transform_function::automatic) &&
            std::any_of(spec.fixed_parameters.begin(), spec.fixed_parameters.end(),
                        [](double x) { return std::isnan(x); })) {
        auto intermediate = spec;
        intermediate.precision = spec.intermediate_precision;
        const auto preliminary = fit_estimation(intermediate, y, entry, 0);
        if (!preliminary.fit.returned || !preliminary.fit.cl_state) return std::nullopt;
        entry.initial_parameters = preliminary.parameters;
    }
    for (int retry = 0; ; ++retry) {
        auto fitted = fit_estimation(spec, y, entry, 0);
        if (!fitted.fit.returned || fitted.fit.cl_state == 0) return std::nullopt;
        if (retry == 5) return fitted;
        TramoRegressionTestRequest test;
        test.mean = fitted.mean;
        test.test_mean = tramo_ami_check_mu(spec.using_auto_model, spec.mean_is_test);
        test.mean_threshold = 1.96;
        test.statistics = fitted_test_statistics(fitted);
        set_calendar_test_positions(test, entry.calendar);
        const auto decision = run_tramo_regression_tests(test);
        if (!decision.estimation_cleared) return fitted;
        entry.mean = decision.mean;
        apply_calendar_decision(entry, decision, {built.domain_year,
            built.domain_position * (12 / built.annual_frequency) + 1, built.annual_frequency, built.estimation_length});
    }
}

TramoDifferencingDecision difference_orders(const TramoFitSpec& spec, const std::vector<double>& response,
                                            bool log, const TramoOrders& orders, bool mean, bool initial_round,
                                            bool seasonal, int nobs) {
    TramoDifferencingRequest dreq;
    dreq.series = response;
    dreq.log_input = log;
    dreq.period = spec.annual_frequency;
    dreq.d0 = orders.d;
    dreq.bd0 = orders.bd;
    dreq.p0 = orders.p;
    dreq.q0 = orders.q;
    dreq.bp0 = orders.bp;
    dreq.bq0 = orders.bq;
    dreq.mean0 = mean;
    dreq.initial_round = initial_round;
    dreq.eps = spec.intermediate_precision;
    dreq.seasonal = seasonal;
    dreq.ub1 = spec.ub1;
    dreq.ub2 = spec.ub2;
    dreq.cancel = spec.cancel;
    dreq.nobs = nobs;
    return decide_tramo_differencing(dreq);
}

TramoArmaSelectionResult select_orders(TramoArmaSelectionRequest request, const TramoFitSpec& spec,
                                       const TramoOrders& orders, bool seasonal) {
    request.period = spec.annual_frequency;
    request.p0 = orders.p;
    request.d0 = orders.d;
    request.q0 = orders.q;
    request.bp0 = orders.bp;
    request.bd0 = orders.bd;
    request.bq0 = orders.bq;
    request.seasonal = seasonal;
    request.accept_white_noise = spec.accept_airline;
    return select_tramo_arma(request);
}

struct IdentifiedCandidate {
    FittedOutlierEffects effects;
    bool changed;
};

struct AutomaticRound {
    int pass = 1;
    int round = 1;
    double pcr;
    double cv;
    bool identify = true;
};

AutomaticRound initial_automatic_round(const TramoFitSpec& spec, int observations) {
    const double cv = spec.outliers_used && spec.critical_value == 0.0
        ? tramo_critical_value(observations - spec.missing.size()) : spec.critical_value;
    return {1, 1, spec.pcr, cv, true};
}

std::optional<IdentifiedCandidate> fit_automatic_candidate(const TramoFitSpec& spec, const tramo_build_result& built,
        bool log, bool seasonal, const FittedOutlierEffects& working, const AutomaticRound& round) {
    const auto& original = working.orders;
    const bool identify = round.identify && !(round.round == 2 && working.automatic_count() == 0);
    TramoFitSeamInputs design;
    design.entry_orders = original;
    design.entry_mean = working.mean;
    design.entry_variables = working.variables;
    design.entry_outliers = working.names;
    if (identify && (original.d < 2 || original.bd < 1)) {
        const bool raw = working.automatic_count() == 0 && (spec.missing.empty() || working.corrected_response.empty());
        if (!raw && working.corrected_response.empty()) return std::nullopt;
        const auto d = difference_orders(spec, raw ? built.interpolated : working.corrected_response,
                                         raw && log, original, working.mean, round.round == 1, seasonal, built.estimation_length);
        design.entry_orders = {d.spec_p, d.spec_d, d.spec_q, d.spec_bp, d.spec_bd, d.spec_bq};
        design.entry_mean = d.mean;
        if (round.pass == 1 && d.spec_d + built.annual_frequency * d.spec_bd != original.d + built.annual_frequency * original.bd) {
            design.entry_variables.resize(working.manual_count);
            design.entry_outliers.resize(working.manual_count);
        }
    }
    EstimationEntry entry{design.entry_orders, design.entry_mean, {}, working.calendar.selection, working.calendar_columns};
    if (identify) {
        TramoArmaSelectionRequest arma;
        arma.residuals = arma_residuals(built, log, design, spec.delta_tc, entry.calendar_columns);
        arma.nobs = built.estimation_length;
        const auto selected = select_orders(std::move(arma), spec, design.entry_orders, seasonal);
        entry.orders = {selected.spec_p, selected.spec_d, selected.spec_q, selected.spec_bp, selected.spec_bd, selected.spec_bq};
        if (round.pass >= 3 && entry.orders.p + entry.orders.q + entry.orders.bp + entry.orders.bq == 0)
            entry.orders.q = 1;
    }
    bool changed = !orders_equal(entry.orders, original) || entry.mean != working.mean;
    if (spec.outliers_used) {
        auto scan = run_scan(spec, built, log, entry.orders, entry.mean, round.cv, entry.calendar_columns);
        if (!scan) return std::nullopt;
        changed = changed || scan->outcome == TramoKernelStageResult::changed;
        entry.variables = std::move(scan->variables);
    }
    const auto y = differenced_response(built.interpolated, log, built.annual_frequency, 0, 0);
    auto fitted = fit_estimation(spec, y, entry, round.pass);
    if (!fitted.fit.returned || fitted.fit.cl_state == 0) return std::nullopt;
    return IdentifiedCandidate{std::move(fitted), changed};
}

TramoRefStatsGateResult compare_automatic_candidate(const TramoFitSpec& spec, int n, bool seasonal,
                                              const FittedOutlierEffects& reference, const IdentifiedCandidate& candidate,
                                              const AutomaticRound& round) {
    const auto& model = candidate.effects;
    const auto current = tramo_model_statistics(model_statistics_input(model, spec.annual_frequency, n));
    const auto previous = tramo_model_statistics(model_statistics_input(reference, spec.annual_frequency, n));
    require(current.built && previous.built, "initial candidate comparison statistics unavailable");
    TramoRefStatsGateRequest request;
    request.pass = round.pass;
    request.round = round.round;
    request.pcr = round.pcr;
    request.changed = !candidate.changed; // the kernel passes pass2(!changed, model)
    request.seasonal = seasonal;
    request.curva = round.cv;
    request.reduce_va = spec.reduce_va;
    request.outliers_detection = spec.outliers_used;
    request.orders = model.orders;
    request.mean = model.mean;
    if (model.orders.p > 0) request.phi1 = model.parameters.at(0);
    if (model.orders.bp > 0) request.bphi1 = model.parameters.at(model.orders.p);
    request.ljung_box_complement = 1.0 - current.ljung_box_pvalue;
    request.standard_error = current.se;
    request.current_outliers = model.automatic_count();
    request.reference_orders = reference.orders;
    request.reference_mean = reference.mean;
    request.reference_outliers = reference.automatic_count();
    request.reference_ljung_box_complement = 1.0 - previous.ljung_box_pvalue;
    request.reference_standard_error = previous.se;
    return tramo_ref_stats_gate(request);
}

TramoFitFinalRecord project_fitted_record(const FittedOutlierEffects& effects,
                                         const std::vector<double>& observations, bool log, int frequency,
                                         const std::vector<double>* original = nullptr, bool transformed = false,
                                         const std::vector<int>& missing = {}) {
    const auto& fit = effects.fit;
    const auto& o = effects.orders;
    TramoFitFinalRecord r;
    r.log = log;
    r.mean = effects.mean;
    r.orders = o;
    r.parameters = effects.parameters;
    r.arma_score = fit.landing_score;
    r.arma_covariance = fit.landing_covariance;
    r.outlier_names = effects.names;
    r.variables = effects.variables;
    r.calendar = effects.calendar;
    r.coefficients = fit.cl_coefs;
    r.nx = static_cast<int>(r.coefficients.size());
    r.dim = fit.cl_dim;
    r.ssq = r.ls_ssq = fit.cl_ssq;
    r.log_determinant = fit.cl_log_determinant;
    r.unscaled_covariance = fit.cl_unscaled_covariance;
    r.free_arma_parameters = static_cast<int>(r.parameters.size()) - effects.fixed_count;
    r.scaling_factor = true;
    auto level = differenced_response(observations, log && !transformed, frequency, 0, 0);
    require(missing.size() == fit.missing_corrections.size(), "invalid missing corrections");
    r.nmissing = static_cast<int>(missing.size());
    for (std::size_t j = 0; j < missing.size(); ++j) level[missing[j]] -= fit.missing_corrections[j];
    r.differenced_response = differenced_response(level, false, frequency, o.d, o.bd);
    require(static_cast<int>(r.differenced_response.size()) == r.dim + r.nmissing &&
            r.nx == static_cast<int>(r.variables.size() + r.calendar.coefficients.size()) + r.mean, "invalid fitted model dimensions");

    // RegArimaUtility.fullResiduals subtracts each fitted regressor on the
    // level scale, differences once, and removes the drift on that domain.
    if (r.nx == 0) {
        r.full_residuals = fit.cl_residuals;
    } else {
        auto corrected = level;
        for (std::size_t j = 0; j < effects.calendar_columns.size(); ++j)
            for (std::size_t i = 0; i < level.size(); ++i)
                corrected[i] += -r.calendar.coefficients[j] * effects.calendar_columns[j][i];
        for (const auto& variable : r.variables)
            for (std::size_t i = 0; i < level.size(); ++i)
                corrected[i] += -variable.coefficient * variable.column[i];
        auto dy = differenced_response(std::move(corrected), false, frequency, o.d, o.bd);
        if (r.mean)
            for (double& v : dy) v -= r.coefficients.front();
        auto residuals = detail::pinned_fast_kalman_residuals(dy, o.p, o.bp, o.q, o.bq, frequency, r.parameters);
        require(residuals && residuals->size() == dy.size(), "final residual filtering failed");
        r.full_residuals = std::move(*residuals);
    }
    r.ls_obs = static_cast<int>(observations.size());
    r.ls_eff = r.dim;
    r.ls_npar = 1 + r.nx + r.free_arma_parameters;
    r.ls_ll = fit.cl_log_likelihood;
    if (log) {
        double sum = 0.0;
        for (std::size_t i = level.size() - r.dim - r.nmissing; i < level.size(); ++i)
            if (!std::binary_search(missing.begin(), missing.end(), static_cast<int>(i)))
                sum += original ? detail::fdlibm_log((*original)[i]) : level[i];
        r.ls_tadj = -sum;
    }
    r.ls_all = r.ls_ll + r.ls_tadj;
    const double n = r.dim, k = r.ls_npar, ln = detail::fdlibm_log(n);
    r.ls_aic = -2.0 * (r.ls_all - k);
    r.ls_aicc = -2.0 * (r.ls_all - n * k / (n - k - 1.0));
    r.ls_bic = -2.0 * r.ls_all + k * ln;
    r.ls_bic2 = (-2.0 * r.ls_ll + k * ln) / n;
    r.ls_bicc = detail::fdlibm_log(r.ssq / n) + (k - 1) * ln / n;
    r.ls_hq = -2.0 * (r.ls_all - k * detail::fdlibm_log(ln));
    return r;
}

void check_final_record(const TramoFitFinalRecord& got, const TramoFitFinalRecord& ref) {
    require(orders_equal(got.orders, ref.orders) && got.mean == ref.mean && got.log == ref.log &&
            got.outlier_names == ref.outlier_names && got.dim == ref.dim && got.ls_npar == ref.ls_npar,
            "projected final description disagrees");
    const auto check = [](const auto& a, const auto& b, const char* field) {
        require(std::equal(a.begin(), a.end(), b.begin(), b.end(), bit_equal),
                std::string("projected final ") + field + " disagrees");
    };
    require(got.ls_obs == ref.ls_obs && got.ls_eff == ref.ls_eff && got.nx == ref.nx &&
            got.nmissing == ref.nmissing && got.scaling_factor == ref.scaling_factor &&
            got.free_arma_parameters == ref.free_arma_parameters, "projected final likelihood dimensions disagree");
    check(got.differenced_response, ref.differenced_response, "differenced response");
    require(got.variables.size() == ref.variables.size(), "projected final variable count disagrees");
    for (std::size_t i = 0; i < got.variables.size(); ++i) {
        const auto& actual = got.variables[i];
        const auto& expected = ref.variables[i];
        require(actual.name == expected.name && actual.type == expected.type &&
                actual.position == expected.position && bit_equal(actual.coefficient, expected.coefficient),
                "projected final variable disagrees");
        if (!expected.column.empty()) check(actual.column, expected.column, "variable column");
    }
    check(got.parameters, ref.parameters, "parameters");
    check(got.coefficients, ref.coefficients, "coefficients");
    check(got.unscaled_covariance, ref.unscaled_covariance, "regression covariance");
    check(got.full_residuals, ref.full_residuals, "residuals");
    for (auto member : {&TramoFitFinalRecord::ssq, &TramoFitFinalRecord::log_determinant,
         &TramoFitFinalRecord::ls_ll, &TramoFitFinalRecord::ls_tadj, &TramoFitFinalRecord::ls_all,
         &TramoFitFinalRecord::ls_aic, &TramoFitFinalRecord::ls_aicc, &TramoFitFinalRecord::ls_bic,
         &TramoFitFinalRecord::ls_bicc, &TramoFitFinalRecord::ls_bic2, &TramoFitFinalRecord::ls_hq})
        require(bit_equal(got.*member, ref.*member), "projected final likelihood statistics disagree");
}

void assemble_fitted_result(TramoFitResult& result, const TramoFitFinalRecord& fin,
                            double tc_rate, const std::vector<double>* covariance_witness = nullptr) {
    result.ssq = fin.ssq;
    result.cl_dim = fin.dim;
    result.cl_nx = fin.nx;
    result.cl_nmissing = fin.nmissing;
    result.log_determinant = fin.log_determinant;
    auto& covariance = result.covariance;
    covariance.n = static_cast<std::size_t>(fin.nx);
    if (fin.nx > 0) {
        const int df = fin.dim - fin.nx - fin.free_arma_parameters;
        require(df > 0, "non-positive residual degrees of freedom");
        result.covariance_scale = fin.ssq / df;
        covariance.covariance = fin.unscaled_covariance;
        for (double& value : covariance.covariance) value *= result.covariance_scale;
        for (std::size_t i = 0; i < covariance.n; ++i)
            for (std::size_t j = i; j < covariance.n; ++j)
                covariance.covariance_upper.push_back(covariance.covariance[i * covariance.n + j]);
    }
    if (covariance_witness) {
        covariance.captured_upper = *covariance_witness;
        covariance.matches_capture = std::equal(covariance.covariance_upper.begin(), covariance.covariance_upper.end(),
            covariance_witness->begin(), covariance_witness->end(), bit_equal);
        require(covariance.matches_capture, "the recomputed D9 covariance differs from the captured coefficientsCovariance bits");
    }
    result.log = fin.log;
    result.mean = fin.mean;
    result.orders = fin.orders;
    result.parameters = fin.parameters;
    result.arma_score = fin.arma_score;
    result.arma_covariance = fin.arma_covariance;
    result.fixed_arma_parameters = fin.parameters.size() - static_cast<std::size_t>(fin.free_arma_parameters);
    result.variables = fin.variables;
    result.calendar = fin.calendar;
    for (auto& variable : result.variables)
        if (variable.type == TramoOutlierKind::Tc) variable.tc_rate = tc_rate;
    result.regression_coefficients = fin.coefficients;
    result.ls_obs = fin.ls_obs;
    result.ls_eff = fin.ls_eff;
    result.ls_npar = fin.ls_npar;
    result.ls_ll = fin.ls_ll;
    result.ls_tadj = fin.ls_tadj;
    result.ls_all = fin.ls_all;
    result.ls_ssq = fin.ls_ssq;
    result.ls_aic = fin.ls_aic;
    result.ls_aicc = fin.ls_aicc;
    result.ls_bic = fin.ls_bic;
    result.ls_bicc = fin.ls_bicc;
    result.ls_bic2 = fin.ls_bic2;
    result.ls_hq = fin.ls_hq;
    result.full_residuals = fin.full_residuals;
    result.status = "available";
}

bool outliers_equal(const std::vector<std::string>& a,
                    const std::vector<std::string>& b) {
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i] != b[i])
            return false;
    return true;
}

// Seam kinds that mutate the description OUTSIDE the module seams (the
// round-0 restore, the pass-2 gate restore/lastSolution, the pass-1
// difference drop): a module ENTRY state may legitimately differ from the
// previous witnessed post-state across one of them.
bool kernel_transition_between(const std::vector<TramoKernelSeam>& seams,
                               std::size_t from, std::size_t to) {
    for (std::size_t k = from + 1; k <= to; ++k) {
        switch (seams[k].kind) {
            case TramoKernelSeamKind::round0:
            case TramoKernelSeamKind::pass2_gate:
            case TramoKernelSeamKind::differencing_drop:
                return true;
            default:
                break;
        }
    }
    return false;
}

// The module seams carry the post-run description state.
bool carries_state(TramoKernelSeamKind kind) {
    return kind == TramoKernelSeamKind::differencing ||
           kind == TramoKernelSeamKind::arma ||
           kind == TramoKernelSeamKind::scan;
}

const char* module_name(TramoKernelSeamKind kind) {
    switch (kind) {
        case TramoKernelSeamKind::differencing: return "tramo_differencing";
        case TramoKernelSeamKind::arma: return "tramo_arma_selection";
        default: return "tramo_outlier_rounds";
    }
}

void apply_fit_control(const TramoFitControl& control, tramo_build_request& build, TramoFitSpec& spec) {
    const int n = static_cast<int>(build.values.size());
    const int period = build.annual_frequency;
    if (control.orders) {
        const auto& o = *control.orders;
        for (int order : {o.p, o.d, o.q, o.bp, o.bd, o.bq})
            require(order >= 0 && order < n, "invalid fixed ARIMA order");
        require(n - o.d - 1LL * period * o.bd > o.p + 1LL * o.q + o.bp + o.bq +
                control.mean.value_or(false) + static_cast<long long>(control.outliers.size()),
                "fixed model has insufficient observations");
        build.using_auto_model = false;
        build.arima.d = o.d;
        build.arima.bd = o.bd;
        build.arima.phi.resize(o.p);
        build.arima.theta.resize(o.q);
        build.arima.bphi.resize(o.bp);
        build.arima.btheta.resize(o.bq);
    }
    if (control.mean || control.orders) {
        // The JD+ order setter clears the regression mean unless requested.
        build.mean = {};
        build.mean.used = build.mean.trend_constant = control.mean.value_or(false);
    }
    if (control.transform) build.transform_function = *control.transform;
    if (!control.initial_parameters.empty())
        require(control.initial_parameters.size() == control.fixed_parameters.size() &&
                std::all_of(control.initial_parameters.begin(), control.initial_parameters.end(),
                            [](double v) { return std::isfinite(v); }),
                "invalid starting ARIMA coefficients");
    if (!control.fixed_parameters.empty()) {
        require(!build.using_auto_model, "fixed ARIMA coefficients require fixed orders");
        const auto& a = build.arima;
        require(control.fixed_parameters.size() == a.phi.size() + a.bphi.size() + a.theta.size() + a.btheta.size(),
                "ARIMA coefficient count does not match orders");
        spec.fixed_parameters = control.fixed_parameters;
    }
    spec.precision = control.precision;
    spec.final_unit_root_threshold = control.unit_root_limit;
    spec.fct = control.fct;
    spec.outliers_ml = control.outliers_ml;
    spec.accept_airline = control.accept_airline;
    spec.pcr = control.pcr;
    spec.tsig = control.tsig;
    spec.reduce_va = control.reduce_va;
    spec.cancel = control.cancel;
    spec.ub1 = control.ub1;
    spec.ub2 = control.ub2;
    require(std::isfinite(control.critical_value) && control.critical_value >= 0, "invalid critical value");
    spec.critical_value = control.critical_value;
    require(control.tcrate > 0 && control.tcrate < 1, "TC decay must be in (0, 1)");
    spec.delta_tc = control.tcrate;
    spec.detection_begin = control.detection_begin;
    spec.detection_end = control.detection_end == -1 ? n : control.detection_end;
    require(spec.detection_begin >= 0 && spec.detection_begin <= spec.detection_end && spec.detection_end <= n,
            "outlier detection span is outside the series");
    if (control.outlier_types) {
        spec.ao = spec.ls = spec.tc = spec.so = false;
        for (const auto type : *control.outlier_types) {
            if (type == TramoOutlierKind::Ao) spec.ao = true;
            else if (type == TramoOutlierKind::Ls) spec.ls = true;
            else if (type == TramoOutlierKind::Tc) spec.tc = true;
            else if (type == TramoOutlierKind::So) spec.so = true;
            else require(false, "unknown outlier type");
        }
    }
    for (const auto& [pos, kind] : control.outliers) {
        require(pos >= 0 && pos < n, "prespecified outlier outside the series");
        require(kind == TramoOutlierKind::Ao || kind == TramoOutlierKind::Ls ||
                kind == TramoOutlierKind::Tc || kind == TramoOutlierKind::So,
                "unknown prespecified outlier type");
        for (const auto& v : spec.manual_outliers)
            require(v.position != pos || v.type != kind, "duplicate prespecified outlier");
        const auto type = static_cast<OutlierType>(kind);
        const auto name = monthly_outlier_name(type, (pos + build.start_month - 1) * (12 / period), build.start_year, 1);
        std::vector<double> column(n);
        fill_outlier_column(type, pos, period, spec.delta_tc, column);
        spec.manual_outliers.push_back({name, kind, pos, 0, std::move(column), spec.delta_tc});
    }
    std::stable_sort(spec.manual_outliers.begin(), spec.manual_outliers.end(),
                     [](const auto& a, const auto& b) { return a.position < b.position; });
}

TramoFitSpec prepare_stock_template(const std::vector<double>& series, int start_year, int start_month,
                                      const char* name, TramoFitResult& result, int period = 12,
                                      const TramoFitControl* control = nullptr,
                                      const std::vector<int>& interpolated = {}) {
    const auto& preset = *tramo_template(name);
    // With quarterly airline differencing, 22 observations leave 17
    // residuals for the 16-lag independence test.
    const std::size_t minimum = period == 4 ? 22 : 24;
    require(series.size() >= minimum && series.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()) &&
            ((control && control->allow_endpoint_gaps) || (std::isfinite(series.front()) && std::isfinite(series.back()))) &&
            std::none_of(series.begin(), series.end(), [](double v) { return std::isinf(v); }),
            std::string(name) + " requires at least " + std::to_string(minimum) +
            (period == 4 ? " quarterly" : " monthly") + " observations and finite endpoints");
    tramo_build_request build;
    build.annual_frequency = period;
    build.values = series;
    build.start_year = start_year;
    build.start_month = start_month;
    build.arima = preset.arima;
    build.arima.period = period;
    build.mean = preset.mean;
    build.transform_function = preset.transform_function;
    build.using_auto_model = preset.using_auto_model;
    TramoFitSpec spec;
    spec.ao = preset.outliers_ao;
    spec.ls = preset.outliers_ls;
    spec.tc = preset.outliers_tc;
    spec.so = preset.outliers_so;
    spec.annual_frequency = period;
    // TRAMO passes the raw decay to TransitoryChangeFactory even on quarterly data.
    spec.delta_tc = preset.delta_tc;
    if (control) apply_fit_control(*control, build, spec);
    result.builder = build_tramo_model(build);
    if (!interpolated.empty()) result.builder.missing = interpolated;
    spec.missing = result.builder.missing;
    spec.using_auto_model = build.using_auto_model;
    spec.transform_function = build.transform_function;
    spec.mean_is_test = build.mean.test;
    spec.outliers_used = (spec.ao || spec.ls || spec.tc || spec.so) && spec.detection_begin != spec.detection_end;
    const bool seasonal = build.using_auto_model || build.arima.bd || !build.arima.bphi.empty() || !build.arima.btheta.empty();
    if (build.transform_function != tramo_transform_function::automatic) {
        auto& transform = result.transformation;
        transform.log_transform = build.transform_function == tramo_transform_function::log;
        transform.seasonal = seasonal;
        if (build.using_auto_model) {
            transform.seasonality = tramo_seasonality(differenced_response(result.builder.interpolated, transform.log_transform, period, 0, 0), period);
            transform.seasonal = transform.seasonality.to_int >= 2;
        }
        return spec;
    }
    TramoTransformDecisionRequest transform{};
    transform.values = result.builder.interpolated;
    transform.period = period;
    transform.mean = result.builder.mean;
    transform.detect_seasonality = build.using_auto_model;
    transform.spec_seasonality = seasonal;
    transform.log_preference = detail::fdlibm_log(spec.fct == 0 ? 0.95 : spec.fct);
    transform.precision = spec.intermediate_precision;
    if (control && control->calendar) {
        auto terms = control->calendar->terms;
        if (terms.test_days || control->calendar->automatic) {
            terms.remove_trading_days();
            terms.leap_year = false;
        }
        if (terms.test_easter) terms.easter = false;
        const calendar_domain domain{start_year, (start_month - 1) * (12 / period) + 1,
                                     period, static_cast<int>(series.size())};
        transform.regressors = tramo_stock_calendar_columns(terms, domain);
    }
    for (const auto& var : spec.manual_outliers) transform.regressors.push_back(var.column);
    if (control && control->transform_outliers) {
        // The preliminary AO/LS scan only changes the log/level comparison.
        // Its variables are discarded before ordinary outlier detection.
        auto robust = spec;
        robust.outliers_used = robust.ao = robust.ls = true;
        robust.tc = robust.so = robust.outliers_ml = false;
        robust.intermediate_precision = 1e-3;
        robust.detection_begin = 0;
        robust.detection_end = -1;
        robust.manual_outliers.clear(); // already present in transform.regressors
        const auto orders = control->orders.value_or(TramoOrders{0, 1, 1, 0, seasonal, seasonal});
        const auto scan = run_scan(robust, result.builder, false, orders, result.builder.mean, 5.0, transform.regressors);
        if (scan) for (const auto& item : scan->variables) {
            auto& column = transform.regressors.emplace_back(series.size());
            fill_outlier_column(item.type, item.position, period, spec.delta_tc, column);
        }
    }
    result.transformation = decide_tramo_transform(transform);
    return spec;
}

// ModelVerifier decides whether the optional ModelBenchmarking controller
// needs to fit the simpler airline model. It uses concentrated residuals.
bool verified_for_benchmark(const FittedOutlierEffects& fit, int period, int observations) {
    const auto& e = fit.fit.cl_residuals;
    const double n = static_cast<double>(e.size());
    if (fit.automatic_count() > 0.03 * observations || n <= 7) return false;
    const auto normal = tramo_residual_normality(e);
    if (!normal || normal->value > 6) return false;
    const auto lb = tramo_residual_ljung_box(e, static_cast<int>(fit.parameters.size()) - fit.fixed_count,
                                             period == 12 ? 24 : 4 * period);
    if (lb.p < 0.05) return false;
    double sum = 0, squares = 0;
    for (double value : e) {
        sum += value;
        squares += value * value;
    }
    const double mean = sum / n;
    double second = 0, third = 0, above = 0, runs = 1;
    bool previous = e.front() >= mean;
    for (double value : e) {
        const double centered = value - mean;
        second += centered * centered;
        third += centered * centered * centered;
        const bool current = value >= mean;
        above += current;
        runs += current != previous;
        previous = current;
    }
    const double variance = second / n;
    if (third / n > 2.576 * variance * std::sqrt(variance)) return false;
    const double pairs = 2 * above * (n - above);
    const double run_variance = std::max(1e-9, pairs * (pairs - n) / (n * n * (n - 1)));
    if ((runs - 1 - pairs / n) / std::sqrt(run_variance) > 2.576) return false;
    const double t = mean / std::sqrt(squares / n / n);
    const auto p = detail::special_inc_beta(n / 2, 0.5, n / (n + t * t));
    if (p && *p < 0.01) return false;
    const auto panel = tramo_model_statistics(model_statistics_input(fit, period, observations));
    if (panel.seasonal_ljung_box > 6) return false;
    const auto tests = tramo_monthly_seasonal_tests(e, TramoSeasonalTestInput::residuals, period);
    return battery_ladder_score(tests, period) <= 1;
}

BatteryState controller_state(const FittedOutlierEffects& model, const std::vector<double>& y,
                              int year, int month, int period) {
    const auto& o = model.orders;
    BatteryState state;
    state.p = o.p; state.d = o.d; state.q = o.q;
    state.bp = o.bp; state.bd = o.bd; state.bq = o.bq;
    state.mean = model.mean;
    const auto& calendar = model.calendar.selection;
    state.has_calendar = model.calendar_columns.size() != calendar.regressor_count();
    state.nvar = static_cast<int>(model.names.size() + calendar.regressor_count()) + calendar.leap_year + calendar.easter +
                 (calendar.trading_days != TramoTradingDays::None);
    state.phi.assign(model.parameters.begin(), model.parameters.begin() + o.p);
    if (o.bp) state.bphi1 = model.parameters.at(o.p);
    if (o.bq) state.btheta1 = model.parameters.at(o.p + o.bp + o.q);
    state.resid = model.fit.cl_residuals;
    auto panel = tramo_model_comparison_panel(model_statistics_input(model, period, y.size()));
    require(panel.has_value(), "controller model statistics unavailable");
    state.mstat = *panel;
    auto columns = model.calendar_columns;
    auto linearized = y;
    for (std::size_t j = 0; j < columns.size(); ++j)
        for (std::size_t i = 0; i < y.size(); ++i)
            linearized[i] += -model.calendar.coefficients[j] * columns[j][i];
    for (const auto& var : model.variables) {
        columns.push_back(var.column);
        // RegArimaEstimation.linearizedSeries skips the mean coefficient
        // and subtracts the fitted regressors in model order.
        for (std::size_t i = 0; i < y.size(); ++i) linearized[i] += -var.coefficient * var.column[i];
    }
    state.ctlst = tramo_monthly_seasonal_tests(linearized, TramoSeasonalTestInput::linearized, period);
    state.resl = tramo_monthly_seasonal_tests(state.resid, TramoSeasonalTestInput::residuals, period);
    state.ftest = tramo_seasonal_f_test(y, year, month, o, columns, period);
    return state;
}

}  // namespace

TramoFitResult refit_tramo_selected_model(const std::vector<double>& series, int start_year, int start_month,
    const TramoOrders& orders, bool log, bool mean, const TramoStockCalendar& calendar,
    const std::vector<std::pair<int, TramoOutlierKind>>& outliers) {
    require(series.size() >= 24 && series.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
            "selected monthly fit requires at least two years of observations");
    require(std::all_of(series.begin(), series.end(), [log](double x) {
        return std::isfinite(x) && (!log || x > 0);
    }), "invalid observation for selected transformation");
    for (int order : {orders.p, orders.q, orders.bp, orders.bq, orders.d, orders.bd})
        require(order >= 0 && order < static_cast<int>(series.size()), "invalid selected ARIMA order");
    require(start_year >= 1 && start_year <= 9999 && start_month >= 1 && start_month <= 12,
            "invalid monthly calendar for selected model");
    const auto n = static_cast<long long>(series.size());
    auto calendar_columns = tramo_stock_calendar_columns(calendar,
        {start_year, start_month, 12, static_cast<int>(n)});
    require(n - orders.d - 12LL * orders.bd > orders.p + static_cast<long long>(orders.q) +
            orders.bp + orders.bq + mean + static_cast<long long>(calendar_columns.size()) +
            static_cast<long long>(outliers.size()),
            "selected model has insufficient observations");
    tramo_build_request build;
    build.values = series;
    build.start_year = start_year;
    build.start_month = start_month;
    build.transform_function = log ? tramo_transform_function::log : tramo_transform_function::none;
    build.arima.d = orders.d;
    build.arima.bd = orders.bd;
    build.arima.phi.resize(orders.p);
    build.arima.theta.resize(orders.q);
    build.arima.bphi.resize(orders.bp);
    build.arima.btheta.resize(orders.bq);
    build.mean.used = build.mean.trend_constant = mean;
    TramoFitResult result;
    result.builder = build_tramo_model(build);
    result.transformation.log_transform = log;
    EstimationEntry entry{orders, mean, {}, calendar, std::move(calendar_columns)};
    for (const auto& [position, kind] : outliers) {
        require(position >= 0 && position < static_cast<int>(series.size()), "selected outlier is outside the series");
        require(kind == TramoOutlierKind::Ao || kind == TramoOutlierKind::Ls || kind == TramoOutlierKind::Tc,
                "selected monthly fit supports AO, LS and TC outliers");
        auto type = static_cast<OutlierType>(kind);
        entry.variables.push_back({type, position, monthly_outlier_name(type, position, start_year, start_month)});
    }
    std::stable_sort(entry.variables.begin(), entry.variables.end(),
        [](const auto& l, const auto& r) { return l.position < r.position; });
    TramoFitSpec spec;
    spec.using_auto_model = false;
    const auto fitted = fit_estimation(spec, differenced_response(series, log, 12, 0, 0), entry, 0);
    require(fitted.fit.returned && fitted.fit.cl_state != 0, "selected model estimation failed");
    assemble_fitted_result(result, project_fitted_record(fitted, series, log, 12), spec.delta_tc);
    result.final_model_computed = true;
    return result;
}

namespace {
EstimationEntry first_full_entry(const std::vector<double>& series, int start_year, int start_month,
                                const TramoFitResult& result) {
    const bool log = result.transformation.log_transform;
    const bool seasonal = result.transformation.seasonal;
    const int period = result.builder.annual_frequency;
    const int month = (start_month - 1) * (12 / period) + 1;
    const auto initial = tramo_full_initial_calendar(series, start_year, month, log, seasonal, period);
    TramoStockCalendar calendar{initial.comparison.selected, initial.keep_leap_year, initial.keep_easter};
    return {{0, 1, 1, 0, seasonal ? 1 : 0, seasonal ? 1 : 0}, initial.keep_mean, {}, calendar,
        tramo_stock_calendar_columns(calendar, {start_year, month, period, result.builder.estimation_length})};
}
} // namespace

TramoFitResult estimate_tramo_trfull_reference(const std::vector<double>& series, int start_year, int start_month) {
    TramoFitResult result;
    const auto spec = prepare_stock_template(series, start_year, start_month, "TRfull", result);
    const bool log = result.transformation.log_transform;
    auto entry = first_full_entry(series, start_year, start_month, result);
    const auto y = differenced_response(series, log, 12, 0, 0);
    const auto fitted = fit_reference(spec, result.builder, log, y, std::move(entry));
    require(fitted.has_value(), "TRfull reference estimation failed");
    assemble_fitted_result(result, project_fitted_record(*fitted, series, log, 12), spec.delta_tc);
    result.initial_regression_checked = true;
    result.reference_model_computed = true;
    return result;
}

TramoFitResult estimate_tramo_tr1(const std::vector<double>& series, int start_year, int start_month) {
    return estimate_tramo_tr1_at_frequency(series, start_year, start_month, 12);
}

TramoFitResult estimate_tramo_tr1_at_frequency(const std::vector<double>& series, int start_year, int start_period, int period) {
    if (std::any_of(series.begin(), series.end(), [](double x) { return std::isnan(x); }))
        return estimate_tramo_controlled(series, start_year, start_period, "TR1", period, {});
    TramoFitResult result;
    const auto spec = prepare_stock_template(series, start_year, start_period, "TR1", result, period);
    const bool log = result.transformation.log_transform;
    EstimationEntry entry{{0, 1, 1, 0, 1, 1}, result.builder.mean, {}};
    const auto cv = tramo_critical_value(series.size());
    auto scan = run_scan(spec, result.builder, log, entry.orders, entry.mean, cv);
    require(scan && scan->outcome != TramoKernelStageResult::failed, "TR1 outlier scan failed");
    entry.variables = std::move(scan->variables);
    // Both TR1 passes scan the same fixed airline with the same threshold
    // after removing automatic outliers. The mean and orders are fixed and
    // the non-AMI final estimator returns directly on either pass.
    const auto y = differenced_response(series, log, period, 0, 0);
    const auto effects = fit_estimation(spec, y, entry, 1);
    require(effects.fit.returned && effects.fit.cl_state != 0, "TR1 final estimation failed");
    const auto record = project_fitted_record(effects, series, log, period);
    assemble_fitted_result(result, record, spec.delta_tc);
    result.final_model_computed = true;
    return result;
}

namespace {
TramoFitResult fit_automatic_template(const std::vector<double>& observed, int start_year, int start_month,
        const std::string& name, int period = 12, const TramoFitControl* control = nullptr,
        const std::vector<std::vector<double>>& fixed_calendar = {}, const std::vector<int>& gaps = {}) {
    auto calendar = control && control->calendar ? *control->calendar : tramo_template_calendar(name);
    const bool full = calendar.automatic;
    TramoFitResult result;
    const auto spec = prepare_stock_template(observed, start_year, start_month, name.c_str(), result, period, control, gaps);
    const auto interpolated = spec.missing.empty() ? std::vector<double>{} : result.builder.interpolated;
    const auto& series = spec.missing.empty() ? observed : interpolated;
    calendar.fixed_parameters = spec.fixed_parameters;
    const auto& built = result.builder;
    const auto& transform = result.transformation;
    const bool external = control && !control->fixed_effect.empty();
    const bool fixed = external || !fixed_calendar.empty();
    if (external)
        require(control->fixed_effect.size() == series.size() &&
                std::all_of(control->fixed_effect.begin(), control->fixed_effect.end(),
                            [](double v) { return std::isfinite(v); }),
                "expected one finite fixed effect per observation");
    // All selection stages must see log(y) - effect directly. Logging a
    // pre-adjusted series introduces rounding before the optimizer runs.
    const bool take_log = transform.log_transform && !fixed;
    const int month = (start_month - 1) * (12 / period) + 1;
    const calendar_domain domain{start_year, month, period, built.estimation_length};
    if (!transform.log_transform) {
        calendar.terms.preadjustment = tramo_lop::none;
        calendar.auto_adjust = false;
    }
    // Explicit period adjustment precedes the regression tests. Automatic
    // adjustment is decided by those tests and takes effect afterwards.
    const auto adjust = [&](tramo_lop type) {
        result.builder.preadjustment = type;
        const auto factors = tramo_period_factors(type, domain);
        if (fixed) result.builder.interpolated = series;
        for (std::size_t i = 0; i < factors.size(); ++i)
            result.builder.interpolated[i] = series[i] * factors[i];
        auto response = differenced_response(built.interpolated, transform.log_transform, period, 0, 0);
        // JD+ subtracts each fixed coefficient separately. Summing them
        // first changes the initial residuals enough to affect model choice.
        for (const auto& effect : fixed_calendar)
            for (std::size_t i = 0; i < response.size(); ++i) response[i] -= effect[i];
        if (external)
            for (std::size_t i = 0; i < response.size(); ++i) response[i] -= control->fixed_effect[i];
        if (fixed) result.builder.interpolated = response;
        return response;
    };
    auto y = adjust(calendar.terms.preadjustment);
    const TramoOrders orders = control && control->orders ? *control->orders :
        TramoOrders{0, 1, 1, 0, transform.seasonal, transform.seasonal};
    EstimationEntry initial;
    if (full || calendar.terms.easter || calendar.terms.trading_days != TramoTradingDays::None ||
        calendar.terms.leap_year || calendar.terms.regressors) {
        std::vector<std::vector<double>> manual;
        for (const auto& var : spec.manual_outliers) manual.push_back(var.column);
        const bool test_mean = tramo_ami_check_mu(spec.using_auto_model, spec.mean_is_test);
        const auto selected = tramo_test_initial_calendar(y, start_year, month, calendar, orders, test_mean,
                                                          built.mean, period, manual, spec.missing);
        initial = {orders, selected.mean, {}, selected.selection,
            tramo_stock_calendar_columns(selected.selection, domain)};
    } else {
        initial = {orders, initial_mean_test(spec, y, orders, built.mean).mean, {}, calendar.terms};
    }
    if (initial.calendar.preadjustment != built.preadjustment) y = adjust(initial.calendar.preadjustment);
    const auto finish = [&](const FittedOutlierEffects& fit) {
        const bool adjusted = built.preadjustment != tramo_lop::none;
        const auto record = project_fitted_record(fit, built.interpolated, transform.log_transform,
            period, adjusted || fixed ? &series : nullptr, fixed, spec.missing);
        if (adjusted || fixed) result.builder.interpolated = series;
        if (external) {
            for (std::size_t i = 0; i < series.size(); ++i) {
                const double effect = control->fixed_effect[i];
                result.builder.interpolated[i] = transform.log_transform ?
                    series[i] / detail::fdlibm_exp(effect) : series[i] - effect;
            }
        }
        for (std::size_t j = 0; j < spec.missing.size(); ++j) {
            auto& value = result.builder.interpolated[spec.missing[j]];
            const auto correction = fit.fit.missing_corrections[j];
            value = transform.log_transform ? detail::fdlibm_exp(detail::fdlibm_log(value) - correction) :
                value - correction;
        }
        result.prediction_covariance = fit.fit.prediction_covariance;
        assemble_fitted_result(result, record, spec.delta_tc);
    };
    // With fixed coefficients, ModelDescription.estimate optimizes from
    // the supplied SARIMA model. Automatic transformation resets its free terms.
    const bool automatic_transform = spec.transform_function == tramo_transform_function::automatic;
    if (control && !control->initial_parameters.empty() && !automatic_transform) {
        const auto& seed = control->initial_parameters;
        // The solver takes parameters in [phi, bphi, theta, btheta] order.
        initial.initial_parameters = seed;
        auto& start = initial.initial_parameters;
        std::rotate(start.begin() + orders.p, start.begin() + orders.p + orders.q,
                    start.begin() + orders.p + orders.q + orders.bp);
    }
    const auto initial_columns = initial.calendar_columns.size();
    const auto initial_mean = initial.mean;
    auto reference = fit_reference(spec, built, take_log, y, std::move(initial));
    require(reference.has_value(), name + " initial reference estimation unavailable");
    if (!spec.using_auto_model) {
        // AMI repeats detection after the first regression tests. On a
        // fixed-order fit it sees a new design only when a term was removed.
        const bool warm = reference->fixed_count && reference->automatic_count() == 0 &&
            static_cast<std::size_t>(reference->fixed_count) < reference->parameters.size();
        if (spec.outliers_used && (warm || initial_columns != reference->calendar_columns.size() ||
                                   initial_mean != reference->mean)) {
            EstimationEntry second{reference->orders, reference->mean, {}, reference->calendar.selection,
                                   reference->calendar_columns};
            const auto cv = initial_automatic_round(spec, built.estimation_length).cv;
            auto scan = run_scan(spec, built, take_log, second.orders, second.mean,
                                 cv, second.calendar_columns);
            require(scan.has_value(), "unsupported fixed-order outlier design");
            second.variables = std::move(scan->variables);
            if (warm && second.variables.empty()) second.initial_parameters = reference->parameters;
            reference = fit_estimation(spec, y, second, 1);
            require(reference->fit.returned && reference->fit.cl_state, "fixed-order refit failed");
        }
        finish(*reference);
        result.initial_regression_checked = true;
        result.final_model_computed = true;
        return result;
    }
    auto round = initial_automatic_round(spec, built.estimation_length);
    auto fit = *reference;
    while (true) {
        auto candidate = fit_automatic_candidate(spec, built, take_log, transform.seasonal, fit, round);
        require(candidate.has_value(), name + " automatic candidate unavailable");
        if (round.pass > 3) {
            fit = std::move(candidate->effects);
            break;
        }
        const auto gate = compare_automatic_candidate(spec, y.size(), transform.seasonal, *reference, *candidate, round);
        if (!gate.reverted) *reference = std::move(candidate->effects);
        fit = *reference;
        round = {gate.pass, gate.round, gate.pcr, gate.curva, gate.need_auto_modelling};
        if (gate.accepted) break;
        if (gate.last_solution) {
            fit.orders = gate.orders_after;
            fit.variables.resize(fit.manual_count);
            fit.names.resize(fit.manual_count);
            fit.corrected_response.clear();
        }
    }
    const auto estimate_controller_model = [&](const TramoOrders& orders, bool mean,
            const TramoStockCalendar& calendar) -> std::optional<FittedOutlierEffects> {
        auto columns = tramo_stock_calendar_columns(calendar, domain);
        auto scan = run_scan(spec, built, take_log, orders, mean, round.cv, columns);
        require(scan.has_value(), "controller candidate requires an unsupported outlier design");
        EstimationEntry next{orders, mean, std::move(scan->variables), calendar, std::move(columns)};
        auto options = spec;
        options.using_auto_model = false;
        auto fitted = fit_estimation(options, y, next, 1, true);
        if (!fitted.fit.returned || fitted.fit.cl_state == 0) return std::nullopt;
        return fitted;
    };
    const auto state_for = [&](const FittedOutlierEffects& model) {
        auto state = controller_state(model, y, start_year, start_month, period);
        // Fixed calendar variables still count as calendar terms in the
        // seasonal under-differencing test, even without fitted columns.
        if (!fixed_calendar.empty()) {
            state.has_calendar = true;
            ++state.nvar;
        }
        return state;
    };
    std::vector<std::optional<FittedOutlierEffects>> trials;
    const auto estimate = [&](const TramoOrders& orders, bool mean) -> std::optional<BatteryState> {
        trials.push_back(estimate_controller_model(orders, mean, fit.calendar.selection));
        if (!trials.back()) return std::nullopt;
        return state_for(*trials.back());
    };
    // TramoKernel benchmarks the incumbent between the two rounds of
    // under-differencing tests. A later test can repair the model that
    // failed verification, so benchmarking the final fit is too late.
    TramoControllerBenchmark benchmark;
    if (control && control->ami_compare) {
        benchmark = [&](int selected, bool seasonal) -> std::optional<BatteryState> {
            const auto& current = selected < 0 ? fit : trials.at(selected).value();
            const TramoOrders airline{0, 1, 1, 0, seasonal, seasonal};
            if (orders_equal(current.orders, airline) ||
                verified_for_benchmark(current, period, built.estimation_length)) return std::nullopt;
            auto candidate = estimate_controller_model(airline, !seasonal || current.mean, current.calendar.selection);
            if (candidate && candidate->mean) {
                const auto t = tramo_test_tstats(fitted_test_statistics(*candidate), true);
                if (!(std::abs(t.front()) >= 1.96))
                    candidate = estimate_controller_model(airline, false, current.calendar.selection);
            }
            if (!candidate) return std::nullopt;
            const auto incumbent = tramo_model_comparison_panel(model_statistics_input(current, period, built.estimation_length));
            const auto trial = tramo_model_comparison_panel(model_statistics_input(*candidate, period, built.estimation_length));
            if (!incumbent || !trial || !tramo_candidate_preferred(*incumbent, *trial)) return std::nullopt;
            trials.push_back(std::move(candidate));
            return state_for(*trials.back());
        };
    }
    bool seasonal = transform.seasonal;
    int score = transform.seasonality.to_int;
    for (bool restart : {false, true}) {
        if (restart) {
            round.pass = 1;
            round.identify = true;
            auto reconsidered = fit_automatic_candidate(spec, built, take_log, seasonal, fit, round);
            require(reconsidered.has_value(), "TR3 seasonality restart estimation failed");
            fit = std::move(reconsidered->effects);
        }
        TramoRegressionTestRequest test;
        test.test_mean = true;
        test.mean = fit.mean;
        test.mean_threshold = spec.tsig;
        test.statistics = fitted_test_statistics(fit);
        set_calendar_test_positions(test, fit.calendar.selection);
        const auto regression = run_tramo_regression_tests(test);
        if (regression.estimation_cleared) {
            EstimationEntry next{fit.orders, regression.mean, {}, fit.calendar.selection, fit.calendar_columns};
            apply_calendar_decision(next, regression, domain);
            for (std::size_t i = fit.manual_count; i < fit.variables.size(); ++i) {
                const auto& var = fit.variables[i];
                next.variables.push_back({static_cast<OutlierType>(var.type), var.position, var.name});
            }
            fit = fit_estimation(spec, y, next, 4);
            require(fit.fit.returned && fit.fit.cl_state != 0, "TR3 fourth-pass estimation failed");
        }
        const auto entry = state_for(fit);
        trials.clear();
        const auto controllers = tramo_monthly_controllers(entry, seasonal, score, estimate, restart, period, benchmark);
        if (controllers.selected_candidate >= 0) fit = std::move(trials.at(controllers.selected_candidate).value());
        if (!controllers.restart) break;
        seasonal = controllers.seasonal;
        score = controllers.seasonality_score;
    }
    if (full && fit.calendar.selection.trading_days == TramoTradingDays::None && !fit.calendar.selection.leap_year) {
        const auto td = tramo_residual_trading_days(fit.fit.cl_residuals, start_year, month,
                                                    built.estimation_length, 0.01, period);
        if (td && td->needs_processing) {
            auto calendar = fit.calendar.selection;
            calendar.trading_days = TramoTradingDays::WorkingDays;
            auto candidate = estimate_controller_model(fit.orders, fit.mean, calendar);
            if (candidate && candidate->mean) {
                const auto t = tramo_test_tstats(fitted_test_statistics(*candidate), true);
                if (!(std::abs(t.front()) >= 1.96))
                    candidate = estimate_controller_model(fit.orders, false, calendar);
            }
            if (candidate) {
                const auto incumbent = tramo_model_comparison_panel(model_statistics_input(fit, period, built.estimation_length));
                const auto trial = tramo_model_comparison_panel(model_statistics_input(*candidate, period, built.estimation_length));
                require(incumbent && trial, "trading-day controller comparison unavailable");
                if (tramo_candidate_preferred(*incumbent, *trial)) fit = std::move(*candidate);
            }
        }
    }
    finish(fit);
    result.initial_regression_checked = true;
    result.reference_model_computed = true;
    result.first_candidate_computed = true;
    result.final_model_computed = true;
    return result;
}

// A fixed calendar coefficient is subtracted before estimating the model.
// Keep free contrasts in their original order so that their covariance
// and the subsequent outlier tests use the same design as the full fit.
TramoFitResult fit_with_fixed_calendar(const std::vector<double>& series, int year, int first,
        const std::string& name, int period, const TramoFitControl& control, const std::vector<int>& gaps = {}) {
    auto options = control;
    options.fixed_td.clear();
    options.fixed_lp.reset();
    options.fixed_easter.reset();
    if (!options.calendar) options.calendar = tramo_template_calendar(name);
    auto& cal = *options.calendar;
    auto& terms = cal.terms;
    const auto original = terms;
    const bool retain_td = !cal.automatic && !terms.test_days;
    const std::size_t dim = tramo_trading_days_dimension(terms.trading_days);
    const bool td = retain_td && dim && !control.fixed_td.empty();
    const bool lp = retain_td && terms.leap_year && control.fixed_lp.has_value();
    const bool easter = terms.easter && control.fixed_easter.has_value();
    require(!easter || !terms.test_easter, "fixed Easter coefficients cannot be tested");
    if (!td && !lp && !easter)
        return fit_automatic_template(series, year, first, name, period, &options, {}, gaps);
    const calendar_domain domain{year, (first - 1) * (12 / period) + 1, period, static_cast<int>(series.size())};
    const auto columns = tramo_stock_calendar_columns(terms, domain);
    const std::size_t users = terms.regressor_count();
    std::vector<std::vector<double>> effects;
    const auto add = [&](std::size_t j, double value) {
        require(std::isfinite(value), "non-finite fixed calendar coefficient");
        auto& effect = effects.emplace_back(columns.at(j));
        for (auto& x : effect) x *= value;
    };
    const auto coefficient = [&](std::size_t j) {
        return control.fixed_td.size() == 1 ? control.fixed_td.front() : control.fixed_td.at(j);
    };
    if (td) {
        require(control.fixed_td.size() == dim || control.fixed_td.size() == 1,
                "expected one trading-day coefficient per contrast");
        auto free = std::make_shared<TramoRegressors>();
        free->first_period = 1LL * year * period + first - 1;
        free->columns.assign(columns.begin(), columns.begin() + users);
        if (terms.regressors) free->unallocated = terms.regressors->unallocated;
        for (std::size_t j = 0; j < dim; ++j) {
            const auto value = coefficient(j);
            if (std::isnan(value)) free->columns.push_back(columns[users + j]);
            else add(users + j, value);
        }
        free->unallocated.resize(free->columns.size(), false);
        if (!free->columns.empty()) terms.regressors = std::move(free);
        terms.trading_days = TramoTradingDays::None;
    }
    if (lp) {
        add(users + dim, *control.fixed_lp);
        terms.leap_year = false;
    }
    if (easter) {
        add(columns.size() - 1, *control.fixed_easter);
        terms.easter = false;
    }
    auto result = fit_automatic_template(series, year, first, name, period, &options, effects, gaps);
    // Restore the calendar for the full-domain SEATS and prediction stages.
    // Regression coefficients and covariance describe only the free terms.
    auto& fitted = result.calendar;
    auto& selection = fitted.selection;
    if (td) {
        selection.trading_days = original.trading_days;
        selection.regressors = original.regressors;
    }
    if (lp) selection.leap_year = true;
    if (easter) selection.easter = true;
    const auto estimated = std::move(fitted.coefficients);
    fitted.coefficients.clear();
    std::size_t pos = 0;
    const auto append = [&](std::optional<double> value) {
        fitted.fixed.push_back(value.has_value());
        fitted.coefficients.push_back(value ? *value : estimated.at(pos++));
    };
    for (std::size_t i = 0; i < selection.regressor_count(); ++i) append({});
    const auto count = tramo_trading_days_dimension(selection.trading_days);
    for (int j = 0; j < count; ++j) {
        if (td && !std::isnan(coefficient(j))) append(coefficient(j));
        else append({});
    }
    if (selection.leap_year) append(lp ? control.fixed_lp : std::nullopt);
    if (selection.easter) append(easter ? control.fixed_easter : std::nullopt);
    require(pos == estimated.size(), "inconsistent fitted calendar design");
    return result;
}

} // namespace

TramoFitResult estimate_tramo_controlled(const std::vector<double>& series, int start_year,
        int start_period, const std::string& name, int period, const TramoFitControl& control) {
    const auto* preset = tramo_template(name);
    require(preset != nullptr, "unknown TRAMO template");
    require(period == 4 || period == 12, "invalid TRAMO frequency");
    require(start_year >= 1 && start_year <= 9999 && start_period >= 1 && start_period <= period,
            "invalid TRAMO start date");
    require(series.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max() - period),
            "TRAMO domain exceeds the index range");
    const int n = static_cast<int>(series.size());
    const int begin = control.estimation_begin;
    const int end = control.estimation_end == -1 ? n : control.estimation_end;
    if (begin == 0 && end == n) {
        if (!control.fixed_td.empty() || control.fixed_lp || control.fixed_easter)
            return fit_with_fixed_calendar(series, start_year, start_period, preset->name, period, control);
        return fit_automatic_template(series, start_year, start_period, preset->name, period, &control);
    }
    require(begin >= 0 && end <= n && begin < end, "estimation span is outside the series");
    // Only the likelihood, residuals and model-selection passes are confined
    // to the estimation span. Regressor matrices already use absolute dates.
    auto options = control;
    options.estimation_begin = 0;
    options.estimation_end = -1;
    const int stop = control.detection_end == -1 ? n : control.detection_end;
    require(control.detection_begin >= 0 && control.detection_begin <= stop && stop <= n,
            "outlier detection span is outside the series");
    options.detection_begin = std::clamp(control.detection_begin, begin, end) - begin;
    options.detection_end = std::clamp(stop, begin, end) - begin;
    options.outliers.clear();
    for (const auto& [pos, kind] : control.outliers) {
        require(pos >= 0 && pos < n, "prespecified outlier outside the series");
        if (pos >= begin && pos < end) options.outliers.emplace_back(pos - begin, kind);
    }
    if (!control.fixed_effect.empty()) {
        require(control.fixed_effect.size() == series.size(), "expected one fixed effect per observation");
        options.fixed_effect.assign(control.fixed_effect.begin() + begin, control.fixed_effect.begin() + end);
    }
    const int first = start_period - 1 + begin;
    // JD3 interpolates the original series before clipping the estimation
    // sample. This matters when its first or last observation is missing.
    std::vector<double> sample(series.begin() + begin, series.begin() + end);
    std::vector<int> gaps;
    if (std::any_of(series.begin(), series.end(), [](double v) { return !std::isfinite(v); })) {
        auto initialized = series;
        for (int index : detail::initialize_missing(initialized, control.allow_endpoint_gaps)) {
            require(index >= begin && index < end, "missing observations must lie within the TRAMO estimation span");
            sample[index - begin] = initialized[index];
            gaps.push_back(index - begin);
        }
    }
    const auto year = start_year + first / period;
    const auto position = first % period + 1;
    require(year <= 9999, "invalid TRAMO start date");
    auto fit = (!options.fixed_td.empty() || options.fixed_lp || options.fixed_easter)
        ? fit_with_fixed_calendar(sample, year, position, preset->name, period, options, gaps)
        : fit_automatic_template(sample, year, position, preset->name, period, &options, {}, gaps);
    auto& build = fit.builder;
    build.domain_year = start_year;
    build.domain_position = start_period - 1;
    build.domain_length = n;
    const auto estimated = std::move(build.interpolated);
    build.interpolated = series;
    for (std::size_t i = 0; i < control.fixed_effect.size(); ++i) {
        const auto effect = control.fixed_effect[i];
        build.interpolated[i] = fit.log ? series[i] / detail::fdlibm_exp(effect) : series[i] - effect;
    }
    for (auto& index : build.missing) {
        build.interpolated[index + begin] = estimated[index];
        index += begin;
    }
    for (auto& variable : fit.variables) {
        variable.position += begin;
        variable.column.assign(n, 0.0);
        fill_outlier_column(static_cast<OutlierType>(variable.type), variable.position, period,
                            variable.tc_rate, variable.column);
    }
    return fit;
}

TramoFitResult estimate_tramo_tested_calendar(const std::vector<double>& series, int start_year, int start_month,
        const std::string& name, int period) {
    require(name == "TR2" || name == "TR4" || name == "TR5", "unknown tested-calendar template");
    return fit_automatic_template(series, start_year, start_month, name, period);
}

TramoFitResult estimate_tramo_tr3(const std::vector<double>& series, int start_year, int start_month) {
    return estimate_tramo_tr3_at_frequency(series, start_year, start_month, 12);
}

TramoFitResult estimate_tramo_tr3_at_frequency(const std::vector<double>& series, int start_year, int start_month, int period) {
    return fit_automatic_template(series, start_year, start_month, "TR3", period);
}

TramoFitResult estimate_tramo_trfull(const std::vector<double>& series, int start_year, int start_month) {
    return estimate_tramo_trfull_at_frequency(series, start_year, start_month, 12);
}

TramoFitResult estimate_tramo_trfull_at_frequency(const std::vector<double>& series, int start_year, int start_period, int period) {
    return fit_automatic_template(series, start_year, start_period, "TRfull", period);
}

TramoFitResult tramo_fit(const TramoFitRequest& request) {
    TramoFitResult result;
    const TramoFitSpec& spec = request.spec;

    // ---- structural validation (throws) ---------------------------------
    require(!request.series.empty(), "empty series");
    require(request.start_month >= 1 && request.start_month <= 12,
            "start_month outside 1..12");

    // ---- fail-closed refusal matrix (before any state is built) ---------
    auto refuse = [&result](const char* reason, std::string note) {
        result.status = std::string("refused:") + reason;
        result.refusal_note = std::move(note);
        return result;
    };
    if (spec.annual_frequency != 12)
        return refuse("d11-frequency",
                      "annual frequency " +
                          std::to_string(spec.annual_frequency) +
                          " is outside the monthly-only envelope (D11)");
    for (const double v : request.series) {
        if (!std::isfinite(v))
            return refuse("missing-values",
                          "the fit envelope carries no interpolation plan "
                          "(qualified at unit level in 23-A/23-B)");
    }
    if (spec.td_automatic || spec.td_test || spec.easter_test ||
        spec.user_variables)
        return refuse("d10-calendar",
                      "the calendar family (trading days automatic/tested, "
                      "Easter tests, user variables) is the joint 21-I "
                      "surface (D10)");
    if (spec.auto_method != tramo_auto_method::unused)
        return refuse("i10-automethod",
                      "the automatic regression methods (FTEST/WALD/BIC/AIC) "
                      "are refused (calendar-roadmap I-10)");
    if (spec.outliers_correction)
        return refuse("oc-precorrection",
                      "the robust outliers pre-correction has never been "
                      "witnessed through the fit seam");
    if (spec.seats_decomposition_mode != -1)
        return refuse("d6-decomposition",
                      "the fit never decomposes (register D6); decomposition "
                      "policy belongs to the 24-D/24-E consumers");

    const TramoKernelRoundsPrestage& prestage = request.kernel.prestage;

    // ---- stage 1: the 23-A builder mirror, cross-checked ----------------
    tramo_build_request breq;
    breq.values = request.series;
    breq.annual_frequency = spec.annual_frequency;
    breq.start_year = request.start_year;
    breq.start_month = request.start_month;
    breq.using_auto_model = spec.using_auto_model;
    breq.transform_function = spec.transform_function;
    breq.transform_adjust = tramo_lop::none;
    breq.arima = spec.fixed_arima;  // read only when !using_auto_model
    breq.mean.used = spec.mean_used;
    breq.mean.trend_constant = spec.mean_used;
    breq.mean.test = spec.mean_is_test;
    breq.delta_tc = spec.delta_tc;
    breq.outliers = request.builder_outliers;
    const tramo_build_result built = build_tramo_model(breq);

    require(static_cast<std::size_t>(built.domain_length) ==
                request.series.size(),
            "builder domain length disagrees with the series");
    require(built.missing.empty(),
            "builder registered missings inside the fit envelope");
    require(built.log_transformation ==
                (spec.transform_function == tramo_transform_function::log),
            "builder log flag disagrees with the transform function");
    {
        // Jar-decoded pre-stage (javap TramoKernel.testSeasonality): the
        // description is rewritten to SarimaOrders.m011(freq) = (0,1,1)(0,0,0)
        // with ctx.seasonal := false only when autoModel is on and the
        // seasonality verdict toInt() < 2 (the fit_gs2 / fit_shortfail shape:
        // prestate orders (0,1,1)(0,0,0) with seasonal off). Every other row
        // keeps the registered orders, so the builder mirror is the authority
        // there; a mismatch is admitted only in the decoded downgrade shape.
        TramoOrders built_orders;
        built_orders.d = built.arima.d;
        built_orders.bd = built.arima.bd;
        built_orders.p = static_cast<int>(built.arima.phi.size());
        built_orders.q = static_cast<int>(built.arima.theta.size());
        built_orders.bp = static_cast<int>(built.arima.bphi.size());
        built_orders.bq = static_cast<int>(built.arima.btheta.size());
        if (!orders_equal(built_orders, prestage.orders)) {
            TramoOrders m011;
            m011.d = 1;
            m011.q = 1;
            require(spec.using_auto_model && !prestage.seasonal &&
                        orders_equal(prestage.orders, m011),
                    "captured prestage orders " + orders_word(prestage.orders) +
                        " match neither the builder registration " +
                        orders_word(built_orders) + " nor the seasonality-"
                        "downgraded (0,1,1)(0,0,0) shape");
        }
    }
    if (prestage.regression_test == "Unprocessed")
        require(built.mean == prestage.mean,
                "builder mean flag disagrees with the captured prestage "
                "mean");
    result.builder = built;

    // ---- stage 2: the 23-B transform mirror, cross-checked --------------
    // testTransformation runs its machine only under TransformationType.Auto
    // with outliersCorrection off (javap, TramoKernel); the +fs row leaves
    // the context defaults in force (seasonal true, log off).
    if (spec.transform_function == tramo_transform_function::automatic) {
        TramoTransformDecisionRequest treq;
        treq.values = built.interpolated;
        treq.period = spec.annual_frequency;
        treq.mean = built.mean;
        treq.detect_seasonality = spec.using_auto_model;
        treq.spec_seasonality = true;  // the ModellingContext default
        // LogSpec.getLogPreference(): the resolved fct through the pinned
        // log (the TramoSpec default is Math.log(0.95)); the resolved line
        // is the authority and the request carries the raw double.
        treq.log_preference = spec.log_preference;
        treq.precision = spec.intermediate_precision;
        result.transformation = decide_tramo_transform(treq);
    } else {
        result.transformation.seasonal = true;
        result.transformation.spec_pre = "(0,1,1)(0,1,1)";
    }
    result.transform_matches_capture =
        result.transformation.seasonal == prestage.seasonal &&
        result.transformation.log_transform == prestage.log;
    require(result.transformation.seasonal == prestage.seasonal,
            "seasonality flag disagrees with the captured prestage");
    require(result.transformation.log_transform == prestage.log,
            "log flag disagrees with the captured prestage");

    // ---- stage 3: the ami() round loop ------------------------------------
    // Jar-decoded ami() branch (javap TramoKernel.ami / isFullySpecified):
    // the round driver is skipped only when the transform is already decided
    // and nothing is automatic - function != Auto && !autoModel &&
    // !outliersDetection && !meanTest && !td.test && !td.automatic &&
    // !easter.test (the last three clauses are vacuous here: the D10 refusal
    // above gates the calendar family out). fit_nomean (auto transform,
    // templates otherwise fixed) therefore runs at least one iterate - the
    // seam stream is cross-checked against the decoded verdict.
    const bool fully_specified =
        spec.transform_function != tramo_transform_function::automatic &&
        !spec.using_auto_model && !spec.outliers_used && !spec.mean_is_test;
    if (fully_specified) {
        require(request.kernel.seams.empty(),
                "a fully-specified request carries round-loop seams");
    } else {
        require(!request.kernel.seams.empty(),
                "a round-driver request carries no round-loop seams");
        result.kernel = tramo_run_kernel_rounds(request.kernel);
    }

    // ---- stage 4: the per-seam live cross-checks --------------------------
    const std::vector<TramoKernelSeam>& seams = request.kernel.seams;
    // The evolving seasonality context (dated 2026-11-23 javap re-decode):
    // the TramoKernel module factories (differencingModule(), armaModule())
    // hand the builder seasonal(ctx.seasonal) - the context at module
    // creation, not the pre-stage value. The seasonality controller seams
    // carry the context mutations (TramoKernelSeam.seasonal_after, from the
    // per-step rsnap witness); the gs2 / shortfail pass-3 modules are created
    // after a "scontroller res Changed" flip back to seasonal.
    const bool has_fixed_regressors = std::any_of(built.variables.begin(), built.variables.end(),
        [](const auto& var) { return var.kind != tramo_variable_kind::trend_constant; });
    std::optional<FittedOutlierEffects> independent_reference;
    if (!fully_specified && !has_fixed_regressors && prestage.outliers.empty()) {
        auto arima = built.arima;
        if (spec.using_auto_model && !result.transformation.seasonal) {
            arima.bd = 0;
            arima.btheta.clear();
        }
        const TramoOrders orders{static_cast<int>(arima.phi.size()), arima.d, static_cast<int>(arima.theta.size()),
            static_cast<int>(arima.bphi.size()), arima.bd, static_cast<int>(arima.btheta.size())};
        const auto y = differenced_response(built.interpolated, result.transformation.log_transform,
                                            built.annual_frequency, 0, 0);
        const auto initial = initial_mean_test(spec, y, orders, built.mean);
        const char* name = initial.result == TramoRegressionTestResult::unprocessed ? "Unprocessed" :
                           initial.result == TramoRegressionTestResult::changed ? "Changed" : "Unchanged";
        require(orders_equal(orders, prestage.orders) && initial.mean == prestage.mean &&
                prestage.regression_test == name, "initial fitted mean test disagrees with the pre-stage");
        result.initial_regression_checked = true;
        if (spec.using_auto_model || spec.outliers_used)
            independent_reference = fit_reference(spec, built, result.transformation.log_transform, y,
                                                  {orders, initial.mean, {}});
    }
    bool ctx_seasonal = prestage.seasonal;
    std::size_t next_input = 0;
    std::optional<EstimationEntry> final_entry;
    std::optional<FittedOutlierEffects> effects, reference_effects;
    bool first_gate = true;
    for (std::size_t s = 0; s < seams.size(); ++s) {
        const TramoKernelSeam& seam = seams[s];
        if (effects && effects->fit.cl_state != 0 &&
            (seam.kind == TramoKernelSeamKind::round0 || seam.kind == TramoKernelSeamKind::pass2_gate)) {
            check_round_statistics(*effects, seam.stats, built.annual_frequency,
                                   static_cast<int>(built.interpolated.size()), s);
            ++result.statistics_checked;
        }
        if (seam.kind == TramoKernelSeamKind::round0) {
            if (independent_reference) {
                const auto& physical = *independent_reference;
                require(effects && orders_equal(effects->orders, physical.orders) &&
                        physical.mean == effects->mean && physical.names == effects->names &&
                        std::equal(physical.parameters.begin(), physical.parameters.end(),
                                   effects->parameters.begin(), effects->parameters.end(), bit_equal),
                        "independent round-zero model disagrees");
                check_round_statistics(physical, seam.stats, built.annual_frequency, built.estimation_length, s);
                effects = std::move(independent_reference);
                result.reference_model_computed = true;
            }
            reference_effects = effects;
        }
        if (seam.kind == TramoKernelSeamKind::pass2_gate && first_gate) {
            first_gate = false;
            if (result.reference_model_computed && reference_effects) {
                const auto round = initial_automatic_round(spec, built.estimation_length);
                auto candidate = fit_automatic_candidate(spec, built, result.transformation.log_transform,
                                                     result.transformation.seasonal, *reference_effects, round);
                if (candidate) {
                    const auto& physical = candidate->effects;
                    require(orders_equal(physical.orders, seam.arima_orders) && effects &&
                            effects->mean == physical.mean && effects->names == physical.names &&
                            std::equal(physical.parameters.begin(), physical.parameters.end(),
                                       seam.parameters.begin(), seam.parameters.end(), bit_equal),
                            "independent first automatic orders or parameters disagree");
                    check_round_statistics(physical, seam.stats, built.annual_frequency, built.estimation_length, s);
                    const auto gate = compare_automatic_candidate(spec, built.estimation_length,
                                                              result.transformation.seasonal, *reference_effects, *candidate, round);
                    const auto& witness = result.kernel.decisions.at(s);
                    require(witness.kind == TramoKernelSeamKind::pass2_gate && gate.reverted == witness.reverted &&
                            gate.accepted == witness.accepted && gate.pass == witness.pass_after &&
                            gate.round == witness.round_after && gate.need_auto_modelling == witness.need_auto_modelling_after &&
                            gate.need_outliers == witness.need_outliers_after && bit_equal(gate.pcr, witness.pcr_after) &&
                            bit_equal(gate.curva, witness.curva_after) && orders_equal(gate.orders_after, witness.orders_after) &&
                            gate.mean_after == witness.mean_after && gate.outliers_after == witness.outliers_after,
                            "independent reference comparison disagrees");
                    effects = std::move(candidate->effects);
                    result.first_candidate_computed = true;
                }
            }
        }
        if (seam.kind == TramoKernelSeamKind::pass2_gate && seam.reverted)
            effects = reference_effects;
        if (seam.kind == TramoKernelSeamKind::estimation && seam.estimation_taken)
            effects.reset();
        if (effects && effects->fit.cl_state != 0 && seam.kind == TramoKernelSeamKind::regression_test) {
            if (check_regression_test(*effects, result.kernel.ami_check_mu, seam))
                effects.reset();
            ++result.regression_tests_checked;
        }
        if (effects && (seam.kind == TramoKernelSeamKind::seasonality_controller ||
                        seam.kind == TramoKernelSeamKind::model_controller) &&
            (seam.parameters != effects->parameters || seam.outliers != effects->names ||
             !orders_equal(seam.orders, effects->orders) || seam.mean != effects->mean))
            effects.reset();
        if (s == 0 && seam.kind == TramoKernelSeamKind::estimation && prestage.outliers.empty()) {
            final_entry = EstimationEntry{prestage.orders, prestage.mean, {}};
            continue;
        }
        if (final_entry && seam.kind == TramoKernelSeamKind::regression_test && seam.retry_site &&
            s > 0 && seams[s - 1].kind == TramoKernelSeamKind::estimation_model) {
            final_entry->mean = seam.mean;
            continue;
        }
        if (seam.kind == TramoKernelSeamKind::seasonality_controller) {
            ctx_seasonal = seam.seasonal_after;
            final_entry.reset();
            continue;
        }
        if (seam.kind == TramoKernelSeamKind::estimation_model) {
            TramoFitSeamCheck check{s, "final_estimator_run", "fact", "entry regression design unavailable"};
            if (!has_fixed_regressors && final_entry) {
                const auto y = differenced_response(built.interpolated, prestage.log, built.annual_frequency, 0, 0);
                effects = check_final_estimation(spec, y, *final_entry, seam);
                check.tier = "live";
                check.note = "match final estimation decision, orders and parameters";
                ++result.seams_live;
            } else {
                effects.reset();
                ++result.seams_fact;
            }
            result.seam_checks.push_back(std::move(check));
            continue;
        }
        // An intervening stage can replace the description. Carry an entry
        // only across its immediately verified predecessor or mean-test retry.
        final_entry.reset();
        if (seam.kind == TramoKernelSeamKind::scan && seam.outliers.empty())
            final_entry = EstimationEntry{seam.orders, seam.mean, {}};
        if (seam.kind != TramoKernelSeamKind::differencing &&
            seam.kind != TramoKernelSeamKind::arma &&
            seam.kind != TramoKernelSeamKind::scan)
            continue;
        while (next_input < request.seam_inputs.size() &&
               request.seam_inputs[next_input].seam < s)
            ++next_input;
        const bool has_input = next_input < request.seam_inputs.size() &&
                               request.seam_inputs[next_input].seam == s;

        TramoFitSeamCheck check;
        check.seam = s;
        check.unit = module_name(seam.kind);
        if (!has_input) {
            check.tier = "fact";
            check.note = "no fitseam entry record";
            result.seam_checks.push_back(check);
            ++result.seams_fact;
            continue;
        }
        const TramoFitSeamInputs& in = request.seam_inputs[next_input];

        // Zero-drift entry chain: the entry state must equal the previous
        // witnessed module post-state unless a kernel-owned transition sits
        // between them.
        for (std::size_t t = s; t-- > 0;) {
            if (!carries_state(seams[t].kind))
                continue;
            if (!kernel_transition_between(seams, t, s)) {
                require(orders_equal(seams[t].orders, in.entry_orders) &&
                            seams[t].mean == in.entry_mean &&
                            outliers_equal(seams[t].outliers,
                                           in.entry_outliers),
                        "seam " + std::to_string(s) +
                            " entry state disagrees with the previous "
                            "witnessed post-state");
            }
            break;
        }

        const bool can_derive_arma = !has_fixed_regressors &&
            (in.entry_outliers.empty() || !in.entry_variables.empty());
        const bool fitted_effects = effects && !effects->corrected_response.empty() &&
            effects->names == in.entry_outliers && orders_equal(effects->orders, in.entry_orders) &&
            effects->mean == in.entry_mean;
        if (seam.kind == TramoKernelSeamKind::differencing && !has_fixed_regressors &&
            (in.entry_outliers.empty() || fitted_effects)) {
            const bool raw = in.entry_outliers.empty();
            const auto d = difference_orders(spec, raw ? built.interpolated : effects->corrected_response,
                                             raw && prestage.log, in.entry_orders, in.entry_mean,
                                             in.round == 1, ctx_seasonal, in.entry_nobs > 0 ? in.entry_nobs : -1);
            const TramoKernelStageResult mapped =
                d.result == TramoDifferencingDecision::Result::Changed
                    ? TramoKernelStageResult::changed
                    : d.result ==
                              TramoDifferencingDecision::Result::Unprocessed
                          ? TramoKernelStageResult::unprocessed
                          : TramoKernelStageResult::unchanged;
            TramoOrders post;
            post.p = d.spec_p;
            post.d = d.spec_d;
            post.q = d.spec_q;
            post.bp = d.spec_bp;
            post.bd = d.spec_bd;
            post.bq = d.spec_bq;
            require(mapped == seam.result,
                    "seam " + std::to_string(s) +
                        ": live differencing result " + stage_word(mapped) +
                        " disagrees with the seam fact " +
                        stage_word(seam.result));
            require(orders_equal(post, seam.orders),
                    "seam " + std::to_string(s) +
                        ": live differencing orders " + orders_word(post) +
                        " disagree with the seam fact " +
                        orders_word(seam.orders));
            require(d.mean == seam.mean,
                    "seam " + std::to_string(s) +
                        ": live differencing mean flag disagrees");
            check.tier = "live";
            check.note = "match " + stage_word(mapped) + " " +
                         orders_word(post);
        } else if (seam.kind == TramoKernelSeamKind::scan && !has_fixed_regressors && in.entry_outliers.empty()) {
            auto selected = check_scan(spec, built, prestage.log, in, seam);
            if (selected) {
                final_entry = EstimationEntry{in.entry_orders, in.entry_mean, std::move(*selected)};
                check.tier = "live";
                check.note = "match " + stage_word(seam.result) + ", ordered outlier selection";
            } else {
                check.tier = "fact";
                check.note = "outside the qualified stationary scan design";
            }
        } else if (seam.kind == TramoKernelSeamKind::arma &&
                   (can_derive_arma || !in.ols_residuals.empty())) {
            TramoArmaSelectionRequest areq;
            if (can_derive_arma) {
                areq.residuals = arma_residuals(built, prestage.log, in, spec.delta_tc);
                areq.nobs = built.estimation_length;
                if (!in.ols_residuals.empty()) {
                    require(areq.nobs == in.nobs && areq.residuals.size() == in.ols_residuals.size() &&
                            std::equal(areq.residuals.begin(), areq.residuals.end(),
                                       in.ols_residuals.begin(), bit_equal),
                            "seam " + std::to_string(s) + ": native ARMA residuals differ from the witness");
                }
            } else {
                areq.residuals = in.ols_residuals;
                areq.nobs = in.nobs;
            }
            const auto a = select_orders(std::move(areq), spec, in.entry_orders, ctx_seasonal);
            const TramoKernelStageResult mapped =
                a.result == TramoArmaSelectionResult::Result::Changed
                    ? TramoKernelStageResult::changed
                    : a.result == TramoArmaSelectionResult::Result::Failed
                          ? TramoKernelStageResult::failed
                          : a.result ==
                                    TramoArmaSelectionResult::Result::
                                        Unprocessed
                                ? TramoKernelStageResult::unprocessed
                                : TramoKernelStageResult::unchanged;
            TramoOrders post;
            post.p = a.spec_p;
            post.d = a.spec_d;
            post.q = a.spec_q;
            post.bp = a.spec_bp;
            post.bd = a.spec_bd;
            post.bq = a.spec_bq;
            require(mapped == seam.result,
                    "seam " + std::to_string(s) +
                        ": live arma result disagrees with the seam fact");
            require(orders_equal(post, seam.orders),
                    "seam " + std::to_string(s) +
                        ": live arma orders disagree with the seam fact");
            check.tier = "live";
            if (in.entry_outliers.empty())
                final_entry = EstimationEntry{post, in.entry_mean, {}};
            check.note = "match " + stage_word(mapped) + " " +
                         orders_word(post);
        } else {
            check.tier = "fact";
            if (seam.kind == TramoKernelSeamKind::scan)
                check.note =
                    "outside the live scan design or differencing envelope";
            else if (seam.kind == TramoKernelSeamKind::arma)
                check.note = "no olsResiduals hand-over captured";
            else
                check.note =
                    "no current fitted outlier effects for the differencing input";
        }
        result.seam_checks.push_back(check);
        if (check.tier == "live")
            ++result.seams_live;
        else
            ++result.seams_fact;
    }

    // ---- stage 5: the final surface and the D9 covariance -----------------
    if (fully_specified && !has_fixed_regressors && built.arima.is_airline() &&
        built.arima.theta.front().kind == tramo_parameter_kind::undefined &&
        built.arima.btheta.front().kind == tramo_parameter_kind::undefined) {
        EstimationEntry entry{{0, 1, 1, 0, 1, 1}, built.mean, {}};
        const auto y = differenced_response(built.interpolated, prestage.log, built.annual_frequency, 0, 0);
        effects = fit_estimation(spec, y, entry, 0);
    }
    std::optional<TramoFitFinalRecord> projected;
    if (effects && effects->fit.cl_state != 0) {
        projected = project_fitted_record(*effects, built.interpolated, prestage.log, built.annual_frequency);
        if (request.verify_final_record) check_final_record(*projected, request.final);
        result.final_model_computed = true;
    }
    require(projected || request.verify_final_record, "final estimator unavailable for native fitted record");
    const auto& fin = projected ? *projected : request.final;
    const auto* covariance_witness = request.verify_final_record ? &request.final.captured_covariance_upper : nullptr;
    require(fin.dim > 0, "final record without a dim");
    require(fin.nx >= 0, "negative nx");
    require(fin.free_arma_parameters == fin.orders.p + fin.orders.q +
                                         fin.orders.bp + fin.orders.bq,
            "free_arma_parameters disagrees with the final orders");
    require(fin.parameters.size() ==
                static_cast<std::size_t>(fin.free_arma_parameters),
            "the final parameter vector length disagrees with k");
    require(fin.coefficients.size() == static_cast<std::size_t>(fin.nx),
            "the coefficient vector length disagrees with nx");
    require(fin.unscaled_covariance.size() ==
                static_cast<std::size_t>(fin.nx) * fin.nx,
            "unscaledCovariance is not nx x nx");
    require(!covariance_witness || covariance_witness->size() ==
                static_cast<std::size_t>(fin.nx) * (fin.nx + 1) / 2,
            "the captured covariance upper triangle has the wrong size");
    require(fin.scaling_factor, "the cl view is not the scaling-factor "
                                "branch covariance(k, true) consumes");
    require(fin.differenced_response.size() ==
                static_cast<std::size_t>(fin.dim),
            "the differenced response length disagrees with cl dim");
    require(fin.variables.size() == fin.outlier_names.size(),
            "the variable records disagree with the outlier names");
    {
        const std::size_t base = fin.mean ? 1 : 0;
        require(base + fin.variables.size() == fin.coefficients.size(),
                "the regression design (mean + outliers) disagrees with nx");
        for (std::size_t i = 0; i < fin.variables.size(); ++i) {
            require(fin.variables[i].name == fin.outlier_names[i],
                    "variable record " + std::to_string(i) +
                        " disagrees with the outlier name list");
            require(bit_equal(fin.variables[i].coefficient,
                              fin.coefficients[base + i]),
                    "the coefficient of variable " +
                        fin.variables[i].name +
                        " disagrees with the cl design slot");
        }
    }

    // The differenced response the landing machine consumed, recomputed
    // natively (pinned log, then the RegArimaUtility.differencingFilter /
    // BackFilter orientation of the 23-C pin: the JVM hands the BackFilter
    // the REVERSED polynomial, applied directly - the (-1)^(d + bd)
    // equivalence of the 23-C note holds entry-wise, but a cancelling sum
    // lands at JVM +0.0 where negating the ascending result would give
    // -0.0 (the fit_fct_air witness at index 99), so the reversed filter is
    // applied as the JVM builds it).
    const auto w = differenced_response(built.interpolated, fin.log, spec.annual_frequency,
                                        fin.orders.d, fin.orders.bd);
    require(w.size() == fin.differenced_response.size(),
            "the recomputed differenced response length disagrees");
    for (std::size_t i = 0; i < w.size(); ++i) {
        require(bit_equal(w[i], fin.differenced_response[i]),
                "the recomputed differenced response differs from the "
                "capture at index " + std::to_string(i));
    }

    assemble_fitted_result(result, fin, spec.delta_tc, covariance_witness);
    return result;
}

}  // namespace kalos
