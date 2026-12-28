#include "kalos/detail/missing_airline.hpp"
#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/estimation_control.hpp"
#include "tramo_airline_forecast.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace kalos::detail {

std::vector<std::size_t> initialize_missing(std::vector<double>& observations, bool allow_endpoint_gaps) {
    if (observations.empty() ||
        (!allow_endpoint_gaps && (!std::isfinite(observations.front()) || !std::isfinite(observations.back()))) ||
        std::any_of(observations.begin(), observations.end(), [](double v) { return std::isinf(v); }))
        throw std::invalid_argument("Only interior gaps are supported in monthly or quarterly observations");

    std::vector<std::size_t> positions;
    // AverageInterpolator initializes each missing run to its two-endpoint
    // average. The indicators below estimate separate corrections for all
    // positions, even within a run.
    for (std::size_t i = 0; i < observations.size(); ++i) {
        if (!std::isnan(observations[i])) continue;
        const auto first = i;
        while (i < observations.size() && std::isnan(observations[i])) positions.push_back(i++);
        if (!first && i == observations.size()) throw std::invalid_argument("No observed values in the sample");
        // A basic span can cut through a gap. Use its nearest in-span
        // observation without reading data outside the selected domain.
        const double midpoint = !first ? observations[i] : i == observations.size() ? observations[first - 1] :
            (observations[first - 1] + observations[i]) / 2.0;
        std::fill(observations.begin() + first, observations.begin() + i, midpoint);
    }
    return positions;
}

void conditional_missing_levels(std::vector<double>& values,
    const std::vector<std::size_t>& positions, bool log) {
    if (positions.empty()) return;
    auto midpoint = values;
    for (auto index : positions) midpoint.at(index) = std::numeric_limits<double>::quiet_NaN();
    initialize_missing(midpoint, true);
    for (auto index : positions)
        values[index] = log ? fdlibm_exp(2 * fdlibm_log(midpoint[index]) - fdlibm_log(values[index])) :
            2 * midpoint[index] - values[index];
}

std::vector<double> missing_prediction_covariance(
    const std::vector<double>& joint, const std::vector<double>& conditional,
    std::size_t regressors, std::size_t gaps, double ssq, std::size_t df) {
    const auto p = regressors + gaps;
    if (!df || joint.size() != p * p || conditional.size() != gaps * gaps)
        throw std::invalid_argument("Invalid joint covariance for missing predictions");
    // The regression uncertainty uses the coefficient variance, while the
    // conditional interpolation errors use the innovation variance.
    const double scale = ssq / (df + 1);
    std::vector<double> covariance(p * p);
    for (std::size_t i = 0; i < p; ++i) {
        for (std::size_t j = 0; j < p; ++j) {
            double value = joint[i * p + j] * scale;
            if (i < gaps && j < gaps)
                value += (ssq / df - scale) * conditional[i * gaps + j];
            const auto row = (i + regressors) % p, col = (j + regressors) % p;
            covariance[row * p + col] = value;
        }
    }
    return covariance;
}

MissingAirlineFit estimate_missing_airline(
    const std::vector<double>& observations, int period, bool mean_correction) {
    if (period != 4 && period != 12)
        throw std::invalid_argument("RSA0 supports only monthly or quarterly observations");
    MissingAirlineFit out;
    out.series = observations;
    auto& positions = out.uncertainty.positions;
    positions = initialize_missing(out.series);
    const auto missing = positions.size();
    const std::size_t parameters = mean_correction ? 4 : 3;
    if (!missing || observations.size() <= missing + period + 1 + parameters)
        throw std::invalid_argument("The missing-observation airline fit needs positive residual degrees of freedom");

    const auto filter = pinned_differencing_polynomial(period, 1, 1);
    SarimaEstimationRequest request{};
    request.period = period;
    request.spec_d = request.spec_bd = 1;
    request.series.values = pinned_backfilter_apply(filter, out.series);
    const auto n = request.series.values.size();
    request.series.missing.resize(n);
    request.missing_columns = missing;
    request.design.columns = missing + mean_correction;
    request.design.fixed.resize(request.design.columns);
    request.design.coefficients.resize(request.design.columns);
    std::vector<std::vector<double>> design;
    design.reserve(request.design.columns);
    std::vector<double> indicator(observations.size());
    for (auto index : positions) {
        indicator[index] = 1.0;
        design.push_back(pinned_backfilter_apply(filter, indicator));
        indicator[index] = 0.0;
    }
    if (mean_correction) design.emplace_back(n, 1.0);
    for (const auto& col : design)
        request.design.values.insert(request.design.values.end(), col.begin(), col.end());
    for (int i : {1, 3}) {
        request.blocks[i].initial = {0.0};
        request.blocks[i].fixed = {0};
    }
    request.control = {1e-7, 1e-4, true, false, true, true,
        mean_correction ? EstimationStartingPoint::HannanRissanen : EstimationStartingPoint::Multiple,
        EstimationSolver::PinnedLevenbergMarquardt};
    auto fitted = estimate_sarima_fixed(request);
    if (!std::isfinite(fitted.log_likelihood) || fitted.coefficients[1].size() != 1 ||
        fitted.coefficients[3].size() != 1)
        throw std::runtime_error("Missing-observation airline estimation failed");
    out.status = fitted.status;
    out.theta = fitted.coefficients[1].front();
    out.btheta = fitted.coefficients[3].front();
    PinnedRegressionDiagnostics diagnostics;
    PinnedDeviancesWorkspace workspace;
    auto point = workspace.evaluate(request.series.values, 0, 0, 1, 1, period, design,
        {out.theta, out.btheta}, PinnedComputerShape::Fixed, &diagnostics, missing);
    if (!point || point->b.size() != design.size() || !std::isfinite(point->log_likelihood) ||
        !(point->ssq_err > 0.0))
        throw std::runtime_error("Cannot jointly estimate the missing values and airline model");
    out.ssq = point->ssq_err;
    out.log_likelihood = point->log_likelihood;
    for (std::size_t j = 0; j < missing; ++j) out.series[positions[j]] -= point->b[j];
    // Eliminate the missing coordinates conditional on the drift, then add
    // the uncertainty of the estimated drift. Process variance uses df,
    // the reported coefficient covariance uses df + 1. In the joint inverse
    // information matrix U, the drift contribution is U[,k] U[k,] / U[k,k].
    const auto& u = diagnostics.unscaled_covariance;
    const auto p = design.size();
    if (u.size() != p * p || !(u.back() > 0.0))
        throw std::runtime_error("Missing-observation covariance unavailable");
    const auto df = n - missing - parameters;
    const double scale = out.ssq / df;
    auto& covariance = out.uncertainty.covariance;
    covariance.resize(p * p);
    for (std::size_t i = 0; i < p; ++i) {
        for (std::size_t j = 0; j < p; ++j) {
            double value = u[i * p + j] * scale;
            if (mean_correction)
                value += (out.ssq / (df + 1) - scale) * u[i * p + missing] * u[j * p + missing] / u.back();
            const auto row = (i + mean_correction) % p, col = (j + mean_correction) % p;
            covariance[row * p + col] = value;
        }
    }

    // RegArimaUtility.fullResiduals returns the QR tail when there are no
    // explicit variables. With drift it returns all Kalman innovations.
    if (!mean_correction) {
        out.residuals = std::move(diagnostics.qr_residuals);
        return out;
    }
    out.mean = point->b.back();
    auto stationary = pinned_backfilter_apply(filter, out.series);
    for (double& value : stationary) value -= out.mean;
    auto residuals = pinned_fast_kalman_residuals(stationary, 0, 0, 1, 1, period, {out.theta, out.btheta});
    if (!residuals || residuals->size() != n)
        throw std::runtime_error("Missing-observation residuals unavailable");
    out.residuals = std::move(*residuals);
    return out;
}

std::optional<std::vector<double>> missing_airline_forecast_errors(
    const std::vector<double>& series, const MissingAirlineUncertainty& uncertainty,
    bool mean, double theta, double btheta, double variance, int horizon, int period) {
    const auto p = uncertainty.positions.size() + mean;
    if (horizon < 0 || !p || uncertainty.covariance.size() != p * p)
        throw std::invalid_argument("Invalid missing-observation forecast covariance");
    std::vector<std::vector<double>> columns;
    for (const auto index : uncertainty.positions) {
        if (index >= series.size())
            throw std::invalid_argument("Invalid missing-observation position");
        columns.emplace_back(series.size() + horizon, 0.0)[index] = 1.0;
    }
    return airline_forecast_uncertainty(series, columns, mean, false, theta, btheta,
        std::vector<double>(p), uncertainty.covariance, variance, horizon, period);
}

} // namespace kalos::detail
