#include "kalos/tramo_tr0.hpp"
#include "tramo_airline_forecast.hpp"
#include "kalos/arma_diagnostics.hpp"

#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/detail/missing_airline.hpp"
#include "kalos/estimation_control.hpp"
#include "kalos/final_information.hpp"
#include "kalos/arma_parameters.hpp"
#include "kalos/tramo_model_builder.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace kalos {

tramo_tr0_result estimate_tramo_tr0(const std::vector<double>& series, int start_year, int start_period, int period) {
    const auto& spec = *tramo_template("TR0");
    if (period != 4 && period != 12)
        throw std::invalid_argument("estimate_tramo_tr0: frequency must be 4 or 12");
    const int difference_order = spec.arima.d + period * spec.arima.bd;
    // Two MA parameters, one regression coefficient and the variance.
    const int estimated = static_cast<int>(spec.arima.theta.size() + spec.arima.btheta.size()) + 2;
    if (series.size() <= static_cast<std::size_t>(difference_order + estimated) ||
        series.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("estimate_tramo_tr0: positive residual degrees of freedom required");
    if (!std::all_of(series.begin(), series.end(), [](double x) { return std::isfinite(x); })) {
        auto fit = detail::estimate_missing_airline(series, period, true);
        tramo_tr0_result result;
        result.missing = std::move(fit.uncertainty);
        result.effective_observations = static_cast<int>(fit.residuals.size() - result.missing.positions.size());
        result.estimated_parameters = estimated;
        result.residual_ssq = fit.ssq;
        result.log_likelihood = fit.log_likelihood;
        result.mean_coefficient = fit.mean;
        result.mean_variance = result.missing.covariance.front();
        const auto start = TimeDomain(start_year, start_period, period, series.size()).at(difference_order);
        result.residuals.start_year = start.first;
        result.residuals.start_month = start.second;
        result.residuals.values = std::move(fit.residuals);
        result.residuals.standard_error = tramo_residual_standard_error(
            result.residual_ssq, result.effective_observations, estimated);
        auto& model = result.model;
        model.series = std::move(fit.series);
        model.start_year = start_year;
        model.start_month = (start_period - 1) * (12 / period) + 1;
        model.frequency = model.period = period;
        model.d = model.bd = 1;
        model.mean_correction = true;
        model.theta = {fit.theta};
        model.btheta = {fit.btheta};
        model.innovation_variance = result.residual_ssq / (result.effective_observations - estimated);
        return result;
    }

    tramo_build_request build;
    build.values = series;
    build.start_year = start_year;
    build.start_month = start_period;
    build.annual_frequency = period;
    build.arima = spec.arima;
    build.arima.period = period;
    build.mean = spec.mean;
    build.transform_function = spec.transform_function;
    auto description = build_tramo_model(build);
    if (!description.mean || description.log_transformation || !description.arima.is_airline())
        throw std::logic_error("estimate_tramo_tr0: inconsistent TR0 model registration");

    SarimaEstimationRequest request{};
    request.series.values = description.interpolated;
    request.series.missing.assign(series.size(), 0);
    request.design.columns = 1;
    request.design.values.assign(series.size(), 1.0);
    request.design.coefficients = {0.0};
    request.design.fixed = {0};
    for (int block : {1, 3}) {
        request.blocks[block].initial = {0.0};
        request.blocks[block].fixed = {0};
    }
    request.period = period;
    request.d = description.arima.d;
    request.seasonal_d = description.arima.bd;
    request.control = {1e-7, 1e-4, true, false, true, true,
        EstimationStartingPoint::HannanRissanen, EstimationSolver::PinnedLevenbergMarquardt};
    request.capture_lm_derivatives = true;
    auto fit = estimate_sarima_fixed(request);
    if (!std::isfinite(fit.log_likelihood) || fit.coefficients[1].size() != 1 || fit.coefficients[3].size() != 1)
        throw std::runtime_error("estimate_tramo_tr0: estimation produced no likelihood point");

    auto dy = detail::pinned_backfilter_apply(
        detail::pinned_differencing_polynomial(period, request.d, request.seasonal_d), series);
    const auto& theta = fit.coefficients[1];
    const auto& btheta = fit.coefficients[3];
    detail::PinnedRegressionDiagnostics diagnostics;
    const auto likelihood = detail::pinned_deviances_evaluate_multi(dy, 0, 0, 1, 1, period,
        {std::vector<double>(dy.size(), 1.0)}, {theta.front(), btheta.front()},
        detail::PinnedComputerShape::Full, &diagnostics);
    if (!likelihood || likelihood->b.size() != 1 || !std::isfinite(likelihood->log_likelihood) ||
        !std::isfinite(likelihood->ssq_err) || likelihood->ssq_err <= 0)
        throw std::runtime_error("estimate_tramo_tr0: no finite positive-variance fitted likelihood");

    tramo_tr0_result result;
    result.residual_ssq = likelihood->ssq_err;
    result.mean_coefficient = likelihood->b.front();
    result.log_likelihood = likelihood->log_likelihood;
    result.effective_observations = static_cast<int>(dy.size());
    result.estimated_parameters = estimated;
    // TR0 skips the exact final-estimator stage. Its reported score and
    // curvature come from the Jacobian retained by Levenberg-Marquardt.
    auto information = final_information_from_derivatives(
        result.effective_observations - estimated + 1, fit.lm_objective,
        std::move(fit.lm_gradient), std::move(fit.lm_curvature));
    result.arma_score = std::move(information.score);
    result.arma_covariance = std::move(information.asymptotic_covariance);
    // The innovation variance is counted in the likelihood statistics, but
    // does not consume a regression degree of freedom in covariance(k, true).
    result.mean_variance = diagnostics.unscaled_covariance.at(0) *
        (result.residual_ssq / (result.effective_observations - estimated + 1));

    // RegArimaUtility.fullResiduals: remove drift from the stationary
    // response, then run FastKalmanFilter.process on the fitted MA model.
    for (double& v : dy) v -= result.mean_coefficient;
    auto residuals = detail::pinned_fast_kalman_residuals(dy, 0, 0, 1, 1, period,
                                                          {theta.front(), btheta.front()});
    if (!residuals || residuals->size() != dy.size())
        throw std::runtime_error("estimate_tramo_tr0: residual filter failed");
    const auto start = TimeDomain(start_year, start_period, period, series.size()).at(difference_order);
    result.residuals.start_year = start.first;
    result.residuals.start_month = start.second;
    result.residuals.values = std::move(*residuals);
    // TsResiduals excludes the regression and free ARMA parameters from
    // its degrees of freedom. The fitted variance counts separately.
    result.residuals.standard_error = tramo_residual_standard_error(
        result.residual_ssq, result.effective_observations, estimated);
    auto& model = result.model;
    model.series = std::move(description.interpolated);
    model.start_year = start_year;
    model.start_month = (start_period - 1) * (12 / period) + 1;
    model.frequency = model.period = period;
    model.d = request.d;
    model.bd = request.seasonal_d;
    model.mean_correction = description.mean;
    model.theta = theta;
    model.btheta = btheta;
    model.innovation_variance = result.residual_ssq / (result.effective_observations - estimated);
    if (model.innovation_variance == 0)
        throw std::runtime_error("estimate_tramo_tr0: fitted innovation variance underflow");
    return result;
}

tramo_tr0_forecast_errors_result tramo_tr0_forecast_errors(const tramo_tr0_result& fit, int months) {
    const auto& model = fit.model;
    if (months < 0) throw std::invalid_argument("tramo_tr0_forecast_errors: negative forecast count");
    if ((model.frequency != 12 && model.frequency != 4) || model.period != model.frequency || model.d != 1 || model.bd != 1 || model.log ||
        !model.mean_correction || !model.phi.empty() || !model.bphi.empty() ||
        model.theta.size() != 1 || model.btheta.size() != 1)
        throw std::invalid_argument("tramo_tr0_forecast_errors: requires the fitted TR0 airline model");
    if (fit.estimated_parameters != 4 || fit.effective_observations <= fit.estimated_parameters ||
        model.series.size() != static_cast<std::size_t>(fit.effective_observations) +
            fit.missing.positions.size() + model.period + 1 ||
        !std::isfinite(fit.residual_ssq) || fit.residual_ssq <= 0.0)
        throw std::invalid_argument("tramo_tr0_forecast_errors: inconsistent TR0 likelihood");
    if (months == 0) return {"no_requested_predictions", {}};
    if (model.series.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - months))
        throw std::length_error("tramo_tr0_forecast_errors: extended domain exceeds the index range");

    const int width = 12 / model.frequency;
    if (model.start_month < 1 || model.start_month > 12 || (model.start_month - 1) % width != 0)
        throw std::invalid_argument("tramo_tr0_forecast_errors: invalid start month");
    TimeDomain(model.start_year, (model.start_month - 1) / width + 1, model.frequency, model.series.size());
    if (!std::all_of(model.series.begin(), model.series.end(), [](double v) { return std::isfinite(v); }))
        throw std::invalid_argument("tramo_tr0_forecast_errors: complete finite observations required");

    const double theta = model.theta.front(), seasonal_theta = model.btheta.front();
    for (const double value : {theta, seasonal_theta}) {
        const auto check = arma_admissibility({value}, true);
        // The finite-MA forecast recurrence never inverts the polynomial.
        // A fitted coefficient strictly inside the unit circle remains
        // usable even when it falls within the optimizer's safety margin.
        if (check.status == "parameter_boundary" && std::abs(value) < 1.) continue;
        if (check.status != "admissible") return {check.status, {}};
    }

    const int df = fit.effective_observations - fit.estimated_parameters;
    const double process_scale = fit.residual_ssq / df;
    if (!fit.missing.positions.empty()) {
        auto errors = detail::missing_airline_forecast_errors(model.series, fit.missing,
            true, theta, seasonal_theta, process_scale, months, model.period);
        if (!errors) return {"covariance_range", {}};
        return {"available", std::move(*errors)};
    }
    detail::AirlineForecastBoundary boundary(theta, seasonal_theta, model.period);
    detail::AirlineForecastBoundary::State drift_state{};
    double drift_information = 0.0;
    for (int t = 0; t < fit.effective_observations; ++t) {
        const double variance = boundary.advance();
        if (!(variance > 0.0) || !std::isfinite(variance)) return {"covariance_range", {}};
        const double innovation = boundary.observe(drift_state, 1.0, variance);
        drift_information += innovation * innovation / variance;
    }
    if (!(drift_information > 0.0) || !std::isfinite(drift_information)) return {"covariance_range", {}};

    const double drift_scale = (fit.residual_ssq / (df + 1)) / drift_information;
    double future_variance = 0.0, drift_sum = 0.0;
    std::vector<double> errors(months);
    for (int h = 1; h <= months; ++h) {
        detail::AirlineForecastBoundary::State weights{};
        const double process = boundary.forecast_variance(h, weights, future_variance);
        drift_sum += boundary.integrated_impulse(h - 1);
        double drift = drift_sum;
        for (std::size_t i = 0; i < weights.size(); ++i) drift -= weights[i] * drift_state[i];
        errors[h - 1] = std::sqrt(process * process_scale + drift * drift * drift_scale);
        if (!std::isfinite(errors[h - 1])) return {"covariance_range", {}};
    }
    return {"available", std::move(errors)};
}

}  // namespace kalos
