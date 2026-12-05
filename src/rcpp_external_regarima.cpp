#include <Rcpp.h>
#include "kalos/arima_forecasts.hpp"
#include "kalos/calendar_generation.hpp"
#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/estimation_control.hpp"

// Profile all dated columns together with the same stationary likelihood
// and QR decomposition used for the stock X-13 and TRAMO calendar effects.
// [[Rcpp::export(name = ".native_external_regarima")]]
Rcpp::List external_regarima(std::vector<double> y, Rcpp::NumericMatrix design,
    Rcpp::IntegerVector orders, int period,
    int backcast, int forecast) {
    using namespace kalos;
    if (orders.size() != 6 || (period != 4 && period != 12) ||
        design.nrow() != static_cast<int>(y.size()) || backcast < 0 || forecast < 0)
        Rcpp::stop("Invalid RegARIMA design, period or horizon.");
    for (int order : orders)
        if (order < 0 || order > 16) Rcpp::stop("Invalid SARIMA order.");
    const int p = orders[0], d = orders[1], q = orders[2];
    const int bp = orders[3], bd = orders[4], bq = orders[5];
    if (d > 2 || bd > 2 || static_cast<int>(y.size()) <= d + period * bd)
        Rcpp::stop("Insufficient data or invalid differencing order.");
    const auto filter = detail::pinned_differencing_polynomial(period, d, bd);
    const auto yd = detail::pinned_backfilter_apply(filter, y);
    const int n = static_cast<int>(yd.size()), k = design.ncol();
    const int df = n - k - p - bp - q - bq;
    if (df <= 1) Rcpp::stop("Insufficient degrees of freedom for external regression.");
    std::vector<std::vector<double>> xd;
    for (int j = 0; j < k; ++j) {
        const auto column = design.column(j);
        xd.push_back(detail::pinned_backfilter_apply(filter, {column.begin(), column.end()}));
    }
    const std::array<int, 4> sizes{p, q, bp, bq};
    std::array<std::vector<double>, 4> blocks;
    if (p + bp + q + bq > 0) {
        SarimaEstimationRequest request{};
        request.period = period;
        request.spec_d = d;
        request.spec_bd = bd;
        request.series.values = yd;
        request.series.missing.resize(n);
        request.design.columns = k;
        request.design.fixed.resize(k);
        request.design.coefficients.resize(k);
        for (const auto& column : xd)
            request.design.values.insert(request.design.values.end(), column.begin(), column.end());
        for (int i = 0; i < 4; ++i) {
            request.blocks[i].initial.resize(sizes[i]);
            request.blocks[i].fixed.resize(sizes[i]);
        }
        request.control = {1e-7, 1e-4, true, false, true, true,
            EstimationStartingPoint::Multiple, EstimationSolver::PinnedLevenbergMarquardt};
        auto fit = estimate_sarima_fixed(request);
        if (!fit.converged || !std::isfinite(fit.log_likelihood)) Rcpp::stop("RegARIMA estimation failed: " + fit.status);
        blocks = std::move(fit.coefficients);
        // The fit uses 1 - phi(B). The likelihood and forecast kernels below
        // take the JD+ polynomial convention, 1 + phi(B).
        for (int i : {0, 2}) for (double& value : blocks[i]) value = -value;
    }
    std::vector<double> jvm;
    for (int i : {0, 2, 1, 3}) jvm.insert(jvm.end(), blocks[i].begin(), blocks[i].end());
    detail::PinnedRegressionDiagnostics diagnostics;
    auto point = detail::pinned_deviances_evaluate_multi(yd, p, bp, q, bq, period, xd, jvm,
        detail::PinnedComputerShape::Fixed, &diagnostics);
    if (!point || static_cast<int>(point->b.size()) != k || point->rank != k ||
        !std::isfinite(point->log_likelihood)) Rcpp::stop("External regressors are not jointly estimable.");
    Rcpp::NumericMatrix covariance(k, k);
    for (int i = 0; i < k; ++i) for (int j = 0; j < k; ++j)
        covariance(i,j) = diagnostics.unscaled_covariance.at(i*k+j) * point->ssq_err / df;
    for (int j = 0; j < k; ++j) for (int i = 0; i < design.nrow(); ++i)
        y[i] -= design(i,j) * point->b[j];
    ArimaForecastModel model{period, p, d, q, bp, bd, bq, blocks[0], blocks[2], blocks[1], blocks[3], false};
    auto extensions = arima_forecasts(model, y, backcast, forecast);
    if (extensions.status != "available") Rcpp::stop(extensions.status);
    auto innovations = detail::pinned_deviances_evaluate(detail::pinned_backfilter_apply(filter, y),
        p, bp, q, bq, period, {}, jvm);
    if (!innovations) Rcpp::stop("RegARIMA innovations unavailable.");
    for (auto& value : innovations->e) value /= std::sqrt(innovations->factor);
    return Rcpp::List::create(Rcpp::_["beta"] = point->b, Rcpp::_["covariance"] = covariance,
        Rcpp::_["parameters"] = Rcpp::List::create(Rcpp::_["ar"] = blocks[0], Rcpp::_["ma"] = blocks[1],
            Rcpp::_["sar"] = blocks[2], Rcpp::_["sma"] = blocks[3]),
        Rcpp::_["loglik"] = point->log_likelihood, Rcpp::_["ssq"] = point->ssq_err,
        Rcpp::_["nobs"] = n, Rcpp::_["df"] = df, Rcpp::_["residuals"] = innovations->e,
        Rcpp::_["forecast"] = extensions.forecasts, Rcpp::_["backcast"] = extensions.backcasts);
}

// [[Rcpp::export(name = ".native_external_easter")]]
std::vector<double> external_easter(int year, int period, int n, int duration, bool x13) {
    return kalos::easter_column(duration, x13 ? kalos::easter_correction::pre_computed :
        kalos::easter_correction::simple, -1, {year, 1, period, n});
}
