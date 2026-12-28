#ifndef KALOS_DETAIL_MISSING_AIRLINE_HPP
#define KALOS_DETAIL_MISSING_AIRLINE_HPP

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace kalos::detail {

// Forecast sensitivities use the drift (when present) before the missing
// indicators. This covariance includes their cross terms.
struct MissingAirlineUncertainty {
    std::vector<std::size_t> positions;
    std::vector<double> covariance;
};

// Use a finite working response for identification. Each gap gets its
// own leading, unpivoted indicator in every likelihood evaluation.
std::vector<std::size_t> initialize_missing(std::vector<double>& observations,
    bool allow_endpoint_gaps = false);

// The forecast distribution integrates the latent observations conditional
// on the actual data, even where an odd differencing filter reverses the
// sign used by the public interpolated series.
void conditional_missing_levels(std::vector<double>& values,
    const std::vector<std::size_t>& positions, bool log);

// The joint covariance in estimation order (missing values first) is
// reordered to the forecast design (ordinary regressors first).
std::vector<double> missing_prediction_covariance(
    const std::vector<double>& joint, const std::vector<double>& conditional,
    std::size_t regressors, std::size_t gaps, double ssq, std::size_t df);

struct MissingAirlineFit {
    std::vector<double> series;
    std::vector<double> residuals;
    std::string status;
    MissingAirlineUncertainty uncertainty;
    double theta = 0.0, btheta = 0.0, mean = 0.0;
    double ssq = 0.0, log_likelihood = 0.0;
};

MissingAirlineFit estimate_missing_airline(
    const std::vector<double>& observations, int period, bool mean_correction);

std::optional<std::vector<double>> missing_airline_forecast_errors(
    const std::vector<double>& series, const MissingAirlineUncertainty& uncertainty,
    bool mean, double theta, double btheta, double variance, int horizon, int period);

} // namespace kalos::detail

#endif
