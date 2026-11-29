#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <vector>

namespace kalos::detail {

// Original-scale forecast uncertainty of the complete monthly or quarterly airline model.
// Response is on the estimation scale; columns cover the observation and forecast domains.
std::optional<std::vector<double>> airline_forecast_uncertainty(
    std::vector<double> response, const std::vector<std::vector<double>>& columns,
    bool mean, bool log, double theta, double seasonal, const std::vector<double>& coefficients,
    const std::vector<double>& covariance, double innovation_variance, int months, int period);

// Conditional distribution of the last period + 1 innovations of the
// differenced airline model. Each observed response or design column uses the
// same gains, with its own conditional mean. Future shocks are independent.
class AirlineForecastBoundary {
public:
    using State = std::array<double, 13>;

    AirlineForecastBoundary(double theta, double seasonal_theta, int period)
        : theta_(theta), seasonal_(seasonal_theta), interaction_(theta * seasonal_theta), period_(period) {
        for (int i = 0; i <= period_; ++i) covariance_[i][i] = 1.0;
    }

    double advance() {
        State cross{};
        for (int i = 0; i <= period_; ++i)
            cross[i] = theta_ * covariance_[i][0] + seasonal_ * covariance_[i][period_ - 1]
                     + interaction_ * covariance_[i][period_];
        const double variance = 1.0 + theta_ * cross[0] + seasonal_ * cross[period_ - 1] + interaction_ * cross[period_];
        if (!(variance > 0.0) || !std::isfinite(variance)) return variance;
        gain_[0] = 1.0;
        std::copy_n(cross.begin(), period_, gain_.begin() + 1);
        for (int i = period_; i >= 0; --i) {
            for (int j = period_; j >= 0; --j) {
                const double prior = i && j ? covariance_[i - 1][j - 1] : double(i == 0 && j == 0);
                covariance_[i][j] = prior - gain_[i] * gain_[j] / variance;
            }
        }
        return variance;
    }

    double observe(State& state, double value, double variance) const {
        const double innovation = value - theta_ * state[0] - seasonal_ * state[period_ - 1] - interaction_ * state[period_];
        for (int i = period_; i >= 0; --i)
            state[i] = (i ? state[i - 1] : 0.0) + gain_[i] * innovation / variance;
        return innovation;
    }

    // The impulse response of the inverse airline differencing filter.
    double integrated_impulse(int lag) const { return lag < 0 ? 0.0 : double(1 + lag / period_); }

    double forecast_variance(int horizon, State& weights, double& cumulative_variance) const {
        const auto g = [this](int lag) { return integrated_impulse(lag); };
        const double psi = g(horizon - 1) + theta_ * g(horizon - 2) + seasonal_ * g(horizon - period_ - 1)
                         + interaction_ * g(horizon - period_ - 2);
        cumulative_variance += psi * psi;
        for (int i = 0; i <= period_; ++i) {
            if (i == 0) weights[i] += theta_ * g(horizon - 1);
            if (i < period_) weights[i] += seasonal_ * g(horizon - period_ + i);
            weights[i] += interaction_ * g(horizon - period_ - 1 + i);
        }
        double process = cumulative_variance;
        for (int i = 0; i <= period_; ++i)
            for (int j = 0; j <= period_; ++j) process += weights[i] * covariance_[i][j] * weights[j];
        return process;
    }

private:
    double theta_, seasonal_, interaction_;
    int period_;
    std::array<State, 13> covariance_{};
    State gain_{};
};

}  // namespace kalos::detail
