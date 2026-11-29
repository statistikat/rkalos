#include "kalos/arma_optimizer.hpp"

#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/ssq_deviances.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace kalos {
namespace {

struct StationaryProfile {
    std::vector<double> response;
    std::vector<std::vector<double>> columns;

    std::optional<ArmaObjective> evaluate(ArmaDecoded parameters, int period) const {
        if (parameters.status != "admissible") return std::nullopt;
        const auto& coefs = parameters.coefficients;
        std::vector<double> jvm;
        for (double value : coefs[0]) jvm.push_back(-value);
        for (double value : coefs[2]) jvm.push_back(-value);
        jvm.insert(jvm.end(), coefs[1].begin(), coefs[1].end());
        jvm.insert(jvm.end(), coefs[3].begin(), coefs[3].end());
        const auto p = coefs[0].size(), bp = coefs[2].size();
        const auto q = coefs[1].size(), bq = coefs[3].size();
        const auto fit = columns.empty()
            ? detail::pinned_deviances_evaluate(response, p, bp, q, bq, period, {}, jvm)
            : detail::pinned_deviances_evaluate_multi(response, p, bp, q, bq, period, columns, jvm);
        if (!fit || fit->rank != static_cast<int>(columns.size()) ||
            fit->e.size() != response.size() ||
            !(fit->ssq_err > 0) || !std::isfinite(fit->log_likelihood)) return std::nullopt;
        // With complete observations the initial-history diffuse pivots have
        // unit determinant in the canonical coordinates. Differencing the
        // response and every raw design column gives the same profile.
        return ArmaObjective{"available", "", std::move(parameters), -fit->log_likelihood,
                             fit->log_likelihood, std::nullopt};
    }
};

OptimizationResult optimize(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    double mean, double rank_tolerance, double log_jacobian,
    const OptimizerControl& control, const Interrupt& interrupt,
    const StationaryProfile* stationary = nullptr) {
    control.validate();
    validate_arma_objective_inputs(series,design,map,period,d,seasonal_d,mean,rank_tolerance,log_jacobian,interrupt);
    if(start.size()!=map.initial_coordinates().size()) throw std::invalid_argument("optimizer start must match the ARMA free parameter count");
    std::vector<bool> reflection;
    for(std::size_t b=0;b<4;++b) for(const auto flag:map.blocks()[b].fixed) {
        if(!flag) reflection.push_back(map.modes()[b]=="reflection");
    }
    auto working=start;
    for(std::size_t j=0;j<working.size();++j) {
        if(!std::isfinite(start[j])) throw std::invalid_argument("optimizer start coordinates must be finite");
        if(reflection[j]) working[j]=detail::fdlibm_tanh(start[j]);
    }
    bool first=true;
    const ObjectiveFunction function=[&](const std::vector<double>& candidate) {
        auto coordinates=candidate;
        if(first) { coordinates=start; first=false; }
        else for(std::size_t j=0;j<candidate.size();++j) {
            if(reflection[j]) {
                if(!std::isfinite(candidate[j]) || std::abs(candidate[j])>=1) {
                    return ObjectiveSample{std::numeric_limits<double>::quiet_NaN(),"parameter_boundary",{}};
                }
                coordinates[j]=detail::fdlibm_atanh(candidate[j]);
            }
        }
        auto detail=std::make_shared<ArmaOptimizationPoint>();
        detail->coordinates=std::move(coordinates);
        if (stationary) {
            if (interrupt) interrupt();
            if (auto point = stationary->evaluate(map.decode(detail->coordinates), period)) {
                detail->objective = std::move(*point);
                return ObjectiveSample{detail->objective.value,detail->objective.status,detail};
            }
        }
        detail->objective=evaluate_arma_objective(series,design,map,detail->coordinates,
            period,d,seasonal_d,mean,rank_tolerance,log_jacobian,interrupt);
        return ObjectiveSample{detail->objective.value,detail->objective.status,detail};
    };
    return minimize_bfgs(function,working,control,interrupt);
}

} // namespace

OptimizationResult optimize_arma_objective(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    double mean, double rank_tolerance, double log_jacobian,
    const OptimizerControl& control, const Interrupt& interrupt) {
    return optimize(series, design, map, start, period, d, seasonal_d,
                    mean, rank_tolerance, log_jacobian, control, interrupt);
}

OptimizationResult detail::optimize_stationary_profile(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    const OptimizerControl& control, const Interrupt& interrupt) {
    constexpr double rank_tolerance = 1e-10;
    validate_arma_objective_inputs(series, design, map, period, d, seasonal_d,
                                   0, rank_tolerance, 0, interrupt);
    const auto rows = series.values.size();
    const auto degree = static_cast<std::size_t>(d + period * seasonal_d);
    if (rows <= degree + design.columns ||
        std::any_of(series.missing.begin(), series.missing.end(), [](auto flag) { return flag != 0; }) ||
        std::any_of(design.fixed.begin(), design.fixed.end(), [](auto flag) { return flag != 0; })) {
        return optimize(series, design, map, start, period, d, seasonal_d,
                        0, rank_tolerance, 0, control, interrupt);
    }
    const auto kernel = pinned_differencing_polynomial(period, d, seasonal_d);
    StationaryProfile stationary;
    stationary.response = pinned_backfilter_apply(kernel, series.values);
    for (std::size_t i = 0; i < design.columns; ++i) {
        const auto first = design.values.begin() + static_cast<std::ptrdiff_t>(i * rows);
        stationary.columns.push_back(pinned_backfilter_apply(kernel,
            std::vector<double>(first, first + static_cast<std::ptrdiff_t>(rows))));
    }
    return optimize(series, design, map, start, period, d, seasonal_d,
                    0, rank_tolerance, 0, control, interrupt, &stationary);
}
} // namespace kalos
