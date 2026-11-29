#ifndef KALOS_ARMA_OPTIMIZER_HPP
#define KALOS_ARMA_OPTIMIZER_HPP

#include "arma_objective.hpp"
#include "optimizer.hpp"

#include <cstdint>
#include <deque>
#include <map>

namespace kalos {
struct ArmaOptimizationPoint {
    std::vector<double> coordinates; // The existing map's z/direct coordinates.
    ArmaObjective objective;
};

// The solver works in u=tanh(z) for fully free factors and in polynomial
// coefficients for mixed factors. This prevents transform saturation from
// looking like a small physical gradient. Constraints are enforced by rejection.
// Returned ObjectiveSample details own ArmaOptimizationPoint, including the
// final fit, without an uncounted extra likelihood evaluation.
OptimizationResult optimize_arma_objective(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    double mean=0, double rank_tolerance=1e-10, double log_jacobian=0,
    const OptimizerControl& control={}, const Interrupt& interrupt={});

namespace detail {
// Reuse profiled likelihoods across BFGS starts and refits of the same
// regression problem. One instance belongs to one X-13 fit.
class ExactArmaProfileCache {
public:
    using Key = std::vector<std::uint64_t>;
    using Values = std::map<Key, double>;
    Values& select(const MaskedSeries& series, const RegressionDesign& design,
                   int period, int d, int seasonal_d);

private:
    std::deque<std::pair<Key, Values>> problems_;
};

OptimizationResult optimize_exact_profile(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    const OptimizerControl& control, const Interrupt& interrupt, ExactArmaProfileCache& cache);

// A decision gate for complete-data calendar fits. Differencing must leave
// a response well above the rounding scale of the input and filter.
bool stationary_differences_resolved(const std::vector<double>& values,
    int period, int d, int seasonal_d);

OptimizationResult optimize_stationary_profile(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    const OptimizerControl& control, const Interrupt& interrupt,
    ExactArmaProfileCache* fallback_cache = nullptr);
}

} // namespace kalos
#endif
