#include "kalos/arma_optimizer.hpp"

#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/ssq_deviances.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace kalos {
namespace {

using ProfileCache = detail::ExactArmaProfileCache;
constexpr std::size_t max_cached_problems = 8;
constexpr std::size_t max_cached_points = 4096;

void append_bits(ProfileCache::Key& key, const std::vector<double>& values) {
    key.push_back(values.size());
    for (double value : values) {
        std::uint64_t bits;
        static_assert(sizeof(bits) == sizeof(value));
        std::memcpy(&bits, &value, sizeof(bits));
        key.push_back(bits);
    }
}

ProfileCache::Key parameter_key(const ArmaDecoded& parameters) {
    ProfileCache::Key key;
    for (const auto& block : parameters.coefficients) append_bits(key, block);
    return key;
}

struct StationaryProfile {
    std::vector<double> response;
    std::vector<std::vector<double>> columns;
    detail::PinnedDeviancesWorkspace workspace;

    std::optional<ArmaObjective> evaluate(ArmaDecoded parameters, int period) {
        if (parameters.status != "admissible") return std::nullopt;
        const auto& coefs = parameters.coefficients;
        std::vector<double> jvm;
        for (double value : coefs[0]) jvm.push_back(-value);
        for (double value : coefs[2]) jvm.push_back(-value);
        jvm.insert(jvm.end(), coefs[1].begin(), coefs[1].end());
        jvm.insert(jvm.end(), coefs[3].begin(), coefs[3].end());
        const auto p = coefs[0].size(), bp = coefs[2].size();
        const auto q = coefs[1].size(), bq = coefs[3].size();
        double likelihood;
        if (columns.empty()) {
            const auto fit = detail::pinned_stationary_scalar_profile(response, p, bp, q, bq, period, jvm);
            if (!fit) return std::nullopt;
            likelihood = *fit;
        } else {
            const auto fit = workspace.evaluate(response, p, bp, q, bq, period, columns, jvm);
            if (!fit || fit->rank != static_cast<int>(columns.size()) ||
                fit->e.size() != response.size() ||
                !(fit->ssq_err > 0) || !std::isfinite(fit->log_likelihood)) return std::nullopt;
            likelihood = fit->log_likelihood;
        }
        // With complete observations the initial-history diffuse pivots have
        // unit determinant in the canonical coordinates. Differencing the
        // response and every raw design column gives the same profile.
        return ArmaObjective{"available", "", std::move(parameters), -likelihood,
                             likelihood, std::nullopt};
    }
};

OptimizationResult optimize(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    double mean, double rank_tolerance, double log_jacobian,
    const OptimizerControl& control, const Interrupt& interrupt,
    StationaryProfile* stationary = nullptr, ProfileCache* cache = nullptr) {
    control.validate();
    validate_arma_objective_inputs(series,design,map,period,d,seasonal_d,mean,rank_tolerance,log_jacobian,interrupt);
    ProfileCache::Values* cached = nullptr;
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
        std::optional<ProfileCache::Key> cache_key;
        if (cache) {
            if (interrupt) interrupt();
            if (!cached) cached = &cache->select(series, design, period, d, seasonal_d);
            auto parameters = map.decode(detail->coordinates);
            if (parameters.status == "admissible") {
                cache_key = parameter_key(parameters);
                if (const auto hit = cached->find(*cache_key); hit != cached->end()) {
                    detail->objective = ArmaObjective{"available", "", std::move(parameters),
                        -hit->second, hit->second, std::nullopt};
                    // BFGS counts the cached result as one logical evaluation.
                    return ObjectiveSample{detail->objective.value, detail->objective.status, detail};
                }
            }
        }
        detail->objective=evaluate_arma_objective(series,design,map,detail->coordinates,
            period,d,seasonal_d,mean,rank_tolerance,log_jacobian,interrupt);
        if (cache_key && detail->objective.status == "available" && cached->size() < max_cached_points)
            cached->emplace(std::move(*cache_key), detail->objective.adjusted_log_likelihood);
        return ObjectiveSample{detail->objective.value,detail->objective.status,detail};
    };
    return minimize_bfgs(function,working,control,interrupt);
}

} // namespace

ProfileCache::Values& detail::ExactArmaProfileCache::select(const MaskedSeries& series,
    const RegressionDesign& design, int period, int d, int seasonal_d) {
    Key key{static_cast<std::uint64_t>(period), static_cast<std::uint64_t>(d),
            static_cast<std::uint64_t>(seasonal_d), design.columns};
    append_bits(key, series.values);
    key.insert(key.end(), series.missing.begin(), series.missing.end());
    append_bits(key, design.values);
    append_bits(key, design.coefficients);
    key.insert(key.end(), design.fixed.begin(), design.fixed.end());
    for (auto& [problem, values] : problems_) {
        if (problem == key) return values;
    }
    if (problems_.size() == max_cached_problems) problems_.pop_front();
    problems_.emplace_back(std::move(key), Values{});
    return problems_.back().second;
}

OptimizationResult optimize_arma_objective(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    double mean, double rank_tolerance, double log_jacobian,
    const OptimizerControl& control, const Interrupt& interrupt) {
    return optimize(series, design, map, start, period, d, seasonal_d,
                    mean, rank_tolerance, log_jacobian, control, interrupt);
}

OptimizationResult detail::optimize_exact_profile(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    const OptimizerControl& control, const Interrupt& interrupt, ExactArmaProfileCache& cache) {
    return optimize(series, design, map, start, period, d, seasonal_d,
                    0, 1e-10, 0, control, interrupt, nullptr, &cache);
}

bool detail::stationary_differences_resolved(const std::vector<double>& values,
    int period, int d, int seasonal_d) {
    const auto maximum_magnitude = [](const std::vector<double>& input) {
        return std::accumulate(input.begin(), input.end(), 0.0,
            [](double current, double value) { return std::max(current, std::abs(value)); });
    };
    const auto filter = pinned_differencing_polynomial(period, d, seasonal_d);
    const auto differenced = pinned_backfilter_apply(filter, values);
    const double scale = maximum_magnitude(values);
    if (!(scale > 0.0)) return false;
    const double filter_norm = std::accumulate(filter.begin(), filter.end(), 0.0,
        [](double sum, double weight) { return sum + std::abs(weight); });
    // The filter's one-norm bounds amplification of input rounding. Keep
    // a square-root-epsilon margin for subsequent finite-difference gradients.
    const double relative_tolerance = std::sqrt(std::numeric_limits<double>::epsilon()) * filter_norm;
    return maximum_magnitude(differenced) / scale > relative_tolerance;
}

OptimizationResult detail::optimize_stationary_profile(const MaskedSeries& series,
    const RegressionDesign& design, const ArmaParameterMap& map,
    const std::vector<double>& start, int period, int d, int seasonal_d,
    const OptimizerControl& control, const Interrupt& interrupt, ExactArmaProfileCache* fallback_cache) {
    constexpr double rank_tolerance = 1e-10;
    validate_arma_objective_inputs(series, design, map, period, d, seasonal_d,
                                   0, rank_tolerance, 0, interrupt);
    const auto rows = series.values.size();
    const auto degree = static_cast<std::size_t>(d + period * seasonal_d);
    if (rows <= degree + design.columns ||
        std::any_of(series.missing.begin(), series.missing.end(), [](auto flag) { return flag != 0; }) ||
        std::any_of(design.fixed.begin(), design.fixed.end(), [](auto flag) { return flag != 0; })) {
        return optimize(series, design, map, start, period, d, seasonal_d,
                        0, rank_tolerance, 0, control, interrupt, nullptr, fallback_cache);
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
                    0, rank_tolerance, 0, control, interrupt, &stationary, fallback_cache);
}
} // namespace kalos
