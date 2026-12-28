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

// For a complete stationary AR(1) with no regressors, the concentrated
// negative log likelihood is (n log Q - log(1-phi^2))/2 plus a constant.
// Near either unit root, write phi = sign*(1-t). Expanding the stationary
// first innovation and the remaining squared residuals gives Q = a+b*t+c*t^2.
// This avoids subtracting two large lag products to resolve a small score.
// Use this only to rescue a failed stencil inside its original step radius.
void polish_ar1(const MaskedSeries& series, double radius, const ObjectiveFunction& function,
                const OptimizerControl& control, const Interrupt& interrupt,
                OptimizationResult& result) {
    const double sign = std::copysign(1., result.coordinates[0]);
    const double u = std::abs(result.coordinates[0]);
    if (1-u >= control.difference_step || series.values.size() < 2) return;
    const auto& x = series.values;
    const long double n = x.size();
    long double a = 0, c = 0;
    for (std::size_t i = 1; i < x.size(); ++i) {
        if (interrupt && i % 1024 == 0) interrupt();
        const long double prev = x[i-1];
        const long double delta = x[i] - sign*prev;
        a += delta*delta;
        if (i > 1) c += prev*prev;
    }
    const long double first = x.front(), last = x.back();
    const long double b = first*first + last*last - a;
    const auto score = [&](double phi) {
        const long double t = 1-phi;
        const long double det = phi/(t*(2-t));
        const long double ssq = n*(b+2*t*c)/(2*(a+t*(b+t*c)));
        return radius*(det-ssq);
    };
    const double width = std::min(control.difference_step, control.max_step);
    double lo = u-width, hi = std::min(u+width, std::nextafter(1.,0.));
    if (!(score(radius*lo) < 0 && score(radius*hi) > 0)) return;
    // Bisect the analytic score in working units. Only the final proposal
    // needs a likelihood evaluation, charged to the ordinary BFGS budget.
    while (true) {
        const double mid = lo+(hi-lo)/2;
        if (mid == lo || mid == hi) break;
        if (score(radius*mid) < 0) lo = mid;
        else hi = mid;
    }
    const double magnitude = std::abs(score(radius*lo)) < std::abs(score(radius*hi)) ? lo : hi;
    const auto step = magnitude-u;
    const auto coefficient = [](const ObjectiveSample& sample) {
        const auto point = std::static_pointer_cast<const ArmaOptimizationPoint>(sample.detail);
        return std::abs(point->objective.parameters.coefficients[0][0]);
    };
    auto trial = result.final;
    if (step != 0) {
        const auto slope = step*score(coefficient(result.final));
        if (!(slope < 0 && std::abs(step) <= control.max_step) ||
            result.iterations >= control.max_iterations ||
            result.evaluations >= control.max_evaluations) return;
        if (interrupt) interrupt();
        trial = function({sign*magnitude});
        ++result.evaluations;
        if (trial.status != "available") { ++result.rejected[trial.status]; return; }
        if (!(trial.value <= result.final.value + control.armijo*slope)) return;
    }
    // Recheck the score at the actual decoded coefficient. A tiny gradient
    // in the saturated atanh coordinate would not certify stationarity.
    const auto phi = coefficient(trial);
    const double gradient = static_cast<double>(sign*score(phi));
    // At a zero of the score both terms have size phi/(1-phi^2).
    // Account for rounding in the sums and the final subtraction.
    const double error = static_cast<double>((16+4*n)*std::numeric_limits<double>::epsilon()/(1-phi));
    if (!(std::abs(gradient)+error <= control.gradient_tolerance &&
          error <= control.gradient_tolerance/8 + 1e-3*std::abs(gradient))) return;
    if (step != 0) {
        const auto change = result.final.value-trial.value;
        result.coordinates[0] = sign*magnitude;
        result.final = std::move(trial);
        ++result.gradient_evaluations;
        result.trace.push_back({++result.iterations, result.evaluations, result.final.value,
            0, 0, std::abs(step), change, 1, 0});
    }
    result.gradient[0] = gradient;
    result.gradient_error[0] = error;
    result.difference_steps[0] = 0;
    result.difference_schemes[0] = "analytic_ar1";
    result.trace.back().gradient_norm = std::abs(gradient);
    result.trace.back().gradient_error = error;
    result.trace.back().gradient_bound = std::abs(gradient)+error;
    result.status = "converged_gradient";
    result.converged = true;
}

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
    auto result = minimize_bfgs(function,working,control,interrupt);
    if (result.status == "gradient_unavailable" && !stationary && !cache &&
        d == 0 && seasonal_d == 0 && mean == 0 && design.columns == 0 &&
        map.blocks()[0].initial.size() == 1 && map.modes()[0] == "reflection" &&
        map.blocks()[1].initial.empty() && map.blocks()[2].initial.empty() &&
        map.blocks()[3].initial.empty() &&
        std::none_of(series.missing.begin(), series.missing.end(), [](auto flag) { return flag != 0; })) {
        polish_ar1(series, 1-map.margin(), function, control, interrupt, result);
    }
    return result;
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
