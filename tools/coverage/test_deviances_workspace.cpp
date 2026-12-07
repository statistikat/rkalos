#include <kalos/detail/ssq_deviances.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace kalos::detail;
using Vector = std::vector<double>;

int main() {
    // White noise with an intercept has the ordinary least squares solution.
    // Reuse a single workspace across successful, rank-deficient and invalid
    // calls, shrinking and expanding the design along the way.
    const Vector y{1, 3, 5, 7};
    const Vector intercept(y.size(), 1);
    const Vector zero(y.size(), 0);
    PinnedDeviancesWorkspace workspace;
    PinnedRegressionDiagnostics diagnostics;
    auto fit = [&](const std::vector<Vector>& design, PinnedComputerShape shape) {
        return workspace.evaluate(y, 0, 0, 0, 0, 12, design, {}, shape, &diagnostics);
    };
    const auto full = PinnedComputerShape::Full;
    const auto fixed = PinnedComputerShape::Fixed;
    auto initial = fit({intercept}, fixed);
    if (!initial || initial->rank != 1 || initial->b != Vector{4} ||
        std::abs(initial->ssq_err - 20) > 1e-12 ||
        diagnostics.unscaled_covariance != Vector{0.25})
        throw std::runtime_error("incorrect intercept-only fit");

    if (fit({intercept, zero}, fixed) || fit({Vector{1}}, full))
        throw std::runtime_error("accepted a deficient fixed or misaligned design");
    auto deficient = fit({intercept, zero}, full);
    if (!deficient || deficient->rank != 1 || deficient->b != Vector{4, 0})
        throw std::runtime_error("incorrect coefficients after dropping a zero column");

    auto empty = fit({}, full);
    if (!empty || empty->rank != 0 || empty->ssq_err != 84 ||
        !diagnostics.unscaled_covariance.empty() || diagnostics.qr_residuals != y)
        throw std::runtime_error("design-free fit retained previous regression diagnostics");
    auto rank_zero = fit({zero}, full);
    if (!rank_zero || rank_zero->e != empty->e || rank_zero->ssq_err != empty->ssq_err)
        throw std::runtime_error("rank-zero fit disagrees with design-free fit");

    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (workspace.evaluate(y, 1, 0, 0, 0, 12, {intercept}, {nan}))
        throw std::runtime_error("accepted a nonfinite AR parameter");
    auto repeated = fit({intercept}, fixed);
    if (!repeated || repeated->b != initial->b || repeated->e != initial->e ||
        repeated->log_likelihood != initial->log_likelihood)
        throw std::runtime_error("workspace reuse changed the fitted likelihood");
}
