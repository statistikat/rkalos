// Item 23-F F.1: transcription of the private decision methods of the
// pinned jdplus.tramoseats.base.core.tramo.FinalEstimator (bytecode
// offsets in tmp_opencode/kalos-m5-pinning.md SECTION 26.2/26.6; probe
// adjudication out/fe1e against the 3.9.0 jars).

#include "kalos/tramo_final_estimation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "kalos/detail/fdlibm.hpp"
#include "kalos/detail/missing_airline.hpp"
#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/detail/ucarima_engine.hpp"
#include "kalos/estimation_control.hpp"
#include "kalos/final_information.hpp"
#include "kalos/regression_likelihood.hpp"

namespace kalos {
namespace {

using detail::cplx;
using detail::Poly;
using detail::p_roots;
using detail::gt_l; // dcmpl + ifgt: strict, NaN excluded
using detail::gt_g; // dcmpg + ifgt: NaN counts as above
using detail::ge_g; // dcmpg + ifge: NaN counts as at-or-above
using detail::lt_g; // dcmpg + iflt: strict, NaN excluded

[[noreturn]] void refuse(const std::string& why) {
    throw std::invalid_argument("tramo_final_estimation: " + why);
}

// Complex.abs: the scaled modulus m * sqrt(1 + (n / m) ^ 2) with the
// (0, 0) and n == 0 shortcuts, NOT the correctly rounded std::hypot
// (23-C pin of the same JVM primitive).
double jvm_complex_abs(double re, double im) {
    if (re == 0.0 && im == 0.0) {
        return 0.0;
    }
    const double a = std::fabs(re), b = std::fabs(im);
    const double m = std::max(a, b), n = std::min(a, b);
    if (n == 0.0) {
        return m;
    }
    const double t = n / m;
    return m * std::sqrt(1.0 + t * t);
}

// getRegularAR()/getSeasonalAR(): Polynomial.ofInternal([1 | block]) - the
// trimming variant (leading zeros of the block shrink the effective
// degree; mr06 of the corpus pins it) - optionally followed by mirror()
// (plain reversal of the trimmed array, itself untrimmed) and roots().
std::vector<cplx> ar_value_roots(
    const std::vector<double>& block, const char* what, bool mirror) {
    std::vector<double> coefficients;
    coefficients.reserve(block.size() + 1);
    coefficients.push_back(1.0);
    coefficients.insert(coefficients.end(), block.begin(), block.end());
    Poly poly = detail::p_of(std::move(coefficients));
    if (mirror) {
        std::reverse(poly.c.begin(), poly.c.end());
    }
    std::vector<cplx> roots;
    try {
        roots = p_roots(std::move(poly), what);
    } catch (const detail::jvm_decompose_abort& abort) {
        throw std::runtime_error(
            std::string("tramo_final_estimation: ") + what + ": " + abort.reason);
    }
    return roots;
}

std::vector<cplx> ar_mirror_roots(const std::vector<double>& block, const char* what) {
    return ar_value_roots(block, what, true);
}

} // namespace

std::string tramo_final_orders_to_string(const TramoFinalOrders& orders) {
    return "(" + std::to_string(orders.p) + "," + std::to_string(orders.d) + ","
        + std::to_string(orders.q) + ")(" + std::to_string(orders.bp) + ","
        + std::to_string(orders.bd) + "," + std::to_string(orders.bq) + ")";
}

std::vector<TramoFinalComplex> tramo_mirror_roots(
    const std::vector<double>& ascending_coefficients) {
    Poly poly = detail::p_of(std::vector<double>(ascending_coefficients));
    std::reverse(poly.c.begin(), poly.c.end());
    std::vector<cplx> roots;
    try {
        roots = p_roots(std::move(poly), "mirror_roots");
    } catch (const detail::jvm_decompose_abort& abort) {
        throw std::runtime_error(
            "tramo_final_estimation: mirror_roots: " + abort.reason);
    }
    std::vector<TramoFinalComplex> out;
    out.reserve(roots.size());
    for (const cplx& z : roots) {
        out.push_back({z.re, z.im});
    }
    return out;
}

int tramo_searchur_roots(const std::vector<TramoFinalComplex>& roots, double ur) {
    int count = 0;
    for (const TramoFinalComplex& z : roots) {
        const double im = std::fabs(z.im);
        const double modulus = jvm_complex_abs(z.re, z.im);
        if (gt_l(modulus, ur) && !gt_g(im, 0.05) && gt_l(z.re, 0.0)) {
            ++count;
        }
    }
    return count;
}

int tramo_searchur(const std::vector<double>& ar_block, double ur) {
    const std::vector<cplx> roots = ar_mirror_roots(ar_block, "searchur");
    std::vector<TramoFinalComplex> converted;
    converted.reserve(roots.size());
    for (const cplx& z : roots) {
        converted.push_back({z.re, z.im});
    }
    return tramo_searchur_roots(converted, ur);
}

TramoUnitRootsResult tramo_check_unit_roots(const TramoUnitRootsRequest& request) {
    TramoUnitRootsResult result;
    result.orders_after = request.orders;
    if (request.orders.p < 0 || request.orders.d < 0 || request.orders.q < 0
        || request.orders.bp < 0 || request.orders.bd < 0 || request.orders.bq < 0) {
        refuse("negative orders");
    }
    // offsets 16-70: if (p > 0 && d < 2 && searchur(AR mirror roots) != 0)
    // { setP(p - 1); setD(d + 1); ans = false; } The length guards sit
    // inside the JVM read sites: a block is required only when its scan
    // actually runs (a gated-off scan never touches the polynomial).
    if (request.orders.p > 0 && request.orders.d < 2) {
        if (request.phi.size() < static_cast<std::size_t>(request.orders.p)) {
            refuse("phi block shorter than p");
        }
        result.regular_checked = true;
        result.regular_count = tramo_searchur(request.phi, request.ur);
        if (result.regular_count != 0) {
            result.regular_fired = true;
            --result.orders_after.p;
            ++result.orders_after.d;
            result.unchanged = false;
        }
    }
    // offsets 72-126: the seasonal twin with the bd < 1 gate.
    if (request.orders.bp > 0 && request.orders.bd < 1) {
        if (request.bphi.size() < static_cast<std::size_t>(request.orders.bp)) {
            refuse("bphi block shorter than bp");
        }
        result.seasonal_checked = true;
        result.seasonal_count = tramo_searchur(request.bphi, request.ur);
        if (result.seasonal_count != 0) {
            result.seasonal_fired = true;
            --result.orders_after.bp;
            ++result.orders_after.bd;
            result.unchanged = false;
        }
    }
    return result;
}

TramoCommonRootsResult tramo_check_common_roots(const TramoCommonRootsRequest& request) {
    TramoCommonRootsResult result;
    result.orders_after = request.orders;
    if (request.orders.p < 0 || request.orders.d < 0 || request.orders.q < 0
        || request.orders.bp < 0 || request.orders.bd < 0 || request.orders.bq < 0) {
        refuse("negative orders");
    }
    // offsets 16-115: p != 0 && q != 0 computes both root arrays (roots()
    // on getRegularAR()/getRegularMA(), NO mirror) and inverts the entries
    // in place; nothing reads the arrays afterwards - but the roots() calls
    // can still raise, so they execute faithfully and only the results are
    // dropped. Complex.inv on a zero root yields NaN without raising, so
    // the inversion itself is unobservable.
    if (request.orders.p != 0 && request.orders.q != 0) {
        if (request.phi.size() < static_cast<std::size_t>(request.orders.p)
            || request.theta.size() < static_cast<std::size_t>(request.orders.q)) {
            refuse("regular blocks shorter than p/q");
        }
        (void)ar_value_roots(request.phi, "checkCommonRoots regular AR", false);
        (void)ar_value_roots(request.theta, "checkCommonRoots regular MA", false);
    }
    // offsets 116-165: bp == 1 && bq == 1 && |bphi(1) - btheta(1)| < cancel.
    const bool rule_eligible = request.orders.bp == 1 && request.orders.bq == 1;
    if (rule_eligible) {
        if (request.bphi.empty() || request.btheta.empty()) {
            refuse("bphi/btheta block missing for the bp == bq == 1 rule");
        }
        const double delta = std::fabs(request.bphi[0] - request.btheta[0]);
        if (lt_g(delta, request.cancel)) { // dcmpg, ifge: NaN never cancels
            result.cancelled = true;
            result.unchanged = false;
            result.orders_after.bp = 0;
            result.orders_after.bq = 0;
        }
    }
    return result;
}

TramoFinalEstimatorTestResult tramo_final_estimator_test(
    const TramoFinalEstimatorTestRequest& request) {
    const TramoFinalOrders& orders = request.orders;
    if (orders.p < 0 || orders.d < 0 || orders.q < 0 || orders.bp < 0 || orders.bd < 0
        || orders.bq < 0) {
        refuse("negative orders");
    }
    const std::size_t dim = static_cast<std::size_t>(orders.p + orders.bp + orders.q
        + orders.bq);
    if (request.parameters.size() < dim) {
        refuse("parameters shorter than p + bp + q + bq");
    }
    if (dim > 0 && request.asy_covariance_diagonal.size() < dim) {
        refuse("asymptotic covariance diagonal shorter than the parameter count");
    }
    const double tsig = request.tsig;
    const double sig2 = request.sample_length <= 150 ? 0.15 : 0.1; // offset 17-34

    TramoFinalEstimatorTestResult result;
    result.orders_after = orders;
    double ratio = 99999.0; // offset 76; the x13 fork starts at 999
    bool ratio_set = false;
    int index = -1; // offset 81; running SarimaModel parameter index

    // One block: offsets 112-183 (P), 193-275 (Bp), 285-370 (Q), 380-464 (Bq).
    struct Block {
        int order;
        bool* flag;
        bool gated;      // P has no ratio gate
        bool clears_p;
        bool clears_bp;
        bool clears_q;
        bool updates_ratio;
    };
    Block blocks[4] = {{orders.p, &result.fired_p, false, false, false, false, true},
        {orders.bp, &result.fired_bp, true, true, false, false, true},
        {orders.q, &result.fired_q, true, true, true, false, true},
        {orders.bq, &result.fired_bq, true, true, true, true, false}};
    for (const Block& block : blocks) {
        index += block.order;
        if (block.order <= 0) {
            continue;
        }
        const double a = std::fabs(request.parameters[static_cast<std::size_t>(index)]);
        const double v = request.asy_covariance_diagonal[static_cast<std::size_t>(index)];
        if (!gt_l(v, 0.0)) { // dcmpl, ifle: NaN variance skips the block
            continue;
        }
        const double t = a / std::sqrt(v);
        if (ge_g(t, tsig) || ge_g(a, sig2)) { // dcmpg, ifge on both
            continue;
        }
        if (block.gated && !gt_l(ratio, t)) { // dcmpl, ifle: strict, NaN t blocks
            continue;
        }
        *block.flag = true;
        if (block.clears_p) {
            result.fired_p = false;
        }
        if (block.clears_bp) {
            result.fired_bp = false;
        }
        if (block.clears_q) {
            result.fired_q = false;
        }
        if (block.updates_ratio) {
            ratio = t;
            ratio_set = true;
        }
    }
    result.ratio_final = ratio_set ? ratio : 0.0;
    result.total = (result.fired_p ? 1 : 0) + (result.fired_bp ? 1 : 0)
        + (result.fired_q ? 1 : 0) + (result.fired_bq ? 1 : 0);
    if (result.total == 0) { // offsets 477-483: no clone, no event
        return result;
    }
    if (result.fired_p) {
        --result.orders_after.p;
    }
    if (result.fired_bp) {
        --result.orders_after.bp;
    }
    if (result.fired_q) {
        --result.orders_after.q;
    }
    if (result.fired_bq) {
        --result.orders_after.bq;
    }
    result.spec_changed = true;
    result.info_detail = tramo_final_orders_to_string(result.orders_after);
    return result;
}

// ---------------------------------------------------------------------------
// Item 23-F F.2: the estimate() round-loop driver. SECTION 29 decodes; the
// Scratch23n corpus (n23-capture-*.out) confirms the decoded driver against
// the live FinalEstimator bit for bit on all ten fe_est cases.
// ---------------------------------------------------------------------------

namespace {

// The fe_est family rebuild (SECTION 29.6): the probe's StrictMath series,
// bit-identical through the fdlibm mirror; the operation grouping follows
// the Java source exactly (left-associative chain, 2 * PI * t / 12 inside
// the trig call).
std::vector<double> est_family_series(TramoEstFamily family, int n) {
    constexpr double kPi = 3.141592653589793; // StrictMath.PI
    std::vector<double> y(static_cast<std::size_t>(n));
    for (int k = 0; k < n; ++k) {
        const double t = static_cast<double>(k + 1);
        y[static_cast<std::size_t>(k)] = 50.0 + 0.05 * t
            + 5.0 * detail::fdlibm_sin(2.0 * kPi * t / 12.0)
            + 3.0 * detail::fdlibm_cos(4.0 * kPi * t / 12.0)
            + 0.5 * detail::fdlibm_sin(14.0 * kPi * t / 12.0);
    }
    if (family == TramoEstFamily::LevelShift) {
        for (int k = 48; k < n; ++k) {
            y[static_cast<std::size_t>(k)] += 20.0;
        }
    } else if (family == TramoEstFamily::TwoOutliers) {
        y[10] += 12.0;
        y[60] -= 18.0;
    }
    return y;
}

TramoFinalEstimatorRunResult run_final_estimator(
    const TramoFinalEstimatorRunRequest& request, const std::vector<double>* observations,
    const std::vector<std::vector<double>>& regressors) {
    if (observations && (observations->size() > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
        (request.n != 0 && static_cast<std::size_t>(request.n) != observations->size()))) {
        refuse("response length does not match the supplied observations");
    }
    const int n = observations ? static_cast<int>(observations->size()) : request.n;
    if (n <= 0) {
        refuse("the response length must be positive");
    }
    if (!observations && request.family == TramoEstFamily::TwoOutliers && n <= 60) {
        refuse("the TwoOutliers family reaches past the response");
    }
    if (!std::isfinite(request.eps) || request.eps <= 0.0
        || !std::isfinite(request.ur)) {
        refuse("eps must be positive and finite and ur finite");
    }
    TramoFinalEstimatorRunResult result;
    TramoFinalOrders orders = request.airline
        ? TramoFinalOrders{0, 1, 1, 0, 1, 1}
        : request.orders;
    if (!request.airline) {
        const int dims[6] = {orders.p, orders.d, orders.q, orders.bp, orders.bd, orders.bq};
        for (const int v : dims) {
            if (v < 0) {
                refuse("negative specification order");
            }
        }
    }
    const int period = request.period;
    if (period != 4 && period != 12) throw std::invalid_argument("unsupported TRAMO estimation period");
    if (orders.d + static_cast<long long>(period) * orders.bd >= n) {
        refuse("the differencing consumes the response");
    }
    if (request.mean && n - orders.d - period * orders.bd <= 1) {
        refuse("the differenced design needs a non-trivial response");
    }

    // RegSarimaModelling state: the response, the optional raw constant
    // column, the specification (orders + arima parameters, empty while the
    // arima_ field is nulled behind a setSpecification) and the estimation
    // slot (0 null, 1 full with point, 2 zero-parameter).
    std::vector<double> family_series;
    if (observations) {
        for (double v : *observations)
            if (!std::isfinite(v))
                refuse("the model-scale observations must be finite");
    } else {
        family_series = est_family_series(request.family, n);
    }
    if (regressors.size() > 32U - static_cast<unsigned>(request.mean))
        refuse("too many regression columns");
    for (const auto& column : regressors) {
        if (column.size() != static_cast<std::size_t>(n) ||
            !std::all_of(column.begin(), column.end(), [](double v) { return std::isfinite(v); }))
            refuse("regression columns must be finite and span the model series");
    }
    const auto& y = observations ? *observations : family_series;
    const auto m = request.missing.size();
    if (m && (request.missing.front() < 0 || request.missing.back() >= n ||
              !std::is_sorted(request.missing.begin(), request.missing.end()) ||
              std::adjacent_find(request.missing.begin(), request.missing.end()) != request.missing.end()))
        refuse("invalid missing positions");

    const auto differencing = [&] {
        return detail::pinned_differencing_polynomial(period, orders.d, orders.bd);
    };
    std::vector<double> pars; // JVM [phi | bphi | theta | btheta]

    int nnsig = 0;
    int estimation_state = 0;
    int cl_dim = 0;
    double cl_ssq = 0.0, cl_logdet = 0.0, cl_loglik = 0.0;
    detail::PinnedRegressionDiagnostics reporting;
    std::vector<double> cl_coefs, covariance_diagonal;
    auto null_estimation = [&] {
        estimation_state = 0;
        cl_dim = 0;
        cl_ssq = cl_logdet = cl_loglik = 0.0;
        reporting = {};
        cl_coefs.clear();
        result.missing_corrections.clear();
        result.prediction_covariance.clear();
        covariance_diagonal.clear();
        result.landing_information.clear();
        result.landing_score.clear();
        result.landing_covariance.clear();
    };
    auto set_specification = [&] {
        pars.clear(); // arima_ := null; parameters() reads empty
        null_estimation();
    };

    // ProcessingLog mirror: push emits before the depth rises, pop after it
    // falls (the probe Observer), info/remark at the current depth.
    int depth = 0;
    result.events.emplace_back(1, depth); // push("full estimation")
    ++depth;
    auto finish = [&](bool returned, int remark) {
        if (remark != 0) {
            result.events.emplace_back(remark, depth); // 3 remark, 4 info
        }
        --depth;
        result.events.emplace_back(2, depth); // pop
        result.returned = returned;
        result.nnsig = nnsig;
        result.mean_out = request.mean;
        result.orders_after = orders;
        result.parameters_after = pars;
        result.cl_state = estimation_state;
        result.cl_dim = cl_dim;
        result.cl_ssq = cl_ssq;
        result.cl_coefs = cl_coefs;
        result.cl_residuals = std::move(reporting.qr_residuals);
        result.cl_unscaled_covariance = std::move(reporting.unscaled_covariance);
        result.cl_log_determinant = cl_logdet;
        result.cl_log_likelihood = cl_loglik;
        result.covariance_diagonal = covariance_diagonal;
        return result;
    };
    // The pinned catch (Exception): remark("estimation faied") [jar typo
    // verbatim], pop, return false; the estimation slot keeps whatever the
    // last completed round left.
    auto estimation_failed = [&] { return finish(false, 3); };

    int continues = 0; // "while (i++ < 5)" post-test: at most five bodies

    for (int round = 0;; ++round) {
        TramoFinalEstimatorRoundRecord rec;
        rec.round = round;
        const int dim = orders.p + orders.bp + orders.q + orders.bq;
        rec.dim = dim;

        // m.estimate(computer): ModelDescription.estimate over
        // desc.regarima() with RegSarimaComputer
        // (minimizer LM, precision eps, computeExactFinalDerivatives true).
        const int dly_size = n - orders.d - period * orders.bd;
        const auto dly = detail::pinned_backfilter_apply(differencing(), y);
        std::vector<std::vector<double>> design_cols; // machine (differenced-domain) view
        for (auto index : request.missing) {
            std::vector<double> indicator(y.size());
            // RegArmaModel inserts the reversed difference polynomial.
            indicator[index] = (orders.d + orders.bd) % 2 ? -1. : 1.;
            design_cols.push_back(detail::pinned_backfilter_apply(differencing(), indicator));
        }
        if (request.mean) {
            // The pinned ConcentratedLikelihoodComputer's meanCorrection
            // constant: 1.0 over the differenced domain (PinnedSsqProvider's
            // qualified view; the differenced ones column is identically 0).
            design_cols.push_back(
                std::vector<double>(static_cast<std::size_t>(dly_size), 1.0));
        }

        for (const auto& column : regressors)
            design_cols.push_back(detail::pinned_backfilter_apply(differencing(), column));

        const auto fit_likelihood = [&] {
            detail::PinnedRegressionDiagnostics candidate;
            detail::PinnedDeviancesWorkspace workspace;
            const auto cl = workspace.evaluate(dly, orders.p, orders.bp, orders.q, orders.bq,
                period, design_cols, pars, detail::PinnedComputerShape::Fixed, &candidate, m);
            if (!cl) return false;
            cl_dim = static_cast<int>(cl->e.size() - m);
            cl_ssq = cl->ssq_err;
            cl_coefs.assign(cl->b.begin() + m, cl->b.end());
            if (m) {
                const auto p = design_cols.size();
                auto joint = std::move(candidate.unscaled_covariance);
                detail::PinnedRegressionDiagnostics indicators;
                if (!workspace.evaluate(dly, orders.p, orders.bp, orders.q, orders.bq, period,
                        {design_cols.begin(), design_cols.begin() + m}, pars,
                        detail::PinnedComputerShape::Fixed, &indicators, m)) return false;
                const auto fixed = std::count_if(request.fixed_parameters.begin(), request.fixed_parameters.end(),
                    [](double v) { return std::isfinite(v); });
                if (dly.size() <= p + pars.size() - fixed + 1) return false;
                result.prediction_covariance = detail::missing_prediction_covariance(
                    joint, indicators.unscaled_covariance, p - m, m, cl_ssq, dly.size() - p - pars.size() + fixed - 1);
                result.missing_corrections.assign(cl->b.begin(), cl->b.begin() + m);
                candidate.unscaled_covariance.clear();
                for (std::size_t i = m; i < p; ++i)
                    for (std::size_t j = m; j < p; ++j)
                        candidate.unscaled_covariance.push_back(joint[i * p + j]);
            }
            cl_logdet = cl->ldet;
            cl_loglik = cl->log_likelihood;
            reporting = std::move(candidate);
            return true;
        };
        if (dim == 0) {
            // The zero-parameter shortcut: DEFAULT_COMPUTER.compute(m4).
            if (!fit_likelihood()) {
                result.rounds.push_back(rec);
                return estimation_failed();
            }
            estimation_state = 2;
            rec.shortcircuit = true;
            rec.nnsig_after = nnsig;
            rec.outcome = "return_true";
            result.rounds.push_back(rec);
            return finish(true, 0); // the dim == 0 short-circuit
        }

        // RegSarimaComputer.process initializes from the differenced model.
        // Its final pass also tries cancelling near-common unit roots in
        // mixed ARMA models. Preserve the original difference orders for
        // those gates while passing the already differenced design.
        SarimaEstimationRequest est_request{};
        est_request.series.values = dly;
        est_request.series.missing.resize(dly.size());
        est_request.design.columns = design_cols.size();
        est_request.missing_columns = m;
        for (const auto& column : design_cols)
            est_request.design.values.insert(est_request.design.values.end(), column.begin(), column.end());
        est_request.design.coefficients.assign(design_cols.size(), 0.0);
        est_request.design.fixed.assign(design_cols.size(), 0);
        const std::size_t block_sizes[4] = {static_cast<std::size_t>(orders.p),
            static_cast<std::size_t>(orders.q), static_cast<std::size_t>(orders.bp),
            static_cast<std::size_t>(orders.bq)};
        for (std::size_t b = 0; b < 4; ++b) {
            est_request.blocks[b].initial.assign(block_sizes[b], 0.0);
            est_request.blocks[b].fixed.assign(block_sizes[b], 0);
        }
        est_request.period = period;
        est_request.spec_d = orders.d;
        est_request.spec_bd = orders.bd;
        est_request.capture_lm_derivatives = request.use_lm_information;
        est_request.control = EstimationControl{request.eps, 1e-4, true, false, true,
            true, EstimationStartingPoint::HannanRissanen,
            EstimationSolver::PinnedLevenbergMarquardt};
        const auto& fixed = request.fixed_parameters;
        const bool constrained = std::any_of(fixed.begin(), fixed.end(), [](double v) { return !std::isnan(v); });
        if (constrained && (request.ami || fixed.size() != static_cast<std::size_t>(dim)))
            refuse("fixed coefficients require matching fixed orders");
        const auto est = [&] {
            if (!constrained) return estimate_sarima_fixed(est_request);
            // ModelDescription.estimate calls optimize instead of process
            // when the specification contains fixed coefficients.
            std::array<std::vector<double>, 4> start;
            std::size_t offset = 0;
            const auto& initial = request.initial_parameters;
            const int first[] = {0, orders.p + orders.bp, orders.p, orders.p + orders.bp + orders.q};
            if (!initial.empty() && initial.size() != fixed.size()) refuse("invalid starting coefficient count");
            for (std::size_t block = 0; block < 4; ++block) {
                const bool ar = block == 0 || block == 2;
                for (std::size_t j = 0; j < block_sizes[block]; ++j) {
                    const double v = fixed[offset++];
                    if (std::isinf(v)) refuse("nonfinite fixed coefficient");
                    est_request.blocks[block].fixed[j] = !std::isnan(v);
                    const double seed = initial.empty() ? (ar ? -0.1 : -0.2) : initial[first[block] + j];
                    const double value = (ar ? -1.0 : 1.0) * (std::isnan(v) ? seed : v);
                    est_request.blocks[block].initial[j] = value;
                    start[block].push_back(value);
                }
            }
            return optimize_sarima_from(est_request, start);
        }();
        if (!constrained) {
            const auto& initialization = est.passes.at(0).detail;
            rec.hr_source = initialization.substr(0, initialization.find(','));
        }
        if (!std::isfinite(est.log_likelihood)) {
            result.rounds.push_back(rec);
            return estimation_failed(); // the pinned Evaluation threw
        }
        pars.clear();
        for (const double v : est.coefficients[0]) {
            pars.push_back(-v);
        }
        for (const double v : est.coefficients[2]) {
            pars.push_back(-v);
        }
        for (const double v : est.coefficients[1]) {
            pars.push_back(v);
        }
        for (const double v : est.coefficients[3]) {
            pars.push_back(v);
        }
        rec.landing = pars;

        if (!fit_likelihood()) {
            result.rounds.push_back(rec);
            return estimation_failed();
        }
        estimation_state = 1;
        if (constrained) {
            rec.shortcircuit = true;
            rec.outcome = "return_true";
            result.rounds.push_back(rec);
            return finish(true, 0);
        }

        // The Point tail, the RegArmaProcessor.compute exact-derivatives
        // branch (computeExactFinalDerivatives, the FE's computer flag):
        // LinearModel.calcResiduals regresses the landing allCoefficients off
        // the differenced response (the mean column included; the pinned b is
        // the ConcentratedLikelihood allCoefficients the JVM feeds in), the
        // deviance machine re-runs DESIGN-FREE on those residuals with the
        // SarimaMapping2 stencil (NumericalDerivatives over
        // DefaultLikelihoodEvaluation.deviance = Likelihood.ssq * factor, the
        // pinned ssq_e), and score/information scale with 0.5 * nobs / fx on
        // the cdf nobs y_d.length - X.getColumnsCount() - dim. The
        // concentrated deviance can be indefinite at the landing (es01
        // vd1 < 0), which the pinned SymmetricMatrix.inverse Cholesky-then-
        // Doolittle fallback absorbs; a singular inverse mirrors the
        // MatrixException into the round catch.
        // RegArmaProcessor's point uses the pivoted optimizer likelihood.
        // RegSarimaComputer.optimize then reports DEFAULT_COMPUTER over the
        // fitted model, fixing every design column in its original order.
        std::vector<double> tail_coefs = result.missing_corrections;
        tail_coefs.insert(tail_coefs.end(), cl_coefs.begin(), cl_coefs.end());
        if (design_cols.size() > 1) {
            detail::PinnedDeviancesWorkspace workspace;
            auto objective = workspace.evaluate(dly, orders.p, orders.bp,
                orders.q, orders.bq, period, design_cols, pars, detail::PinnedComputerShape::Full, nullptr, m);
            if (!objective) {
                result.rounds.push_back(rec);
                return estimation_failed();
            }
            tail_coefs = std::move(objective->b);
        }
        std::vector<double> tail_y = dly;
        if (tail_coefs.size() != design_cols.size()) {
            result.rounds.push_back(rec);
            return estimation_failed(); // calcResiduals would throw
        }
        for (std::size_t k = 0; k < design_cols.size(); ++k) {
            for (std::size_t i = 0; i < tail_y.size(); ++i) {
                tail_y[i] -= design_cols[k][i] * tail_coefs[k];
            }
        }
        final_information_request fi;
        fi.orders = SarimaOrders{orders.p, orders.bp, orders.q, orders.bq};
        fi.point = pars;
        fi.nobs = dly_size - static_cast<int>(design_cols.size()) - dim;
        {
            const auto tail_c = tail_y;
            const SarimaOrders o{orders.p, orders.bp, orders.q, orders.bq};
            fi.deviance =
                [tail_c, o, period](
                    const std::vector<double>& x) -> std::optional<double> {
                    const auto pt = detail::pinned_deviances_evaluate(tail_c,
                        static_cast<std::size_t>(o.p),
                        static_cast<std::size_t>(o.bp),
                        static_cast<std::size_t>(o.q),
                        static_cast<std::size_t>(o.bq), period, {}, x);
                    if (!pt) {
                        return std::nullopt;
                    }
                    return pt->ssq_e;
                };
        }
        const final_information_result tail = final_information(fi);
        rec.tail_ssq_e = tail.fx;
        rec.tail_score = tail.score;
        rec.tail_information = tail.information;
        if (tail.status != final_information_status::available) {
            result.rounds.push_back(rec);
            return estimation_failed(); // the Point build throws; the round catch
        }
        result.landing_information = tail.information;
        if (request.use_lm_information) {
            // Model controllers fit the chosen model through the quick
            // estimation path. Keep final-estimator decisions independent
            // of the uncertainty reported for that refit.
            auto fast = final_information_from_derivatives(fi.nobs, est.lm_objective,
                                                          est.lm_gradient, est.lm_curvature);
            result.landing_score = std::move(fast.score);
            result.landing_covariance = std::move(fast.asymptotic_covariance);
        } else {
            result.landing_score = tail.score;
            result.landing_covariance = tail.asymptotic_covariance;
        }
        covariance_diagonal = tail.asymptotic_covariance_diagonal;

        // if (!ami) { pop; return true; }: the auto-modeling gate, after the
        // estimation is assigned. nnsig keeps its previous value; es03 shows
        // it is indistinguishable from the nnsig == 0 exit for a first round.
        if (!request.ami) {
            rec.nnsig_after = nnsig;
            rec.outcome = "return_true";
            result.rounds.push_back(rec);
            return finish(true, 0);
        }

        // The decision cascade on the fresh landing.
        std::vector<double> phi, bphi, theta, btheta;
        {
            std::size_t at = 0;
            phi.assign(pars.begin() + at, pars.begin() + at + orders.p);
            at += orders.p;
            bphi.assign(pars.begin() + at, pars.begin() + at + orders.bp);
            at += orders.bp;
            theta.assign(pars.begin() + at, pars.begin() + at + orders.q);
            at += orders.q;
            btheta.assign(pars.begin() + at, pars.begin() + at + orders.bq);
        }
        const TramoUnitRootsResult cur = tramo_check_unit_roots(
            TramoUnitRootsRequest{orders, phi, bphi, request.ur});
        rec.checkur = cur.unchanged ? 1 : 0;
        if (!cur.unchanged) {
            orders = cur.orders_after;
            set_specification();
            rec.nnsig_after = nnsig;
            rec.outcome = "continue";
            result.rounds.push_back(rec);
            if (++continues >= 5) {
                return finish(false, 0); // the loop test failed
            }
            continue;
        }
        const TramoCommonRootsResult cc = tramo_check_common_roots(
            TramoCommonRootsRequest{orders, phi, bphi, theta, btheta, 0.044});
        rec.checkcr = cc.unchanged ? 1 : 0;
        if (cc.unchanged) {
            TramoFinalEstimatorTestRequest treq;
            treq.orders = orders;
            treq.parameters = pars;
            treq.asy_covariance_diagonal = covariance_diagonal;
            treq.sample_length = dly_size;
            treq.tsig = 1.0;
            const TramoFinalEstimatorTestResult tst = tramo_final_estimator_test(treq);
            rec.test_total = tst.total;
            nnsig = tst.total;
            if (tst.spec_changed) { // setSpecification + the info event
                orders = tst.orders_after;
                set_specification();
                result.events.emplace_back(4, depth);
            }
        } else {
            nnsig = 2; // the seasonal AR/MA cancellation
            orders = cc.orders_after;
            set_specification();
        }
        rec.nnsig_after = nnsig;
        if (nnsig == 0) {
            rec.outcome = "return_true";
            result.rounds.push_back(rec);
            return finish(true, 0);
        }
        if (nnsig >= 2 && request.outliers && request.pass <= 1) {
            rec.outcome = "return_false";
            result.rounds.push_back(rec);
            return finish(false, 0);
        }
        rec.outcome = "continue";
        result.rounds.push_back(rec);
        if (++continues >= 5) {
            return finish(false, 0);
        }
    }
}

} // namespace

TramoFinalEstimatorRunResult tramo_final_estimator_run(
    const TramoFinalEstimatorRunRequest& request) {
    return run_final_estimator(request, nullptr, {});
}

TramoFinalEstimatorRunResult tramo_final_estimator_run(
    const TramoFinalEstimatorRunRequest& request, const std::vector<double>& model_series) {
    return run_final_estimator(request, &model_series, {});
}

TramoFinalEstimatorRunResult tramo_final_estimator_run(
    const TramoFinalEstimatorRunRequest& request, const std::vector<double>& model_series,
    const std::vector<std::vector<double>>& regressors) {
    return run_final_estimator(request, &model_series, regressors);
}

} // namespace kalos
