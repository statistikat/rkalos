#include "sarima_forecast_uncertainty.hpp"

#include "kalos/detail/fdlibm.hpp"
#include "kalos/numerics.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace kalos {
namespace {

// Column-major dense square-matrix helpers (element (i, j) of an n-row
// matrix lives at i + n * j). Products carry the (T P) T' association and
// the update order of the proven R reference.

void matrix_times_vector(const std::vector<double>& a, std::size_t n,
                         const std::vector<double>& x, std::vector<double>& y) {
    for (std::size_t i = 0; i < n; ++i) {
        double value = 0.;
        for (std::size_t k = 0; k < n; ++k) value += a[i + n * k] * x[k];
        y[i] = value;
    }
}

// P becomes (A P) A'. Interleave the rows within each column so both
// products walk contiguous storage and every entry still sums k in order.
void sandwich(const std::vector<double>& a, std::vector<double>& p,
              std::size_t n, std::vector<double>& ap) {
    std::fill(ap.begin(), ap.end(), 0.);
    for (std::size_t j = 0; j < n; ++j) {
        double* const column = ap.data() + n * j;
        for (std::size_t k = 0; k < n; ++k) {
            const double b = p[k + n * j];
            const double* const left = a.data() + n * k;
            for (std::size_t i = 0; i < n; ++i) column[i] += left[i] * b;
        }
    }
    std::fill(p.begin(), p.end(), 0.);
    for (std::size_t j = 0; j < n; ++j) {
        double* const column = p.data() + n * j;
        for (std::size_t k = 0; k < n; ++k) {
            const double b = a[j + n * k];
            const double* const left = ap.data() + n * k;
            for (std::size_t i = 0; i < n; ++i) column[i] += left[i] * b;
        }
    }
}

bool all_finite(const std::vector<double>& v) {
    return std::all_of(v.begin(), v.end(), [](double x) { return std::isfinite(x); });
}

// Most rows of the companion transition are single shifts. Index the nonzeros
// of this fit's T in increasing lag order, preserving both product reductions.
// With round-to-nearest and sums starting at +0, omitted zero products cannot
// affect a finite sum. Keep dense products for other modes and for 0 * Inf/NaN.
class Transition {
public:
    Transition(const std::vector<double>& t, std::size_t n) : t_(t), n_(n) {
        if (std::fegetround() != FE_TONEAREST || !all_finite(t)) return;
        offsets_.reserve(n + 1);
        indices_.reserve(2 * n);
        for (std::size_t i = 0; i < n; ++i) {
            offsets_.push_back(indices_.size());
            for (std::size_t k = 0; k < n; ++k)
                if (t[i + n * k] != 0.) indices_.push_back(k);
        }
        offsets_.push_back(indices_.size());
    }

    bool sparse() const { return !offsets_.empty(); }

    void propagate_state(std::vector<double>& state, std::vector<double>& next) const {
        if (sparse() && all_finite(state)) multiply(state.data(), next.data());
        else matrix_times_vector(t_, n_, state, next);
        state.swap(next);
    }

    void propagate_covariance(std::vector<double>& p, std::vector<double>& tp) const {
        if (!sparse() || !all_finite(p)) return sandwich(t_, p, n_, tp);
        for (std::size_t j = 0; j < n_; ++j)
            multiply(p.data() + n_ * j, tp.data() + n_ * j);
        // Even finite inputs may have overflowed in the first product.
        if (!all_finite(tp)) return sandwich(t_, p, n_, tp);
        std::fill(p.begin(), p.end(), 0.);
        for (std::size_t j = 0; j < n_; ++j) {
            double* const out = p.data() + n_ * j;
            for (std::size_t q = offsets_[j]; q < offsets_[j + 1]; ++q) {
                const std::size_t k = indices_[q];
                const double b = t_[j + n_ * k];
                const double* const column = tp.data() + n_ * k;
                for (std::size_t i = 0; i < n_; ++i) out[i] += column[i] * b;
            }
        }
    }

private:
    void multiply(const double* x, double* y) const {
        for (std::size_t i = 0; i < n_; ++i) {
            double sum = 0.;
            for (std::size_t q = offsets_[i]; q < offsets_[i + 1]; ++q) {
                const std::size_t k = indices_[q];
                sum += t_[i + n_ * k] * x[k];
            }
            y[i] = sum;
        }
    }

    const std::vector<double>& t_;
    const std::size_t n_;
    std::vector<std::size_t> offsets_, indices_;
};

void symmetrize(std::vector<double>& p, std::size_t n) {
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < j; ++i) {
            const double mean = 0.5 * (p[i + n * j] + p[j + n * i]);
            p[i + n * j] = p[j + n * i] = mean;
        }
}

double maximum_abs(const std::vector<double>& p) {
    double best = 0.;
    for (const double v : p) best = std::fmax(best, std::fabs(v));
    return best;
}

// Gauss-Jordan solution of the (M^2) x (M^2) Lyapunov system with partial
// pivoting; b is consumed, the solution returned.
std::vector<double> solve_linear(std::vector<double> a, std::vector<double> b, std::size_t n) {
    std::vector<std::size_t> rows(n);
    std::vector<double> factors(n);
    const bool nearest = std::fegetround() == FE_TONEAREST;
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        double best = std::fabs(a[col + n * col]);
        for (std::size_t row = col + 1; row < n; ++row)
            if (std::fabs(a[row + n * col]) > best) {
                best = std::fabs(a[row + n * col]);
                pivot = row;
            }
        if (!(best > 0.) || !std::isfinite(best))
            throw std::domain_error("stationary Lyapunov system is singular");
        std::swap(a[col + n * col], a[pivot + n * col]);
        std::swap(b[col], b[pivot]);
        const double diagonal = a[col + n * col];
        b[col] /= diagonal;
        std::size_t count = 0;
        bool finite_factors = true;
        for (std::size_t row = 0; row < n; ++row) {
            if (row == col) continue;
            const double factor = a[row + n * col];
            if (factor == 0.) continue;
            rows[count] = row;
            factors[count++] = factor;
            if (!std::isfinite(factor)) finite_factors = false;
            b[row] -= factor * b[col];
        }
        // Only later columns participate in subsequent pivots. Apply the row
        // swap and elimination one column at a time, in the same pivot order.
        // Either sign of a zero in a future pivot column is skipped above.
        for (std::size_t k = col + 1; k < n; ++k) {
            double* const column = a.data() + n * k;
            if (pivot != col) std::swap(column[col], column[pivot]);
            column[col] /= diagonal;
            const double value = column[col];
            if (nearest && finite_factors && value == 0.) continue;
            for (std::size_t j = 0; j < count; ++j)
                column[rows[j]] -= factors[j] * value;
        }
    }
    return b;
}

} // namespace

namespace detail {

std::optional<std::vector<double>> sarima_forecast_uncertainty(
    const std::vector<double>& response,
    const std::vector<std::vector<double>>& columns,
    const std::vector<double>& ar, const std::vector<double>& sar,
    const std::vector<double>& ma, const std::vector<double>& sma,
    int d, int bd, const std::vector<double>& coefficients,
    const std::vector<double>& covariance, double innovation_variance,
    bool log, int months, int period) {
    if (period != 4 && period != 12) throw std::invalid_argument("unsupported SARIMA forecast frequency");
    if (months < 0) throw std::invalid_argument("sarima_forecast_uncertainty: negative months");
    const std::size_t n = response.size(), p = columns.size();
    if (n == 0) throw std::invalid_argument("sarima_forecast_uncertainty: empty response");
    if (p != coefficients.size())
        throw std::invalid_argument("sarima_forecast_uncertainty: columns and coefficients disagree");
    if (covariance.size() != p * p)
        throw std::invalid_argument("sarima_forecast_uncertainty: covariance shape");
    if (!(innovation_variance > 0.) || !std::isfinite(innovation_variance))
        throw std::invalid_argument("sarima_forecast_uncertainty: innovation variance");
    if (d < 0 || d > 2 || bd < 0 || bd > 2)
        throw std::invalid_argument("sarima_forecast_uncertainty: differencing order");
    if (ar.size() > 3 || sar.size() > 2 || ma.size() > 3 || sma.size() > 2)
        throw std::invalid_argument("sarima_forecast_uncertainty: ARMA order");
    for (const double value : response)
        if (std::isinf(value))
            throw std::invalid_argument("sarima_forecast_uncertainty: infinite response");
    for (std::size_t j = 0; j < p; ++j) {
        if (columns[j].size() != n + static_cast<std::size_t>(months))
            throw std::invalid_argument("sarima_forecast_uncertainty: a column misses the extended domain");
        for (const double value : columns[j])
            if (!std::isfinite(value))
                throw std::invalid_argument("sarima_forecast_uncertainty: non-finite column");
    }
    for (const double value : covariance)
        if (!std::isfinite(value))
            throw std::invalid_argument("sarima_forecast_uncertainty: non-finite covariance");
    for (const double value : coefficients)
        if (!std::isfinite(value))
            throw std::invalid_argument("sarima_forecast_uncertainty: non-finite coefficient");
    if (!months) return std::vector<double>{};

    // Polynomials in ascending lag (JVM SarimaModel.parameters() convention):
    // A0(B) = (1 + sum ar_i B^i)(1 + sum sar_j B^(12 j)), likewise for the MA.
    const auto block_polynomial = [](const std::vector<double>& block, std::size_t stride) {
        if (block.empty()) return std::vector<double>{1.};
        std::vector<double> poly(stride * block.size() + 1, 0.);
        poly[0] = 1.;
        for (std::size_t i = 0; i < block.size(); ++i) poly[stride * (i + 1)] = block[i];
        return poly;
    };
    const std::vector<double> a0 = convolve(block_polynomial(ar, 1), block_polynomial(sar, period));
    const std::vector<double> cc = convolve(block_polynomial(ma, 1), block_polynomial(sma, period));
    const std::vector<double> dd = difference_polynomial(d, bd, period);

    // Canonical ARMA block on the differenced response plus the exactly
    // diffuse differencing history (the reference build_ss state).
    // A model with no AR or MA terms still needs a state for the white-noise
    // innovation. With padded, zero lag coefficients the companion transition
    // simply replaces that state with the newest innovation each step.
    const std::size_t m1 = std::max({std::size_t{1}, a0.size() - 1, cc.size() - 1});
    const std::size_t mm = 2 * m1, k = dd.size() - 1, nn = mm + k;
    if (nn > 64) return std::nullopt;
    std::vector<double> t(nn * nn, 0.), loading(nn * nn, 0.), z(nn, 0.);
    for (std::size_t i = 0; i < m1; ++i)  // the -A0 lag row and the C row
        t[0 + nn * i] = i < a0.size() - 1 ? -a0[i + 1] : 0.;
    for (std::size_t i = 0; i < m1; ++i)
        t[0 + nn * (m1 + i)] = i < cc.size() - 1 ? cc[i + 1] : 0.;
    for (std::size_t i = 1; i < m1; ++i) t[i + nn * (i - 1)] = 1.;
    for (std::size_t i = 1; i < m1; ++i) t[(m1 + i) + nn * (m1 + i - 1)] = 1.;
    std::vector<double> r(nn, 0.);
    r[0] = 1.;
    r[m1] = 1.;  // G hits positions 1 and m1 + 1 (zero-indexed 0 and m1)
    z[0] = 1.;
    for (std::size_t i = 0; i < k; ++i) z[mm + i] = -dd[i + 1];
    if (k > 0) {
        for (std::size_t j = 0; j < nn; ++j) t[mm + nn * j] = z[j];  // the y_t row
        for (std::size_t j = 1; j < k; ++j) t[(mm + j) + nn * (mm + j - 1)] = 1.;
    }
    for (std::size_t j = 0; j < nn; ++j)
        for (std::size_t i = 0; i < nn; ++i) loading[i + nn * j] = r[i] * r[j];

    // Stationary initialization of the ARMA block: the exact discrete
    // Lyapunov solution vec(P) = (I - kron(F, F))^-1 vec(G G') in the
    // reference's Kronecker layout, then symmetrized.
    const std::size_t sys = mm * mm;
    std::vector<double> kk(sys * sys, 0.), rhs(sys, 0.);
    for (std::size_t row = 0; row < sys; ++row) {
        kk[row + sys * row] += 1.;
        const std::size_t i1 = row / mm, i2 = row % mm;
        for (std::size_t col = 0; col < sys; ++col)
            kk[row + sys * col] -= t[i1 + nn * (col / mm)] * t[i2 + nn * (col % mm)];
    }
    for (std::size_t j = 0; j < mm; ++j)
        for (std::size_t i = 0; i < mm; ++i) rhs[i + mm * j] = r[i] * r[j];
    std::vector<double> pstat;
    try {
        pstat = solve_linear(std::move(kk), std::move(rhs), sys);
    } catch (const std::domain_error&) {
        return std::nullopt;
    }
    if (!all_finite(pstat)) return std::nullopt;
    std::vector<double> pm(nn * nn, 0.), pc(nn * nn, 0.);
    for (std::size_t i = 0; i < mm; ++i)
        for (std::size_t j = 0; j < mm; ++j)
            pc[i + nn * j] = 0.5 * (pstat[i + mm * j] + pstat[j + mm * i]);
    for (std::size_t i = 0; i < k; ++i) pm[(mm + i) + nn * (mm + i)] = 1.;

    std::vector<double> x(nn, 0.);
    std::vector<std::vector<double>> xs(p, std::vector<double>(nn, 0.));
    std::vector<double> zm(nn), zc(nn), gain0(nn), next_state(nn), ap(nn * nn);
    const Transition transition(t, nn);
    // Once the diffuse component is exactly zero it stays zero. Only the
    // finite component receives the innovation loading.
    bool diffuse = k > 0 || !transition.sparse();
    const auto propagate_covariance = [&] {
        if (diffuse) transition.propagate_covariance(pm, ap);
        transition.propagate_covariance(pc, ap);
        for (std::size_t j = 0; j < nn * nn; ++j) pc[j] += loading[j];
        if (diffuse) symmetrize(pm, nn);
        symmetrize(pc, nn);
    };

    // Observation rows: the columns ride the response gains (the reference's
    // gain_of branch), then the response step (the ss_step dual diffuse
    // update with its branch thresholds, rank-annihilation kill, propagation
    // by T and symmetrization order).
    for (std::size_t step = 0; step < n; ++step) {
        // A missing observation carries the prior forward. In particular
        // its corresponding regressor values must not update their states.
        if (std::isnan(response[step])) {
            for (auto& state : xs) transition.propagate_state(state, next_state);
            transition.propagate_state(x, next_state);
            propagate_covariance();
            continue;
        }
        if (diffuse) matrix_times_vector(pm, nn, z, zm);
        matrix_times_vector(pc, nn, z, zc);
        double a = 0., b = 0.;
        for (std::size_t i = 0; i < nn; ++i) {
            if (diffuse) a += z[i] * zm[i];
            b += z[i] * zc[i];
        }
        if (a > 1e-12) {
            for (std::size_t i = 0; i < nn; ++i) gain0[i] = zm[i] / a;
            const double inverse = 1. / a, scaled = b / (a * a);
            for (std::size_t j = 0; j < nn; ++j)
                for (std::size_t i = 0; i < nn; ++i) {
                    pm[i + nn * j] -= zm[i] * zm[j] * inverse;
                    pc[i + nn * j] -= (zm[i] * zc[j] + zc[i] * zm[j]) * inverse;
                    pc[i + nn * j] += scaled * zm[i] * zm[j];
                }
        } else if (b > 1e-14) {
            for (std::size_t i = 0; i < nn; ++i) gain0[i] = zc[i] / b;
            for (std::size_t j = 0; j < nn; ++j)
                for (std::size_t i = 0; i < nn; ++i)
                    pc[i + nn * j] -= zc[i] * zc[j] / b;
        } else std::fill(gain0.begin(), gain0.end(), 0.);
        if (diffuse && maximum_abs(pm) < 1e-9) {
            std::fill(pm.begin(), pm.end(), 0.);
            diffuse = !transition.sparse();
        }
        for (std::size_t j = 0; j < p; ++j) {
            std::vector<double>& state = xs[j];
            double prediction = 0.;
            for (std::size_t i = 0; i < nn; ++i) prediction += z[i] * state[i];
            const double innovation = columns[j][step] - prediction;
            for (std::size_t i = 0; i < nn; ++i) state[i] += gain0[i] * innovation;
            transition.propagate_state(state, next_state);
        }
        double prediction = 0.;
        for (std::size_t i = 0; i < nn; ++i) prediction += z[i] * x[i];
        const double innovation = response[step] - prediction;
        for (std::size_t i = 0; i < nn; ++i) x[i] += gain0[i] * innovation;
        transition.propagate_state(x, next_state);
        propagate_covariance();
    }

    // Future rows never read the diffuse component, even for short histories.
    diffuse = false;
    // Future rows: predict-only response; the columns record their
    // sensitivities on the prior states and propagate under T alone (the
    // JVM FastDkFilter skips the gain where the response is missing).
    std::vector<double> errors(static_cast<std::size_t>(months));
    std::vector<double> s(p);
    for (int h = 1; h <= months; ++h) {
        double f0 = 0., v = 0.;
        matrix_times_vector(pc, nn, z, zc);
        for (std::size_t i = 0; i < nn; ++i) {
            f0 += z[i] * x[i];
            v += z[i] * zc[i];
        }
        double forecast = f0, variance = innovation_variance * v;
        for (std::size_t j = 0; j < p; ++j) {
            std::vector<double>& state = xs[j];
            double prediction = 0.;
            for (std::size_t i = 0; i < nn; ++i) prediction += z[i] * state[i];
            s[j] = columns[j][n + static_cast<std::size_t>(h) - 1] - prediction;
            forecast += s[j] * coefficients[j];
            transition.propagate_state(state, next_state);
        }
        for (std::size_t i = 0; i < p; ++i)
            for (std::size_t j = 0; j < p; ++j) variance += s[i] * covariance[i * p + j] * s[j];
        if (!(variance > 0.) || !std::isfinite(variance) || !(v >= 0.)) return std::nullopt;
        double error = std::sqrt(variance);
        if (log) {
            // JD+ LogNormal.stdev on the raw forecast and its total variance.
            error = detail::fdlibm_exp(forecast + 0.5 * variance) *
                    std::sqrt(detail::fdlibm_exp(variance) - 1.);
        }
        if (!std::isfinite(error)) return std::nullopt;
        errors[static_cast<std::size_t>(h) - 1] = error;
        if (h < months) {  // the predict-only response step for the next row
            transition.propagate_state(x, next_state);
            propagate_covariance();
        }
    }
    return errors;
}

} // namespace detail
} // namespace kalos
