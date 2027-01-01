// Pinned jdplus 3.9.0 deviances machine for the differencing-decision
// estimation seams (item 21-D.2). See include/kalos/detail/ssq_deviances.hpp
// for the scope; every stage below mirrors one pinned class:
//
//   Polynomial / Polynomials / Coefficients.getUsedCoefficients  (poly_*)
//   RationalFunction.prepare                                     (rf_coefficients)
//   AutoCovarianceFunction + defaultComputer                     (acf_values)
//   LULinearSystemSolver2                                        (lu_solve)
//   DeterminantalTerm                                            (det_term)
//   internal KalmanFilter (prepare/tx/calcC/sfilter/mfilter/tlast)(kalman)
//   HouseholderWithPivoting + Reflector.larfg (single column)     (hwp_1col)
//   QRDecomposition.applyQt + QRLeastSquaresSolver.leastSquares   (least_squares)
//   ConcentratedLikelihoodComputer.process + CLWM builder/ctor    (evaluate)
//
// Comparison flavours follow the pinned bytecode: a `dcmpl`-guarded test
// treats NaN as "less", a `dcmpg`-guarded test treats NaN as "greater" and
// `dcmp`-guarded tests treat NaN as unordered-equal; the transcriptions below
// reproduce each branch table explicitly.

#include "kalos/detail/ssq_deviances.hpp"

#include "kalos/detail/fdlibm.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

namespace kalos::detail {

namespace {

#if (defined(__clang__) || defined(__GNUC__)) && (defined(__SSE2__) || defined(__aarch64__))
#define KALOS_SSQ_VECTOR2
using Double2 = double __attribute__((vector_size(16)));
#endif

// Group independent dot products. Within each one the first division and
// every subsequent multiply and add retain the scalar reflector's order.
template <std::size_t Width>
void apply_columns(const double* v, double* first, std::size_t stride,
                   std::size_t length, double beta) {
    double sums[Width];
    for (std::size_t j = 0; j < Width; ++j) sums[j] = first[j * stride] / beta;
#ifdef KALOS_SSQ_VECTOR2
    if constexpr (Width == 8) {
        // A 2-by-8 register tile uses four independent pairs of columns.
        // Consume two adjacent rows per load, accumulating each in order.
        Double2 acc[4];
        for (std::size_t j = 0; j < 4; ++j) acc[j] = Double2{sums[j * 2], sums[j * 2 + 1]};
        std::size_t i = 1;
        for (; i + 1 < length; i += 2) {
            for (std::size_t j = 0; j < 4; ++j) {
                const double* p = first + 2 * j * stride + i;
                acc[j] += Double2{p[0], p[stride]} * v[i];
                acc[j] += Double2{p[1], p[stride + 1]} * v[i + 1];
            }
        }
        for (std::size_t j = 0; j < 4; ++j) {
            sums[j * 2] = acc[j][0];
            sums[j * 2 + 1] = acc[j][1];
        }
        if (i < length)
            for (std::size_t j = 0; j < 8; ++j) sums[j] += first[j * stride + i] * v[i];
    } else
#endif
    {
        for (std::size_t i = 1; i < length; ++i) {
            for (std::size_t j = 0; j < Width; ++j)
                sums[j] += first[j * stride + i] * v[i];
        }
    }
    for (std::size_t j = 0; j < Width; ++j) {
        const double s = sums[j];
        if (s != 0.0) { // dcmpl ifeq: a NaN sum still applies
            double* x = first + j * stride;
            x[0] -= s;
            const double c = -s * beta;
            for (std::size_t i = 1; i < length; ++i) x[i] += c * v[i];
        }
    }
}

// Keep the original four-column loop and scalar tail for directed rounding.
// Clang can move the sign of -s * beta across the multiplication when the
// loop shape changes. Upward and downward rounding can distinguish them.
void apply_directed(double* diagonal, std::size_t stride, std::size_t length,
                    std::size_t columns, double beta) {
    const double* v = diagonal;
    const auto update = [=](double* x, double s) {
        if (s != 0.0) { // dcmpl ifeq: a NaN s still applies
            x[0] -= s;
            const double c = -s * beta;
            for (std::size_t t = 1; t < length; ++t) {
                x[t] += c * v[t];
            }
        }
    };

    std::size_t j = 0;
    for (; j + 4 <= columns; j += 4) {
        double* x0 = diagonal + (j + 1) * stride;
        double* x1 = x0 + stride;
        double* x2 = x1 + stride;
        double* x3 = x2 + stride;
        double s0 = x0[0] / beta;
        double s1 = x1[0] / beta;
        double s2 = x2[0] / beta;
        double s3 = x3[0] / beta;
        for (std::size_t t = 1; t < length; ++t) {
            s0 += x0[t] * v[t];
            s1 += x1[t] * v[t];
            s2 += x2[t] * v[t];
            s3 += x3[t] * v[t];
        }
        update(x0, s0);
        update(x1, s1);
        update(x2, s2);
        update(x3, s3);
    }
    for (; j < columns; ++j) {
        double* x = diagonal + (j + 1) * stride;
        double s = x[0] / beta;
        for (std::size_t t = 1; t < length; ++t) {
            s += x[t] * v[t];
        }
        update(x, s);
    }
}

void apply_grouped(double* diagonal, std::size_t stride, std::size_t length,
                    std::size_t columns, double beta) {
    std::size_t j = 0;
    for (; j + 8 <= columns; j += 8)
        apply_columns<8>(diagonal, diagonal + (j + 1) * stride, stride, length, beta);
    if (j == columns) return;
    // Keep the remaining sums independent, even when the last group is
    // short. Never pad with a fictitious column or read past the response.
    double* tail = diagonal + (j + 1) * stride;
    switch (columns - j) {
    case 7: apply_columns<7>(diagonal, tail, stride, length, beta); break;
    case 6: apply_columns<6>(diagonal, tail, stride, length, beta); break;
    case 5: apply_columns<5>(diagonal, tail, stride, length, beta); break;
    case 4: apply_columns<4>(diagonal, tail, stride, length, beta); break;
    case 3: apply_columns<3>(diagonal, tail, stride, length, beta); break;
    case 2: apply_columns<2>(diagonal, tail, stride, length, beta); break;
    case 1: apply_columns<1>(diagonal, tail, stride, length, beta); break;
    }
}

} // namespace

void pinned_apply_reflector(double* diagonal, std::size_t stride, std::size_t length,
                            std::size_t columns, double beta) {
    if (std::fegetround() == FE_TONEAREST)
        apply_grouped(diagonal, stride, length, columns, beta);
    else
        apply_directed(diagonal, stride, length, columns, beta);
}

namespace {

// jdplus.toolkit.base.api.math.Constants.
constexpr double kEpsilon = 1.1102230246251565e-16;   // getEpsilon()
constexpr double kSafeMin = 2.2250738585072014e-308;  // getSafeMin()
constexpr double kMinValue = 4.9406564584124654e-324; // Double.MIN_VALUE
constexpr double kLogTwoPi = 1.8378770664093453;      // Constants.LOGTWOPI
constexpr double kLog2 = 0.6931471805599453;          // DeterminantalTerm.LOG2
// Coefficients.getUsedCoefficients tolerance behind Polynomial.ofInternal.
constexpr double kTrimTol = 1e-9;
// The steady-state scan bound in KalmanFilter.calcC/sfilter.
constexpr double kSteadyTol = 1e-15;
// LULinearSystemSolver2(1e-13) singularity bound and the
// ConcentratedLikelihoodComputer rcond handed to QRLeastSquaresSolver.
constexpr double kLUEps = 1e-13;
constexpr double kRcond = 1e-12;

// Polynomial.ofInternal: Coefficients.getUsedCoefficients(c, 1e-9) strips
// trailing entries while !(|c| > 1e-9); the dcmpg guard treats a NaN trailing
// coefficient as stripped.
void trim_used(std::vector<double>& c) {
    while (!c.empty() && !(std::abs(c.back()) > kTrimTol)) {
        c.pop_back();
    }
}

double poly_get(const std::vector<double>& c, std::size_t i) {
    return i < c.size() ? c[i] : 0.0;
}

// Polynomial.isIdentity: a single 1.0 coefficient; Polynomial.isZero: a
// single 0.0 coefficient.
bool poly_is_one(const std::vector<double>& c) {
    return c.size() == 1 && c[0] == 1.0; // dcmpl ifne: NaN is not the identity
}
bool poly_is_zero(const std::vector<double>& c) {
    return c.size() == 1 && c[0] == 0.0;
}

// internal.toolkit...Polynomials.times: skip zero operands, out[i + j] +=
// a[i] * b[j] with i ascending outside; the zero-element skips (dcmpl ifeq)
// keep untouched products out of the accumulator, preserving signed zeros.
std::vector<double> poly_times(const std::vector<double>& a, const std::vector<double>& b) {
    if (poly_is_zero(a) || poly_is_zero(b)) {
        return {0.0};
    }
    if (poly_is_one(b)) {
        return a;
    }
    if (poly_is_one(a)) {
        return b;
    }
    std::vector<double> out(a.size() + b.size() - 1, 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i] == 0.0) {
            continue;
        }
        for (std::size_t j = 0; j < b.size(); ++j) {
            if (b[j] == 0.0) {
                continue;
            }
            out[i + j] += a[i] * b[j];
        }
    }
    return out;
}

// The pinned JVM evaluates the estimation machine with the default floating
// point environment: flush-to-zero and denormals-are-zero are clear. BLAS
// back ends leave those MXCSR bits set (and the C library's exp and log set
// flush-to-zero themselves), which changes results by an ulp whenever a
// denormal appears in an intermediate scaling sequence. The machine therefore
// restores the default environment for the duration of an evaluation and puts
// the caller's state back afterwards. The instruction encoding matches the
// 32-bit MXCSR operand of ldmxcsr and stmxcsr; x86-64 always assembles it.
namespace {

#if defined(__x86_64__) || defined(__i386__)
inline unsigned mxcsr_get() {
    unsigned value = 0;
    asm volatile("stmxcsr %0" : "=m"(value));
    return value;
}
inline void mxcsr_set(unsigned value) { asm volatile("ldmxcsr %0" :: "m"(value)); }

class default_fp_environment {
    unsigned saved_ = 0;

public:
    default_fp_environment() {
        saved_ = mxcsr_get();
        // Bit 6 (0x40, flush-to-zero) and bit 1 (0x2, denormals-are-zero)
        // cleared; every other control bit is left as the caller set it.
        mxcsr_set(saved_ & ~0x42u);
    }
    ~default_fp_environment() { mxcsr_set(saved_); }
    default_fp_environment(const default_fp_environment&) = delete;
    default_fp_environment& operator=(const default_fp_environment&) = delete;
};
#else
// On other architectures the denormal mode is not observable through MXCSR;
// the JVM semantics hold to the extent the platform provides them.
class default_fp_environment {};
#endif

} // namespace

// Polynomial.factor(coef, s): [1, -coef * B^s]; coef == 0 gives ONE. The
// result goes through ofInternal (trailing trim).
std::vector<double> poly_factor(double coef, int s) {
    if (coef == 0.0) { // dcmpl ifne: NaN factors
        return {1.0};
    }
    std::vector<double> c(static_cast<std::size_t>(s) + 1, 0.0);
    c[0] = 1.0;
    c[static_cast<std::size_t>(s)] = -coef;
    trim_used(c);
    return c;
}

// RationalFunction.of(num, den).coefficients(k): the power-series quotient
// coefficients [0..k). The first prepare(n) call with n = k - 1 sizes the
// cache at max(n, maxdeg) or ((n - 1) / 32 + 1) * 32 entries (Java integer
// division) before the literal recurrence.
std::vector<double> rf_coefficients(const std::vector<double>& num, const std::vector<double>& den,
    std::size_t k) {
    if (k == 0) {
        return {};
    }
    const std::size_t dendeg = den.size() - 1;
    const std::size_t maxdeg = std::max(num.size() - 1, dendeg);
    std::size_t n = k - 1;
    if (n < maxdeg) {
        n = maxdeg;
    } else {
        n = static_cast<std::size_t>(
                (static_cast<std::int64_t>(n) - 1) / 32 + 1) * 32; // Java / truncates
    }
    std::vector<double> c(n + 1, 0.0);
    const double d0 = poly_get(den, 0);
    c[0] = poly_get(num, 0) / d0;
    for (std::size_t i = 1; i <= n; ++i) {
        double s = 0.0;
        const std::size_t jmax = std::min(i, dendeg);
        for (std::size_t j = 1; j <= jmax; ++j) {
            s += poly_get(den, j) * c[i - j];
        }
        const double q = poly_get(num, i); // 0 beyond the numerator degree
        c[i] = (q - s) / d0;
    }
    c.resize(std::min(k, c.size()));
    return c;
}

// LULinearSystemSolver2.solve(A, b) with the pinned column bookkeeping: the
// m x (m + 1) workspace is the column-major storage of A followed by b, the
// pivot search at step k scans row k over the unassigned columns (storage
// index k + m * col), and the solution of column col is written from row
// ip[col] of the augmented block. False mirrors the pinned MatrixException.
bool lu_solve(const std::vector<double>& a, std::size_t m, const double* b, double* sol) {
    const std::size_t nn = m + 1;
    std::vector<double> ab(m * nn, 0.0);
    for (std::size_t i = 0; i < m * m; ++i) {
        ab[i] = a[i];
    }
    for (std::size_t i = 0; i < m; ++i) {
        ab[m * m + i] = b[i];
    }
    std::vector<int> ip(nn, -1);
    for (std::size_t k = 0; k < m; ++k) {
        double max = kMinValue;
        std::int64_t imax = -1;
        for (std::size_t r = 0; r < m; ++r) {
            if (ip[r] != -1) {
                continue;
            }
            const double v = std::abs(ab[k + r * m]);
            if (v > max) { // dcmpl ifle: NaN never wins
                imax = static_cast<std::int64_t>(r);
                max = v;
            }
        }
        if (imax < 0) {
            return false;
        }
        ip[static_cast<std::size_t>(imax)] = static_cast<int>(k);
        const double piv = ab[k + static_cast<std::size_t>(imax) * m];
        if (std::abs(piv) < kLUEps) { // dcmpg: a NaN pivot passes
            return false;
        }
        const double inv = 1.0 / piv;
        for (std::size_t i = 0; i < m; ++i) { // Gauss-Jordan: all other rows
            if (i == k) {
                continue;
            }
            const double u = ab[static_cast<std::size_t>(imax) * m + i];
            if (u == 0.0) { // dcmpl ifeq: a NaN factor eliminates
                continue;
            }
            const double f = inv * u;
            for (std::size_t col = 0; col < nn; ++col) {
                if (ip[col] == -1) {
                    ab[col * m + i] -= f * ab[col * m + k];
                }
            }
        }
        for (std::size_t col = 0; col < nn; ++col) {
            if (ip[col] == -1) {
                ab[col * m + k] *= inv;
            }
        }
    }
    for (std::size_t col = 0; col < m; ++col) {
        if (ip[col] != -1) {
            sol[col] = ab[static_cast<std::size_t>(ip[col]) + m * m];
        }
    }
    return true;
}

// AutoCovarianceFunction.ac: the sma (ardeg == 0) and defaultComputer
// branches, then the 36-aligned prepare growth and values(nb) copy that the
// KalmanFilter consumes. nullopt mirrors "acgf of non stationary model".
std::optional<std::vector<double>> acf_values(    const std::vector<double>& ar, const std::vector<double>& ma, std::size_t nb_want) {    const std::size_t ardeg = ar.size() - 1;
    std::vector<double> ac;
    if (ardeg == 0) {
        // SymmetricFilter.convolutionOf(BackFilter(ma), 1): c[k] accumulates
        // w[u] * w[u + k] in the pinned u-major sweep over the REVERSED ma
        // coefficients (BackFilter.weightsToArray), i.e. descending in the
        // ma index; ivar enters as 1.
        const std::vector<double> w(ma.rbegin(), ma.rend());
        std::vector<double> c(w.size(), 0.0);
        for (std::size_t u = 0; u < w.size(); ++u) {
            for (std::size_t v = u; v < w.size(); ++v) {
                c[v - u] += w[u] * w[v];
            }
        }
        // SymmetricFilter.convolutionOf finishes with Polynomial.ofInternal.
        // Trim the autocovariance polynomial here, not the MA product. A
        // small final cross-term can still affect earlier lags and alter
        // numerical derivatives at a zero AR/MA restart.
        trim_used(c);
        ac = std::move(c);
    } else {
        const std::size_t madeg = ma.size() - 1;
        std::size_t nb = nb_want;
        const std::size_t m6 = std::max(ardeg, madeg) + 1;
        if (nb < m6) {
            nb = m6;
        }
        ac.assign(nb + 1, 0.0);
        const auto psi = rf_coefficients(ma, ar, madeg + 1);
        for (std::size_t i = 0; i <= madeg; ++i) {
            double s = 0.0;
            for (std::size_t j = i; j <= madeg; ++j) {
                s += poly_get(ma, j) * psi[j - i];
            }
            ac[i] = s;
        }
        std::vector<double> a(m6 * m6, 0.0); // column-major
        for (std::size_t i = 0; i < m6; ++i) {
            for (std::size_t j = 0; j <= ardeg; ++j) {
                const double c = poly_get(ar, j);
                if (c != 0.0) {
                    const std::size_t col = i >= j ? i - j : j - i;
                    a[col * m6 + i] += c;
                }
            }
        }
        std::vector<double> sol(m6, 0.0);
        if (!lu_solve(a, m6, ac.data(), sol.data())) {
            return std::nullopt;
        }
        for (std::size_t i = 0; i < m6; ++i) {
            ac[i] = sol[i];
        }
        for (std::size_t i = m6; i <= nb; ++i) {
            double s = 0.0;
            for (std::size_t j = 1; j <= ardeg; ++j) {
                s += poly_get(ar, j) * ac[i - j];
            }
            ac[i] = -s;
        }
        return std::optional<std::vector<double>>(std::move(ac));
    }
    // The sma branch: prepare() grows the cache to the 36-aligned length and
    // the outer ac() loop extends it to that length with the AR recursion
    // (ardeg == 0 here, so every extended entry is -0.0).
    std::size_t nb = nb_want;
    if (nb == 0) {
        nb = 36;
    } else if (const std::size_t rem = nb % 36; rem != 0) {
        nb = nb + 36 - rem;
    }
    if (ac.size() <= nb) {
        const std::size_t old = ac.size();
        ac.resize(nb + 1);
        for (std::size_t i = old; i <= nb; ++i) {
            double s = 0.0;
            for (std::size_t j = 1; j <= ardeg; ++j) {
                s += poly_get(ar, j) * ac[i - j];
            }
            ac[i] = -s;
        }
    }
    ac.resize(std::min(nb_want, ac.size()));
    return std::optional<std::vector<double>>(std::move(ac));
}

// DeterminantalTerm: the scaled detman / detcar accumulator. The JVM throws
// EcoException on a non-finite or non-positive variance; callers catch that
// through std::-domain failure via the returned flag.
struct det_term {
    double detman = 1.0;
    double detcar = 0.0;
    bool failed = false;

    void add(double x) {
        if (!std::isfinite(x) || failed) {
            failed = true; // "Invalid variance"
            return;
        }
        if (!(x > 0.0)) { // dcmpg ifgt: NaN throws, already caught
            failed = true; // "Negative variance"
            return;
        }
        detman *= x;
        while (detman >= 1.0) {
            detman *= 0.0625;
            detcar += 4.0;
        }
        if (detman != 0.0) {
            while (detman <= 0.0625) {
                detman *= 16.0;
                detcar -= 4.0;
            }
        }
    }

    double log_determinant() const {
        // DeterminantalTerm.getLogDeterminant: Math.log(detman) + detcar*LOG2.
        return fdlibm_log(detman) + detcar * kLog2;
    }
};

// internal KalmanFilter over the pinned stationary model. prepare() runs tx
// and, for the multi-use (design present) machine, calcC; sfilter runs the
// design-free machine and re-derives the state pair like the JVM.
struct kalman {
    bool multi_use = false;
    std::vector<double> phi; // getAr() coefficients, raw JVM signs
    std::vector<double> c0;  // the acf window, tx-transformed in place
    std::vector<double> C;   // calcC state rows (multi-use only)
    std::vector<double> s;   // innovation standard deviations
    std::vector<double> cc;  // calcC scratch
    double var = 1.0;
    double h0 = 0.0;
    double ldet = std::numeric_limits<double>::quiet_NaN();
    std::size_t dim = 0;
    std::size_t n = 0;
    std::size_t steady_pos = 0;
    bool failed = false; // "invalid ARIMA" / det_term failure

    // KalmanFilter.tlast(w) = -sum_{j=1}^{|phi|-1} phi[j] * w[dim - j], the
    // dsub chain from +0.0.
    double tlast(const double* w) const {
        double s = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            s -= phi[j] * w[dim - j];
        }
        return s;
    }

    void prepare(std::vector<double> arfull, std::vector<double> acf, std::size_t n_,
        std::size_t dim_) {
        failed = false;
        phi = std::move(arfull);
        dim = dim_;
        n = n_;
        c0 = std::move(acf);
        h0 = c0[0];
        // tx(): the last entry becomes the -sum chain over the original
        // window, then the window shifts left.
        double last = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            last -= phi[j] * c0[dim - j];
        }
        for (std::size_t j = 1; j < dim; ++j) {
            c0[j - 1] = c0[j];
        }
        c0[dim - 1] = last;
        if (multi_use) {
            calc_c();
        }
    }

    void calc_c() {
        cc = c0;
        // Whitening reuses the last row once the variance reaches steady
        // state. Reserve room for the full sequence but populate only rows
        // that can be read by mfilter.
        C.reserve(dim * n);
        C.assign(c0.begin(), c0.end());
        s.assign(n, 0.0);
        double h = h0;
        det_term dterm;
        steady_pos = n - 1;
        const std::size_t kmax = dim - 1;
        std::size_t rowbase = 0;
        std::size_t nextbase = dim;
        for (std::size_t i = 0; i < n; ++i) {
            if (std::isnan(h) || h < 0.0) { // dcmpg ifge: NaN threw earlier
                failed = true;
                return;
            }
            dterm.add(h);
            s[i] = std::sqrt(h);
            if (i < steady_pos) {
                C.resize(nextbase + dim);
                const double c_0 = cc[0];
                const double r = c_0 / h;
                const double tl = tlast(cc.data());
                const double last_c = C[rowbase + kmax];
                for (std::size_t j = 0; j < kmax; ++j) {
                    const double nxt = cc[j + 1];
                    if (r != 0.0) { // dcmpl ifeq: a NaN r eliminates
                        cc[j] = nxt - C[rowbase + j] * r;
                        C[nextbase + j] = C[rowbase + j] - r * nxt;
                    } else {
                        cc[j] = nxt;
                        C[nextbase + j] = C[rowbase + j];
                    }
                }
                cc[kmax] = tl - r * last_c;
                C[nextbase + kmax] = C[rowbase + kmax] - r * tl;
                h = h - c_0 * r;
                if (h < var) { // dcmpg: a NaN h keeps NaN
                    h = var;
                }
                std::size_t j = 0;
                for (; j < dim; ++j) {
                    if (std::abs(cc[j]) > kSteadyTol) { // dcmpl ifle: NaN keeps
                        // scanning, matching the pinned loop
                        break;
                    }
                }
                if (j == dim) {
                    steady_pos = i + 1;
                }
            }
            rowbase = nextbase;
            nextbase += dim;
        }
        if (dterm.failed) {
            failed = true;
            return;
        }
        ldet = dterm.log_determinant();
    }

    // sfilter: the design-free filter with the (cc, cc2) state pair; sets
    // ldet from its own DeterminantalTerm run, exactly like the JVM.
    template <bool profile_only = false>
    std::optional<std::vector<double>> sfilter(const std::vector<double>& y, double* ssq = nullptr) {
        det_term dterm;
        std::vector<double> cc = c0;
        std::vector<double> cc2 = cc;
        double h = h0;
        double root = 0.0;
        std::vector<double> w(dim, 0.0);
        std::vector<double> out;
        if constexpr (!profile_only) out.resize(n);
        steady_pos = n - 1;
        const std::size_t kmax = dim - 1;
        for (std::size_t i = 0; i < n; ++i) {
            if (std::isnan(h) || h < 0.0) {
                failed = true;
                return std::nullopt;
            }
            // A unit innovation variance leaves the normalized determinant
            // and the innovation unchanged. The scalar objective needs no
            // residual vector, and the root is constant after steady_pos.
            const bool unit_variance = profile_only && h == 1.0;
            if (!unit_variance) dterm.add(h);
            if (dterm.failed) {
                failed = true;
                return std::nullopt;
            }
            if (!profile_only || i <= steady_pos) root = std::sqrt(h);
            const double innov = y[i] - w[0];
            const double standardized = unit_variance ? innov : innov / root;
            if constexpr (profile_only) {
                if (!std::isfinite(standardized)) return std::nullopt;
                *ssq += standardized * standardized;
            } else {
                out[i] = standardized;
            }
            const double tl = tlast(w.data());
            if (innov != 0.0) { // dcmpl ifeq: a NaN innovation updates
                const double r = unit_variance ? innov : innov / h;
                for (std::size_t j = 0; j < kmax; ++j) {
                    w[j] = w[j + 1] + cc[j] * r;
                }
                w[kmax] = tl + cc[kmax] * r;
            } else {
                for (std::size_t j = 0; j < kmax; ++j) {
                    w[j] = w[j + 1];
                }
                w[kmax] = tl;
            }
            if (i < steady_pos) {
                const double c_0 = cc2[0];
                const double r2 = c_0 / h;
                const double tl2 = tlast(cc2.data());
                const double last_c = cc[kmax];
                for (std::size_t j = 0; j < kmax; ++j) {
                    const double nxt = cc2[j + 1];
                    if (r2 != 0.0) {
                        cc2[j] = nxt - cc[j] * r2;
                        cc[j] = cc[j] - r2 * nxt;
                    } else {
                        cc2[j] = nxt;
                    }
                }
                cc2[kmax] = tl2 - r2 * last_c;
                cc[kmax] = cc[kmax] - r2 * tl2;
                h = h - c_0 * r2;
                if (h < var) {
                    h = var;
                }
                std::size_t j = 0;
                for (; j < dim; ++j) {
                    if (std::abs(cc2[j]) > kSteadyTol) {
                        break;
                    }
                }
                if (j == dim) {
                    steady_pos = i + 1;
                }
            }
        }
        if (dterm.failed) {
            failed = true;
            return std::nullopt;
        }
        ldet = dterm.log_determinant();
        return std::optional<std::vector<double>>(std::move(out));
    }

    // A fixed amount of stack storage covers the common monthly models.
    static constexpr std::size_t max_grouped_dim = 16;

    // Apply the same Kalman recursion to four columns. The state is indexed
    // by lag first so consecutive elements belong to independent recursions.
    // Preserve the two divisions, the tlast subtraction order, and the
    // shift without a multiply/add for a zero innovation in each column.
    void mfilter_four(const std::vector<double>* in, std::vector<double>* out) const {
        // Common monthly models use fixed-size state panels. The generic
        // kernel handles the remaining shapes without padding the input.
        // A monthly product AR(1) x SAR(1) has only three active lags.
        if (dim == 15 && phi.size() == 14 &&
            std::all_of(phi.begin() + 2, phi.begin() + 12, [](double x) { return x == 0.; }))
            return filter_panel<15, 13>(in, out);
        if (dim == 15 && phi.size() == 2) return filter_panel<15, 1>(in, out);
        if (dim == 14 && phi.size() == 4) return filter_panel<14, 3>(in, out);
        if (dim == 14 && phi.size() == 1) return filter_panel<14, 0>(in, out);
        filter_panel<0, 0>(in, out);
    }

    template <std::size_t Rows, std::size_t Order>
    void filter_panel(const std::vector<double>* in, std::vector<double>* out) const {
        const std::size_t rows = Rows ? Rows : dim;
        const std::size_t terms = Rows ? Order + 1 : phi.size();
        using Row = std::array<double, 4>;
        // The extra row holds tlast so the shift has no special final step.
        Row state[(Rows ? Rows : max_grouped_dim) + 1]{};
        for (std::size_t a = 0; a < 4; ++a) out[a].resize(n);

        // Under round-to-nearest a lane that has not started yet stays at
        // +0 throughout the state, and subtracting +0 preserves either sign
        // of a leading zero. Skip the prefix common to the entire group.
        std::size_t i = 0;
        for (; i < n; ++i) {
            if (in[0][i] != 0.0 || in[1][i] != 0.0 || in[2][i] != 0.0 || in[3][i] != 0.0)
                break;
            for (std::size_t a = 0; a < 4; ++a) out[a][i] = in[a][i];
        }
        std::size_t crow = std::min(i, steady_pos) * rows;
        for (; i < n; ++i) {
            const double si = s[i];
            Row r, k, last{};
            for (std::size_t a = 0; a < 4; ++a) {
                r[a] = (in[a][i] - state[0][a]) / si;
                out[a][i] = r[a];
                k[a] = r[a] / si;
            }
            if constexpr (Rows == 15 && Order == 13) {
                for (std::size_t j : {1u, 12u, 13u})
                    for (std::size_t a = 0; a < 4; ++a)
                        last[a] -= phi[j] * state[rows - j][a];
            } else {
                for (std::size_t j = 1; j < terms; ++j) {
                    for (std::size_t a = 0; a < 4; ++a)
                        last[a] -= phi[j] * state[rows - j][a];
                }
            }
            state[rows] = last;
            if (r[0] != 0.0 && r[1] != 0.0 && r[2] != 0.0 && r[3] != 0.0) {
                for (std::size_t j = 0; j < rows; ++j) {
                    for (std::size_t a = 0; a < 4; ++a)
                        state[j][a] = state[j + 1][a] + C[crow + j] * k[a];
                }
            } else {
                for (std::size_t j = 0; j < rows; ++j) {
                    const Row& next = state[j + 1];
                    for (std::size_t a = 0; a < 4; ++a)
                        state[j][a] = r[a] == 0.0 ? next[a] : next[a] + C[crow + j] * k[a];
                }
            }
            if (i < steady_pos) crow += rows;
        }
        if constexpr (Rows == 15 && Order == 13) {
            // Skipping zero coefficients is exact for finite states under
            // round-to-nearest. A nonfinite value shifts to lag zero and
            // then propagates through the innovation. Replay the full dot
            // products in that case, since zero times infinity gives NaN.
            for (std::size_t j = 0; j < rows; ++j)
                for (double value : state[j])
                    if (!std::isfinite(value)) return filter_panel<0, 0>(in, out);
        }
    }

    // mfilter: the multi-use whitening with the pinned sticky "seen a
    // non-zero response" flag.
    std::vector<double> mfilter(const std::vector<double>& y) const {
        std::vector<double> state;
        std::vector<double> out;
        mfilter(y, state, out);
        return out;
    }

    void mfilter(const std::vector<double>& y, std::vector<double>& w,
                 std::vector<double>& out) const {
        w.assign(dim, 0.0);
        out.resize(n);
        // Before the first nonzero value, the state remains zero. Every
        // innovation variance is finite and positive after calc_c succeeds,
        // so copying those zeros preserves their sign and skips division.
        std::size_t i = 0;
        for (; i < n && y[i] == 0.0; ++i) out[i] = y[i];

        const std::size_t kmax = dim - 1;
        std::size_t crow = std::min(i, steady_pos) * dim;
        for (; i < n; ++i) {
            const double si = s[i];
            const double r = (y[i] - w[0]) / si;
            out[i] = r;
            const double tl = tlast(w.data());
            if (r != 0.0) {
                const double k = r / si;
                for (std::size_t j = 0; j < kmax; ++j) {
                    w[j] = w[j + 1] + C[crow + j] * k;
                }
                w[kmax] = tl + C[crow + kmax] * k;
            } else {
                for (std::size_t j = 0; j < kmax; ++j) {
                    w[j] = w[j + 1];
                }
                w[kmax] = tl;
            }
            if (i < steady_pos) crow += dim;
        }
    }
};

// HouseholderWithPivoting over a single column: the fixed-block branch
// (nfixed = 1) and the dqrdc2 branch (nfixed = 0) both run exactly one
// Reflector.larfg over the whole column, so they produce identical storage;
// only the pivot differs (null vs [0]), which the least-squares tail treats
// identically for a single column.
struct hwp_1col {
    std::vector<double> v; // v[0] is the R diagonal, v[1..] the reflector
    double beta = 0.0;

    explicit hwp_1col(const std::vector<double>& col) : v(col) {
        const std::size_t m = v.size();
        const double s0 = kSafeMin / kEpsilon;
        double alpha = v[0];
        double norm = pinned_data_norm2(v.data(), m);
        int count = 0;
        if (norm != 0.0 && std::isless(norm, s0)) { // dcmpg ifge: NaN skips
            while (true) {
                const double sc = 1.0 / s0;
                for (std::size_t t = 1; t < m; ++t) {
                    v[t] *= sc;
                }
                alpha *= sc;
                norm *= sc;
                if (!std::isless(norm, s0)) { // dcmpg ifge: NaN recomputes
                    norm = pinned_data_norm2(v.data(), m);
                    break;
                }
                ++count;
                if (count >= 4) {
                    norm = pinned_data_norm2(v.data(), m);
                    break;
                }
            }
        }
        if (std::isless(alpha, 0.0)) { // dcmpg ifge: NaN keeps the sign
            norm = -norm;
        }
        for (int t = 0; t < count; ++t) {
            norm *= s0;
        }
        beta = norm == 0.0 ? 0.0 : norm / (norm + alpha);
        for (std::size_t t = 1; t < m; ++t) {
            v[t] /= norm; // the stored reflector tail; the pivot is implicit 1
        }
        v[0] = -norm; // Reflector.alpha, the rawR() diagonal after decompose
    }
};

// QRDecomposition.applyQt on the (single-reflector) whitened right-hand
// side, then UpperTriangularMatrix.rank / solveUx with the pinned rcond:
// fastRank counts |R(j,j)| > rcond and a NaN diagonal does not count (the
// lambda$fastRank$1 dcmpl returns false for NaN).
struct ls_solution {
    int rank = 0;
    double bb = 0.0;
    std::vector<double> e;
    double ssq_err = 0.0;
    bool singular = false;
};

ls_solution least_squares(const hwp_1col& hwp, const std::vector<double>& w,
    double rcond = kRcond) {
    ls_solution out;
    const double r00 = hwp.v[0];
    if (std::isgreaterequal(std::abs(r00), rcond)) { // NaN does not count
        out.rank = 1;
    }
    std::vector<double> b = w;
    const std::size_t m = b.size();
    if (hwp.beta != 0.0) { // dcmpl ifeq: a NaN beta still applies
        double t = b[0] / hwp.beta;
        for (std::size_t i = 1; i < m; ++i) {
            t += b[i] * hwp.v[i];
        }
        if (t != 0.0) {
            b[0] -= t;
            const double c = -t * hwp.beta;
            for (std::size_t i = 1; i < m; ++i) {
                b[i] += c * hwp.v[i];
            }
        }
    }
    if (out.rank == 1) {
        if (r00 == 0.0) { // the pinned m_err_sing mirror
            out.singular = true;
            return out;
        }
        out.bb = b[0] / r00;
    }
    // DataBlock.ssq: ascending, skipping the non-finite coordinates.
    double acc = 0.0;
    for (std::size_t i = static_cast<std::size_t>(out.rank); i < m; ++i) {
        if (std::isfinite(b[i])) {
            acc += b[i] * b[i];
        }
    }
    out.e.assign(b.begin() + out.rank, b.end());
    out.ssq_err = acc;
    return out;
}

// DataPointer.fastNorm2: sqrt of the plain ssq sweep (RPointer.ssq has no
// scaling, no zero skip; a NaN coordinate propagates through the sum).
double data_fast_norm2(const double* p, std::size_t n) {
    double acc = 0.0;
    for (std::size_t t = 0; t < n; ++t) {
        const double v = p[t];
        acc += v * v;
    }
    return std::sqrt(acc);
}

#ifdef KALOS_SSQ_VECTOR2
// A regressor and the response may share a tile, but only design columns
// participate in the norm estimates. Keep the existing row stride with
// space for the response and padding. Only one padding lane is now read.
constexpr std::size_t kMaxPackedColumns = 64;
constexpr std::size_t kPanelExtra = 4;

// Same scaled sum as pinned_data_norm2. When four entries cannot increase
// the scale, divide and square them together, then add in original order.
double packed_norm(const double* x, std::size_t len) {
    double scale = 0.0, ssq = 1.0;
    for (std::size_t i = 0; i < len; ++i) {
        if (scale > 0.0 && i + 4 <= len) {
            Double2 a{std::abs(x[i]), std::abs(x[i + 1])};
            Double2 b{std::abs(x[i + 2]), std::abs(x[i + 3])};
            const auto stable = (a <= scale) & (b <= scale);
            if (stable[0] && stable[1]) {
                a /= scale;
                b /= scale;
                a *= a;
                b *= b;
                ssq += a[0];
                ssq += a[1];
                ssq += b[0];
                ssq += b[1];
                i += 3;
                continue;
            }
        }
        const double a = std::abs(x[i]);
        if (a == 0.0) continue;
        if (scale < a) {
            const double r = scale / a;
            ssq = 1.0 + ssq * r * r;
            scale = a;
        } else {
            const double r = a / scale;
            ssq += r * r;
        }
    }
    return scale * std::sqrt(ssq);
}

// Finish the preceding rank-one update while loading each row for the
// current dot products. The starting column can be odd, so use memcpy
// for unaligned vector loads and stores. Each lane is a separate column.
template <std::size_t Width>
void update_and_project(double* rows, std::size_t stride, std::size_t len,
                        const double* previous, const double* factor,
                        const double* v, double beta, double* sums) {
    Double2 acc[Width / 2], scale[Width / 2];
    std::memcpy(scale, factor, sizeof(scale));
    for (std::size_t j = 0; j < Width / 2; ++j) {
        Double2 x;
        std::memcpy(&x, rows + 2 * j, sizeof(x));
        x += scale[j] * previous[0];
        std::memcpy(rows + 2 * j, &x, sizeof(x));
        acc[j] = x / beta;
    }
    for (std::size_t i = 1; i < len; ++i) {
        double* row = rows + i * stride;
        for (std::size_t j = 0; j < Width / 2; ++j) {
            Double2 x;
            std::memcpy(&x, row + 2 * j, sizeof(x));
            x += scale[j] * previous[i];
            std::memcpy(row + 2 * j, &x, sizeof(x));
            acc[j] += x * v[i];
        }
    }
    std::memcpy(sums, acc, sizeof(acc));
}

// The current top row is needed immediately for pivot selection. Keep the
// remaining rows one update behind until the next reflector consumes them.
struct PackedUpdate {
    double coefficients[kMaxPackedColumns + kPanelExtra] = {};
    bool pending = false;

    bool apply(double* rows, std::size_t stride, std::size_t len, std::size_t width,
               std::size_t first, const double* previous, const double* v, double beta) {
        double* factor = coefficients + first;
        if (beta == 0.0) {
            if (pending) {
                for (std::size_t i = 0; i < len; ++i)
                    for (std::size_t j = 0; j < width; ++j)
                        rows[i * stride + j] += factor[j] * previous[i];
            }
            pending = false;
            return true;
        }

        double sums[kMaxPackedColumns + kPanelExtra];
        if (pending) {
            std::size_t j = 0;
            for (; width - j > 20; j += 12)
                update_and_project<12>(rows + j, stride, len, previous, factor + j, v, beta, sums + j);
            // Round the final 1 to 20 columns up to the next even width.
            double* tail = rows + j;
            const double* c = factor + j;
            double* out = sums + j;
            switch ((width - j + 1) / 2) {
            case 1: update_and_project<2>(tail, stride, len, previous, c, v, beta, out); break;
            case 2: update_and_project<4>(tail, stride, len, previous, c, v, beta, out); break;
            case 3: update_and_project<6>(tail, stride, len, previous, c, v, beta, out); break;
            case 4: update_and_project<8>(tail, stride, len, previous, c, v, beta, out); break;
            case 5: update_and_project<10>(tail, stride, len, previous, c, v, beta, out); break;
            case 6: update_and_project<12>(tail, stride, len, previous, c, v, beta, out); break;
            case 7: update_and_project<14>(tail, stride, len, previous, c, v, beta, out); break;
            case 8: update_and_project<16>(tail, stride, len, previous, c, v, beta, out); break;
            case 9: update_and_project<18>(tail, stride, len, previous, c, v, beta, out); break;
            default: update_and_project<20>(tail, stride, len, previous, c, v, beta, out); break;
            }
        } else {
            for (std::size_t j = 0; j < width; ++j) sums[j] = rows[j] / beta;
            for (std::size_t i = 1; i < len; ++i)
                for (std::size_t j = 0; j < width; ++j)
                    sums[j] += rows[i * stride + j] * v[i];
        }

        pending = true;
        for (std::size_t j = 0; j < width; ++j) {
            if (!std::isfinite(sums[j])) return false;
            if (sums[j] == 0.0) {
                pending = false;
                continue;
            }
            rows[j] -= sums[j];
            factor[j] = -sums[j] * beta;
        }
        // A zero projection leaves its column untouched, even its signed
        // zeros. Finish the active columns now to avoid a mask in every tile.
        if (!pending) {
            for (std::size_t i = 1; i < len; ++i)
                for (std::size_t j = 0; j < width; ++j)
                    if (sums[j] != 0.0) rows[i * stride + j] += factor[j] * v[i];
        }
        return true;
    }
};
#endif

// HouseholderWithPivoting over a general m x n column-major design, the
// multi-column sibling of hwp_1col (item 23-B): the fixed-column block runs
// Reflector.larfg plus lapply over the trailing window, the dqrdc2 branch
// adds the LINPACK norm bookkeeping, the pivot search (a dcmpl compare, a NaN
// candidate loses), the column/pivot swap and the norm update with the
// sqrt(epsilon) dcmpg split. pivot stays empty exactly when the JVM leaves
// the pivot null (nfixed == n), which least_squares_n honors for the b
// scatter.
struct hwp_n {
    std::vector<double> qr;
    std::size_t m = 0;
    std::size_t n = 0;
    std::size_t nfixed = 0;
    std::vector<double> beta;
    std::vector<int> pivot; // empty mirrors the null pivot
    std::vector<double> vnrm;
    std::vector<double> anrm;

    // Reflector.larfg over (xstart, len): rewrites the storage tail into the
    // reflector and the entry into 1 + x0 / norm; hands back alpha = -norm.
    double larfg(std::size_t xstart, std::size_t len) {
        return larfg(xstart, len, pinned_data_norm2(qr.data() + xstart, len));
    }

    double larfg(std::size_t xstart, std::size_t len, double norm) {
        double x0 = qr[xstart];
        const double s0 = kSafeMin / kEpsilon;
        int count = 0;
        if (norm != 0.0 && std::isless(norm, s0)) { // dcmpg ifge: NaN skips
            while (true) {
                const double sc = 1.0 / s0;
                for (std::size_t t = 1; t < len; ++t) {
                    qr[xstart + t] *= sc;
                }
                x0 *= sc;
                norm *= sc;
                if (!std::isless(norm, s0)) { // dcmpg ifge: NaN recomputes
                    norm = pinned_data_norm2(qr.data() + xstart, len);
                    break;
                }
                ++count;
                if (count >= 4) {
                    norm = pinned_data_norm2(qr.data() + xstart, len);
                    break;
                }
            }
        }
        if (std::isless(x0, 0.0)) { // dcmpg ifge: NaN keeps the sign
            norm = -norm;
        }
        for (int t = 0; t < count; ++t) {
            norm *= s0;
        }
        const double b = norm == 0.0 ? 0.0 : norm / (norm + x0);
        beta[xstart / (m + 1)] = b;
        for (std::size_t t = 1; t < len; ++t) {
            qr[xstart + t] /= norm;
        }
        qr[xstart] = 1.0 + x0 / norm;
        return -norm;
    }

    // With round-to-nearest, transform the response at index n with
    // every reflector, including the last one.
    void lapply(std::size_t k, std::size_t len, bool grouped) {
        double* v = qr.data() + k * (m + 1);
        if (grouped) {
            apply_grouped(v, m, len, n - k, beta[k]);
        } else if (n - k > 1) {
            apply_directed(v, m, len, n - k - 1, beta[k]);
        }
    }

#ifdef KALOS_SSQ_VECTOR2
    std::vector<double> panel;

    // Pack the active columns by row and form the same initial fastNorm2
    // sums. Only the working copy is transposed. Each selected column goes
    // back to its normal column-major QR slot before larfg.
    bool decompose_packed(const std::vector<std::vector<double>>& xcols,
                          const std::vector<double>& y) {
        const std::size_t stride = n + kPanelExtra + (n % 2);
        if (m > panel.max_size() / stride) return false;
        panel.resize(m * stride);
        beta.resize(n);
        pivot.resize(n);
        anrm.assign(n, 0.0);
        vnrm.resize(n);
        std::size_t col = 0;
        for (; col + 8 <= n; col += 8) {
            double sums[8] = {};
            for (std::size_t i = 0; i < m; ++i) {
                for (std::size_t j = 0; j < 8; ++j) {
                    const double a = xcols[col + j][i];
                    sums[j] += a * a;
                    panel[i * stride + col + j] = a;
                }
            }
            std::copy_n(sums, 8, anrm.data() + col);
        }
        for (std::size_t i = 0; i < m; ++i) {
            double* row = panel.data() + i * stride;
            for (std::size_t j = col; j < n; ++j) {
                const double a = xcols[j][i];
                row[j] = a;
                anrm[j] += a * a;
            }
            if (!std::isfinite(y[i])) return false;
            row[n] = y[i];
            std::fill_n(row + n + 1, kPanelExtra - 1, 0.0);
        }
        for (std::size_t j = 0; j < n; ++j) {
            if (!std::isfinite(anrm[j])) return false;
            vnrm[j] = anrm[j] = std::sqrt(anrm[j]);
            pivot[j] = static_cast<int>(j);
        }

        PackedUpdate update;
        const double safe = std::sqrt(kEpsilon);
        for (std::size_t k = 0; k < n; ++k) {
            std::size_t jp = k;
            for (std::size_t j = k + 1; j < n; ++j)
                if (vnrm[j] > vnrm[jp]) jp = j;

            double* selected = qr.data() + k * m;
            const double* previous = k ? selected - m : nullptr;
            for (std::size_t i = 0; i < m; ++i) {
                double* row = panel.data() + i * stride;
                selected[i] = row[jp];
                row[jp] = row[k];
            }
            if (update.pending)
                for (std::size_t i = k; i < m; ++i)
                    selected[i] += update.coefficients[jp] * previous[i];
            update.coefficients[jp] = update.coefficients[k];
            std::swap(pivot[k], pivot[jp]);
            vnrm[jp] = vnrm[k];
            anrm[jp] = anrm[k];

            const double norm = packed_norm(selected + k, m - k);
            const double alpha = larfg(k * (m + 1), m - k, norm);
            if (!std::isfinite(alpha) || !std::isfinite(beta[k])) return false;
            double* row = panel.data() + k * stride;
            if (!update.apply(row + k + 1, stride, m - k, n - k, k + 1,
                              k ? previous + k : nullptr, selected + k, beta[k])) return false;
            selected[k] = alpha;
            for (std::size_t j = k + 1; j < n; ++j) {
                const double v = vnrm[j];
                if (v == 0.0) continue;
                double q = row[j] / v;
                q = std::max(1.0 - q * q, 0.0);
                const double s = v / anrm[j];
                if (std::islessequal((q * s) * s, safe)) {
                    // A norm refresh needs the corrected entries even
                    // though the working row still holds the old values.
                    double ssq = 0.0;
                    for (std::size_t i = k + 1; i < m; ++i) {
                        double value = panel[i * stride + j];
                        if (update.pending) value += update.coefficients[j] * selected[i];
                        ssq += value * value;
                    }
                    anrm[j] = vnrm[j] = std::sqrt(ssq);
                } else {
                    vnrm[j] = v * std::sqrt(q);
                }
            }
        }

        double* response = qr.data() + n * m;
        for (std::size_t i = 0; i < m; ++i) response[i] = panel[i * stride + n];
        if (update.pending)
            for (std::size_t i = n; i < m; ++i)
                response[i] += update.coefficients[n] * qr[(n - 1) * m + i];
        return true;
    }
#endif

    void decompose(const std::vector<std::vector<double>>& xcols, std::size_t nfixed_,
        const std::vector<double>& y, bool grouped) {
        m = y.size();
        n = xcols.size();
        nfixed = nfixed_;
        // Factor [X | y] in one pass. Only the first n columns take part
        // in pivoting, norm updates and rank tests. Keep y itself intact
        // for the original-order residual calculation after the solve.
        qr.resize(m * (n + 1));
#ifdef KALOS_SSQ_VECTOR2
        // Pack only wide, fully pivoted designs under round-to-nearest.
        // On nonfinite inputs or intermediate overflow, restart from X and y
        // using the original column-major implementation.
        if (grouped && nfixed == 0 && n >= 16 && n <= kMaxPackedColumns && m >= n &&
            decompose_packed(xcols, y)) return;
#endif
        for (std::size_t j = 0; j < n; ++j) {
            std::copy_n(xcols[j].begin(), m, qr.begin() + j * m);
        }
        std::copy_n(y.begin(), m, qr.begin() + n * m);
        beta.assign(n, 0.0);
        std::size_t pos = 0;
        const std::size_t kmax_fixed = std::min(m, nfixed);
        for (std::size_t k = 0; k < kmax_fixed; ++k) {
            const double alpha = larfg(pos, m - k);
            if (beta[k] != 0.0) { // dcmpl ifeq: NaN applies
                lapply(k, m - k, grouped);
            }
            qr[pos] = alpha;
            pos += m + 1;
        }
        if (nfixed == n) {
            pivot.clear();
            return; // the pinned early return leaves the pivot null
        }
        const std::size_t kmax = std::min(m, n);
        vnrm.resize(kmax);
        anrm.resize(kmax);
        pivot.resize(kmax);
        for (std::size_t k = 0; k < kmax; ++k) {
            pivot[k] = static_cast<int>(k);
        }
        // Interleave the initial fastNorm2 sums over the free columns,
        // starting at the first row not handled by the fixed block.
        std::size_t col = nfixed;
        for (; grouped && col + 8 <= kmax; col += 8) {
            double sums[8] = {};
            const double* first = qr.data() + col * m;
            for (std::size_t i = nfixed; i < m; ++i) {
                for (std::size_t j = 0; j < 8; ++j) {
                    const double v = first[j * m + i];
                    sums[j] += v * v;
                }
            }
            for (std::size_t j = 0; j < 8; ++j)
                vnrm[col + j] = anrm[col + j] = std::sqrt(sums[j]);
        }
        for (std::size_t k = col; k < kmax; ++k) {
            // DataPointer.of(qr, nfixed * (m + 1)) advanced by m per free
            // column: the norm runs over ROWS [nfixed, m) of column k.
            const double nv =
                data_fast_norm2(qr.data() + k * m + nfixed, m - nfixed);
            anrm[k] = nv;
            vnrm[k] = nv;
        }
        const double safe = std::sqrt(kEpsilon);
        for (std::size_t k = nfixed; k < kmax; ++k) {
            std::size_t jp = k;
            for (std::size_t j = k + 1; j < kmax; ++j) {
                if (vnrm[j] > vnrm[jp]) { // dcmpl ifle: NaN loses the search
                    jp = j;
                }
            }
            if (jp != k) {
                for (std::size_t i = 0; i < m; ++i) {
                    const double v = qr[k * m + i];
                    qr[k * m + i] = qr[jp * m + i];
                    qr[jp * m + i] = v;
                }
                std::swap(pivot[k], pivot[jp]);
                vnrm[jp] = vnrm[k];
                anrm[jp] = anrm[k];
            }
            const double alpha = larfg(pos, m - k);
            if (beta[k] != 0.0) {
                lapply(k, m - k, grouped);
            }
            qr[pos] = alpha;
            std::size_t p2 = pos + m; // row k of column k + 1
            for (std::size_t j = k + 1; j < kmax; ++j) {
                const double v = vnrm[j];
                if (v != 0.0) { // dcmpl ifeq: a NaN norm updates
                    double q = qr[p2] / v;
                    q = std::max(1.0 - q * q, 0.0); // Java max: NaN wins
                    const double s = v / anrm[j];
                    const double ss = (q * s) * s;
                    if (std::islessequal(ss, safe)) { // dcmpg ifgt: NaN defers
                        const double rn =
                            data_fast_norm2(qr.data() + p2 + 1, m - k - 1);
                        anrm[j] = rn;
                        vnrm[j] = rn;
                    } else {
                        vnrm[j] = v * std::sqrt(q);
                    }
                }
                p2 += m;
            }
            pos += m + 1;
        }
    }

    // QRDecomposition.applyQt over the full reflector chain.
    void apply_qt(double* x) const {
        for (std::size_t k = 0, sp = 0; k < n; ++k, sp += m + 1) {
            if (beta[k] == 0.0) { // dcmpl ifeq: a NaN beta still applies
                continue;
            }
            double s = x[k] / beta[k];
            for (std::size_t i = k + 1, q = sp + 1; i < m; ++i, ++q) {
                s += x[i] * qr[q];
            }
            if (s != 0.0) { // dcmpl ifeq: a NaN s applies
                x[k] -= s;
                const double c = -s * beta[k];
                for (std::size_t i = k + 1, q = sp + 1; i < m; ++i, ++q) {
                    x[i] += c * qr[q];
                }
            }
        }
    }

    // UpperTriangularMatrix.rank: |R(j, j)| > tol counts (the lambda dcmpl
    // never counts a NaN diagonal), counted over the whole diagonal.
    std::size_t rank(double tol) const {
        std::size_t r = 0;
        const std::size_t kmax = std::min(m, n);
        for (std::size_t k = 0; k < kmax; ++k) {
            if (std::isgreater(std::abs(qr[k * (m + 1)]), tol)) {
                ++r;
            }
        }
        return r;
    }

    // UpperTriangularMatrix.solveUx at tolerance 0 on the leading rank block,
    // in place on x; false mirrors the m_err_sing MatrixException (the
    // |x| < tol escape at tolerance 0 fires only for a NaN entry, which the
    // dcmpl comparison walks around into the zero assignment).
    bool solve_ux(std::size_t rank_, double* x) const {
        for (std::size_t ii = rank_; ii-- > 0;) {
            const double xi = x[ii];
            const double u = qr[ii * (m + 1)];
            if (!std::isgreater(std::abs(u), 0.0)) {
                if (std::isgreaterequal(std::abs(xi), 0.0)) {
                    return false;
                }
                x[ii] = 0.0;
                continue;
            }
            const double q = xi / u;
            x[ii] = q;
            std::size_t p = ii * m + ii - 1;
            for (std::size_t jj = ii; jj-- > 0; --p) {
                x[jj] -= q * qr[p];
            }
        }
        return true;
    }
};

// QRLeastSquaresSolver.leastSquares(decomposition, y, rcond) for the general
// shape. The last column holds the response. solveUx overwrites
// its leading rank entries only, leaving the residual slice intact. A
// singular solve mirrors the MatrixException the pinned tail throws.
struct ls_solution_n {
    std::size_t rank = 0;
    std::vector<double> b;
    double ssq_err = 0.0;
    bool singular = false;
};

ls_solution_n least_squares_n(hwp_n& decomp, const std::vector<std::vector<double>>& xcols,
    std::size_t nfixed, const std::vector<double>& y, double rcond,
    std::vector<double>* qr_residuals = nullptr) {
    const bool grouped = std::fegetround() == FE_TONEAREST;
    decomp.decompose(xcols, nfixed, y, grouped);
    ls_solution_n out;
    out.rank = decomp.rank(rcond);
    double* x = decomp.qr.data() + decomp.n * decomp.m;
    // Adding y to a short tail can complete a group of four and change
    // the rounding of a design column. Keep the two passes in that case.
    if (!grouped) decomp.apply_qt(x);
    if (!decomp.solve_ux(out.rank, x)) {
        out.singular = true;
        return out;
    }
    out.b.assign(decomp.n, 0.0);
    if (decomp.pivot.empty()) {
        for (std::size_t k = 0; k < out.rank; ++k) {
            out.b[k] = x[k];
        }
    } else {
        for (std::size_t k = 0; k < out.rank; ++k) {
            out.b[static_cast<std::size_t>(decomp.pivot[k])] = x[k];
        }
    }
    // DataBlock.ssq over the residual slice: ascending, skipping the
    // non-finite coordinates.
    if (qr_residuals)
        qr_residuals->assign(x + out.rank, x + decomp.m);
    double acc = 0.0;
    for (std::size_t i = out.rank; i < decomp.m; ++i) {
        if (std::isfinite(x[i])) {
            acc += x[i] * x[i];
        }
    }
    out.ssq_err = acc;
    return out;
}

bool regression_covariance_from_qr(const hwp_n& decomp, std::size_t r,
                                   std::vector<double>& diagonal, std::vector<double>* full = nullptr) {
    for (std::size_t k = 0; k < r; ++k) { // inverse()'s m_err_sing precheck
        if (std::isgreater(decomp.qr[k * (decomp.m + 1)], 0.0)
            || std::isless(decomp.qr[k * (decomp.m + 1)], 0.0)) {
            continue; // dcmpg != 0: a nonzero diagonal passes
        }
        if (!std::isnan(decomp.qr[k * (decomp.m + 1)])) {
            return false; // exactly zero (signed zero included)
        }
    }
    // U = inverse(R block): identity columns, ascending, through solve_ux
    // (the rank-bounded loop reads only x[0..rank), so an r-long column is
    // the extracted block's column).
    diagonal.assign(decomp.n, 0.0);
    if (full) full->assign(decomp.n * decomp.n, 0.0);
    std::vector<std::vector<double>> ucols;
    ucols.reserve(r);
    for (std::size_t j = 0; j < r; ++j) {
        std::vector<double> x(r, 0.0);
        x[j] = 1.0;
        if (!decomp.solve_ux(r, x.data())) {
            return false; // MatrixException
        }
        ucols.push_back(std::move(x));
    }
    for (std::size_t i = 0; i < r; ++i) {
        const auto ii = decomp.pivot.empty() ? i : static_cast<std::size_t>(decomp.pivot[i]);
        for (std::size_t k = full ? 0 : i; k <= i; ++k) {
            double dot = 0.0;
            for (std::size_t j = 0; j < r; ++j) dot += ucols[j][i] * ucols[j][k];
            if (i == k) diagonal[ii] = dot;
            if (full) {
                const auto kk = decomp.pivot.empty() ? k : static_cast<std::size_t>(decomp.pivot[k]);
                (*full)[ii * decomp.n + kk] = (*full)[kk * decomp.n + ii] = dot;
            }
        }
    }
    return true;
}

// SarimaModel.getRegularAR/getRegularMA: [1, c...] through ofInternal.
std::vector<double> raw_poly(const std::vector<double>& c) {
    std::vector<double> p;
    p.reserve(c.size() + 1);
    p.push_back(1.0);
    p.insert(p.end(), c.begin(), c.end());
    trim_used(p);
    return p;
}

// SarimaModel.seasonalAR/seasonalMA: ONE for no seasonals, factor(-b, s) for
// a single seasonal (the JVM stores the raw sign, factor flips it back), the
// lag-padded ofInternal array otherwise.
std::vector<double> seasonal_poly(const std::vector<double>& b, int s) {
    if (b.empty()) {
        return {1.0};
    }
    if (b.size() == 1) {
        return poly_factor(-b[0], s);
    }
    std::vector<double> p(static_cast<std::size_t>(s) * b.size() + 1, 0.0);
    p[0] = 1.0;
    for (std::size_t j = 0; j < b.size(); ++j) {
        p[(j + 1) * static_cast<std::size_t>(s)] = b[j];
    }
    trim_used(p);
    return p;
}

} // namespace

std::vector<double> pinned_differencing_polynomial(int period, int d, int bd) {
    std::vector<double> f{1.0};
    for (int i = 0; i < d; ++i) {
        std::vector<double> next(f.size() + 1, 0.0);
        for (std::size_t j = 0; j < f.size(); ++j) {
            next[j] += f[j];
            next[j + 1] -= f[j];
        }
        f = std::move(next);
    }
    for (int i = 0; i < bd; ++i) {
        std::vector<double> next(f.size() + static_cast<std::size_t>(period), 0.0);
        for (std::size_t j = 0; j < f.size(); ++j) {
            next[j] += f[j];
            next[j + static_cast<std::size_t>(period)] -= f[j];
        }
        f = std::move(next);
    }
    return f;
}

std::vector<double> pinned_backfilter_apply(
    const std::vector<double>& f, const std::vector<double>& x) {
    const std::size_t deg = f.size() - 1;
    if (deg >= x.size()) {
        return {};
    }
    std::vector<double> out(x.size() - deg, 0.0);
    for (std::size_t t = deg; t < x.size(); ++t) {
        double acc = 0.0;
        for (std::size_t k = 0; k <= deg; ++k) {
            const double w = f[deg - k];
            if (w != 0.0) { // the pinned apply skips zero weights
                acc += w * x[t - deg + k];
            }
        }
        out[t - deg] = acc;
    }
    return out;
}

double pinned_ols_1col(const std::vector<double>& col, const std::vector<double>& y) {
    // Pinned OlsComputer with one regressor column: HouseholderWithPivot
    // (nfixed = 0) plus QRLeastSquaresSolver.leastSquares at the
    // robustLeastSquares rcond 1e-9. A rank-0 solution hands back the
    // zero-padded getB(), i.e. a zero coefficient.
    const hwp_1col hwp(col);
    return least_squares(hwp, y, 1e-9).bb;
}

template <bool profile_only = false>
static std::optional<PinnedMachinePoint> scalar_deviances(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<double>& design, const std::vector<double>& jvm,
    std::vector<double>* innovations) {
    if (jvm.size() != p + bp + q + bq || period < 2 || y.empty()) {
        return std::nullopt;
    }
    if (!design.empty() && design.size() != y.size()) {
        return std::nullopt;
    }
    // JVM semantics: the machine runs with the default floating point
    // environment regardless of what the caller's BLAS back end left behind.
    const default_fp_environment fp_guard;
    for (const double v : jvm) {
        if (!std::isfinite(v)) {
            return std::nullopt; // the pinned domain never emits them; the JVM
                                 // machine would carry NaN into a throw
        }
    }
    auto split = [&](std::size_t off, std::size_t len) {
        return std::vector<double>(
            jvm.begin() + static_cast<std::ptrdiff_t>(off),
            jvm.begin() + static_cast<std::ptrdiff_t>(off + len));
    };
    const auto phi = split(0, p);
    const auto bphi = split(p, bp);
    const auto th = split(p + bp, q);
    const auto bth = split(p + bp + q, bq);

    // Stationary model polynomials (the unit roots are already differenced
    // out of y): getStationaryAr = regAR.times(seasAR), getMa likewise.
    const auto reg_ar = raw_poly(phi);
    const auto seas_ar = seasonal_poly(bphi, period);
    const auto ar = poly_times(reg_ar, seas_ar);
    const auto reg_ma = raw_poly(th);
    const auto seas_ma = seasonal_poly(bth, period);
    const auto ma = poly_times(reg_ma, seas_ma);

    // KalmanFilter dimensions: getArOrder / getMaOrder over the stationary
    // spec counts (d = bd = 0 after the unit-root filter).
    const std::size_t ar_order = p + static_cast<std::size_t>(period) * bp;
    const std::size_t ma_order = q + static_cast<std::size_t>(period) * bq;
    const std::size_t dim = std::max(ar_order, ma_order + 1);

    auto acf = acf_values(ar, ma, dim);
    if (!acf || acf->size() < dim) {
        return std::nullopt; // "acgf of non stationary model"
    }
    acf->resize(dim);

    const bool multi_use = !design.empty();
    kalman kf;
    kf.multi_use = multi_use;
    kf.prepare(ar, std::move(*acf), y.size(), dim);
    if (kf.failed) {
        return std::nullopt;
    }

    PinnedMachinePoint pt;
    std::vector<double> w;
    if (multi_use) {
        w = kf.mfilter(y);
    } else {
        auto filtered = kf.sfilter<profile_only>(y, &pt.ssq_err);
        if (!filtered || kf.failed) {
            return std::nullopt;
        }
        w = std::move(*filtered);
    }
    pt.ldet = kf.ldet;

    std::vector<double> xx;
    ls_solution sol;
    if (multi_use) {
        xx = kf.mfilter(design);
        hwp_1col hwp(xx);
        sol = least_squares(hwp, w);
        if (sol.singular) {
            return std::nullopt;
        }
        if (sol.rank == 0) {
            // ConcentratedLikelihoodComputer: the rank-0 branch profiles no
            // regressor and uses w.ssq() with the raw residuals.
            double wssq = 0.0;
            for (const double v : w) {
                if (std::isfinite(v)) {
                    wssq += v * v;
                }
            }
            pt.ssq_err = wssq;
            pt.rank = 0;
        } else {
            pt.ssq_err = sol.ssq_err;
            pt.rank = 1;
            pt.coefficient = sol.bb;
            const double inv = 1.0 / hwp.v[0];
            pt.uc00 = inv * inv; // UpperTriangularMatrix.inverse on a 1x1
                                 // block, then UUt(inv)
        }
    } else if constexpr (!profile_only) {
        double wssq = 0.0;
        for (const double v : w) {
            if (std::isfinite(v)) {
                wssq += v * v;
            }
        }
        pt.ssq_err = wssq;
        pt.rank = 0;
    }

    const double n = static_cast<double>(y.size());
    // Likelihood.factor(): Math.exp(logDeterminant()/dim()).
    pt.factor = fdlibm_exp(pt.ldet / n);
    if (!std::isfinite(pt.factor)) {
        return std::nullopt;
    }
    pt.ssq_e = pt.ssq_err * pt.factor;
    pt.log_likelihood =
        -0.5 * (n * kLogTwoPi + n * (1.0 + fdlibm_log(pt.ssq_err / n)) + pt.ldet);
    if constexpr (profile_only) return pt;

    // ConcentratedLikelihoodComputer.process residual assembly: the full
    // residuals w - sum b_j xx_j (design present, rank 1) or w, then
    // deviances(): select(isFinite) and map(x -> x * sqrt(factor)) with the
    // pinned factor == 1.0 shortcut.
    std::vector<double> res = w;
    if (multi_use && sol.rank == 1) {
        for (std::size_t i = 0; i < res.size(); ++i) {
            res[i] += -sol.bb * xx[i]; // the pinned dneg + addAY order
        }
    }
    const double root = std::sqrt(pt.factor);
    pt.e.clear();
    pt.e.reserve(res.size());
    for (const double v : res) {
        if (!std::isfinite(v)) {
            continue; // DoubleSeq.select(isFinite)
        }
        pt.e.push_back(pt.factor == 1.0 ? v : v * root); // dcmpl ifne shortcut
    }

    if (innovations) *innovations = std::move(w);
    if (multi_use && sol.rank == 1) {
        // ConcentratedLikelihood.tstat(0, 0, false): the ser order is
        // sqrt((uc * ssq) / dim) with the uc == 0 and coefficient == 0
        // shortcuts.
        if (pt.uc00 == 0.0) {
            pt.tstat = pt.coefficient / std::numeric_limits<double>::quiet_NaN();
        } else if (pt.coefficient == 0.0) {
            pt.tstat = 0.0;
        } else {
            const double ser = std::sqrt((pt.uc00 * pt.ssq_err) / n);
            pt.tstat = pt.coefficient / ser;
        }
    }
    return pt;
}

std::optional<PinnedMachinePoint> pinned_deviances_evaluate(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<double>& design, const std::vector<double>& jvm) {
    return scalar_deviances(y, p, bp, q, bq, period, design, jvm, nullptr);
}

std::optional<double> pinned_stationary_scalar_profile(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<double>& jvm) {
    const auto fit = scalar_deviances<true>(y, p, bp, q, bq, period, {}, jvm, nullptr);
    if (!fit || !(fit->ssq_err > 0.0) || !std::isfinite(fit->log_likelihood))
        return std::nullopt;
    return fit->log_likelihood;
}

namespace {

// Two independent parameter probes share the same input but have different
// Kalman gains, variances, AR coefficients and steady-state transitions.
#ifdef KALOS_SSQ_VECTOR2
void filter_probes(const kalman& a, const kalman& b, const std::vector<double>& input,
                   std::vector<double>& left, std::vector<double>& right) {
    Double2 state[kalman::max_grouped_dim + 1]{};
    const std::size_t dim = a.dim;
    left.resize(a.n);
    right.resize(a.n);
    std::size_t i = 0;
    for (; i < a.n && input[i] == 0.0; ++i) left[i] = right[i] = input[i];
    for (; i < a.n; ++i) {
        const Double2 sigma{a.s[i], b.s[i]};
        const Double2 error = (Double2{input[i], input[i]} - state[0]) / sigma;
        left[i] = error[0];
        right[i] = error[1];
        Double2 last{};
        for (std::size_t j = 1; j < a.phi.size(); ++j)
            last -= Double2{a.phi[j], b.phi[j]} * state[dim - j];
        state[dim] = last;
        const double* ca = a.C.data() + std::min(i, a.steady_pos) * dim;
        const double* cb = b.C.data() + std::min(i, b.steady_pos) * dim;
        const Double2 k = error / sigma;
        if (error[0] != 0.0 && error[1] != 0.0) {
            for (std::size_t j = 0; j < dim; ++j)
                state[j] = state[j + 1] + Double2{ca[j], cb[j]} * k;
        } else {
            // Shift a zero innovation without adding a signed zero.
            for (std::size_t j = 0; j < dim; ++j) {
                state[j] = state[j + 1];
                if (error[0] != 0.0) state[j][0] += ca[j] * k[0];
                if (error[1] != 0.0) state[j][1] += cb[j] * k[1];
            }
        }
    }
}
#endif

struct MultiDeviancesScratch {
    kalman kf;
    std::vector<double> filter_state;
    std::vector<double> w;
    std::vector<std::vector<double>> xx;
    hwp_n decomp;

    bool prepare(const std::vector<double>& y, std::size_t p, std::size_t bp,
        std::size_t q, std::size_t bq, int period, const std::vector<std::vector<double>>& design,
        const std::vector<double>& jvm);

    bool can_group() const {
        return kf.dim <= kalman::max_grouped_dim && std::fegetround() == FE_TONEAREST &&
            std::all_of(kf.phi.begin(), kf.phi.end(), [](double v) { return std::isfinite(v); });
    }

    std::size_t filter_panels(const std::vector<std::vector<double>>& design) {
        xx.resize(design.size());
        std::size_t col = 0;
        if (design.size() >= 4 && can_group()) {
            for (; col + 4 <= design.size(); col += 4)
                kf.mfilter_four(&design[col], &xx[col]);
        }
        return col;
    }

    void filter(const std::vector<double>& y, const std::vector<std::vector<double>>& design) {
        kf.mfilter(y, filter_state, w);
        for (std::size_t col = filter_panels(design); col < design.size(); ++col)
            kf.mfilter(design[col], filter_state, xx[col]);
    }

    std::optional<PinnedMachinePoint> solve(PinnedComputerShape shape,
        PinnedRegressionDiagnostics* diagnostics, std::size_t missing_columns = 0);

    std::optional<PinnedMachinePoint> evaluate(
        const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
        int period, const std::vector<std::vector<double>>& design, const std::vector<double>& jvm,
        PinnedComputerShape shape, PinnedRegressionDiagnostics* diagnostics, std::size_t missing_columns = 0);
};

std::optional<PinnedMachinePoint> MultiDeviancesScratch::evaluate(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<std::vector<double>>& design, const std::vector<double>& jvm,
    PinnedComputerShape shape, PinnedRegressionDiagnostics* diagnostics, std::size_t missing_columns) {
    if (missing_columns > design.size() || missing_columns >= y.size()) return std::nullopt;
    if (diagnostics && design.empty()) {
        diagnostics->unscaled_covariance.clear();
        return scalar_deviances(y, p, bp, q, bq, period, {}, jvm, &diagnostics->qr_residuals);
    }
    const default_fp_environment fp_guard;
    if (!prepare(y, p, bp, q, bq, period, design, jvm)) return std::nullopt;
    filter(y, design);
    return solve(shape, diagnostics, missing_columns);
}

bool MultiDeviancesScratch::prepare(const std::vector<double>& y, std::size_t p, std::size_t bp,
    std::size_t q, std::size_t bq, int period, const std::vector<std::vector<double>>& design,
    const std::vector<double>& jvm) {
    if (jvm.size() != p + bp + q + bq || period < 2 || y.empty() || design.empty()) {
        return false;
    }
    for (const auto& col : design) {
        if (col.size() != y.size()) {
            return false;
        }
    }
    for (const double v : jvm) {
        if (!std::isfinite(v)) {
            return false;
        }
    }
    auto split = [&](std::size_t off, std::size_t len) {
        return std::vector<double>(
            jvm.begin() + static_cast<std::ptrdiff_t>(off),
            jvm.begin() + static_cast<std::ptrdiff_t>(off + len));
    };
    const auto phi = split(0, p);
    const auto bphi = split(p, bp);
    const auto th = split(p + bp, q);
    const auto bth = split(p + bp + q, bq);

    const auto reg_ar = raw_poly(phi);
    const auto seas_ar = seasonal_poly(bphi, period);
    const auto ar = poly_times(reg_ar, seas_ar);
    const auto reg_ma = raw_poly(th);
    const auto seas_ma = seasonal_poly(bth, period);
    const auto ma = poly_times(reg_ma, seas_ma);

    const std::size_t ar_order = p + static_cast<std::size_t>(period) * bp;
    const std::size_t ma_order = q + static_cast<std::size_t>(period) * bq;
    const std::size_t dim = std::max(ar_order, ma_order + 1);

    auto acf = acf_values(ar, ma, dim);
    if (!acf || acf->size() < dim) {
        return false; // "acgf of non stationary model"
    }
    acf->resize(dim);

    kf.multi_use = true;
    kf.prepare(ar, std::move(*acf), y.size(), dim);
    return !kf.failed;
}

std::optional<PinnedMachinePoint> MultiDeviancesScratch::solve(
    PinnedComputerShape shape, PinnedRegressionDiagnostics* diagnostics, std::size_t missing_columns) {
    PinnedMachinePoint pt;
    pt.ldet = kf.ldet;

    // The ssq function's default cll is DEFAULT_FULL_COMPUTER: xfixed = false,
    // so process hands HouseholderWithPivoting nfixed = nmissing (0 for a
    // missing-free design), i.e. full column pivoting. There is no
    // rank-equals-columns requirement here (that is the xfixed computer,
    // which is the estimateModel landing seam, pinned_gls_point). The Fixed
    // shape (item 23-F F.2, the zero-parameter FinalEstimator round) fixes
    // every whitened column and takes the rank requirement: rank below the
    // column count is the pinned "Gls failed" throw.
    const std::size_t nfixed = shape == PinnedComputerShape::Fixed ? xx.size() : missing_columns;
    auto sol = least_squares_n(decomp, xx, nfixed, w, kRcond,
        diagnostics ? &diagnostics->qr_residuals : nullptr);
    if (sol.singular) {
        return std::nullopt;
    }
    pt.rank = sol.rank;
    // JD+ integrates the unknown observations using the first QR block.
    // Its determinant enters the profile but those coordinates do not
    // count as observations or estimated regression coefficients.
    if (missing_columns) {
        if (sol.rank < missing_columns) return std::nullopt;
        double log_volume = 0.0;
        for (std::size_t j = 0; j < missing_columns; ++j)
            log_volume += fdlibm_log(std::abs(decomp.qr[j * (decomp.m + 1)]));
        pt.ldet += 2.0 * log_volume;
    }
    if (shape == PinnedComputerShape::Fixed && sol.rank < xx.size()) {
        return std::nullopt; // "Gls failed" (EcoException at the caller)
    }
    if (diagnostics) {
        std::vector<double> diagonal;
        if (!regression_covariance_from_qr(decomp, sol.rank, diagonal, &diagnostics->unscaled_covariance))
            return std::nullopt;
    }
    if (sol.rank == 0) {
        // ConcentratedLikelihoodComputer: the rank-0 branch profiles no
        // regressor and uses w.ssq() with the raw residuals.
        double wssq = 0.0;
        for (const double v : w) {
            if (std::isfinite(v)) {
                wssq += v * v;
            }
        }
        pt.ssq_err = wssq;
    } else {
        pt.ssq_err = sol.ssq_err;
    }

    const double n = static_cast<double>(w.size() - missing_columns);
    pt.factor = fdlibm_exp(pt.ldet / n);
    if (!std::isfinite(pt.factor)) {
        return std::nullopt;
    }
    pt.ssq_e = pt.ssq_err * pt.factor;
    pt.log_likelihood =
        -0.5 * (n * kLogTwoPi + n * (1.0 + fdlibm_log(pt.ssq_err / n)) + pt.ldet);

    // ConcentratedLikelihoodComputer.process residual assembly: w minus the
    // per-column dneg/addAY walk in design-column order.
    if (sol.rank > 0) {
        for (std::size_t j = 0; j < xx.size(); ++j) {
            const double b = sol.b[j];
            for (std::size_t i = 0; i < w.size(); ++i) {
                w[i] += -b * xx[j][i];
            }
        }
    }
    pt.b = std::move(sol.b);
    const double root = std::sqrt(pt.factor);
    pt.e.reserve(w.size());
    for (const double v : w) {
        if (!std::isfinite(v)) {
            continue; // DoubleSeq.select(isFinite)
        }
        pt.e.push_back(pt.factor == 1.0 ? v : v * root); // dcmpl ifne shortcut
    }
    return pt;
}

} // namespace

struct PinnedDeviancesWorkspace::Storage : MultiDeviancesScratch {
    std::unique_ptr<MultiDeviancesScratch> second;
};

PinnedDeviancesWorkspace::PinnedDeviancesWorkspace() = default;
PinnedDeviancesWorkspace::~PinnedDeviancesWorkspace() = default;

std::optional<PinnedMachinePoint> PinnedDeviancesWorkspace::evaluate(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<std::vector<double>>& design, const std::vector<double>& jvm,
    PinnedComputerShape shape, PinnedRegressionDiagnostics* diagnostics, std::size_t missing_columns) {
    if (!storage_) storage_ = std::make_unique<Storage>();
    return storage_->evaluate(y, p, bp, q, bq, period, design, jvm, shape, diagnostics, missing_columns);
}

std::array<std::optional<PinnedMachinePoint>, 2> PinnedDeviancesWorkspace::evaluate_pair(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<std::vector<double>>& design,
    const std::vector<double>& first, const std::vector<double>& second) {
#ifdef KALOS_SSQ_VECTOR2
    const default_fp_environment fp_guard;
    if (!storage_) storage_ = std::make_unique<Storage>();
    if (!storage_->second) storage_->second = std::make_unique<MultiDeviancesScratch>();
    auto& a = *storage_;
    auto& b = *storage_->second;
    const bool valid_a = a.prepare(y, p, bp, q, bq, period, design, first);
    const bool valid_b = b.prepare(y, p, bp, q, bq, period, design, second);
    if (valid_a && valid_b && a.can_group() && b.can_group() &&
        a.kf.phi.size() == b.kf.phi.size()) {
        // Full panels already use the four-column kernel. Pair the response
        // and every remaining column across evaluations instead.
        filter_probes(a.kf, b.kf, y, a.w, b.w);
        const auto start = a.filter_panels(design);
        b.filter_panels(design);
        for (std::size_t j = start; j < design.size(); ++j)
            filter_probes(a.kf, b.kf, design[j], a.xx[j], b.xx[j]);
    } else {
        if (valid_a) a.filter(y, design);
        if (valid_b) b.filter(y, design);
    }
    return {valid_a ? a.solve(PinnedComputerShape::Full, nullptr) : std::nullopt,
            valid_b ? b.solve(PinnedComputerShape::Full, nullptr) : std::nullopt};
#else
    return {evaluate(y, p, bp, q, bq, period, design, first),
            evaluate(y, p, bp, q, bq, period, design, second)};
#endif
}

std::optional<PinnedMachinePoint> pinned_deviances_evaluate_multi(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<std::vector<double>>& design, const std::vector<double>& jvm,
    PinnedComputerShape shape) {
    return pinned_deviances_evaluate_multi(y, p, bp, q, bq, period, design, jvm, shape, nullptr);
}

std::optional<PinnedMachinePoint> pinned_deviances_evaluate_multi(
    const std::vector<double>& y, std::size_t p, std::size_t bp, std::size_t q, std::size_t bq,
    int period, const std::vector<std::vector<double>>& design, const std::vector<double>& jvm,
    PinnedComputerShape shape, PinnedRegressionDiagnostics* diagnostics) {
    return MultiDeviancesScratch{}.evaluate(y, p, bp, q, bq, period, design, jvm, shape, diagnostics);
}

std::vector<double> pinned_polynomial_times(const std::vector<double>& a,
    const std::vector<double>& b) {
    return poly_times(a, b);
}

std::vector<double> pinned_rational_weights(const std::vector<double>& num,
    const std::vector<double>& den, std::size_t k) {
    return rf_coefficients(num, den, k);
}

std::optional<std::vector<double>> pinned_ls_divide(const std::vector<double>& a,
    const std::vector<double>& b) {
    // LeastSquaresDivision.divide(a, b): the divisor block copied down one
    // column at a time (rows j .. j + m), fastLeastSquares (Householder2, no
    // pivoting, rcond 0) and the quotient from getB(). A refused divide (a
    // divisor longer than the dividend, a MatrixException from the solve) and
    // the isExact miss both map onto nullopt; isExact compares ssqErr / m with
    // sqrt(epsilon) through dcmpg, so a NaN error counts as exact.
    const std::size_t n = a.size();
    const std::size_t m = b.size();
    if (m > n || m == 0) {
        return std::nullopt;
    }
    const std::size_t k = n - m + 1;
    std::vector<std::vector<double>> xcols(k, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < k; ++j) {
        for (std::size_t t = 0; t < m; ++t) {
            xcols[j][j + t] = b[t];
        }
    }
    hwp_n decomp;
    // Householder2 fixes all k columns.
    const ls_solution_n sol = least_squares_n(decomp, xcols, k, a, 0.0);
    if (sol.singular) {
        return std::nullopt;
    }
    const double err = sol.ssq_err / static_cast<double>(m);
    const double eps = std::sqrt(kEpsilon);
    if (std::isgreaterequal(err, eps)) { // dcmpg ifge: NaN stays exact
        return std::nullopt;
    }
    return sol.b; // getQuotient: Polynomial.of over the k coefficients
}

namespace {

// The stationary-model pieces the Kalman-family machines consume: JVM-
// convention [phi, bphi, theta, btheta] coordinates -> the product AR and MA
// polynomials, the dim = max(arOrder, maOrder + 1) window and its acf. False
// mirrors "acgf of non stationary model" (or a rejected coordinate vector).
bool stationary_setup(const std::vector<double>& jvm, std::size_t p, std::size_t bp,
    std::size_t q, std::size_t bq, int period, std::vector<double>& ar,
    std::vector<double>& ma, std::size_t& dim, std::vector<double>& acf) {
    if (jvm.size() != p + bp + q + bq || period < 2) {
        return false;
    }
    for (const double v : jvm) {
        if (!std::isfinite(v)) {
            return false;
        }
    }
    auto split = [&](std::size_t off, std::size_t len) {
        return std::vector<double>(
            jvm.begin() + static_cast<std::ptrdiff_t>(off),
            jvm.begin() + static_cast<std::ptrdiff_t>(off + len));
    };
    const auto phi = split(0, p);
    const auto bphi = split(p, bp);
    const auto th = split(p + bp, q);
    const auto bth = split(p + bp + q, bq);
    ar = poly_times(raw_poly(phi), seasonal_poly(bphi, period));
    ma = poly_times(raw_poly(th), seasonal_poly(bth, period));
    const std::size_t ar_order = p + static_cast<std::size_t>(period) * bp;
    const std::size_t ma_order = q + static_cast<std::size_t>(period) * bq;
    dim = std::max(ar_order, ma_order + 1);
    auto got = acf_values(ar, ma, dim);
    if (!got || got->size() < dim) {
        return false;
    }
    acf = std::move(*got);
    acf.resize(dim);
    return true;
}

} // namespace

std::optional<PinnedOlsFit> pinned_fast_ols_fit(const std::vector<double>& y,
    const std::vector<std::vector<double>>& xcols) {
    if (xcols.empty() || y.size() < xcols.size() ||
        std::any_of(xcols.begin(), xcols.end(), [&](const auto& column) { return column.size() != y.size(); }))
        return std::nullopt;
    hwp_n qr;
    auto solution = least_squares_n(qr, xcols, xcols.size(), y, 0.0);
    if (solution.singular) return std::nullopt;
    return PinnedOlsFit{std::move(solution.b), solution.rank, solution.ssq_err};
}

std::optional<PinnedOlsFit> pinned_ols_fit(const std::vector<double>& y,
    const std::vector<std::vector<double>>& xcols) {
    return pinned_ols_fit(y, xcols, nullptr);
}

std::optional<PinnedOlsFit> pinned_ols_fit(const std::vector<double>& y,
    const std::vector<std::vector<double>>& xcols, std::vector<double>* unscaled_covariance) {
    // OlsComputer.compute: a response whose scaled norm misses
    // Constants.epsilon yields the null result (the dcmpg comparison lets a
    // NaN norm through); the matrix tail runs
    // QRLeastSquaresSolver.robustLeastSquares (nfixed = 0, rcond 1e-9) and a
    // MatrixException from the solve maps onto the null result the driver
    // turns into "Ols failed".
    if (std::isless(pinned_data_norm2(y.data(), y.size()), kEpsilon)) {
        return std::nullopt;
    }
    for (const auto& col : xcols) {
        if (col.size() != y.size()) {
            return std::nullopt; // the pinned machine would fail the solve
        }
    }
    if (xcols.empty()) {
        if (unscaled_covariance) unscaled_covariance->clear();
        double ssq = 0.0;
        for (const double v : y) ssq += v * v;
        return PinnedOlsFit{{}, 0, ssq};
    }
    hwp_n decomp;
    auto sol = least_squares_n(decomp, xcols, 0, y, 1e-9);
    if (sol.singular) {
        return std::nullopt;
    }
    if (unscaled_covariance) {
        std::vector<double> diagonal;
        if (!regression_covariance_from_qr(decomp, sol.rank, diagonal, unscaled_covariance))
            return std::nullopt;
    }
    return PinnedOlsFit{std::move(sol.b), sol.rank, sol.ssq_err};
}

std::optional<std::vector<double>> pinned_ols_coefficients(const std::vector<double>& y,
    const std::vector<std::vector<double>>& xcols) {
    auto fit = pinned_ols_fit(y, xcols);
    if (!fit) return std::nullopt;
    return std::move(fit->coefficients);
}

std::optional<std::vector<double>> pinned_gls_coefficients(const std::vector<double>& y,
    std::size_t p, std::size_t bp, std::size_t q, std::size_t bq, int period,
    const std::vector<std::vector<double>>& xcols, const std::vector<double>& jvm) {
    // ConcentratedLikelihoodComputer.DEFAULT_COMPUTER at a coordinate vector
    // (item 23-B initmodel seam): multi-use KalmanFilter whitening of the
    // response and every design column, HouseholderWithPivoting with all
    // columns fixed (DEFAULT_COMPUTER runs xfixed = true, which passes
    // nfixed = ncols) and QRLeastSquaresSolver.leastSquares at the machine
    // rcond. xfixed = true turns a rank below the column count into
    // "Gls failed"; the scan machine runs with xfixed = true.
    if (y.empty() || xcols.empty()) {
        return std::nullopt; // the scan seam always carries the mean column
    }
    const default_fp_environment fp_guard;
    std::vector<double> ar, ma, acf;
    std::size_t dim = 0;
    if (!stationary_setup(jvm, p, bp, q, bq, period, ar, ma, dim, acf)) {
        return std::nullopt;
    }
    for (const auto& col : xcols) {
        if (col.size() != y.size()) {
            return std::nullopt;
        }
    }
    kalman kf;
    kf.multi_use = true;
    kf.prepare(ar, std::move(acf), y.size(), dim);
    if (kf.failed) {
        return std::nullopt;
    }
    const std::vector<double> w = kf.mfilter(y);
    std::vector<std::vector<double>> whitened;
    whitened.reserve(xcols.size());
    for (const auto& col : xcols) {
        whitened.push_back(kf.mfilter(col));
    }
    hwp_n decomp;
    const ls_solution_n sol = least_squares_n(decomp, whitened, whitened.size(), w, kRcond);
    if (sol.singular || sol.rank != whitened.size()) {
        return std::nullopt;
    }
    return sol.b;
}

std::optional<PinnedGlsPoint> pinned_gls_point(const std::vector<double>& y,
    std::size_t p, std::size_t bp, std::size_t q, std::size_t bq, int period,
    const std::vector<std::vector<double>>& xcols, const std::vector<double>& jvm,
    std::size_t nmissing) {
    // The same DEFAULT_COMPUTER solve as pinned_gls_coefficients, additionally
    // assembling the ConcentratedLikelihoodWithMissing views the outlier
    // rounds' updateLikelihood reads (item 23-F F.2): QRLeastSquaresSolution
    // .unscaledCovariance() = SymmetricMatrix.UUt applied to
    // UpperTriangularMatrix.inverse of the rawR (0, rank) block, pivot-
    // scattered over the n-column design; CLWM.unscaledCovariance() then
    // extracts the (nmissing, nx) diagonal block, so ser() reads the
    // surviving diagonal entries. UUt's (k, k) cell is the serial ascending
    // dot of row k with itself (plain dmul/dadd, no fused pass); inverse()
    // throws on a diagonal exactly equal to zero (dcmpg, so a NaN defers to
    // the solveUx walk, mirrored by solve_ux) and solves the identity's
    // columns through the same solveUx the b vector went through.
    if (y.empty() || xcols.empty()) {
        return std::nullopt;
    }
    const default_fp_environment fp_guard;
    std::vector<double> ar, ma, acf;
    std::size_t dim = 0;
    if (!stationary_setup(jvm, p, bp, q, bq, period, ar, ma, dim, acf)) {
        return std::nullopt;
    }
    for (const auto& col : xcols) {
        if (col.size() != y.size()) {
            return std::nullopt;
        }
    }
    kalman kf;
    kf.multi_use = true;
    kf.prepare(ar, std::move(acf), y.size(), dim);
    if (kf.failed) {
        return std::nullopt;
    }
    const std::vector<double> w = kf.mfilter(y);
    std::vector<std::vector<double>> whitened;
    whitened.reserve(xcols.size());
    for (const auto& col : xcols) {
        whitened.push_back(kf.mfilter(col));
    }
    hwp_n decomp;
    const ls_solution_n sol = least_squares_n(decomp, whitened, whitened.size(), w, kRcond);
    if (sol.singular || sol.rank != whitened.size()) {
        return std::nullopt;
    }

    PinnedGlsPoint pt;
    pt.b = sol.b;
    pt.ssq_err = sol.ssq_err;
    std::vector<double> uc_full;
    if (!regression_covariance_from_qr(decomp, sol.rank, uc_full)) return std::nullopt;
    const std::size_t nx = decomp.n - nmissing; // nx() = b.length - nmissing
    pt.uc_diag.assign(uc_full.begin() + static_cast<std::ptrdiff_t>(nmissing),
        uc_full.begin() + static_cast<std::ptrdiff_t>(nmissing + nx));
    return pt;
}

std::optional<std::vector<double>> pinned_fast_kalman_residuals(const std::vector<double>& x,
    std::size_t p, std::size_t bp, std::size_t q, std::size_t bq, int period,
    const std::vector<double>& jvm) {
    // FastKalmanFilter.process(x).e(): the Durbin-Magenau innovations with
    // the (c, c4) pair and the sticky steady-state switch, running on the
    // stationary model at the coordinates. The innovations use f = e / sqrt(h)
    // in the state sweep (no zero-innovation branch), the pair update uses
    // r = c4[0] / h and runs while the machine is not fast; h clamps at the
    // innovation variance 1.0 (a NaN h stays NaN) and the switch fires when
    // (h - sa2) <= eps, the dcmpg comparison letting a NaN h keep the
    // machine slow.
    if (x.empty()) {
        return std::vector<double>{};
    }
    const default_fp_environment fp_guard;
    std::vector<double> ar, ma, acf;
    std::size_t dim = 0;
    if (!stationary_setup(jvm, p, bp, q, bq, period, ar, ma, dim, acf)) {
        return std::nullopt;
    }
    const std::vector<double>& phi = ar; // tlast reads the AR coefficients
    std::vector<double> c0 = acf;
    const double h0 = c0[0];
    {
        // FastKalmanFilter.tx(c): drop gamma_0, left-shift the acf window and
        // append the AR tail term -sum_j phi[j] * gamma[dim - j] (phi is the
        // raw AR polynomial array, leading 1 at index 0).
        double d = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            d -= phi[j] * c0[dim - j];
        }
        for (std::size_t j = 1; j < dim; ++j) {
            c0[j - 1] = c0[j];
        }
        c0[dim - 1] = d;
    }
    auto tlast = [&](const std::vector<double>& v) {
        double s = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            s -= phi[j] * v[dim - j];
        }
        return s;
    };
    constexpr double kEps = 1e-12; // FastKalmanFilter.eps
    const double sa2 = 1.0;              // getInnovationVariance()
    std::vector<double> c = c0;
    std::vector<double> c4 = c0;
    std::vector<double> w(dim, 0.0);
    std::vector<double> e(x.size(), 0.0);
    double h = h0;
    bool fast = false;
    const std::size_t kmax = dim - 1;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (std::isnan(h) || h < 0.0) {
            return std::nullopt; // the null Likelihood the caller dereferences
        }
        const double root = std::sqrt(h);
        const double innov = (x[i] - w[0]) / root;
        e[i] = innov;
        const double tl = tlast(w);
        const double f = innov / root;
        for (std::size_t j = 0; j < kmax; ++j) {
            w[j] = w[j + 1] + c[j] * f;
        }
        w[kmax] = tl + c[kmax] * f;
        if (!fast) {
            const double c0v = c4[0];
            const double r = c0v / h;
            const double tl2 = tlast(c4);
            const double last_c = c[kmax];
            for (std::size_t j = 0; j < kmax; ++j) {
                const double nxt = c4[j + 1];
                if (r != 0.0) { // dcmpl ifeq: a NaN r eliminates
                    c4[j] = nxt - c[j] * r;
                    c[j] = c[j] - r * nxt;
                } else {
                    c4[j] = nxt;
                }
            }
            c4[kmax] = tl2 - r * last_c;
            c[kmax] = c[kmax] - r * tl2;
            h = h - c0v * r;
            if (h < sa2) { // dcmpg: a NaN h keeps NaN
                h = sa2;
            }
            if (std::islessequal(h - sa2, kEps)) { // dcmpg ifgt: NaN keeps the machine slow
                fast = true;
            }
        }
    }
    return e;
}

std::optional<std::vector<double>> pinned_fast_filter_residuals(const std::vector<double>& x,
    std::size_t p, std::size_t bp, std::size_t q, std::size_t bq, int period,
    const std::vector<double>& jvm) {
    if (x.empty()) {
        return std::nullopt;
    }
    const default_fp_environment fp_guard;
    std::vector<double> ar, ma, acf;
    std::size_t dim = 0;
    if (!stationary_setup(jvm, p, bp, q, bq, period, ar, ma, dim, acf)) {
        return std::nullopt;
    }
    const std::vector<double>& phi = ar; // tlast reads the AR coefficients
    std::vector<double> c0 = acf;
    const double h0 = c0[0]; // h0 is read before the tx window drop
    {
        // FastKalmanFilter.tx(c): the same window drop as the process(x)
        // machine.
        double d = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            d -= phi[j] * c0[dim - j];
        }
        for (std::size_t j = 1; j < dim; ++j) {
            c0[j - 1] = c0[j];
        }
        c0[dim - 1] = d;
    }
    auto tlast = [&](const std::vector<double>& v) {
        double s = 0.0;
        for (std::size_t j = 1; j < phi.size(); ++j) {
            s -= phi[j] * v[dim - j];
        }
        return s;
    };
    constexpr double kEps = 1e-12; // FastKalmanFilter.eps
    const double sa2 = 1.0;              // getInnovationVariance()
    std::vector<double> c = c0;
    std::vector<double> c4 = c0;
    std::vector<double> w(dim, 0.0);
    std::vector<double> e(x.size(), 0.0);
    double h = h0;
    bool fast = false;
    const std::size_t kmax = dim - 1;
    const std::size_t tmax = std::max(phi.size(), ma.size()) - 1;
    if (x.size() < tmax) {
        return std::nullopt; // the JVM index failure on a short series
    }
    for (std::size_t i = 0; i < tmax; ++i) {
        const double root = std::sqrt(h);
        const double innov = (x[i] - w[0]) / root;
        e[i] = innov;
        const double tl = tlast(w);
        const double f = innov / root;
        for (std::size_t j = 0; j < kmax; ++j) {
            w[j] = w[j + 1] + c[j] * f;
        }
        w[kmax] = tl + c[kmax] * f;
        const double c0v = c4[0];
        const double r = c0v / h;
        h = h - c0v * r;
        if (h < sa2) { // dcmpg: a NaN h keeps NaN
            h = sa2;
        }
        if (std::isnan(h)) {
            return std::nullopt; // the ArimaException abort
        }
        if (!fast) {
            const double tl2 = tlast(c4);
            const double last_c = c[kmax];
            for (std::size_t j = 0; j < kmax; ++j) {
                const double nxt = c4[j + 1];
                if (r != 0.0) { // dcmpl ifeq: a NaN r eliminates
                    c4[j] = nxt - c[j] * r;
                    c[j] = c[j] - r * nxt;
                } else {
                    c4[j] = nxt;
                }
            }
            c4[kmax] = tl2 - r * last_c;
            c[kmax] = c[kmax] - r * tl2;
            bool settled = true;
            for (const double v : c4) {
                if (!(std::fabs(v) <= kEps)) { // dcmpl ifle: NaN keeps it slow
                    settled = false;
                    break;
                }
            }
            fast = settled;
        }
    }
    // The Durbin-Magenau tail on raw series lags (no state, no h).
    for (std::size_t t = tmax; t < x.size(); ++t) {
        double v = x[t];
        for (std::size_t j = 1; j < phi.size(); ++j) {
            v += phi[j] * x[t - j];
        }
        for (std::size_t j = 1; j < ma.size(); ++j) {
            v -= ma[j] * e[t - j];
        }
        e[t] = v;
    }
    return e;
}

std::optional<std::vector<double>> pinned_kalman_innovations(const std::vector<double>& y,
    std::size_t p, std::size_t bp, std::size_t q, std::size_t bq, int period,
    const std::vector<double>& jvm) {
    // The design-free ConcentratedLikelihoodComputer machine: KalmanFilter
    // .prepare over the stationary model at the coordinates followed by
    // sfilter, whose innovations are the likelihood's e() (the empty
    // allCoefficients branch of the item 23-B fullResiduals).
    if (y.empty()) {
        return std::nullopt;
    }
    const default_fp_environment fp_guard;
    std::vector<double> ar, ma, acf;
    std::size_t dim = 0;
    if (!stationary_setup(jvm, p, bp, q, bq, period, ar, ma, dim, acf)) {
        return std::nullopt;
    }
    kalman kf;
    kf.multi_use = false;
    kf.prepare(ar, std::move(acf), y.size(), dim);
    if (kf.failed) {
        return std::nullopt;
    }
    auto out = kf.sfilter(y);
    if (!out || kf.failed) {
        return std::nullopt;
    }
    return out;
}

} // namespace kalos::detail
