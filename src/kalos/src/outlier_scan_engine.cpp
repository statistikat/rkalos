// Self-contained scan engine for the 21-C outlier decision unit: the pinned
// ExactSingleOutlierDetector.calc() pipeline (differenced model, Ansley
// whitening, robust pivoting-QR initialization, Mad(50) scale over the ML
// residuals, per-factory T/coefficient tables and the searchMax winner).
// Every loop, comparison and constant is the literal transcription of the
// jdplus 3.9.0 bytecode qualified in docs/contracts/outlier-scoring-contract.md.
// The engine never allocates across scans and uses no BLAS/LAPACK.

#include "kalos/detail/ssq_deviances.hpp"
#include "kalos/outlier_scoring.hpp"
#include "kalos/parallel.hpp"

#include "outlier_detail.hpp"
#include "mlj_engine.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace kalos {

namespace {

using outlier_detail::dcmpl;
using outlier_detail::dcmpg;
using outlier_detail::java_max;
using outlier_detail::robust_lu_solve;

constexpr double kEpsilon = 1.1102230246251565e-16; // Constants.getEpsilon().
// Only group independent positions. Each lane keeps the scalar order of
// the AR recursion, triangular solves and dot products.
constexpr std::size_t min_scan_positions = 128;
constexpr std::size_t scan_width = 8;
using PositionRow = std::array<double, scan_width>;

struct ScanScratch {
    std::vector<double> candidate;
    std::vector<double> regression;
    std::vector<PositionRow> candidates;
    std::vector<PositionRow> projections;
};

// Dot products in QR pivot order. Pairing adjacent columns shares the
// candidate loads without changing the order of either accumulation.
void project_positions(const std::vector<PositionRow>& x, std::size_t first,
    const std::vector<double>& xl, const std::vector<int>& pivot,
    std::vector<PositionRow>& v) {
    const auto column = [&](std::size_t k) {
        return xl.data() + static_cast<std::size_t>(pivot[k]) * x.size();
    };
    std::size_t k = 0;
    for (; k + 1 < v.size(); k += 2) {
        const double* a = column(k);
        const double* b = column(k + 1);
        PositionRow left{}, right{};
        for (std::size_t i = first; i < x.size(); ++i) {
            for (std::size_t lane = 0; lane < scan_width; ++lane) {
                left[lane] += x[i][lane] * a[i];
                right[lane] += x[i][lane] * b[i];
            }
        }
        v[k] = left;
        v[k + 1] = right;
    }
    if (k < v.size()) {
        const double* a = column(k);
        PositionRow sum{};
        for (std::size_t i = first; i < x.size(); ++i)
            for (std::size_t lane = 0; lane < scan_width; ++lane)
                sum[lane] += x[i][lane] * a[i];
        v[k] = sum;
    }
}

// solve_xu across positions. Full rank and finite U were checked before
// entering the scan, so each diagonal is finite and nonzero.
void solve_positions(const std::vector<double>& u, std::vector<PositionRow>& v) {
    for (std::size_t k = 0; k < v.size(); ++k) {
        const double* column = u.data() + k * v.size();
        PositionRow values = v[k];
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t lane = 0; lane < scan_width; ++lane)
                values[lane] -= v[i][lane] * column[i];
        for (std::size_t lane = 0; lane < scan_width; ++lane)
            v[k][lane] = values[lane] / column[k];
    }
}

// ---- Polynomial / filter helpers ----------------------------------------------

// The dot / ssq / rational-function / Acvf / ModifiedLjungBox / MaLjungBox /
// triangular-solver machinery moved verbatim to src/mlj_engine.hpp (item
// 21-H) so the accept-model machine shares the identical code; names are
// brought back unchanged.
using mlj::Acvf;
using mlj::apply_backfilter;
using mlj::differencing_filter;
using mlj::poly_times;
using mlj::unit_roots_d;
using mlj::MaLjungBox;
using mlj::ModifiedLjungBox;
using mlj::dot;
using mlj::mat_mul;
using mlj::rational_coefficients;
using mlj::solve_lx;
using mlj::solve_ux;
using mlj::solve_xl;
using mlj::solve_xu;
using mlj::ssq;
using mlj::symmetric_lcholesky;


// ---- AnsleyFilter ---------------------------------------------------------------

class Ansley {
public:
    // prepare on the stationary arma (raw polynomials, leading 1) and length n.
    void prepare(std::vector<double> ar, std::vector<double> ma, std::size_t n, Acvf& acvf) {
        ar_ = std::move(ar);
        ma_ = std::move(ma);
        n_ = n;
        p_ = ar_.size() - 1;
        q_ = ma_.size() - 1;
        var_ = 1.0; // SarimaModel.getInnovationVariance()
        trivial_ = (p_ == 0 && q_ == 0);
        if (trivial_) return;
        mm_ = std::max(p_, q_ + 1);
        std::vector<double> mabuf(mm_, 0.0);
        std::vector<double> acvf_vals;
        if (p_ > 0) {
            acvf_vals = acvf.values(mm_);
            const auto psi = rational_coefficients(ma_, ar_, q_);
            for (std::size_t i = 1; i <= q_; ++i) {
                double t = ma_[i];
                for (std::size_t j = i + 1; j <= q_; ++j) t += ma_[j] * psi[j - i];
                mabuf[i] = t * var_;
            }
        }
        l_.assign(mm_ * n_, 0.0);
        for (std::size_t c = 0; c < p_; ++c) {
            double* col = &l_[c * mm_];
            for (std::size_t i = 0; i < p_ - c; ++i) col[i] = acvf_vals[i];
            for (std::size_t i = p_ - c; i < mm_; ++i) col[i] = mabuf[i];
        }
        // W = extract(0, q+1, p, n-p): rows 0..q, cols p..n-1 get the
        // MA-convolution weight of the row (overwrite; the block was zero).
        // SymmetricFilter.convolutionOf reads BackFilter weights from -q to 0.
        for (std::size_t r = 0; r <= q_ && r < mm_; ++r) {
            double w = 0.0;
            for (std::size_t i = q_ + 1; i-- > r;) w += ma_[i] * ma_[i - r];
            if (var_ != 1.0) w *= var_; // dcmpl(var, 1) != 0; var == 1 skips.
            if (dcmpl(w, 0.0) == 0) continue;
            for (std::size_t c = p_; c < n_; ++c) l_[c * mm_ + r] = w;
        }
        lcholesky();
    }

    void apply(std::vector<double>& a) const {
        if (trivial_) {
            if (var_ != 1.0) {
                const double s = std::sqrt(var_);
                for (auto& v : a) v /= s;
            }
            return;
        }
        // Pinned loop (Java ints, n-1 down to p inclusive). p_ == 0 is legal
        // (a pure MA model reaches here with a trivial AR block), so the
        // descending size_t loop must break on the inclusive bound instead of
        // testing i >= p_ (which never ends at p_ == 0).
        for (std::size_t i = n_ - 1; i >= p_; --i) {
            double s = 0.0;
            for (std::size_t k = 1; k <= p_; ++k) s += ar_[k] * a[i - k];
            a[i] += s;
            if (i == p_) break;
        }
        rsolve(a);
    }


    bool finite() const {
        const auto valid = [](double x) { return std::isfinite(x); };
        return std::all_of(ar_.begin(), ar_.end(), valid) &&
               std::all_of(l_.begin(), l_.end(), valid);
    }

    // Rows before first are zero in all lanes and need not be materialized.
    // Traverse the AR filter backwards, then substitute forwards through
    // the same banded lower triangle as rsolve.
    void apply_positions(std::vector<PositionRow>& x, std::size_t first) const {
        if (trivial_) return; // the innovation variance is always one
        for (std::size_t i = n_; i-- > std::max(p_, first);) {
            PositionRow sum{};
            const auto stop = std::min(p_, i - first);
            for (std::size_t k = 1; k <= stop; ++k)
                for (std::size_t lane = 0; lane < scan_width; ++lane)
                    sum[lane] += ar_[k] * x[i - k][lane];
            for (std::size_t lane = 0; lane < scan_width; ++lane)
                x[i][lane] += sum[lane];
        }
        for (std::size_t i = first; i < n_; ++i) {
            const double* column = l_.data() + i * mm_;
            PositionRow values;
            for (std::size_t lane = 0; lane < scan_width; ++lane)
                values[lane] = x[i][lane] / column[0];
            x[i] = values;
            const auto count = std::min(mm_, n_ - i);
            for (std::size_t t = 1; t < count; ++t)
                for (std::size_t lane = 0; lane < scan_width; ++lane)
                    x[i + t][lane] -= values[lane] * column[t];
        }
    }

private:
    // Pinned lcholesky() on the banded storage (column c = rows c..c+mm-1 of
    // the implicit lower-triangular factor): band recursion of section
    // F_AnsleyFilter.lcholesky.
    void lcholesky() {
        if (mm_ == 1) {
            for (auto& v : l_) {
                if (dcmpg(v, 0.0) <= 0) throw std::runtime_error("m_err_chol");
                v = std::sqrt(v);
            }
            return;
        }
        const std::size_t rr = mm_ - 1;
        const std::size_t rr2 = rr * rr;
        long long ptr = 0;
        for (std::size_t i = 0; i < n_; ++i) {
            double diag = l_[static_cast<std::size_t>(ptr)];
            long long lim = ptr - static_cast<long long>(rr2);
            if (lim < 0) lim = 0;
            long long k = ptr - static_cast<long long>(rr);
            while (k >= lim) {
                const double v = l_[static_cast<std::size_t>(k)];
                if (dcmpl(v, 0.0) != 0) diag -= v * v;
                k -= static_cast<long long>(rr);
            }
            if (dcmpg(diag, 0.0) <= 0) throw std::runtime_error("m_err_chol");
            diag = std::sqrt(diag);
            l_[static_cast<std::size_t>(ptr)] = diag;
            k = ptr - static_cast<long long>(rr);
            long long jj = static_cast<long long>(i) + static_cast<long long>(mm_) - 1;
            while (k >= lim) {
                const double v = l_[static_cast<std::size_t>(k)];
                if (dcmpl(v, 0.0) != 0) {
                    // Pinned bound: while (s < k + cnt), i.e. cnt - 1 updates
                    // (the pinned loop starts at s = k + 1).
                    const std::size_t cnt =
                        std::min(static_cast<std::size_t>(jj), n_) - i;
                    long long d = ptr + 1;
                    long long s = k + 1;
                    for (std::size_t t = 0; t + 1 < cnt; ++t, ++d, ++s) {
                        l_[static_cast<std::size_t>(d)] -=
                            v * l_[static_cast<std::size_t>(s)];
                    }
                }
                k -= static_cast<long long>(rr);
                --jj;
            }
            const long long end = static_cast<long long>(mm_) * (static_cast<long long>(i) + 1);
            for (long long d = ptr + 1; d < end; ++d) {
                l_[static_cast<std::size_t>(d)] /= diag;
            }
            ptr += static_cast<long long>(mm_);
        }
    }

    // rsolve: forward substitution with the banded factor (first nonzero).
    void rsolve(std::vector<double>& x) const {
        std::size_t f = 0;
        while (f < n_ && x[f] == 0.0) ++f;
        std::size_t k = f * mm_;
        for (std::size_t i = f; i < n_; ++i, k += mm_) {
            const double v = x[i] / l_[k];
            const std::size_t cnt = std::min(mm_, n_ - i);
            for (std::size_t t = 1; t < cnt; ++t) x[i + t] -= v * l_[k + t];
            x[i] = v;
        }
    }

    std::vector<double> ar_;
    std::vector<double> ma_;
    std::vector<double> l_;
    std::size_t n_ = 0;
    std::size_t p_ = 0;
    std::size_t q_ = 0;
    std::size_t mm_ = 0;
    double var_ = 1.0;
    bool trivial_ = false;
};

// ---- Mad(50) ---------------------------------------------------------------------

double mad50(const std::vector<double>& x) {
    std::vector<double> a(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) a[i] = std::fabs(x[i]);
    // Arrays.sort places NaN last; std::sort with NaN is UB — map NaN to +inf,
    // the same tail position. (Qualified fixtures are NaN-free; tiered.)
    for (auto& v : a) {
        if (std::isnan(v)) v = std::numeric_limits<double>::infinity();
    }
    std::sort(a.begin(), a.end());
    const double q = (static_cast<double>(a.size()) + 1.0) * 50.0 / 100.0;
    const int i = static_cast<int>(q);
    const double f = q - static_cast<double>(i);
    double m;
    if (dcmpg(f, 1.0e-9) < 0) {
        m = a[static_cast<std::size_t>(i) - 1];
    } else {
        m = a[static_cast<std::size_t>(i) - 1] * (1.0 - f) + a[static_cast<std::size_t>(i)] * f;
    }
    return m / standard_normal_lower_quantile(0.5 + 0.005 * 50.0); // Phi^-1(0.75)
}

// ---- HouseholderWithPivoting (full pivoting, nfixed = 0) --------------------------

struct Qr {
    std::size_t m = 0;
    std::size_t n = 0;
    std::size_t kmax = 0;                 // min(m, n)
    std::vector<double> qr;               // m x n storage, column-major
    std::vector<double> beta;             // kmax entries
    std::vector<int> pivot;               // kmax entries
};

double fast_norm2(const double* p, std::size_t n) {
    return std::sqrt(ssq(p, n));
}

struct Reflector {
    double beta = 0.0;
    double alpha = 0.0;
};

// Reflector.set(ptr, len).larfg() on the storage window [ptr, ptr + len).
// Pinned: norm = DataPointer(x).norm2(n) over the FULL window (x0 included),
// the underflow scaling multiplies the tail (n-1 entries) plus x0 and always
// recomputes the full norm on either loop exit, then beta = norm/(norm + x0)
// (0 only when norm == 0 exactly), v /= norm, x0 <- 1 + x0/norm, alpha = -norm.
Reflector larfg(std::vector<double>& storage, std::size_t ptr, std::size_t len) {
    Reflector refl;
    if (len == 0) return refl;
    double x0 = storage[ptr];
    double* v = storage.data() + ptr + 1;
    const std::size_t vn = len - 1;
    double norm = detail::pinned_data_norm2(storage.data() + ptr, len);
    const double safmin = std::numeric_limits<double>::min();
    const double underlim = safmin / kEpsilon;
    int scales = 0;
    if (dcmpl(norm, 0.0) != 0 && dcmpg(norm, underlim) < 0) {
        const double scale = 1.0 / underlim;
        while (true) {
            for (std::size_t i = 0; i < vn; ++i) v[i] *= scale;
            x0 *= scale;
            norm *= scale;
            if (dcmpg(norm, underlim) >= 0) break;
            if (++scales >= 4) break;
        }
        norm = detail::pinned_data_norm2(storage.data() + ptr, len); // Pinned recompute at both exits.
    }
    if (!(dcmpg(x0, 0.0) >= 0)) norm = -norm;
    for (int i = 0; i < scales; ++i) norm *= underlim;
    refl.beta = dcmpl(norm, 0.0) == 0 ? 0.0 : norm / (norm + x0);
    for (std::size_t i = 0; i < vn; ++i) v[i] /= norm;
    storage[ptr] = 1.0 + x0 / norm;
    refl.alpha = -norm;
    return refl;
}

// Reflector.lapply over the trailing window: dest column = rows [ptr_start..).
// dest points at the reflector's diag row for each column; v = storage[ptr+1..].
void lapply(const std::vector<double>& storage, std::size_t ptr, std::size_t len,
    const Reflector& refl, std::vector<double>& matrix, std::size_t matrix_rows,
    std::size_t first_col, std::size_t last_col, std::size_t row0) {
    const double* v = storage.data() + ptr + 1;
    for (std::size_t col = first_col; col <= last_col; ++col) {
        double* dest = matrix.data() + col * matrix_rows + row0;
        double tau = dest[0] / refl.beta;
        for (std::size_t i = 1; i < len; ++i) tau += dest[i] * v[i - 1];
        if (dcmpl(tau, 0.0) != 0) {
            dest[0] -= tau;
            const double t = -tau * refl.beta;
            for (std::size_t i = 1; i < len; ++i) dest[i] += t * v[i - 1];
        }
    }
}

// QRLeastSquaresSolver.robustLeastSquares(y, X): full-pivoting decompose,
// tol 1e-9 least squares. Returns rank, b (original order), pivot, R
// (kmax x kmax upper) and qy (Q^T y).
struct QrSolution {
    std::size_t rank;
    std::vector<double> b;
    std::vector<double> u; // rank-relevant rawR, kmax x kmax column-major
    std::vector<double> qy;
    std::vector<int> pivot;
    double ssq_err;
};

QrSolution robust_least_squares(
    const std::vector<double>& y, const std::vector<double>& x, std::size_t m, std::size_t n,
    bool group_columns) {
    Qr q;
    q.m = m;
    q.n = n;
    q.qr = x; // column-major m x n (deep copy of the design)
    q.beta.assign(n, 0.0);
    q.kmax = std::min(m, n);
    q.pivot.assign(q.kmax, 0);
    std::vector<double> cnorm(q.kmax, 0.0);
    std::vector<double> wnorm(q.kmax, 0.0);
    for (std::size_t i = 0; i < q.kmax; ++i) q.pivot[i] = static_cast<int>(i);
    for (std::size_t j = 0; j < q.kmax; ++j) {
        const double nv = fast_norm2(&q.qr[j * m], m);
        cnorm[j] = nv;
        wnorm[j] = nv;
    }
    const double lim = std::sqrt(kEpsilon);
    std::size_t ptr = 0;
    for (std::size_t k = 0; k < q.kmax; ++k) {
        std::size_t sel = k;
        for (std::size_t j = k + 1; j < q.kmax; ++j) {
            if (dcmpl(wnorm[j], wnorm[sel]) > 0) sel = j;
        }
        if (sel != k) {
            for (std::size_t i = 0; i < m; ++i) std::swap(q.qr[k * m + i], q.qr[sel * m + i]);
            std::swap(q.pivot[k], q.pivot[sel]);
            wnorm[sel] = wnorm[k];
            cnorm[sel] = cnorm[k];
        }
        const Reflector refl = larfg(q.qr, ptr, m - k);
        const std::size_t rem_cols = n > k + 1 ? n - k - 1 : 0;
        if (rem_cols > 0 && dcmpl(refl.beta, 0.0) != 0) {
            // Pinned Reflector.lapply: each trailing window column starts AT
            // the reflector's first row (bhshrink only drops the left
            // column), so dest[0] is row k and the vector runs to row m-1.
            if (group_columns && std::isfinite(refl.beta)) {
                detail::pinned_apply_reflector(q.qr.data() + ptr, m, m - k, rem_cols, refl.beta);
            } else {
                lapply(q.qr, ptr, m - k, refl, q.qr, m, k + 1, n - 1, k);
            }
        }
        q.beta[k] = refl.beta;
        q.qr[ptr] = refl.alpha;
        std::size_t col_start = ptr + m; // storage pos of R(k, k+1)
        for (std::size_t jp = k + 1; jp < q.kmax; ++jp) {
            if (dcmpl(wnorm[jp], 0.0) != 0) {
                double t = q.qr[col_start] / wnorm[jp];
                t = java_max(1.0 - t * t, 0.0); // Pinned max(1 - t*t, 0.0); NaN propagates.
                const double ratio = wnorm[jp] / cnorm[jp];
                const double upd = t * ratio * ratio;
                if (dcmpg(upd, lim) > 0) { // Pinned ifgt after dcmpg: NaN takes
                    wnorm[jp] *= std::sqrt(t); // the cheap multiply.
                } else {
                    const double nv = fast_norm2(q.qr.data() + col_start + 1, m - k - 1);
                    wnorm[jp] = nv;
                    cnorm[jp] = nv;
                }
            }
            col_start += m;
        }
        ptr += m + 1;
    }

    // leastSquares(qr, y, tol = 1e-9).
    QrSolution sol;
    sol.qy = y;
    // applyQt: forward reflector order, skip beta == 0 cells.
    {
        std::size_t pos = 0;
        for (std::size_t k = 0; k < n; ++k) {
            if (dcmpl(q.beta[k], 0.0) != 0) {
                double tau = sol.qy[k] / q.beta[k];
                for (std::size_t i = k + 1; i < m; ++i) {
                    tau += sol.qy[i] * q.qr[pos + (i - k)];
                }
                if (dcmpl(tau, 0.0) != 0) {
                    sol.qy[k] -= tau;
                    const double t = -tau * q.beta[k];
                    for (std::size_t i = k + 1; i < m; ++i) {
                        sol.qy[i] += t * q.qr[pos + (i - k)];
                    }
                }
            }
            pos += m + 1;
        }
    }
    // rawR: extract(0, n, 0, n) upper part.
    std::vector<double> u(n * n, 0.0);
    for (std::size_t c = 0; c < n; ++c) {
        for (std::size_t r = 0; r <= c && r < m; ++r) u[c * n + r] = q.qr[c * m + r];
        for (std::size_t r = c + 1; r < n && r < m; ++r) u[c * n + r] = 0.0;
    }
    sol.u = u;
    // fastRank: count |diag| > 1e-9 (dcmpl: a NaN diagonal entry does not count).
    sol.rank = 0;
    const std::size_t r = std::min(q.kmax, n);
    for (std::size_t k = 0; k < r; ++k) {
        if (dcmpl(std::fabs(u[k * n + k]), 1.0e-9) > 0) ++sol.rank;
    }
    sol.ssq_err = ssq(sol.qy.data() + r, m - r);
    solve_ux(u, r, sol.qy); // tol 0, leading r entries
    sol.b.assign(n, 0.0);
    for (std::size_t k = 0; k < r; ++k) sol.b[static_cast<std::size_t>(q.pivot[k])] = sol.qy[k];
    sol.pivot = q.pivot;
    return sol;
}

} // namespace

// ---- scan_outlier_candidates -------------------------------------------------------

OutlierScanResult scan_outlier_candidates(
    const OutlierScanRequest& request, const Interrupt& interrupt) {
    OutlierScanResult result;
    result.available = false;
    const std::size_t rows = request.series.values.size();
    result.rows = rows;
    const std::size_t nf = request.types.size();
    if (request.types.empty()) {
        throw std::invalid_argument("the scan requires at least one candidate type");
    }
    for (std::size_t i = 0; i < nf; ++i) {
        for (std::size_t j = i + 1; j < nf; ++j) {
            if (request.types[i] == request.types[j]) {
                throw std::invalid_argument("duplicate outlier candidate type");
            }
        }
    }
    if (request.period <= 1 && std::find(request.types.begin(), request.types.end(),
                                    OutlierType::SeasonalOutlier) != request.types.end()) {
        throw std::invalid_argument("the seasonal factory requires period > 1");
    }
    if (std::any_of(request.series.missing.begin(), request.series.missing.end(),
            [](std::uint8_t flag) { return flag != 0; })) {
        throw std::invalid_argument("the scan requires a complete response");
    }
    if (request.d < 0 || request.seasonal_d < 0 || request.period < 1) {
        throw std::invalid_argument("invalid differencing orders");
    }
    const std::size_t nx = request.design.columns;
    if ((rows && nx > request.design.values.max_size() / rows)
        || request.design.values.size() != nx * rows
        || request.design.coefficients.size() != nx || request.design.fixed.size() != nx) {
        throw std::invalid_argument("inconsistent regression design");
    }
    if (std::any_of(request.design.fixed.begin(), request.design.fixed.end(),
            [](std::uint8_t flag) { return flag != 0; })) {
        throw std::invalid_argument("the scan requires a fully free design");
    }
    if (std::any_of(request.design.values.begin(), request.design.values.end(),
            [](double v) { return !std::isfinite(v); })) {
        throw std::invalid_argument("the scan design must carry finite values");
    }
    if (request.excluded.size() != rows * nf) {
        throw std::invalid_argument("the exclusion table must cover rows x types");
    }
    if (request.upper_bound < request.lower_bound || request.upper_bound > rows) {
        throw std::invalid_argument("scan bounds must satisfy l <= r <= length");
    }
    if (std::isnan(request.transitory_rate)) {
        throw std::invalid_argument("the transitory rate must not be NaN");
    }
    result.t_table.assign(rows * nf, 0.0);
    result.coefficient_table.assign(rows * nf, 0.0);
    result.excluded_after = request.excluded;

    if (request.upper_bound <= request.lower_bound) {
        result.status = "empty_bounds"; // Pinned calc(): ubound <= lbound -> false.
        return result;
    }
    if (interrupt) interrupt();

    // Kalos blocks -> pinned raw polynomials (AR sign flip, MA identity),
    // transcribed verbatim into mlj::expand_sarima_polynomials (item 21-H).
    std::vector<double> ar_full{1.0};
    std::vector<double> ma_full{1.0};
    mlj::expand_sarima_polynomials(request.arma[0], request.arma[1], request.arma[2],
        request.arma[3], request.period, ar_full, ma_full);
    auto ns = differencing_filter(request.period, request.d, request.seasonal_d);
    // BackFilter applies ascending polynomial coefficients in reverse time.
    // Keep the data, design and candidate columns on the same convention.
    std::reverse(ns.begin(), ns.end());
    const std::size_t w = ns.size() - 1;
    if (rows <= w) {
        result.status = "too_short"; // Pinned "Not enough observations" -> calc false.
        return result;
    }
    const std::size_t m = rows - w;
    if (nx > m) {
        result.status = "rank_deficient";
        return result;
    }

    try {
        Acvf acvf(ma_full, ar_full);
        const auto psi = rational_coefficients(ma_full, ar_full, ma_full.size() - 1);
        Ansley ansley;
        ansley.prepare(ar_full, ma_full, m, acvf);
        // ML-residual machine over the differenced length.
        const ModifiedLjungBox mlj(ar_full, ma_full, acvf, psi, m);

        std::vector<double> ydiff(m);
        apply_backfilter(ns, request.series.values, 0, ydiff);

        std::vector<double> yl = ydiff;
        ansley.apply(yl);

        std::vector<double> xdiff;   // m x nx column-major
        std::vector<double> xl;      // whitened design
        std::vector<double> u;       // rawR (nx x nx)
        std::vector<int> pivot;
        std::vector<double> z;
        double mad = 0.0;

        const auto first = request.lower_bound, last = request.upper_bound;
        const auto width = last - first;
        const auto finite = [](double x) { return std::isfinite(x); };
        // A callback may change the rounding mode between chunks.
        bool group_positions = !interrupt && width >= min_scan_positions &&
            std::fegetround() == FE_TONEAREST && ansley.finite() &&
            std::all_of(yl.begin(), yl.end(), finite);
        if (nx > 0) {
            xdiff.resize(m * nx);
            xl.resize(m * nx);
            std::vector<double> col(m);
            for (std::size_t c = 0; c < nx; ++c) {
                apply_backfilter(ns, request.design.values, c * rows, col);
                std::copy_n(col.begin(), m, xdiff.data() + c * m);
                ansley.apply(col);
                std::copy_n(col.begin(), m, xl.data() + c * m);
            }
            group_positions = group_positions && std::all_of(xl.begin(), xl.end(), finite);
            const auto sol = robust_least_squares(yl, xl, m, nx, group_positions);
            if (sol.rank != nx) {
                result.status = "rank_deficient";
                return result;
            }
            u = sol.u;
            pivot = sol.pivot;
            z.assign(nx, 0.0);
            for (std::size_t k = 0; k < nx; ++k) {
                z[k] = dot(yl.data(), xl.data() + static_cast<std::size_t>(pivot[k]) * m, m);
            }
            solve_xu(u, nx, z);
            std::vector<double> wvec = ydiff;
            for (std::size_t k = 0; k < nx; ++k) {
                const double b = sol.b[k];
                if (dcmpl(b, 0.0) == 0) continue;
                for (std::size_t i = 0; i < m; ++i) wvec[i] -= b * xdiff[k * m + i];
            }
            mad = mad50(mlj.residuals(wvec));
        } else {
            mad = mad50(mlj.residuals(ydiff));
        }
        if (interrupt) interrupt();

        group_positions = group_positions && std::isfinite(mad) && mad > 0.0 &&
            std::all_of(u.begin(), u.end(), finite) && std::all_of(z.begin(), z.end(), finite);

        // processOutlier for each factory.
        std::vector<double> buf(2 * rows, 0.0);
        std::vector<double> xlbuf(2 * rows - w, 0.0);
        ScanScratch serial;
        serial.candidate.resize(m);
        serial.regression.resize(nx);
        if (group_positions) {
            serial.candidates.resize(m);
            serial.projections.resize(nx);
        }
#ifdef _OPENMP
        const auto work = m > parallel_work_threshold / (nx + 2)
            ? parallel_work_threshold : m * (nx + 2);
        const auto min_work_positions = (parallel_work_threshold + work - 1) / work;
        const auto min_positions = std::max(min_scan_positions, min_work_positions);
        std::fenv_t caller_environment;
        const int threads = width >= min_positions && std::fegetenv(&caller_environment) == 0
            ? parallel_info().selected_threads : 1;
        std::vector<ScanScratch> worker_scratch;
        std::vector<std::uint8_t> retry;
#endif
        for (std::size_t j = 0; j < nf; ++j) {
            buf.assign(2 * rows, 0.0);
            fill_outlier_column(request.types[j], rows, request.period,
                request.transitory_rate, buf);
            apply_backfilter(ns, buf, 0, xlbuf);
            const auto zone = outlier_excluding_zone(request.types[j], request.period);
            const auto eligible = [&](std::size_t position) {
                return position >= zone.start && position + zone.end < rows &&
                    request.excluded[position + j * rows] == 0;
            };
            const auto omit = [&](std::size_t cell) {
                result.t_table[cell] = std::nan("");
                result.coefficient_table[cell] = std::nan("");
            };
            const auto store = [&](std::size_t cell, double den, double num) {
                if (dcmpg(den, 0.0) > 0) {
                    result.t_table[cell] = num / (std::sqrt(den) * mad);
                    result.coefficient_table[cell] = num / den;
                } else {
                    result.excluded_after[cell] = 1;
                    // With a design the pinned exclusion leaves both zero.
                    if (nx == 0) omit(cell);
                }
            };
            const auto score = [&](std::size_t p, ScanScratch& scratch) {
                const std::size_t cell = p + j * rows;
                if (!eligible(p)) {
                    omit(cell);
                    return;
                }
                auto& rvec = scratch.candidate;
                auto& v = scratch.regression;
                std::copy_n(xlbuf.data() + (rows - p), m, rvec.begin());
                ansley.apply(rvec);
                double den = ssq(rvec.data(), m);
                double num = dot(rvec.data(), yl.data(), m);
                if (nx > 0) {
                    for (std::size_t k = 0; k < nx; ++k) {
                        v[k] = dot(rvec.data(),
                            xl.data() + static_cast<std::size_t>(pivot[k]) * m, m);
                    }
                    solve_xu(u, nx, v);
                    den -= ssq(v.data(), nx);
                    if (dcmpg(den, 0.0) > 0) num -= dot(z.data(), v.data(), nx);
                }
                store(cell, den, num);
            };
            const bool grouped = group_positions && std::all_of(xlbuf.begin(), xlbuf.end(), finite);
            const auto score_positions = [&](std::size_t p, ScanScratch& scratch) {
                auto& x = scratch.candidates;
                auto& v = scratch.projections;
                std::array<bool, scan_width> include;
                std::size_t active = 0;
                for (std::size_t lane = 0; lane < scan_width; ++lane) {
                    include[lane] = eligible(p + lane);
                    active += include[lane];
                }
                if (active == 0) {
                    for (std::size_t lane = 0; lane < scan_width; ++lane)
                        omit(p + lane + j * rows);
                    return true;
                }
                // Each lane starts one row earlier in the factory buffer.
                // With finite multipliers and round-to-nearest, adding either
                // sign of zero to an initial +0 leaves +0. Skip only rows
                // known to be zero in every lane.
                const double* raw = xlbuf.data() + (rows - p);
                std::size_t skip = 0;
                if (std::all_of(raw - (scan_width - 1), raw, [](double a) { return a == 0.0; }))
                    while (skip < m && raw[skip] == 0.0) ++skip;
                if (active == scan_width) {
                    for (std::size_t i = skip; i < m; ++i)
                        for (std::size_t lane = 0; lane < scan_width; ++lane)
                            x[i][lane] = *(raw + i - lane);
                } else {
                    for (std::size_t i = skip; i < m; ++i)
                        for (std::size_t lane = 0; lane < scan_width; ++lane)
                            x[i][lane] = include[lane] ? *(raw + i - lane) : 0.0;
                }
                ansley.apply_positions(x, skip);
                PositionRow den{}, num{};
                for (std::size_t i = skip; i < m; ++i) {
                    for (std::size_t lane = 0; lane < scan_width; ++lane) {
                        den[lane] += x[i][lane] * x[i][lane];
                        num[lane] += x[i][lane] * yl[i];
                    }
                }
                if (nx > 0) {
                    project_positions(x, skip, xl, pivot, v);
                    solve_positions(u, v);
                    PositionRow norm{}, projected{};
                    for (std::size_t k = 0; k < nx; ++k) {
                        for (std::size_t lane = 0; lane < scan_width; ++lane) {
                            norm[lane] += v[k][lane] * v[k][lane];
                            projected[lane] += z[k] * v[k][lane];
                        }
                    }
                    for (std::size_t lane = 0; lane < scan_width; ++lane) {
                        den[lane] -= norm[lane];
                        num[lane] -= projected[lane];
                    }
                }
                // Finite inputs can still overflow. Retry the whole group
                // with scalar arithmetic before publishing any of its cells.
                if (!std::all_of(den.begin(), den.end(), finite) ||
                    !std::all_of(num.begin(), num.end(), finite)) return false;
                for (std::size_t lane = 0; lane < scan_width; ++lane) {
                    const auto cell = p + lane + j * rows;
                    if (include[lane]) store(cell, den[lane], num[lane]);
                    else omit(cell);
                }
                return true;
            };
            const auto score_range = [&](std::size_t begin, std::size_t end, ScanScratch& scratch) {
                if (grouped) {
                    while (end - begin >= scan_width && score_positions(begin, scratch))
                        begin += scan_width;
                }
                for (auto p = begin; p < end; ++p) score(p, scratch);
            };
#ifdef _OPENMP
            std::size_t eligible_count = 0;
            if (threads > 1) {
                for (auto p = first; p < last && eligible_count < min_positions; ++p)
                    eligible_count += eligible(p);
            }
            if (eligible_count >= min_positions) {
                if (worker_scratch.empty()) {
                    worker_scratch.assign(threads, serial);
                    retry.resize(threads);
                }
                // Callback-free grouped scans need no interrupt checkpoints.
                // Pair early and late ranges to balance long and short tails.
                const bool mirror = grouped;
                const auto chunk_size = mirror ? width :
                    std::max(static_cast<std::size_t>(threads), parallel_chunk_work / work);
                for (auto begin = first; begin < last;) {
                    if (interrupt) interrupt();
                    const auto count = std::min(chunk_size, last - begin);
                    const int blocks = static_cast<int>(
                        std::min(static_cast<std::size_t>(threads), count));
                    const int parts = mirror ? 2 * blocks : blocks;
                    const auto boundary = [&](int part) {
                        // Split before multiplying, even for full-width scans.
                        const auto offset = (count / parts) * part + (count % parts) * part / parts;
                        // Keep just one scalar tail for the full scan.
                        if (mirror && part != parts)
                            return begin + std::min(count, (offset + scan_width / 2) / scan_width * scan_width);
                        return begin + offset;
                    };
                    std::fill_n(retry.begin(), blocks, 0);
#pragma omp parallel for schedule(static) num_threads(blocks) if(blocks > 1)
                    for (int block = 0; block < blocks; ++block) {
                        const detail::ParallelFloatingEnvironment environment(caller_environment);
                        if (!environment.ready()) {
                            retry[block] = true;
                            continue;
                        }
                        try {
                            score_range(boundary(block), boundary(block + 1), worker_scratch[block]);
                            if (mirror) {
                                const int other = parts - block - 1;
                                score_range(boundary(other), boundary(other + 1), worker_scratch[block]);
                            }
                        } catch (...) {
                            retry[block] = true;
                        }
                    }
                    if (std::any_of(retry.begin(), retry.begin() + blocks,
                                    [](std::uint8_t flag) { return flag != 0; })) {
                        // Reset the whole chunk (both halves if mirrored) and
                        // replay in position order to retain the first failure.
                        const auto offset = j * rows + begin;
                        std::fill_n(result.t_table.begin() + offset, count, 0.0);
                        std::fill_n(result.coefficient_table.begin() + offset, count, 0.0);
                        std::copy_n(request.excluded.begin() + offset, count,
                                    result.excluded_after.begin() + offset);
                        score_range(begin, begin + count, serial);
                    }
                    begin += count;
                }
            } else
#endif
            {
                score_range(request.lower_bound, request.upper_bound, serial);
            }
            if (interrupt) interrupt();
        }

        // searchMax: column-major scan, weights all 1.0.
        double best = 0.0;
        long long idx = -1;
        long long k = 0;
        for (std::size_t j = 0; j < nf; ++j) {
            for (std::size_t i = 0; i < rows; ++i, ++k) {
                const double v2 = std::fabs(result.t_table[static_cast<std::size_t>(k)]);
                if (dcmpl(v2, best) > 0) {
                    idx = k;
                    best = v2;
                }
            }
            if (idx == -1) {
                // Pinned oMax escape: getMaxTStat would throw; the driver
                // treats the sentinel as "stop" (see the contract).
                result.available = true;
                result.status = "ok";
                result.max_position = OutlierScanResult::max_type_sentinel;
                result.max_type = OutlierScanResult::max_type_sentinel;
                result.max_t_stat = 0.0;
                return result;
            }
        }
        result.max_position = static_cast<std::size_t>(idx) % rows;
        result.max_type = static_cast<std::size_t>(idx) / rows;
        result.max_t_stat = result.t_table[static_cast<std::size_t>(idx)];
        result.available = true;
        result.status = "ok";
        return result;
    } catch (const std::invalid_argument&) {
        throw; // Request-level problems stay errors (fail-closed).
    } catch (const std::exception&) {
        // Pinned calc() catches every exception and returns false.
        result.status = "whitening_failed";
        result.available = false;
        return result;
    }
}

} // namespace kalos
