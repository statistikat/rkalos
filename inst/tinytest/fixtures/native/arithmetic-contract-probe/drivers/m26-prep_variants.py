#!/usr/bin/env python3
"""m26 arithmetic-contract probe: build variant source trees in scratch by
copying the certified clone at 27db83f and applying exact, assert-guarded
source patches. Nothing touches any repository working tree."""
import os, shutil, subprocess, sys

ROOT = "/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perf"
CLONE = "/data/home/kowa/seasonaladjustment/tmp_opencode/m26-perfclone"
VARIANTS = os.path.join(ROOT, "src-variants")

def fresh_tree(name):
    dst = os.path.join(VARIANTS, name)
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(CLONE, dst, ignore=shutil.ignore_patterns(".git"), symlinks=False)
    return dst

def sub(path, old, new, count=1):
    text = open(path).read()
    n = text.count(old)
    assert n == count, f"{path}: pattern occurs {n} times, expected {count}:\n{old[:160]}"
    open(path, "w").write(text.replace(old, new))

FSF = "src/finite_state_factor.cpp"
DSS = "src/diffuse_state_space.cpp"
FSH = "include/kalos/finite_state_factor.hpp"

# ---------------------------------------------------------------- vfast
t = fresh_tree("vfast")
sub(os.path.join(t, "CMakeLists.txt"),
    "target_compile_options(kalos PUBLIC -ffp-contract=off)",
    "target_compile_options(kalos PUBLIC -ffp-contract=fast)", count=1)
print("vfast patched")

# ---------------------------------------------------------------- vdbl
t = fresh_tree("vdbl")
p = os.path.join(t, FSF)
sub(p, "        long double value = 0;\n        for (std::size_t i = 0; i < m; ++i) value += static_cast<long double>(z[i]) * factor_(i, j);\n        result[j] = checked(value);",
      "        double value = 0;  // m26 vdbl: double-width accumulation policy\n        for (std::size_t i = 0; i < m; ++i) value += z[i] * factor_(i, j);\n        result[j] = checked(value);")
sub(p, "        long double value = 0;\n        for (std::size_t j = 0; j < m; ++j) value += static_cast<long double>(factor_(i, j)) * w[j];\n        pz[i] = checked(value);",
      "        double value = 0;  // m26 vdbl\n        for (std::size_t j = 0; j < m; ++j) value += factor_(i, j) * w[j];\n        pz[i] = checked(value);")
sub(p, "            qr_input_[j + rows * i] = checked(static_cast<long double>(factor[i + m * j]) -\n                                              static_cast<long double>(gain[i]) * w[j]);",
      "            qr_input_[j + rows * i] = checked(factor[i + m * j] - gain[i] * w[j]);  // m26 vdbl")
sub(p, "            long double value = 0;\n            for (std::size_t pos = row_offsets[i]; pos < row_offsets[i + 1]; ++pos) {\n                const std::size_t k = nonzero_columns[pos];\n                value += static_cast<long double>(transition_values[i + k * m]) * factor_values[k + j * m];\n            }\n            qr_input_[j + rows * i] = checked(value);",
      "            double value = 0;  // m26 vdbl\n            for (std::size_t pos = row_offsets[i]; pos < row_offsets[i + 1]; ++pos) {\n                const std::size_t k = nonzero_columns[pos];\n                value += transition_values[i + k * m] * factor_values[k + j * m];\n            }\n            qr_input_[j + rows * i] = checked(value);")
sub(p, "            long double value = 0;\n            for (std::size_t k = 0; k < m; ++k) value += static_cast<long double>(factor_(i, k)) * factor_(j, k);\n            result(i, j) = result(j, i) = checked(value);",
      "            double value = 0;  // m26 vdbl\n            for (std::size_t k = 0; k < m; ++k) value += factor_(i, k) * factor_(j, k);\n            result(i, j) = result(j, i) = checked(value);")
q = os.path.join(t, DSS)
sub(q, "        long double predicted = mean;\n        for (std::size_t i = 0; i < m; ++i) predicted += static_cast<long double>(model.observation[i]) * state[i];",
      "        double predicted = mean;  // m26 vdbl\n        for (std::size_t i = 0; i < m; ++i) predicted += model.observation[i] * state[i];")
sub(q, "            for (std::size_t i = 0; i < m; ++i) state[i] = checked(static_cast<long double>(state[i]) + static_cast<long double>(gain[i]) * innovation);",
      "            for (std::size_t i = 0; i < m; ++i) state[i] = checked(state[i] + gain[i] * innovation);  // m26 vdbl")
sub(q, "                for (std::size_t i = 0; i < d4_r; ++i) {\n                    long double value = 0;\n                    for (std::size_t j = 0; j < d4_r; ++j)\n                        value += static_cast<long double>((*d4_transition)(i, j)) * state[j];\n                    d4_state_scratch[i] = checked(value);\n                }",
      "                for (std::size_t i = 0; i < d4_r; ++i) {  // m26 vdbl\n                    double value = 0;\n                    for (std::size_t j = 0; j < d4_r; ++j)\n                        value += (*d4_transition)(i, j) * state[j];\n                    d4_state_scratch[i] = checked(value);\n                }")
print("vdbl patched")

# ---------------------------------------------------------------- vkahan
t = fresh_tree("vkahan")
p = os.path.join(t, FSF)
kahan_pre = "        long double comp = 0;  // m26 vkahan compensated accumulation\n"
sub(p, "        long double value = 0;\n        for (std::size_t i = 0; i < m; ++i) value += static_cast<long double>(z[i]) * factor_(i, j);\n        result[j] = checked(value);",
      "        long double value = 0, comp = 0;  // m26 vkahan\n        for (std::size_t i = 0; i < m; ++i) {\n            const long double yv = static_cast<long double>(z[i]) * factor_(i, j) - comp;\n            const long double tv = value + yv; comp = (tv - value) - yv; value = tv;\n        }\n        result[j] = checked(value);")
sub(p, "        long double value = 0;\n        for (std::size_t j = 0; j < m; ++j) value += static_cast<long double>(factor_(i, j)) * w[j];\n        pz[i] = checked(value);",
      "        long double value = 0, comp = 0;  // m26 vkahan\n        for (std::size_t j = 0; j < m; ++j) {\n            const long double yv = static_cast<long double>(factor_(i, j)) * w[j] - comp;\n            const long double tv = value + yv; comp = (tv - value) - yv; value = tv;\n        }\n        pz[i] = checked(value);")
sub(p, "            qr_input_[j + rows * i] = checked(static_cast<long double>(factor[i + m * j]) -\n                                              static_cast<long double>(gain[i]) * w[j]);",
      "            qr_input_[j + rows * i] = checked(factor[i + m * j] - gain[i] * w[j]);  // m26 vkahan: exact binary64 difference (single-op sites need no compensation)")
sub(p, "            long double value = 0;\n            for (std::size_t pos = row_offsets[i]; pos < row_offsets[i + 1]; ++pos) {\n                const std::size_t k = nonzero_columns[pos];\n                value += static_cast<long double>(transition_values[i + k * m]) * factor_values[k + j * m];\n            }\n            qr_input_[j + rows * i] = checked(value);",
      "            long double value = 0, comp = 0;  // m26 vkahan\n            for (std::size_t pos = row_offsets[i]; pos < row_offsets[i + 1]; ++pos) {\n                const std::size_t k = nonzero_columns[pos];\n                const long double yv = static_cast<long double>(transition_values[i + k * m]) * factor_values[k + j * m] - comp;\n                const long double tv = value + yv; comp = (tv - value) - yv; value = tv;\n            }\n            qr_input_[j + rows * i] = checked(value);")
print("vkahan patched")

# ---------------------------------------------------------------- vnb1 (lwork policy behind env switch)
t = fresh_tree("vnb1")
p = os.path.join(t, FSF)
sub(p, """        qr_workspace_.resize(static_cast<std::size_t>(workspace_size(query, cols)));
        qr_workspace_rows_ = rows;""",
    """        int wanted = workspace_size(query, cols);
        // m26 probe: LAPACK working-size policy switch (P31_LWORK=min|head|big).
        // min shrinks lwork so DGEQRF's internal NB selection drops to the
        // unblocked path; big inflates lwork with NB selection unchanged.
        static const char* policy = getenv("P31_LWORK");
        if (policy) {
            if (strcmp(policy, "min") == 0) wanted = static_cast<int>(cols);
            else if (strcmp(policy, "big") == 0) wanted = 4 * wanted;
        }
        qr_workspace_.resize(static_cast<std::size_t>(wanted));
        qr_workspace_rows_ = rows;""")
sub(p, "#include <utility>", "#include <utility>\n#include <cstdlib>\n#include <cstring>")
print("vnb1 patched")

# ---------------------------------------------------------------- vbuf
t = fresh_tree("vbuf")
h = os.path.join(t, FSH)
sub(h, """    std::size_t post_pivot_rebuild_count() const { return post_pivot_rebuild_count_; }""",
    """    std::size_t post_pivot_rebuild_count() const { return post_pivot_rebuild_count_; }
    // m26 probe (vbuf): buffer-reuse variants. Same operations, same order,
    // caller-owned persistent outputs; no per-call allocation.
    void observation_loading_into(const std::vector<double>& z, std::vector<double>& out,
                                  const Interrupt& interrupt) const;
    void observation_into(const std::vector<double>& z, double h, long double& variance,
                          std::vector<double>& pz, const Interrupt& interrupt) const;""")
p = os.path.join(t, FSF)
# persistent compress result + pointer-local observation dots + into-variants
sub(p, """void FiniteStateFactor::compress_transpose(std::size_t rows, const Interrupt& interrupt) {""",
    """void FiniteStateFactor::observation_loading_into(const std::vector<double>& z,
                                                 std::vector<double>& out,
                                                 const Interrupt& interrupt) const {
    // m26 probe (vbuf): identical term order and long-double accumulation to
    // observation_loading, pointer-local reads, caller-owned buffer.
    const auto m = dimension();
    if (z.size() != m) throw std::invalid_argument("finite state observation dimensions must agree");
    for (const auto value : z) if (!std::isfinite(value)) throw std::invalid_argument("finite state observation coefficients must be finite");
    out.assign(m, 0);
    const auto& fv = factor_.values();
    for (std::size_t j = 0; j < m; ++j) {
        checkpoint(interrupt);
        long double value = 0;
        for (std::size_t i = 0; i < m; ++i) value += static_cast<long double>(z[i]) * fv[i + m * j];
        out[j] = checked(value);
    }
}

void FiniteStateFactor::observation_into(const std::vector<double>& z, double h,
                                         long double& variance, std::vector<double>& pz,
                                         const Interrupt& interrupt) const {
    check_variance(h);
    observation_loading_into(z, scratch_w_, interrupt);
    const auto m = dimension();
    double norm = std::sqrt(h);
    for (const auto value : scratch_w_) norm = checked(kalos::detail::glibc_hypot(norm, value));
    variance = checked(static_cast<long double>(norm) * norm);
    if (norm != 0 && variance == 0) throw std::underflow_error("finite innovation variance underflows");
    pz.assign(m, 0);
    const auto& fv = factor_.values();
    const auto& w = scratch_w_;
    for (std::size_t i = 0; i < m; ++i) {
        long double value = 0;
        for (std::size_t j = 0; j < m; ++j) value += static_cast<long double>(fv[i + m * j]) * w[j];
        pz[i] = checked(value);
    }
}

void FiniteStateFactor::compress_transpose(std::size_t rows, const Interrupt& interrupt) {""")
sub(p, """    DenseMatrix result(m, m);
    auto& result_values = result.values();
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = j; i < m; ++i) result_values[i + m * j] = checked(qr_input_[j + rows * i]);
    }
    factor_ = std::move(result);
    ++compression_count_;""",
    """    // m26 probe (vbuf): reuse factor_'s storage directly. The lower triangle
    // of the fresh R depends only on qr_input_ (not on the old factor_), and
    // the strict upper triangle is zero-filled exactly as the fresh matrix's
    // default-initialised storage, so the resulting bits are unchanged and the
    // per-compression DenseMatrix acquisition is elided.
    auto& result_values = factor_.values();
    std::fill(result_values.begin(), result_values.end(), 0.0);
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = j; i < m; ++i) result_values[i + m * j] = checked(qr_input_[j + rows * i]);
    }
    ++compression_count_;""")
sub(h, """    std::vector<double> qr_input_;""",
    """    std::vector<double> qr_input_;
    mutable std::vector<double> scratch_w_;   // m26 probe (vbuf) persistent loading buffer""")
print("vbuf header/factor patched")
q = os.path.join(t, DSS)
sub(q, """std::vector<double> observation_loading(const std::vector<double>& z, const Basis& basis) {
    std::vector<double> result(basis.columns, 0);
    for (std::size_t j = 0; j < basis.columns; ++j) {
        long double value = 0;
        for (std::size_t i = 0; i < basis.rows; ++i) value += static_cast<long double>(z[i]) * basis(i, j);
        result[j] = checked(value);
    }
    return result;
}""",
    """std::vector<double> observation_loading(const std::vector<double>& z, const Basis& basis) {
    std::vector<double> result(basis.columns, 0);
    for (std::size_t j = 0; j < basis.columns; ++j) {
        long double value = 0;
        for (std::size_t i = 0; i < basis.rows; ++i) value += static_cast<long double>(z[i]) * basis(i, j);
        result[j] = checked(value);
    }
    return result;
}

// m26 probe (vbuf): same terms and order into a persistent caller buffer.
void observation_loading_into(const std::vector<double>& z, const Basis& basis,
                              std::vector<double>& out) {
    out.assign(basis.columns, 0);
    for (std::size_t j = 0; j < basis.columns; ++j) {
        long double value = 0;
        for (std::size_t i = 0; i < basis.rows; ++i) value += static_cast<long double>(z[i]) * basis(i, j);
        out[j] = checked(value);
    }
}""")
sub(q, """    std::vector<double> d4_pz, d4_state_scratch, d4_gain_r;""",
    """    std::vector<double> d4_pz, d4_state_scratch, d4_gain_r;
    // m26 probe (vbuf): persistent per-step buffers (zeroed/reassigned in full
    // each step, so buffer reuse carries no stale bits).
    std::vector<double> vbuf_gain(m, 0), vbuf_w;
    std::vector<double> vbuf_pz_full;""")
sub(q, """            auto projected = finite_factor->observation(d4_observation, model.observation_variance, interrupt);
            // Case E4: the r-wide loading moves out directly; the gain
            // division below reads it (case E3), so the m-wide zero
            // padding and its copy — which only re-created exact +0
            // entries at the certified positions — are not computed.
            d4_pz = std::move(projected.pz);
            finite_f = projected.variance;""",
    """            // m26 probe (vbuf): write the r-wide loading directly into d4_pz.
            finite_factor->observation_into(d4_observation, model.observation_variance,
                                            finite_f, d4_pz, interrupt);""")
sub(q, """        } else if (finite_factor) {
            auto projected = finite_factor->observation(model.observation, model.observation_variance, interrupt);
            pz = std::move(projected.pz);
            finite_f = projected.variance;""",
    """        } else if (finite_factor) {
            finite_factor->observation_into(model.observation, model.observation_variance,
                                            finite_f, vbuf_pz_full, interrupt);
            pz = vbuf_pz_full;""")
sub(q, """        auto w = observation_loading(model.observation, basis);
        double w_norm = norm(w);""",
    """        observation_loading_into(model.observation, basis, vbuf_w);
        auto& w = vbuf_w;
        double w_norm = norm(w);""")
sub(q, """            std::vector<double> gain(m, 0);""",
    """            std::fill(vbuf_gain.begin(), vbuf_gain.end(), 0.0);
            auto& gain = vbuf_gain;""")
print("vbuf filter patched")

# ---------------------------------------------------------------- vinst (CLOCK_MONOTONIC section scopes)
t = fresh_tree("vinst")
insth = '''
// m26 probe (vinst): in-process CLOCK_MONOTONIC section scopes. Measurement
// only; execution order and values unchanged (byte-identity gated via
// p31-dump against build-head).
namespace kalos { namespace p31inst {
struct Secs { double ns[12] = {}; unsigned long long calls[12] = {}; const char* names[12] = {
    "pre_loop", "unused_loop", "obs_branch", "upd_call", "pred_call", "hist_scratch",
    "step_tail", "basis_scratch", "fsf_upd_asm", "fsf_pred_asm",
    "fsf_cmp_lapack", "fsf_extract"}; };
inline Secs& g() { static Secs s; return s; }
inline double stamp() { struct timespec now; clock_gettime(CLOCK_MONOTONIC, &now);
    return static_cast<double>(now.tv_sec) * 1e9 + static_cast<double>(now.tv_nsec); }
struct Scope {
    int slot; double start;
    explicit Scope(int s) : slot(s), start(stamp()) {}
    ~Scope() { g().ns[slot] += stamp() - start; ++g().calls[slot]; }
};
}}
#define P31_SCOPE(slot) ::kalos::p31inst::Scope p31_scope_##slot(slot)
'''
for rel in (FSF, DSS):
    p = os.path.join(t, rel)
    text = open(p).read()
    first = text.index("\n", text.index("#include")) + 1
    text = text[:first] + "\n#include <time.h>\n#include <cstdio>\n" + insth + text[first:]
    open(p, "w").write(text)
q = os.path.join(t, DSS)
sub(q, """    const auto process = gram(model.noise_loading);""",
    """    const double p31_t_pre = kalos::p31inst::stamp();
    const auto process = gram(model.noise_loading);""")
sub(q, """    bool observation_null_certified = false;
    for (std::size_t t = 0; t < n; ++t) {""",
    """    bool observation_null_certified = false;
    kalos::p31inst::g().ns[0] += kalos::p31inst::stamp() - p31_t_pre;
    ++kalos::p31inst::g().calls[0];
    for (std::size_t t = 0; t < n; ++t) {""")
sub(q, """        long double finite_f = model.observation_variance;
        if (d4_state == 2) {""",
    """        { struct p31_guard { double a; p31_guard() : a(kalos::p31inst::stamp()) {}
              ~p31_guard() { kalos::p31inst::g().ns[2] += kalos::p31inst::stamp() - a;
                             ++kalos::p31inst::g().calls[2]; } } p31_obs;
        long double finite_f = model.observation_variance;
        if (d4_state == 2) {""")
# close the guard right after finite_variances[t] is set: the branch that follows re-enters
# update territory, so bound the scope at the named variance line.
sub(q, """        finite_variances[t] = checked(finite_f);""",
    """        finite_variances[t] = checked(finite_f); }""")
sub(q, """                    for (std::size_t i = 0; i < d4_r; ++i) d4_gain_r[i] = gain[i];
                    finite_factor->update(d4_gain_r, d4_observation, model.observation_variance, interrupt);""",
    """                    for (std::size_t i = 0; i < d4_r; ++i) d4_gain_r[i] = gain[i];
                    { P31_SCOPE(3); finite_factor->update(d4_gain_r, d4_observation, model.observation_variance, interrupt); }""")
sub(q, """                if (finite_factor) finite_factor->update(gain, model.observation, model.observation_variance, interrupt);
                else p = joseph(p, gain, model.observation, model.observation_variance);""",
    """                if (finite_factor) { P31_SCOPE(3); finite_factor->update(gain, model.observation, model.observation_variance, interrupt); }
                else p = joseph(p, gain, model.observation, model.observation_variance);""")
sub(q, """            if (basis.columns > 0) {
                if (stable_history) {
                    basis = history_loading(*stable_history, m, static_cast<std::uint64_t>(t) + 2, interrupt);""",
    """            if (basis.columns > 0) {
                P31_SCOPE(7);
                if (stable_history) {
                    basis = history_loading(*stable_history, m, static_cast<std::uint64_t>(t) + 2, interrupt);""")
sub(q, """            if (d4_state == 2) {
                finite_factor->predict(*d4_transition, *d4_noise, interrupt);
            } else if (d4_state == 1) {""",
    """            if (d4_state == 2) {
                { P31_SCOPE(4); finite_factor->predict(*d4_transition, *d4_noise, interrupt); }
            } else if (d4_state == 1) {""")
sub(q, """        if (t + 1 < n) {
            if (history) history->advance();""",
    """        if (t + 1 < n) {
            { P31_SCOPE(5); if (history) history->advance(); }""")
sub(q, """            observation_null_certified = true;
            if (stable_history) stable_history->observe(static_cast<std::uint64_t>(t) + 1, interrupt);""",
    """            observation_null_certified = true;
            { P31_SCOPE(5); if (stable_history) stable_history->observe(static_cast<std::uint64_t>(t) + 1, interrupt); }""")
sub(q, """        rank_after[t] = basis.columns;""",
    """        P31_SCOPE(6);
        rank_after[t] = basis.columns;""")
p = os.path.join(t, FSF)
sub(p, """    qr_input_.resize(rows * m);
    const auto& factor = factor_.values();
    const auto root_h = std::sqrt(h);""",
    """    qr_input_.resize(rows * m);
    P31_SCOPE(8);
    const auto& factor = factor_.values();
    const auto root_h = std::sqrt(h);""")
sub(p, """    const int work_size = static_cast<int>(qr_workspace_.size());
    lapack::dgeqrf(&nrows, &cols, qr_input_.data(), &nrows, tau.data(), qr_workspace_.data(), &work_size, &info);
    checkpoint(interrupt);
    if (info != 0) throw std::runtime_error("finite state QR compression failed");
    DenseMatrix result(m, m);
    auto& result_values = result.values();
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = j; i < m; ++i) result_values[i + m * j] = checked(qr_input_[j + rows * i]);
    }
    factor_ = std::move(result);
    ++compression_count_;""",
    """    const int work_size = static_cast<int>(qr_workspace_.size());
    { P31_SCOPE(10); lapack::dgeqrf(&nrows, &cols, qr_input_.data(), &nrows, tau.data(), qr_workspace_.data(), &work_size, &info); }
    checkpoint(interrupt);
    if (info != 0) throw std::runtime_error("finite state QR compression failed");
    P31_SCOPE(11);
    DenseMatrix result(m, m);
    auto& result_values = result.values();
    for (std::size_t j = 0; j < m; ++j) {
        for (std::size_t i = j; i < m; ++i) result_values[i + m * j] = checked(qr_input_[j + rows * i]);
    }
    factor_ = std::move(result);
    ++compression_count_;""")
sub(p, """    const auto rows = m + noise_loading.columns();
    qr_input_.resize(rows * m);
    for (std::size_t j = 0; j < m; ++j) {""",
    """    const auto rows = m + noise_loading.columns();
    qr_input_.resize(rows * m);
    P31_SCOPE(9);
    for (std::size_t j = 0; j < m; ++j) {""")
# accessor implementations (single copy, in the filter TU)
p = os.path.join(t, DSS)
text = open(p).read()
text += '''
extern "C" void p31_inst_reset() { kalos::p31inst::g() = kalos::p31inst::Secs{}; }
extern "C" void p31_inst_dump() {
    for (int i = 0; i < 12; ++i)
        std::printf("SECTION %s ns=%.0f calls=%llu\\n", kalos::p31inst::g().names[i],
                    kalos::p31inst::g().ns[i], kalos::p31inst::g().calls[i]);
    std::fflush(stdout);
}
'''
open(p, "w").write(text)
print("vinst patched")
print("ALL TREES READY")
