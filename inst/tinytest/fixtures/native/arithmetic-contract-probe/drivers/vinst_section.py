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
                basis = remove_observed_direction(basis, w, model.observation, w_norm,
                                                    maximum_projection_residual, interrupt);""",
    """                if (finite_factor) { P31_SCOPE(3); finite_factor->update(gain, model.observation, model.observation_variance, interrupt); }
                basis = remove_observed_direction(basis, w, model.observation, w_norm,
                                                    maximum_projection_residual, interrupt);""")
sub(q, """            if (history && basis.columns > 0) {
                if (stable_history) {
                    basis = history_loading(*stable_history, m, static_cast<std::uint64_t>(t) + 2, interrupt);""",
    """            if (history && basis.columns > 0) {
                P31_SCOPE(7);
                if (stable_history) {
                    basis = history_loading(*stable_history, m, static_cast<std::uint64_t>(t) + 2, interrupt);""")
sub(q, """            if (d4_state == 2) {
                finite_factor->predict(*d4_transition, *d4_noise, interrupt);
            } else if (d4_state == 1) {""",
    """            if (d4_state == 2) {
                { P31_SCOPE(4); finite_factor->predict(*d4_transition, *d4_noise, interrupt); }
            } else if (d4_state == 1) {""")
sub(q, """            if (t + 1 < n) {
                if (history) history->advance();""",
    """            if (t + 1 < n) {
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
