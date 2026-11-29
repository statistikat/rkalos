#ifndef KALOS_FINITE_STATE_FACTOR_HPP
#define KALOS_FINITE_STATE_FACTOR_HPP

#include "linear_algebra.hpp"

#include <cstddef>
#include <vector>

namespace kalos {
namespace detail {

struct FiniteObservation {
    double variance;
    std::vector<double> pz;
};

// Validated transition and disturbance loadings for repeated predictions.
// Entries in each row retain their original dot product order.
class FiniteStatePrediction {
public:
    FiniteStatePrediction(const DenseMatrix& transition, const DenseMatrix& noise_loading,
                          const Interrupt& interrupt);

private:
    friend class FiniteStateFactor;
    struct Entry {
        std::size_t column;
        double value;
    };
    DenseMatrix noise_loading_;
    std::vector<std::size_t> row_offsets_;
    std::vector<Entry> entries_;
    bool single_noise_hessenberg_ = false;
};

// A unit-scale finite covariance P=C C'. Unlike a Cholesky covariance API,
// zero/rank-deficient factors are allowed. QR compression keeps all columns;
// it never decides the diffuse rank or drops weak positive finite directions.
class FiniteStateFactor {
public:
    explicit FiniteStateFactor(const DenseMatrix& covariance,
                               const Interrupt& interrupt = {});
    std::size_t dimension() const { return factor_.rows(); }
    std::size_t compression_count() const { return compression_count_; }
    std::size_t clipped_negative_count() const { return clipped_negative_count_; }
    double initialization_residual() const { return initialization_residual_; }

    FiniteObservation observation(const std::vector<double>& z, double h,
                                   const Interrupt& interrupt = {}) const;
    void update(const std::vector<double>& gain, const std::vector<double>& z,
                 double h, const Interrupt& interrupt = {});
    void predict(const DenseMatrix& transition, const DenseMatrix& noise_loading,
                  const Interrupt& interrupt = {});
    void predict(const FiniteStatePrediction& prediction, const Interrupt& interrupt);
    DenseMatrix covariance(const Interrupt& interrupt = {}) const;

    // Item-29 design D4 (docs/item29-diffuse-filter-probe-2026-11-26.md §4
    // E2, §6 D4). A canonical zero-observation-variance SARIMA filter proves
    // P^+Z = 0 after every observed update, so once its diffuse pivots are
    // exhausted the history rows of this factor carry only rounding-level
    // residuals of a mathematically zero block (the E2 induction of
    // docs/item29-diffuse-filter-probe-2026-11-26.md §4). The two certify_
    // helpers measure that premise at the current factor and return whether
    // it sits at rounding level against the house 512*eps*dimension band;
    // they never change the factor. compress_to_stationary_block replaces the
    // factor by the r-wide Householder compression of its stationary rows
    // (the one re-association of the certified-zero drop); it fails loudly on
    // a rejected precondition, never silently falls back. Selection between
    // the full-m and reduced-r recursions is owned by the filter and made
    // observable through DiffuseNumerics — both recursions stay exact.
    bool certify_observation_nullity(const std::vector<double>& z,
                                     double& relative_residual) const;
    bool certify_history_block(std::size_t stationary_rows,
                               double& relative_residual,
                               const Interrupt& interrupt = {}) const;
    void compress_to_stationary_block(std::size_t stationary_rows,
                                      const Interrupt& interrupt = {});
    std::size_t post_pivot_rebuild_count() const { return post_pivot_rebuild_count_; }
    // vbuf adoption (maintainer ruling 2026-11-29, arithmetic-contract probe
    // dossier tmp_opencode/m26-perf/ARITHMETIC-CONTRACT-PROBE-2026-11-29.md
    // option 1): buffer-reuse siblings of observation/observation_loading.
    // Same operations, same term order and accumulation widths, caller-owned
    // persistent outputs; no per-call allocation. The time recursion is
    // serial (OpenMP contract) and these buffers are per-factor-instance,
    // not global.
    void observation_loading_into(const std::vector<double>& z, std::vector<double>& out,
                                  const Interrupt& interrupt) const;
    void observation_into(const std::vector<double>& z, double h, long double& variance,
                          std::vector<double>& pz, std::vector<double>& loading,
                          const Interrupt& interrupt) const;
    // The loading is C' z from observation_into() on this factor before any
    // update or prediction.
    void update_from_loading(const std::vector<double>& gain, const std::vector<double>& loading,
                             double h, const Interrupt& interrupt);
    double post_pivot_rebuild_residual() const { return post_pivot_rebuild_residual_; }

private:
    enum class Compression { general, triangular, prediction_hessenberg };
    std::vector<double> observation_loading(const std::vector<double>& z,
                                            const Interrupt& interrupt) const;
    void compress_transpose(std::size_t rows, const Interrupt& interrupt,
                            Compression compression = Compression::general);

    DenseMatrix factor_;
    std::size_t post_pivot_rebuild_count_ = 0;
    double post_pivot_rebuild_residual_ = 0;
    // QR uses the transposed loading directly. Both buffers belong to this filter.
    std::vector<double> qr_input_;
    std::vector<double> qr_workspace_;
    std::size_t qr_workspace_rows_ = 0;
    std::size_t compression_count_ = 0;
    std::size_t clipped_negative_count_ = 0;
    double initialization_residual_ = 0;
};

} // namespace detail
} // namespace kalos
#endif
