#ifndef RKALOS_BATCH_JOB_HPP
#define RKALOS_BATCH_JOB_HPP

#include <Rcpp.h>
#include <utility>
#include <optional>
#include <type_traits>

// A job owns all estimator inputs before the scheduler starts. Only fit()
// is called on a worker; conversion and destruction of R objects stay on
// the R thread. The scalar and batch routes share the same serializers.
namespace rkalos_batch {
struct Job {
    virtual ~Job() = default;
    virtual void fit() = 0;
    virtual Rcpp::List collect() = 0;
};

template <typename Fit, typename Wrap>
struct TypedJob final : Job {
    Fit compute;
    Wrap wrap;
    std::optional<std::invoke_result_t<Fit&>> result;
    TypedJob(Fit f, Wrap w) : compute(std::move(f)), wrap(std::move(w)) {}
    void fit() override { result.emplace(compute()); }
    Rcpp::List collect() override {
        auto fitted = std::move(result.value());
        result.reset();
        return wrap(fitted);
    }
};

template <typename Fit, typename Wrap>
SEXP submit(bool defer, Fit fit, Wrap wrap) {
    if (!defer) return wrap(fit());
    Rcpp::XPtr<Job> job(new TypedJob<Fit, Wrap>(std::move(fit), std::move(wrap)),
                        true, Rf_install("rkalos_batch_job"));
    return job;
}
} // namespace rkalos_batch
#endif
