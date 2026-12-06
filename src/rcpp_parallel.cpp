#include <Rcpp.h>
#include <set>
#include "kalos/parallel.hpp"
#include "batch_job.hpp"
#include "kalos/batch_fit.hpp"

extern "C" int openblas_get_num_threads(void);
extern "C" void openblas_set_num_threads(int);

// [[Rcpp::export(name = ".native_parallel_info")]]
Rcpp::List native_parallel_info() {
    const auto info = kalos::parallel_info();
    const auto actual = kalos::parallel_probe_threads(info);
    return Rcpp::List::create(
        Rcpp::Named("compiled") = info.compiled,
        Rcpp::Named("openmp_version") = info.version,
        Rcpp::Named("requested_threads") = info.requested_threads,
        Rcpp::Named("runtime_max_threads") = info.runtime_max_threads,
        Rcpp::Named("selected_threads") = info.selected_threads,
        Rcpp::Named("probe_threads") = actual,
        Rcpp::Named("parallel_enabled") = actual > 1,
        Rcpp::Named("work_threshold") = static_cast<double>(kalos::parallel_work_threshold),
        Rcpp::Named("chunk_work") = static_cast<double>(kalos::parallel_chunk_work));
}

// [[Rcpp::export(name = ".native_fit_batch", rng = false)]]
Rcpp::List native_fit_batch(Rcpp::List requests) {
    std::vector<rkalos_batch::Job*> jobs;
    for (SEXP ptr : requests) {
        if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != Rf_install("rkalos_batch_job") ||
            !R_ExternalPtrAddr(ptr))
            Rcpp::stop("Invalid or expired native batch job.");
        jobs.push_back(static_cast<rkalos_batch::Job*>(R_ExternalPtrAddr(ptr)));
    }
    // A caller can submit a plan more than once. Reject aliasing before two
    // workers can write into the same result.
    std::set<rkalos_batch::Job*> unique(jobs.begin(), jobs.end());
    if (unique.size() != jobs.size()) Rcpp::stop("Duplicate native batch job.");
    struct RestoreBlas {
        int threads = openblas_get_num_threads();
        ~RestoreBlas() { openblas_set_num_threads(threads); }
    } restore;
    openblas_set_num_threads(1);
    auto outcomes = kalos::fit_batch(jobs.size(), [&](std::size_t i) {
        jobs[i]->fit();
        return true;
    }, [] { Rcpp::checkUserInterrupt(); });
    Rcpp::List result(jobs.size());
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        Rcpp::checkUserInterrupt();
        try {
            if (const auto* error = std::get_if<0>(&outcomes[i])) std::rethrow_exception(*error);
            result[i] = Rcpp::List::create(Rcpp::_["value"] = jobs[i]->collect());
        } catch (const std::exception& e) {
            result[i] = Rcpp::List::create(Rcpp::_["error"] = e.what());
        }
    }
    return result;
}
