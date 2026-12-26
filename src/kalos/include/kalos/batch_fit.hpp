#ifndef KALOS_BATCH_FIT_HPP
#define KALOS_BATCH_FIT_HPP

#include "kalos/parallel.hpp"

#include <type_traits>
#include <variant>

namespace kalos {

template <typename Result>
using BatchFitOutcome = std::variant<std::exception_ptr, Result>;

namespace detail {

enum class BatchSchedule { Dynamic, Static };

template <BatchSchedule Schedule, typename Fit>
auto fit_batch_impl(std::size_t count, const Fit& fit, const Interrupt& interrupt = {}) {
    using Result = std::decay_t<std::invoke_result_t<const Fit&, std::size_t>>;
    std::vector<BatchFitOutcome<Result>> outcomes(count);
    if (count == 0) return outcomes;

    const auto run = [&](std::size_t i) {
        try {
            outcomes[i].template emplace<1>(fit(i));
        } catch (...) {
            outcomes[i].template emplace<0>(std::current_exception());
        }
    };
#ifdef _OPENMP
    std::fenv_t caller_environment;
    const int threads = count > 1 && std::fegetenv(&caller_environment) == 0
        ? parallel_info().selected_threads : 1;
    if (threads > 1) {
        const auto group_size = static_cast<std::size_t>(threads) * 8;
        const int team = static_cast<int>(std::min(count, static_cast<std::size_t>(threads)));
        for (std::size_t first = 0; first < count;) {
            if (interrupt) interrupt();
            const auto width = static_cast<int>(std::min(group_size, count - first));
#pragma omp parallel num_threads(team)
            {
                const ParallelFloatingEnvironment environment(caller_environment);
                if constexpr (Schedule == BatchSchedule::Static) {
                    // Same-model perturbations have similar work. Assign them
                    // once and join at the end of the parallel region.
#pragma omp for schedule(static) nowait
                    for (int offset = 0; offset < width; ++offset) {
                        if (environment.ready()) run(first + offset);
                    }
                } else {
#pragma omp for schedule(dynamic, 1)
                    for (int offset = 0; offset < width; ++offset) {
                        if (environment.ready()) run(first + offset);
                    }
                }
            }
            for (int offset = 0; offset < width; ++offset) {
                const auto i = first + offset;
                const auto* pending = std::get_if<0>(&outcomes[i]);
                if (pending && !*pending) run(i);
            }
            first += width;
        }
        if (interrupt) interrupt();
        return outcomes;
    }
#endif
    for (std::size_t i = 0; i < count; ++i) {
        if (interrupt && !in_parallel_region()) interrupt();
        run(i);
    }
    if (interrupt && !in_parallel_region()) interrupt();
    return outcomes;
}

} // namespace detail

// Fit independent inputs indexed [0, count). The callable must be safe to
// invoke concurrently and use native data only. Keep host API calls on the
// calling thread, and configure the BLAS provider to use one thread before
// running concurrent fits. Kalos does not change process-wide BLAS settings.
//
// Outcomes follow input order. A fitting exception occupies that input's
// slot and the other fits still run. The interrupt callback runs on the
// calling thread between bounded groups, and its exceptions propagate.
template <typename Fit>
auto fit_batch(std::size_t count, const Fit& fit, const Interrupt& interrupt = {}) {
    return detail::fit_batch_impl<detail::BatchSchedule::Dynamic>(count, fit, interrupt);
}

} // namespace kalos
#endif
