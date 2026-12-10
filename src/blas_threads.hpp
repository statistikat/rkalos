#ifndef RKALOS_BLAS_THREADS_HPP
#define RKALOS_BLAS_THREADS_HPP

#ifdef RKALOS_USE_OPENBLAS
extern "C" int openblas_get_num_threads(void);
extern "C" void openblas_set_num_threads(int);
#endif

// Limit the separately linked OpenBLAS during parallel Kalos fits. When
// linking through R, the host controls the shared BLAS thread count.
class ScopedSingleBlas {
public:
#ifdef RKALOS_USE_OPENBLAS
    ScopedSingleBlas() : previous_(openblas_get_num_threads()) {
        openblas_set_num_threads(1);
    }
    ~ScopedSingleBlas() { openblas_set_num_threads(previous_); }
private:
    const int previous_;
#else
    ScopedSingleBlas() = default;
#endif
};

#endif
