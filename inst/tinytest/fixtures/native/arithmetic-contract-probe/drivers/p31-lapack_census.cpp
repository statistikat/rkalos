// m26 arithmetic-contract probe: LD_PRELOAD census of the kalos LAPACK
// provider boundary. Interposes the exact LAPACKE_*_work / cblas_dgemm entry
// points that backends/openblas.cpp calls, counts calls, accumulates time and
// (for dgeqrf/dsyev real calls, lwork >= 0) hashes the input matrix to test
// QR/eigen input repeatability (the across-evaluation factorization-cache
// falsification). Measurement-only scratch; loads with LD_PRELOAD, prints on
// exit; log via P31_LAPACK_LOG.
#include <dlfcn.h>
#include <time.h>
#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>

#include <lapacke.h>
#include <cblas.h>

namespace {

struct Counter {
    const char* name;
    unsigned long long calls = 0;
    unsigned long long ns = 0;
};

Counter counters[] = {
    {"LAPACKE_dgeqrf_work", 0, 0},
    {"LAPACKE_dsyev_work", 0, 0},
    {"LAPACKE_dgelsy_work", 0, 0},
    {"LAPACKE_dgeev_work", 0, 0},
    {"LAPACKE_dgesvd_work", 0, 0},
    {"LAPACKE_dpocon_work", 0, 0},
    {"LAPACKE_dpotrf_work", 0, 0},
    {"LAPACKE_dpotrs_work", 0, 0},
    {"LAPACKE_dlarfg_work", 0, 0},
    {"cblas_dgemm", 0, 0},
};
constexpr int slots = sizeof(counters) / sizeof(counters[0]);

// Per-(fam,m,n) accounting for dgeqrf and dgelsy: calls, exclusive-ish wall
// ns, input-hash repeats. dgelsy families are stored with negative m.
struct DimStat {
    int m = 0, n = 0;
    unsigned long long calls = 0, ns = 0, repeats = 0;
};
constexpr int dim_slots = 64;
DimStat dim_stats[dim_slots];
int dim_count = 0;

int dim_slot(int m, int n) {
    for (int i = 0; i < dim_count; ++i)
        if (dim_stats[i].m == m && dim_stats[i].n == n) return i;
    if (dim_count < dim_slots) {
        dim_stats[dim_count].m = m;
        dim_stats[dim_count].n = n;
        return dim_count++;
    }
    return -1;
}

unsigned long long now_ns() {
    timespec ts{};
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return static_cast<unsigned long long>(ts.tv_sec) * 1000000000ULL + ts.tv_nsec;
}

// Open-addressing 64-bit hash table for input-repeatability census.
constexpr unsigned hash_bits = 20;
constexpr unsigned long long hash_size = 1ULL << hash_bits;
unsigned long long* hash_table = nullptr;
unsigned char* hash_used = nullptr;
unsigned long long hash_inserts = 0, hash_hits = 0, hash_collisions = 0;

void hash_init() {
    if (!hash_table) {
        hash_table = static_cast<unsigned long long*>(
            calloc(hash_size, sizeof(unsigned long long)));
        hash_used = static_cast<unsigned char*>(calloc(hash_size, 1));
    }
}

void hash_record(unsigned long long key) {
    hash_init();
    ++hash_inserts;
    unsigned long long slot = key & (hash_size - 1);
    for (unsigned probe = 0; probe < 64; ++probe) {
        if (!hash_used[slot]) { hash_used[slot] = 1; hash_table[slot] = key; return; }
        if (hash_table[slot] == key) { ++hash_hits; return; }
        ++hash_collisions;
        slot = (slot + 1) & (hash_size - 1);
    }
}

unsigned long long hash_matrix(const double* a, lapack_int rows, lapack_int cols, lapack_int lda) {
    // FNV-1a over the used part of the column-major matrix.
    unsigned long long h = 1469598103934665603ULL;
    for (lapack_int j = 0; j < cols; ++j)
        for (lapack_int i = 0; i < rows; ++i) {
            unsigned long long bits;
            double v = a[i + static_cast<lapack_int>(lda) * j];
            memcpy(&bits, &v, sizeof(bits));
            h ^= bits;
            h *= 1099511628211ULL;
        }
    return h;
}

FILE* log_file() {
    static FILE* f = [] {
        const char* path = getenv("P31_LAPACK_LOG");
        return path ? fopen(path, "w") : nullptr;
    }();
    return f;
}

void report() __attribute__((destructor));
void report() {
    FILE* out = stderr;
    fprintf(out, "P31-LAPACK-CENSUS\n");
    for (const auto& c : counters)
        fprintf(out, "SYM %s calls=%llu total_ns=%llu\n", c.name, c.calls, c.ns);
    fprintf(out, "HASH inserts=%llu repeats=%llu collisions=%llu\n",
            hash_inserts, hash_hits, hash_collisions);
    for (int i = 0; i < dim_count; ++i)
        fprintf(out, "DIM %s m=%d n=%d calls=%llu total_ns=%llu input_repeats=%llu\n",
                dim_stats[i].m < 0 ? "dgelsy" : "dgeqrf",
                dim_stats[i].m < 0 ? -dim_stats[i].m : dim_stats[i].m,
                dim_stats[i].n, dim_stats[i].calls, dim_stats[i].ns,
                dim_stats[i].repeats);
    fflush(out);
}

template <int Slot>
struct Timer {
    unsigned long long start;
    Timer() : start(now_ns()) {}
    ~Timer() { counters[Slot].ns += now_ns() - start; ++counters[Slot].calls; }
};

} // namespace

extern "C" {

lapack_int LAPACKE_dgeqrf_work(int matrix_layout, lapack_int m, lapack_int n,
                               double* a, lapack_int lda, double* tau,
                               double* work, lapack_int lwork) {
    const unsigned long long t0 = now_ns();
    int slot = -1;
    if (lwork >= 0) {
        slot = dim_slot(int(m), int(n));
        const unsigned long long key = hash_matrix(a, m, n, lda);
        const unsigned long long before = hash_hits;
        hash_record(key);
        if (slot >= 0 && hash_hits > before) ++dim_stats[slot].repeats;
        if (auto* f = log_file())
            fprintf(f, "CALL dgeqrf m=%d n=%d lwork=%lld hash=%016llx\n",
                    int(m), int(n), (long long)lwork, key);
    } else if (auto* f = log_file())
        fprintf(f, "CALL dgeqrf QUERY m=%d n=%d\n", int(m), int(n));
    static decltype(&LAPACKE_dgeqrf_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dgeqrf_work"));
    const lapack_int info_value = real(matrix_layout, m, n, a, lda, tau, work, lwork);
    const unsigned long long elapsed = now_ns() - t0;
    counters[0].ns += elapsed;
    ++counters[0].calls;
    if (slot >= 0) { ++dim_stats[slot].calls; dim_stats[slot].ns += elapsed; }
    return info_value;
}

lapack_int LAPACKE_dsyev_work(int matrix_layout, char jobz, char uplo,
                              lapack_int n, double* a, lapack_int lda, double* w,
                              double* work, lapack_int lwork) {
    Timer<1> timer;
    if (lwork >= 0) hash_record(hash_matrix(a, n, n, lda));
    static decltype(&LAPACKE_dsyev_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dsyev_work"));
    return real(matrix_layout, jobz, uplo, n, a, lda, w, work, lwork);
}

lapack_int LAPACKE_dgelsy_work(int matrix_layout, lapack_int m, lapack_int n,
                               lapack_int nrhs, double* a, lapack_int lda, double* b,
                               lapack_int ldb, lapack_int* jpvt, double rcond,
                               lapack_int* rank, double* work, lapack_int lwork) {
    const unsigned long long t0 = now_ns();
    int slot = -1;
    if (lwork >= 0) {
        slot = dim_slot(-int(m), int(n));
        const unsigned long long key = hash_matrix(a, m, n, lda);
        const unsigned long long before = hash_hits;
        hash_record(key);
        if (slot >= 0 && hash_hits > before) ++dim_stats[slot].repeats;
        if (auto* f = log_file())
            fprintf(f, "CALL dgelsy m=%d n=%d lwork=%lld hash=%016llx\n",
                    int(m), int(n), (long long)lwork, key);
    } else if (auto* f = log_file())
        fprintf(f, "CALL dgelsy QUERY m=%d n=%d\n", int(m), int(n));
    static decltype(&LAPACKE_dgelsy_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dgelsy_work"));
    const lapack_int info_value =
        real(matrix_layout, m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork);
    const unsigned long long elapsed = now_ns() - t0;
    counters[2].ns += elapsed;
    ++counters[2].calls;
    if (slot >= 0) { ++dim_stats[slot].calls; dim_stats[slot].ns += elapsed; }
    return info_value;
}

lapack_int LAPACKE_dgeev_work(int matrix_layout, char jobvl, char jobvr, lapack_int n,
                              double* a, lapack_int lda, double* wr, double* wi,
                              double* vl, lapack_int ldvl, double* vr, lapack_int ldvr,
                              double* work, lapack_int lwork) {
    Timer<3> timer;
    static decltype(&LAPACKE_dgeev_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dgeev_work"));
    return real(matrix_layout, jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork);
}

lapack_int LAPACKE_dgesvd_work(int matrix_layout, char jobu, char jobvt, lapack_int m,
                               lapack_int n, double* a, lapack_int lda, double* s,
                               double* u, lapack_int ldu, double* vt, lapack_int ldvt,
                               double* work, lapack_int lwork) {
    Timer<4> timer;
    static decltype(&LAPACKE_dgesvd_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dgesvd_work"));
    return real(matrix_layout, jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork);
}

lapack_int LAPACKE_dpocon_work(int matrix_layout, char uplo, lapack_int n,
                               const double* a, lapack_int lda, double anorm,
                               double* rcond, double* work, lapack_int* iwork) {
    Timer<5> timer;
    static decltype(&LAPACKE_dpocon_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dpocon_work"));
    return real(matrix_layout, uplo, n, a, lda, anorm, rcond, work, iwork);
}

lapack_int LAPACKE_dpotrf_work(int matrix_layout, char uplo, lapack_int n,
                               double* a, lapack_int lda) {
    Timer<6> timer;
    static decltype(&LAPACKE_dpotrf_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dpotrf_work"));
    return real(matrix_layout, uplo, n, a, lda);
}

lapack_int LAPACKE_dpotrs_work(int matrix_layout, char uplo, lapack_int n,
                               lapack_int nrhs, const double* a, lapack_int lda,
                               double* b, lapack_int ldb) {
    Timer<7> timer;
    static decltype(&LAPACKE_dpotrs_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dpotrs_work"));
    return real(matrix_layout, uplo, n, nrhs, a, lda, b, ldb);
}

lapack_int LAPACKE_dlarfg_work(lapack_int n, double* alpha, double* x,
                               lapack_int incx, double* tau) {
    Timer<8> timer;
    static decltype(&LAPACKE_dlarfg_work) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "LAPACKE_dlarfg_work"));
    return real(n, alpha, x, incx, tau);
}

void cblas_dgemm(CBLAS_ORDER order, CBLAS_TRANSPOSE transa, CBLAS_TRANSPOSE transb,
                 int m, int n, int k, double alpha, const double* a, int lda,
                 const double* b, int ldb, double beta, double* c, int ldc) {
    Timer<9> timer;
    static decltype(&cblas_dgemm) real =
        reinterpret_cast<decltype(real)>(dlsym(RTLD_NEXT, "cblas_dgemm"));
    real(order, transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}


} // extern "C"
