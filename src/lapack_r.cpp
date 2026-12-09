#include "kalos/detail/lapack.hpp"
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// The calls below type-check Kalos's int arguments against R's declarations.
static_assert(sizeof(int) == 4, "Kalos requires R's 32-bit BLAS/LAPACK ABI");

namespace kalos { namespace lapack {
namespace {
int qr_workspace_size(double query, int info, const char* error) {
    if (info != 0) throw std::runtime_error(error);
    if (!std::isfinite(query) || query < 1 || query > std::numeric_limits<int>::max())
        throw std::length_error("LAPACK shift Lyapunov QR workspace exceeds the integer range");
    return static_cast<int>(std::ceil(query));
}
}

void factor_square_pivoted_qr(int n, double* a, int* pivots, double* tau) {
    if (n <= 0) throw std::invalid_argument("Invalid shift Lyapunov QR order");
    const int query_size = -1;
    int info = 0;
    double query = 0;
    F77_CALL(dgeqp3)(&n, &n, a, &n, pivots, tau, &query, &query_size, &info);
    const int work_size = qr_workspace_size(query, info, "LAPACK shift Lyapunov QR workspace query failed");
    std::vector<double> work(work_size);
    F77_CALL(dgeqp3)(&n, &n, a, &n, pivots, tau, work.data(), &work_size, &info);
    if (info != 0) throw std::runtime_error("LAPACK shift Lyapunov QR factorization failed");
}

void solve_square_pivoted_qr(int n, int nrhs, const double* a, const double* tau, double* b) {
    if (n <= 0 || nrhs < 0) throw std::invalid_argument("Invalid shift Lyapunov QR solve dimensions");
    if (nrhs == 0) return;
    const int query_size = -1;
    int info = 0;
    double query = 0;
    F77_CALL(dormqr)("L", "T", &n, &nrhs, &n, a, &n, tau, b, &n,
                     &query, &query_size, &info FCONE FCONE);
    const int work_size = qr_workspace_size(query, info, "LAPACK shift Lyapunov QR workspace query failed");
    std::vector<double> work(work_size);
    F77_CALL(dormqr)("L", "T", &n, &nrhs, &n, a, &n, tau, b, &n,
                     work.data(), &work_size, &info FCONE FCONE);
    if (info != 0) throw std::runtime_error("LAPACK shift Lyapunov QR application failed");
    const double one = 1.0;
    F77_CALL(dtrsm)("L", "U", "N", "N", &n, &nrhs, &one, a, &n, b, &n
                    FCONE FCONE FCONE FCONE);
}

void dgelsy(const int* m, const int* n, const int* nrhs, double* a, const int* lda, double* b, const int* ldb, int* jpvt, const double* rcond, int* rank, double* work, const int* lwork, int* info) {
    F77_CALL(dgelsy)(m, n, nrhs, a, lda, b, ldb, jpvt, rcond, rank, work, lwork, info);
}
void dgeev(const char* jobvl, const char* jobvr, const int* n, double* a, const int* lda, double* wr, double* wi, double* vl, const int* ldvl, double* vr, const int* ldvr, double* work, const int* lwork, int* info) {
    F77_CALL(dgeev)(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr, work, lwork, info FCONE FCONE);
}
void dgeqrf(const int* m, const int* n, double* a, const int* lda, double* tau, double* work, const int* lwork, int* info) {
    F77_CALL(dgeqrf)(m, n, a, lda, tau, work, lwork, info);
}
bool try_prediction_qr(int, double*) {
    return false;
}
void dgesvd(const char* jobu, const char* jobvt, const int* m, const int* n, double* a, const int* lda, double* s, double* u, const int* ldu, double* vt, const int* ldvt, double* work, const int* lwork, int* info) {
    F77_CALL(dgesvd)(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, info FCONE FCONE);
}
void dpocon(const char* uplo, const int* n, const double* a, const int* lda, const double* anorm, double* rcond, double* work, int* iwork, int* info) {
    F77_CALL(dpocon)(uplo, n, a, lda, anorm, rcond, work, iwork, info FCONE);
}
void dpotrf(const char* uplo, const int* n, double* a, const int* lda, int* info) {
    F77_CALL(dpotrf)(uplo, n, a, lda, info FCONE);
}
void dpotrs(const char* uplo, const int* n, const int* nrhs, const double* a, const int* lda, double* b, const int* ldb, int* info) {
    F77_CALL(dpotrs)(uplo, n, nrhs, a, lda, b, ldb, info FCONE);
}
void dsyev(const char* jobz, const char* uplo, const int* n, double* a, const int* lda, double* w, double* work, const int* lwork, int* info) {
    F77_CALL(dsyev)(jobz, uplo, n, a, lda, w, work, lwork, info FCONE FCONE);
}
void dlarfg(const int* n, double* alpha, double* x, const int* incx, double* tau) {
    F77_CALL(dlarfg)(n, alpha, x, incx, tau);
}
void dgemm(const char* transa, const char* transb, const int* m, const int* n, const int* k, const double* alpha, const double* a, const int* lda, const double* b, const int* ldb, const double* beta, double* c, const int* ldc) {
    F77_CALL(dgemm)(transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc FCONE FCONE);
}
const char* provider_name() noexcept { return "R-configured BLAS/LAPACK"; }
const char* provider_version() noexcept { return "configured by R"; }
}}
