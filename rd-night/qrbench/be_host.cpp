// be_host.cpp -- host-only backend (naive loops + system LAPACK) to check the driver logic and the self-test without a GPU.
// Build (Mac): clang++ -O2 -std=c++17 be_host.cpp -o qrbench_host -framework Accelerate ; (Linux: -llapack)
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <cmath>
using zc = std::complex<double>;
extern "C" {
void zgeqrf_(const int*, const int*, zc*, const int*, zc*, zc*, const int*, int*);
void zungqr_(const int*, const int*, const int*, zc*, const int*, const zc*, zc*, const int*, int*);
void zunmqr_(const char*, const char*, const int*, const int*, const int*, const zc*, const int*, const zc*, zc*, const int*, zc*, const int*, int*);
void zpotrf_(const char*, const int*, zc*, const int*, int*);
void zgetrf_(const int*, const int*, zc*, const int*, int*, int*);
}
namespace be {
using cplx = zc;
static std::vector<cplx> work(1 << 22);
const char* name() { return "host (naive loops + LAPACK)"; }
std::string device_name() { return "CPU"; }
void init() {}
void fin() {}
void sync() {}
cplx* dalloc(size_t n) { return (cplx*)calloc(std::max<size_t>(n, 1), sizeof(cplx)); }
double* dalloc_d(size_t n) { return (double*)calloc(std::max<size_t>(n, 1), sizeof(double)); }
int* dalloc_i(size_t n) { return (int*)calloc(std::max<size_t>(n, 1), sizeof(int)); }
void dfree(void* p) { free(p); }
void h2d(cplx* d, const cplx* h, size_t n) { memcpy(d, h, n * sizeof(cplx)); }
void h2d_d(double* d, const double* h, size_t n) { memcpy(d, h, n * sizeof(double)); }
void d2h(cplx* h, const cplx* d, size_t n) { memcpy(h, d, n * sizeof(cplx)); }
void d2h_i(int* h, const int* d, size_t n) { memcpy(h, d, n * sizeof(int)); }
void copy(cplx* d, const cplx* s, size_t n) { memmove(d, s, n * sizeof(cplx)); }
void zero(cplx* d, size_t n) { memset(d, 0, n * sizeof(cplx)); }
void zeroi(int* d, size_t n) { memset(d, 0, n * sizeof(int)); }
void copy2d(int m, int n, const cplx* s, int lds, cplx* d, int ldd) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) d[(size_t)j * ldd + i] = s[(size_t)j * lds + i]; }
void d2h_2d(int m, int n, const cplx* s, int lds, cplx* h, int ldh) { copy2d(m, n, s, lds, h, ldh); }
void h2d_2d(int m, int n, const cplx* h, int ldh, cplx* d, int ldd) { copy2d(m, n, h, ldh, d, ldd); }
void d2h_diag(int n, const cplx* A, int lda, cplx* h) { for (int i = 0; i < n; i++) h[i] = A[(size_t)i * (lda + 1)]; }
static inline cplx el(char t, const cplx* A, int ld, int i, int j) {   // op(A)(i,j)
  if (t == 'N') return A[(size_t)j * ld + i];
  if (t == 'T') return A[(size_t)i * ld + j];
  return std::conj(A[(size_t)i * ld + j]);
}
void gemm(char ta, char tb, int m, int n, int k, cplx al, const cplx* A, int lda, const cplx* B, int ldb, cplx bt, cplx* C, int ldc) {
  std::vector<cplx> out((size_t)m * n);
  for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) {
    cplx s = 0; for (int l = 0; l < k; l++) s += el(ta, A, lda, i, l) * el(tb, B, ldb, l, j);
    out[(size_t)j * m + i] = al * s + (bt == cplx(0) ? cplx(0) : bt * C[(size_t)j * ldc + i]);
  }
  for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) C[(size_t)j * ldc + i] = out[(size_t)j * m + i];
}
void herk_uc(int n, int k, const cplx* A, int lda, cplx* C, int ldc) {
  for (int j = 0; j < n; j++) for (int i = 0; i <= j; i++) { cplx s = 0; for (int l = 0; l < k; l++) s += std::conj(A[(size_t)i * lda + l]) * A[(size_t)j * lda + l]; C[(size_t)j * ldc + i] = s; }
}
void trsm(char side, char uplo, char trans, int m, int n, const cplx* A, int lda, cplx* B, int ldb) {
  if (side == 'R' && uplo == 'U' && trans == 'N') {   // B = B A^-1: column j: b_j = (b_j - sum_{k<j} b_k A(k,j)) / A(j,j)
    for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) {
      cplx s = B[(size_t)j * ldb + i]; for (int k = 0; k < j; k++) s -= B[(size_t)k * ldb + i] * A[(size_t)j * lda + k];
      B[(size_t)j * ldb + i] = s / A[(size_t)j * lda + j];
    }
  } else if (side == 'L' && uplo == 'U' && trans == 'N') {   // B = A^-1 B, back substitution per column
    for (int j = 0; j < n; j++) for (int i = m - 1; i >= 0; i--) {
      cplx s = B[(size_t)j * ldb + i]; for (int k = i + 1; k < m; k++) s -= A[(size_t)k * lda + i] * B[(size_t)j * ldb + k];
      B[(size_t)j * ldb + i] = s / A[(size_t)i * lda + i];
    }
  } else { fprintf(stderr, "host trsm: case not implemented\n"); exit(2); }
}
void trmm_lun(int m, int n, const cplx* A, int lda, cplx* B, int ldb) {
  for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) { cplx s = 0; for (int k = i; k < m; k++) s += A[(size_t)k * lda + i] * B[(size_t)j * ldb + k]; B[(size_t)j * ldb + i] = s; }
}
void ws_prepare(int, int, cplx*, cplx*, cplx*, cplx*, int*) {}
void geqrf(int m, int n, cplx* A, int lda, cplx* tau, int* info) { int lw = (int)work.size(); zgeqrf_(&m, &n, A, &lda, tau, work.data(), &lw, info); }
void ungqr(int m, int n, int k, cplx* A, int lda, const cplx* tau, int* info) { int lw = (int)work.size(); zungqr_(&m, &n, &k, A, &lda, tau, work.data(), &lw, info); }
void unmqr(char side, char trans, int m, int n, int k, const cplx* A, int lda, const cplx* tau, cplx* C, int ldc, int* info) {
  int lw = (int)work.size(); char s[2] = {side, 0}, t[2] = {trans, 0};
  zunmqr_(s, t, &m, &n, &k, A, &lda, tau, C, &ldc, work.data(), &lw, info);
}
void potrf_u(int n, cplx* A, int lda, int* info) { zpotrf_("U", &n, A, &lda, info); }
void getrf(int n, cplx* A, int lda, int* ipiv, int* info) { zgetrf_(&n, &n, A, &lda, ipiv, info); }
void colscale_pow2(int m, int n, cplx* Y, int ld, double* s) {
  for (int j = 0; j < n; j++) {
    double ss = 0; for (int i = 0; i < m; i++) ss += std::norm(Y[(size_t)j * ld + i]);
    double nr = std::sqrt(ss); int e = (nr > 0 && std::isfinite(nr)) ? std::ilogb(nr) + 1 : 0;
    s[j] = std::ldexp(1.0, e); for (int i = 0; i < m; i++) Y[(size_t)j * ld + i] = std::ldexp(1.0, -e) * Y[(size_t)j * ld + i];
  }
}
void rowscale(int m, int n, cplx* A, int ld, const double* s) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) A[(size_t)j * ld + i] *= s[i]; }
void colscale_d(int m, int n, cplx* A, int ld, const double* s) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) A[(size_t)j * ld + i] *= s[j]; }
void set_identity(int m, int n, cplx* A, int ld) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) A[(size_t)j * ld + i] = i == j ? 1.0 : 0.0; }
void triu_copy(int m, int n, const cplx* A, int lda, cplx* B, int ldb) { for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) B[(size_t)j * ldb + i] = i <= j ? A[(size_t)j * lda + i] : cplx(0); }
void add_diag(int n, cplx* A, int ld, double s) { for (int i = 0; i < n; i++) A[(size_t)i * ld + i] += s; }
void chol_own(int n, cplx* G, int ld, int* info, double shift, cplx* Ri = nullptr, int ldr = 0, int = 1) {
  std::vector<cplx> g0((size_t)ld * n); copy2d(n, n, G, ld, g0.data(), ld);
  for (int a = 0; a < 3; a++) {
    copy2d(n, n, g0.data(), ld, G, ld);
    double s = a == 0 ? 0 : (a == 1 ? shift : 1e4 * shift);
    for (int i = 0; i < n; i++) G[(size_t)i * ld + i] += s;
    int inf; zpotrf_("U", &n, G, &ld, &inf);
    if (inf == 0) {
      for (int j = 0; j < n; j++) for (int i = j + 1; i < n; i++) G[(size_t)j * ld + i] = 0;
      if (Ri) { set_identity(n, n, Ri, ldr); trsm('L', 'U', 'N', n, n, G, ld, Ri, ldr); }
      *info = a; return;
    }
  }
  *info = 99;
}
void host_potrf_u(const int* n, cplx* a, const int* lda, int* info) { zpotrf_("U", n, a, lda, info); }
int vendor_fail_count() { return 0; }
}  // namespace be

#include "driver.hpp"
