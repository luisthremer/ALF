// be_sycl.cpp -- SYCL + oneMKL backend of the QR benchmark (driver.hpp).  One in-order queue on one tile, USM device memory.
// Build (SuperMUC-NG Phase 2, modules intel/2025.3.0 intel-mpi/2021.15.0 intel-mkl/2025.3.0):
//   icpx -O2 -fsycl -fsycl-targets=spir64_gen -Xs '-device pvc' -fiopenmp -std=c++17 -DMKL_ILP64 be_sycl.cpp -o qrbench_sycl \
//        -L${MKLROOT}/lib -lmkl_sycl_blas -lmkl_sycl_lapack -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -liomp5 -lpthread -ldl
// (ILP64: the oneMKL SYCL LAPACK is host-assisted and needs the ILP64 interface layer; Intel OpenMP threading as ALF; MKL_NUM_THREADS / OMP_NUM_THREADS control the host part of oneMKL.)
#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#include <mkl_lapack.h>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <algorithm>
#include <vector>

namespace be {
using cplx = std::complex<double>;
namespace bl = oneapi::mkl::blas::column_major;
namespace lp = oneapi::mkl::lapack;
static sycl::queue* q = nullptr;
static cplx* ws = nullptr;
static std::int64_t lws = 0;
static std::int64_t* ipiv64 = nullptr;
static std::int64_t nipiv = 0;
static int potrf_fail_host = 0;   // vendor potrf failures reported by exception (counted at sync)
// Explicit dependency chain: every submission depends on the event of the previous one and becomes the new `last`.
// Reason: with SYCL_UR_USE_LEVEL_ZERO_V2=1 (needed on these nodes) the in-order queue alone did not order / wait for the
// oneMKL calls (job 572756: non-deterministic wrong results of gemm, trsm, unmqr and of an own kernel after oneMKL calls).
static std::vector<sycl::event> dep;
static inline void chain(sycl::event e) { dep.assign(1, e); }

static void handler(sycl::exception_list el) {
  for (auto& e : el) {
    try { std::rethrow_exception(e); }
    catch (lp::computation_error& ce) { potrf_fail_host++; }
    catch (sycl::exception& se) { fprintf(stderr, "async SYCL exception: %s\n", se.what()); }
  }
}

const char* name() { return "SYCL oneMKL"; }
std::string device_name() { return q->get_device().get_info<sycl::info::device::name>(); }
void init() { q = new sycl::queue(sycl::gpu_selector_v, handler, sycl::property::queue::in_order{}); }
void sync();
void fin() { sync(); }   // buffers and queue are left to process exit (a delete of the queue crashed at exit, job 572757)
void sync() {
  try { for (auto& e : dep) e.wait_and_throw(); q->wait_and_throw(); }
  catch (lp::computation_error& ce) { potrf_fail_host++; }
}

cplx* dalloc(size_t n) { return sycl::malloc_device<cplx>(std::max<size_t>(n, 1), *q); }
double* dalloc_d(size_t n) { return sycl::malloc_device<double>(std::max<size_t>(n, 1), *q); }
int* dalloc_i(size_t n) { return sycl::malloc_device<int>(std::max<size_t>(n, 1), *q); }
void dfree(void* p) { if (p) { sync(); sycl::free(p, *q); } }

void h2d(cplx* d, const cplx* h, size_t n) { chain(q->memcpy(d, h, n * sizeof(cplx), dep)); sync(); }
void h2d_d(double* d, const double* h, size_t n) { chain(q->memcpy(d, h, n * sizeof(double), dep)); sync(); }
void d2h(cplx* h, const cplx* d, size_t n) { chain(q->memcpy(h, d, n * sizeof(cplx), dep)); sync(); }
void d2h_i(int* h, const int* d, size_t n) { chain(q->memcpy(h, d, n * sizeof(int), dep)); sync(); }
void copy(cplx* d, const cplx* s, size_t n) { chain(q->memcpy(d, s, n * sizeof(cplx), dep)); }
void zero(cplx* d, size_t n) { chain(q->memset(d, 0, n * sizeof(cplx), dep)); }
void zeroi(int* d, size_t n) { chain(q->memset(d, 0, n * sizeof(int), dep)); }
// 2D copies as kernels (device-device) or column loops (host transfers of small blocks)
void copy2d(int m, int n, const cplx* s, int lds, cplx* d, int ldd) {
  chain(q->parallel_for(sycl::range<2>(n, m), dep, [=](sycl::id<2> id) { int j = id[0], i = id[1]; d[(size_t)j * ldd + i] = s[(size_t)j * lds + i]; }));
}
void d2h_2d(int m, int n, const cplx* s, int lds, cplx* h, int ldh) {
  if (lds == ldh) { chain(q->memcpy(h, s, ((size_t)(n - 1) * lds + m) * sizeof(cplx), dep)); sync(); return; }
  for (int j = 0; j < n; j++) chain(q->memcpy(h + (size_t)j * ldh, s + (size_t)j * lds, m * sizeof(cplx), dep));
  sync();
}
void h2d_2d(int m, int n, const cplx* h, int ldh, cplx* d, int ldd) {
  if (ldh == ldd) { chain(q->memcpy(d, h, ((size_t)(n - 1) * ldh + m) * sizeof(cplx), dep)); sync(); return; }
  for (int j = 0; j < n; j++) chain(q->memcpy(d + (size_t)j * ldd, h + (size_t)j * ldh, m * sizeof(cplx), dep));
  sync();
}
static cplx* diag_buf = nullptr; static int ndiag = 0;
void d2h_diag(int n, const cplx* A, int lda, cplx* h) {
  if (n > ndiag) { if (diag_buf) sycl::free(diag_buf, *q); diag_buf = sycl::malloc_device<cplx>(n, *q); ndiag = n; }
  cplx* db = diag_buf;
  chain(q->parallel_for(sycl::range<1>(n), dep, [=](sycl::id<1> i) { db[i] = A[(size_t)i * (lda + 1)]; }));
  chain(q->memcpy(h, db, n * sizeof(cplx), dep)); sync();
}

static inline oneapi::mkl::transpose tr(char t) {
  return t == 'N' ? oneapi::mkl::transpose::nontrans : (t == 'T' ? oneapi::mkl::transpose::trans : oneapi::mkl::transpose::conjtrans);
}
// ---------------- BLAS
void gemm(char ta, char tb, int m, int n, int k, cplx al, const cplx* A, int lda, const cplx* B, int ldb, cplx bt, cplx* C, int ldc) {
  if (m <= 0 || n <= 0) return;
  chain(bl::gemm(*q, tr(ta), tr(tb), m, n, k, al, A, lda, B, ldb, bt, C, ldc, dep));
}
void herk_uc(int n, int k, const cplx* A, int lda, cplx* C, int ldc) {
  chain(bl::herk(*q, oneapi::mkl::uplo::upper, oneapi::mkl::transpose::conjtrans, n, k, 1.0, A, lda, 0.0, C, ldc, dep));
}
void trsm(char side, char uplo, char trans, int m, int n, const cplx* A, int lda, cplx* B, int ldb) {
  chain(bl::trsm(*q, side == 'L' ? oneapi::mkl::side::left : oneapi::mkl::side::right, uplo == 'U' ? oneapi::mkl::uplo::upper : oneapi::mkl::uplo::lower,
           tr(trans), oneapi::mkl::diag::nonunit, m, n, cplx(1, 0), A, lda, B, ldb, dep));
}
void trmm_lun(int m, int n, const cplx* A, int lda, cplx* B, int ldb) {
  chain(bl::trmm(*q, oneapi::mkl::side::left, oneapi::mkl::uplo::upper, oneapi::mkl::transpose::nontrans, oneapi::mkl::diag::nonunit, m, n,
           cplx(1, 0), A, lda, B, ldb, dep));
}
// ---------------- LAPACK
static void ws_need(std::int64_t lw) {
  if (lw > lws) { if (ws) { sync(); sycl::free(ws, *q); } ws = sycl::malloc_device<cplx>(lw, *q); lws = lw; }
}
void ws_prepare(int N, int bmax, cplx*, cplx*, cplx*, cplx*, int*) {
  using T = cplx;
  for (int n : {N, bmax}) {
    if (n > N) continue;
    ws_need(lp::geqrf_scratchpad_size<T>(*q, N, n, N));
    ws_need(lp::ungqr_scratchpad_size<T>(*q, N, n, n, N));
  }
  ws_need(lp::unmqr_scratchpad_size<T>(*q, oneapi::mkl::side::left, oneapi::mkl::transpose::nontrans, N, N, N, N, N));
  ws_need(lp::unmqr_scratchpad_size<T>(*q, oneapi::mkl::side::left, oneapi::mkl::transpose::conjtrans, N, N, N, N, N));
  ws_need(lp::getrf_scratchpad_size<T>(*q, N, N, N));
  for (int n : {32, 64, 128, bmax}) if (n <= bmax) ws_need(lp::potrf_scratchpad_size<T>(*q, oneapi::mkl::uplo::upper, n, bmax));
  if (nipiv < N) { if (ipiv64) sycl::free(ipiv64, *q); ipiv64 = sycl::malloc_device<std::int64_t>(N, *q); nipiv = N; }
}
void geqrf(int m, int n, cplx* A, int lda, cplx* tau, int*) { chain(lp::geqrf(*q, m, n, A, lda, tau, ws, lws, dep)); }
void ungqr(int m, int n, int k, cplx* A, int lda, const cplx* tau, int*) { chain(lp::ungqr(*q, m, n, k, A, lda, const_cast<cplx*>(tau), ws, lws, dep)); }
void unmqr(char side, char trans, int m, int n, int k, const cplx* A, int lda, const cplx* tau, cplx* C, int ldc, int*) {
  chain(lp::unmqr(*q, side == 'L' ? oneapi::mkl::side::left : oneapi::mkl::side::right, tr(trans), m, n, k, const_cast<cplx*>(A), lda,
            const_cast<cplx*>(tau), C, ldc, ws, lws, dep));
}
void potrf_u(int n, cplx* A, int lda, int*) {
  // oneMKL reports a non-positive pivot by an exception (lapack::computation_error), surfaced at the next wait: counted in
  // potrf_fail_host, not in the per-panel info array.
  try { chain(lp::potrf(*q, oneapi::mkl::uplo::upper, n, A, lda, ws, lws, dep)); }
  catch (lp::computation_error& ce) { potrf_fail_host++; }
}
void getrf(int n, cplx* A, int lda, int* ipiv, int*) {
  chain(lp::getrf(*q, n, n, A, lda, ipiv64, ws, lws, dep));
  std::int64_t* p64 = ipiv64;
  chain(q->parallel_for(sycl::range<1>(n), dep, [=](sycl::id<1> i) { ipiv[i] = (int)p64[i]; }));
}

// ---------------- own kernels (complex as two doubles)
void colscale_pow2(int m, int n, cplx* Yc, int ld, double* s) {
  double* Y = reinterpret_cast<double*>(Yc);
  const int WG = 256;
  chain(q->parallel_for(sycl::nd_range<1>(sycl::range<1>((size_t)n * WG), sycl::range<1>(WG)), dep, [=](sycl::nd_item<1> it) {
    int j = it.get_group(0), t = it.get_local_id(0);
    double* y = Y + 2 * (size_t)j * ld;
    double mx = 0;
    for (int i = t; i < m; i += WG) mx = sycl::fmax(mx, sycl::fmax(sycl::fabs(y[2 * i]), sycl::fabs(y[2 * i + 1])));
    mx = sycl::reduce_over_group(it.get_group(), mx, sycl::maximum<double>());
    int e0 = (mx > 0 && sycl::isfinite(mx)) ? sycl::ilogb(mx) : 0;
    double acc = 0;
    for (int i = t; i < m; i += WG) { double a = sycl::ldexp(y[2 * i], -e0), b = sycl::ldexp(y[2 * i + 1], -e0); acc += a * a + b * b; }
    acc = sycl::reduce_over_group(it.get_group(), acc, sycl::plus<double>());
    double nr = sycl::sqrt(acc);
    int e = 0;
    if (nr > 0 && sycl::isfinite(nr) && mx > 0 && sycl::isfinite(mx)) e = e0 + sycl::ilogb(nr) + 1;
    if (t == 0) s[j] = sycl::ldexp(1.0, e);
    for (int i = t; i < m; i += WG) { y[2 * i] = sycl::ldexp(y[2 * i], -e); y[2 * i + 1] = sycl::ldexp(y[2 * i + 1], -e); }
  }));
}
void rowscale(int m, int n, cplx* Ac, int ld, const double* s) {
  double* A = reinterpret_cast<double*>(Ac);
  chain(q->parallel_for(sycl::range<2>(n, m), dep, [=](sycl::id<2> id) { int j = id[0], i = id[1]; size_t k = 2 * ((size_t)j * ld + i); A[k] *= s[i]; A[k + 1] *= s[i]; }));
}
void colscale_d(int m, int n, cplx* Ac, int ld, const double* s) {
  double* A = reinterpret_cast<double*>(Ac);
  chain(q->parallel_for(sycl::range<2>(n, m), dep, [=](sycl::id<2> id) { int j = id[0], i = id[1]; size_t k = 2 * ((size_t)j * ld + i); A[k] *= s[j]; A[k + 1] *= s[j]; }));
}
void set_identity(int m, int n, cplx* Ac, int ld) {
  double* A = reinterpret_cast<double*>(Ac);
  chain(q->parallel_for(sycl::range<2>(n, m), dep, [=](sycl::id<2> id) { int j = id[0], i = id[1]; size_t k = 2 * ((size_t)j * ld + i); A[k] = (i == j) ? 1.0 : 0.0; A[k + 1] = 0.0; }));
}
void triu_copy(int m, int n, const cplx* Ac, int lda, cplx* Bc, int ldb) {
  const double* A = reinterpret_cast<const double*>(Ac); double* B = reinterpret_cast<double*>(Bc);
  chain(q->parallel_for(sycl::range<2>(n, m), dep, [=](sycl::id<2> id) {
    int j = id[0], i = id[1]; size_t kb = 2 * ((size_t)j * ldb + i), ka = 2 * ((size_t)j * lda + i);
    B[kb] = i <= j ? A[ka] : 0.0; B[kb + 1] = i <= j ? A[ka + 1] : 0.0; }));
}
void add_diag(int n, cplx* Ac, int ld, double sh) {
  double* A = reinterpret_cast<double*>(Ac);
  chain(q->parallel_for(sycl::range<1>(n), dep, [=](sycl::id<1> i) { A[2 * ((size_t)i * ld + i)] += sh; }));
}
// Own one-work-group Cholesky (same algorithm as k_chol_col of be_cuda.cu): work-item j owns column j, 2 barriers per
// step; SLM if n*n*16 <= 64 KiB, else a global scratch copy.  Optional R^-1 (upper) in Ri.
static double* chol_scratch = nullptr;
static void chol_elem(int n, cplx* Gc, int ld, int* info, double shift, cplx* Ric, int ldr);
void chol_own(int n, cplx* Gc, int ld, int* info, double shift, cplx* Ric = nullptr, int ldr = 0, int variant = 1) {
  if (variant != 1) { chol_elem(n, Gc, ld, info, shift, Ric, ldr); return; }
  if (n > 256) { fprintf(stderr, "chol_own: n > 256\n"); exit(2); }
  double* G = reinterpret_cast<double*>(Gc);
  double* Ri = reinterpret_cast<double*>(Ric);
  bool slm = (size_t)n * n * 16 <= 64 * 1024;
  if (!slm && !chol_scratch) chol_scratch = sycl::malloc_device<double>(2 * 256 * 256, *q);
  double* scr = chol_scratch;
  const int WG = ((n + 31) / 32) * 32;
  chain(q->submit([&](sycl::handler& h) {
    h.depends_on(dep);
    sycl::local_accessor<double, 1> lm(sycl::range<1>(slm ? 2 * (size_t)n * n : 2), h);
    h.parallel_for(sycl::nd_range<1>(sycl::range<1>(WG), sycl::range<1>(WG)), [=](sycl::nd_item<1> it) {
      double* A = slm ? &lm[0] : scr;
      int j = it.get_local_id(0);
      bool act = j < n;
      auto g = it.get_group();
      for (int attempt = 0; attempt < 3; attempt++) {
        double s = attempt == 0 ? 0.0 : (attempt == 1 ? shift : 1e4 * shift);
        if (act) for (int i = 0; i < n; i++) {
          double re = 0, im = 0;
          if (i <= j) { re = G[2 * ((size_t)j * ld + i)]; im = G[2 * ((size_t)j * ld + i) + 1]; }
          if (i == j) { re += s; im = 0; }
          A[2 * (j * n + i)] = re; A[2 * (j * n + i) + 1] = im;
        }
        sycl::group_barrier(g);
        bool bad = false;
        for (int k = 0; k < n; k++) {
          double d = A[2 * (k * n + k)];
          if (!(d > 0) || !sycl::isfinite(d)) { bad = true; break; }
          double r = sycl::sqrt(d), ri = 1.0 / r;
          sycl::group_barrier(g);
          if (act && j > k) { A[2 * (j * n + k)] *= ri; A[2 * (j * n + k) + 1] *= ri; }
          if (j == k) { A[2 * (k * n + k)] = r; A[2 * (k * n + k) + 1] = 0; }
          sycl::group_barrier(g);
          if (act && j > k) {
            double bx = A[2 * (j * n + k)], by = A[2 * (j * n + k) + 1];
            for (int i = k + 1; i <= j; i++) {
              double ax = A[2 * (i * n + k)], ay = A[2 * (i * n + k) + 1];
              A[2 * (j * n + i)] -= ax * bx + ay * by;
              A[2 * (j * n + i) + 1] -= ax * by - ay * bx;
            }
          }
          sycl::group_barrier(g);
        }
        if (!bad) {
          if (act) {
            for (int i = 0; i < n; i++) { G[2 * ((size_t)j * ld + i)] = A[2 * (j * n + i)]; G[2 * ((size_t)j * ld + i) + 1] = A[2 * (j * n + i) + 1]; }
            if (Ri) {
              double* x = Ri + 2 * (size_t)j * ldr;
              for (int i = j + 1; i < n; i++) { x[2 * i] = 0; x[2 * i + 1] = 0; }
              x[2 * j] = 1.0 / A[2 * (j * n + j)]; x[2 * j + 1] = 0;
              for (int i = j - 1; i >= 0; i--) {
                double sx = 0, sy = 0;
                for (int k = i + 1; k <= j; k++) {
                  double ax = A[2 * (k * n + i)], ay = A[2 * (k * n + i) + 1], yx = x[2 * k], yy = x[2 * k + 1];
                  sx += ax * yx - ay * yy; sy += ax * yy + ay * yx;
                }
                double rii = 1.0 / A[2 * (i * n + i)];
                x[2 * i] = -sx * rii; x[2 * i + 1] = -sy * rii;
              }
            }
          }
          if (j == 0) *info = attempt;
          return;
        }
        sycl::group_barrier(g);
      }
      if (j == 0) *info = 99;
    });
  }));
}
// Element-parallel variant (same scheme as k_chol_elem of be_cuda.cu): one barrier per step, deferred row scaling.
static void chol_elem(int n, cplx* Gc, int ld, int* info, double shift, cplx* Xc, int ldx) {
  if (n > 256) { fprintf(stderr, "chol_own: n > 256\n"); exit(2); }
  double* G = reinterpret_cast<double*>(Gc);
  double* X = reinterpret_cast<double*>(Xc);
  bool slm = (size_t)n * n * 16 <= 64 * 1024;
  if (!slm && !chol_scratch) chol_scratch = sycl::malloc_device<double>(2 * 256 * 256, *q);
  double* scr = chol_scratch;
  const int WG = n <= 64 ? 256 : 512;
  chain(q->submit([&](sycl::handler& h) {
    h.depends_on(dep);
    sycl::local_accessor<double, 1> lm(sycl::range<1>(slm ? 2 * (size_t)n * n : 2), h);
    h.parallel_for(sycl::nd_range<1>(sycl::range<1>(WG), sycl::range<1>(WG)), [=](sycl::nd_item<1> it) {
      double* A = slm ? &lm[0] : scr;
      int t = it.get_local_id(0);
      auto g = it.get_group();
      for (int attempt = 0; attempt < 3; attempt++) {
        sycl::group_barrier(g);
        double s = attempt == 0 ? 0.0 : (attempt == 1 ? shift : 1e4 * shift);
        for (int idx = t; idx < n * n; idx += WG) {
          int i = idx % n, j = idx / n;
          double re = 0, im = 0;
          if (i <= j) { re = G[2 * ((size_t)j * ld + i)]; im = G[2 * ((size_t)j * ld + i) + 1]; }
          if (i == j) { re += s; im = 0; }
          A[2 * idx] = re; A[2 * idx + 1] = im;
        }
        sycl::group_barrier(g);
        bool bad = false;
        double dprev = 1.0;
        for (int k = 0; k <= n; k++) {
          if (k > 0) {
            double rp = sycl::sqrt(dprev), rip = 1.0 / rp;
            for (int j = k - 1 + t; j < n; j += WG) {
              if (j == k - 1) { A[2 * (j * n + j)] = rp; A[2 * (j * n + j) + 1] = 0; }
              else { A[2 * (j * n + k - 1)] *= rip; A[2 * (j * n + k - 1) + 1] *= rip; }
            }
          }
          if (k == n) break;
          double d = A[2 * (k * n + k)];
          if (!(d > 0) || !sycl::isfinite(d)) { bad = true; break; }
          double di = 1.0 / d;
          int m = n - k - 1;
          for (int idx = t; idx < m * m; idx += WG) {
            int i = k + 1 + idx % m, j = k + 1 + idx / m;
            if (i <= j) {
              double ax = A[2 * (i * n + k)], ay = A[2 * (i * n + k) + 1], bx = A[2 * (j * n + k)], by = A[2 * (j * n + k) + 1];
              A[2 * (j * n + i)] -= (ax * bx + ay * by) * di;
              A[2 * (j * n + i) + 1] -= (ax * by - ay * bx) * di;
            }
          }
          dprev = d;
          sycl::group_barrier(g);
        }
        if (bad) continue;
        sycl::group_barrier(g);
        for (int idx = t; idx < n * n; idx += WG) { int i = idx % n, j = idx / n; G[2 * ((size_t)j * ld + i)] = A[2 * idx]; G[2 * ((size_t)j * ld + i) + 1] = A[2 * idx + 1]; }
        if (X) {
          for (int idx = t; idx < n * n; idx += WG) { int i = idx % n, j = idx / n; X[2 * ((size_t)j * ldx + i)] = (i == j) ? 1.0 : 0.0; X[2 * ((size_t)j * ldx + i) + 1] = 0; }
          sycl::group_barrier(g);
          for (int l = n - 1; l >= -1; l--) {
            if (l < n - 1) {
              double rr = 1.0 / A[2 * ((l + 1) * n + l + 1)];
              for (int j = l + 1 + t; j < n; j += WG) { X[2 * ((size_t)j * ldx + l + 1)] *= rr; X[2 * ((size_t)j * ldx + l + 1) + 1] *= rr; }
            }
            if (l < 0) break;
            double rl = 1.0 / A[2 * (l * n + l)];
            int w = n - l;
            for (int idx = t; idx < l * w; idx += WG) {
              int i = idx % l, j = l + idx / l;
              double rx = A[2 * (l * n + i)], ry = A[2 * (l * n + i) + 1];
              double xx = X[2 * ((size_t)j * ldx + l)], xy = X[2 * ((size_t)j * ldx + l) + 1];
              X[2 * ((size_t)j * ldx + i)] -= (rx * xx - ry * xy) * rl;
              X[2 * ((size_t)j * ldx + i) + 1] -= (rx * xy + ry * xx) * rl;
            }
            sycl::group_barrier(g);
          }
        }
        if (t == 0) *info = attempt;
        return;
      }
      if (t == 0) *info = 99;
    });
  }));
}
void host_potrf_u(const int* n, cplx* a, const int* lda, int* info) {
  MKL_INT nn = *n, ll = *lda, inf = 0; zpotrf_("U", &nn, reinterpret_cast<MKL_Complex16*>(a), &ll, &inf); *info = (int)inf;
}
int vendor_fail_count() { int r = potrf_fail_host; potrf_fail_host = 0; return r; }
}  // namespace be

#include "driver.hpp"
