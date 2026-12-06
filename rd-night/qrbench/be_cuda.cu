// be_cuda.cu -- cuBLAS / cuSOLVER backend of the QR benchmark (driver.hpp).  One stream, all calls asynchronous on it.
// Build (A30): nvcc -O2 -arch=sm_80 -std=c++17 be_cuda.cu -o qrbench_cuda -lcublas -lcusolver -llapack
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <algorithm>

extern "C" void zpotrf_(const char*, const int*, std::complex<double>*, const int*, int*);
namespace be {
using cplx = std::complex<double>;
static cudaStream_t st;
static cublasHandle_t hb;
static cusolverDnHandle_t hs;
static cuDoubleComplex* ws = nullptr;
static int lws = 0;

#define CKE(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(2); } } while (0)
#define CKB(x) do { cublasStatus_t e_ = (x); if (e_ != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cuBLAS error %d at %s:%d\n", (int)e_, __FILE__, __LINE__); exit(2); } } while (0)
#define CKS(x) do { cusolverStatus_t e_ = (x); if (e_ != CUSOLVER_STATUS_SUCCESS) { fprintf(stderr, "cuSOLVER error %d at %s:%d\n", (int)e_, __FILE__, __LINE__); exit(2); } } while (0)

static inline cuDoubleComplex* Z(cplx* p) { return reinterpret_cast<cuDoubleComplex*>(p); }
static inline cuDoubleComplex* Z(std::nullptr_t) { return nullptr; }
static inline const cuDoubleComplex* Z(const cplx* p) { return reinterpret_cast<const cuDoubleComplex*>(p); }
static inline cuDoubleComplex zc(cplx a) { return make_cuDoubleComplex(a.real(), a.imag()); }
static inline cublasOperation_t opz(char t) { return t == 'N' ? CUBLAS_OP_N : (t == 'T' ? CUBLAS_OP_T : CUBLAS_OP_C); }

const char* name() { return "CUDA cuBLAS/cuSOLVER"; }
std::string device_name() { cudaDeviceProp p; CKE(cudaGetDeviceProperties(&p, 0)); return p.name; }
void init() {
  CKE(cudaStreamCreate(&st));
  CKB(cublasCreate(&hb)); CKB(cublasSetStream(hb, st));
  CKS(cusolverDnCreate(&hs)); CKS(cusolverDnSetStream(hs, st));
}
void fin() { cudaFree(ws); cusolverDnDestroy(hs); cublasDestroy(hb); cudaStreamDestroy(st); }
void sync() { CKE(cudaStreamSynchronize(st)); }

cplx* dalloc(size_t n) { void* p; CKE(cudaMalloc(&p, std::max<size_t>(n, 1) * sizeof(cplx))); return (cplx*)p; }
double* dalloc_d(size_t n) { void* p; CKE(cudaMalloc(&p, std::max<size_t>(n, 1) * sizeof(double))); return (double*)p; }
int* dalloc_i(size_t n) { void* p; CKE(cudaMalloc(&p, std::max<size_t>(n, 1) * sizeof(int))); return (int*)p; }
void dfree(void* p) { if (p) CKE(cudaFree(p)); }

void h2d(cplx* d, const cplx* h, size_t n) { CKE(cudaMemcpyAsync(d, h, n * sizeof(cplx), cudaMemcpyHostToDevice, st)); sync(); }
void h2d_d(double* d, const double* h, size_t n) { CKE(cudaMemcpyAsync(d, h, n * sizeof(double), cudaMemcpyHostToDevice, st)); sync(); }
void d2h(cplx* h, const cplx* d, size_t n) { CKE(cudaMemcpyAsync(h, d, n * sizeof(cplx), cudaMemcpyDeviceToHost, st)); sync(); }
void d2h_i(int* h, const int* d, size_t n) { CKE(cudaMemcpyAsync(h, d, n * sizeof(int), cudaMemcpyDeviceToHost, st)); sync(); }
void copy(cplx* d, const cplx* s, size_t n) { CKE(cudaMemcpyAsync(d, s, n * sizeof(cplx), cudaMemcpyDeviceToDevice, st)); }
void zero(cplx* d, size_t n) { CKE(cudaMemsetAsync(d, 0, n * sizeof(cplx), st)); }
void zeroi(int* d, size_t n) { CKE(cudaMemsetAsync(d, 0, n * sizeof(int), st)); }
void copy2d(int m, int n, const cplx* s, int lds, cplx* d, int ldd) {
  CKE(cudaMemcpy2DAsync(d, (size_t)ldd * 16, s, (size_t)lds * 16, (size_t)m * 16, n, cudaMemcpyDeviceToDevice, st));
}
void d2h_2d(int m, int n, const cplx* s, int lds, cplx* h, int ldh) {
  CKE(cudaMemcpy2DAsync(h, (size_t)ldh * 16, s, (size_t)lds * 16, (size_t)m * 16, n, cudaMemcpyDeviceToHost, st)); sync();
}
void h2d_2d(int m, int n, const cplx* h, int ldh, cplx* d, int ldd) {
  CKE(cudaMemcpy2DAsync(d, (size_t)ldd * 16, h, (size_t)ldh * 16, (size_t)m * 16, n, cudaMemcpyHostToDevice, st));
  sync();   // h is reused by the caller right away
}
void d2h_diag(int n, const cplx* A, int lda, cplx* h) {
  CKE(cudaMemcpy2DAsync(h, 16, A, (size_t)(lda + 1) * 16, 16, n, cudaMemcpyDeviceToHost, st)); sync();
}

// ---------------- BLAS
void gemm(char ta, char tb, int m, int n, int k, cplx al, const cplx* A, int lda, const cplx* B, int ldb, cplx bt, cplx* C, int ldc) {
  if (m <= 0 || n <= 0) return;
  cuDoubleComplex a = zc(al), b = zc(bt);
  CKB(cublasZgemm(hb, opz(ta), opz(tb), m, n, k, &a, Z(A), lda, Z(B), ldb, &b, Z(C), ldc));
}
void herk_uc(int n, int k, const cplx* A, int lda, cplx* C, int ldc) {   // C (upper) = A^H A
  double a = 1, b = 0;
  CKB(cublasZherk(hb, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_C, n, k, &a, Z(A), lda, &b, Z(C), ldc));
}
void trsm(char side, char uplo, char trans, int m, int n, const cplx* A, int lda, cplx* B, int ldb) {
  cuDoubleComplex one = make_cuDoubleComplex(1, 0);
  CKB(cublasZtrsm(hb, side == 'L' ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT, uplo == 'U' ? CUBLAS_FILL_MODE_UPPER : CUBLAS_FILL_MODE_LOWER,
                  opz(trans), CUBLAS_DIAG_NON_UNIT, m, n, &one, Z(A), lda, Z(B), ldb));
}
void trmm_lun(int m, int n, const cplx* A, int lda, cplx* B, int ldb) {   // B = A B in place, A upper
  cuDoubleComplex one = make_cuDoubleComplex(1, 0);
  CKB(cublasZtrmm(hb, CUBLAS_SIDE_LEFT, CUBLAS_FILL_MODE_UPPER, CUBLAS_OP_N, CUBLAS_DIAG_NON_UNIT, m, n, &one, Z(A), lda, Z(B), ldb, Z(B), ldb));
}

// ---------------- LAPACK (workspace sized once by ws_prepare)
static void ws_need(int lw) {
  if (lw > lws) { if (ws) CKE(cudaFree(ws)); CKE(cudaMalloc(&ws, (size_t)lw * 16)); lws = lw; }
}
void ws_prepare(int N, int bmax, cplx* A, cplx* tau, cplx* C, cplx* G, int* ipiv) {
  int lw;
  for (int n : {N, bmax}) {
    if (n > N) continue;
    CKS(cusolverDnZgeqrf_bufferSize(hs, N, n, Z(A), N, &lw)); ws_need(lw);
    CKS(cusolverDnZungqr_bufferSize(hs, N, n, n, Z(A), N, Z(tau), &lw)); ws_need(lw);
  }
  CKS(cusolverDnZunmqr_bufferSize(hs, CUBLAS_SIDE_LEFT, CUBLAS_OP_N, N, N, N, Z(A), N, Z(tau), Z(C), N, &lw)); ws_need(lw);
  CKS(cusolverDnZunmqr_bufferSize(hs, CUBLAS_SIDE_LEFT, CUBLAS_OP_C, N, N, N, Z(A), N, Z(tau), Z(C), N, &lw)); ws_need(lw);
  CKS(cusolverDnZgetrf_bufferSize(hs, N, N, Z(A), N, &lw)); ws_need(lw);
  for (int n : {32, 64, 128, bmax, N}) {
    if (n > bmax) continue;
    CKS(cusolverDnZpotrf_bufferSize(hs, CUBLAS_FILL_MODE_UPPER, n, Z(G), bmax, &lw)); ws_need(lw);
  }
}
void geqrf(int m, int n, cplx* A, int lda, cplx* tau, int* info) { CKS(cusolverDnZgeqrf(hs, m, n, Z(A), lda, Z(tau), ws, lws, info)); }
void ungqr(int m, int n, int k, cplx* A, int lda, const cplx* tau, int* info) {
  CKS(cusolverDnZungqr(hs, m, n, k, Z(A), lda, Z(tau), ws, lws, info));
}
void unmqr(char side, char trans, int m, int n, int k, const cplx* A, int lda, const cplx* tau, cplx* C, int ldc, int* info) {
  CKS(cusolverDnZunmqr(hs, side == 'L' ? CUBLAS_SIDE_LEFT : CUBLAS_SIDE_RIGHT, opz(trans), m, n, k, Z(A), lda, Z(tau), Z(C), ldc, ws, lws, info));
}
void potrf_u(int n, cplx* A, int lda, int* info) { CKS(cusolverDnZpotrf(hs, CUBLAS_FILL_MODE_UPPER, n, Z(A), lda, ws, lws, info)); }
void getrf(int n, cplx* A, int lda, int* ipiv, int* info) { CKS(cusolverDnZgetrf(hs, n, n, Z(A), lda, ws, ipiv, info)); }

// ---------------- own kernels
__global__ void k_colscale_pow2(int m, cuDoubleComplex* Y, int ld, double* s) {
  // column j: s_j = 2^e with ||y_j|| / s_j in [0.5, 1); y_j /= s_j (exact).  Two passes (max, then scaled sum): no over/underflow.
  __shared__ double sh[256];
  __shared__ int esh;
  int j = blockIdx.x, t = threadIdx.x;
  cuDoubleComplex* y = Y + (size_t)j * ld;
  double mx = 0;
  for (int i = t; i < m; i += blockDim.x) mx = fmax(mx, fmax(fabs(y[i].x), fabs(y[i].y)));
  sh[t] = mx; __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w >>= 1) { if (t < w) sh[t] = fmax(sh[t], sh[t + w]); __syncthreads(); }
  mx = sh[0]; __syncthreads();
  int e0 = (mx > 0 && isfinite(mx)) ? ilogb(mx) : 0;
  double acc = 0;
  for (int i = t; i < m; i += blockDim.x) { double a = ldexp(y[i].x, -e0), b = ldexp(y[i].y, -e0); acc += a * a + b * b; }
  sh[t] = acc; __syncthreads();
  for (int w = blockDim.x / 2; w > 0; w >>= 1) { if (t < w) sh[t] += sh[t + w]; __syncthreads(); }
  if (t == 0) {
    double nr = sqrt(sh[0]);   // ||y|| = nr * 2^e0
    int e = 0;
    if (nr > 0 && isfinite(nr) && mx > 0 && isfinite(mx)) e = e0 + ilogb(nr) + 1;
    esh = e; s[j] = ldexp(1.0, e);
  }
  __syncthreads();
  int e = esh;
  for (int i = t; i < m; i += blockDim.x) { y[i].x = ldexp(y[i].x, -e); y[i].y = ldexp(y[i].y, -e); }
}
__global__ void k_rowscale(int m, int n, cuDoubleComplex* A, int ld, const double* s) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= (size_t)m * n) return;
  int i = idx % m, j = idx / m;
  cuDoubleComplex& a = A[(size_t)j * ld + i]; a.x *= s[i]; a.y *= s[i];
}
__global__ void k_colscale_d(int m, int n, cuDoubleComplex* A, int ld, const double* s) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= (size_t)m * n) return;
  int i = idx % m, j = idx / m;
  cuDoubleComplex& a = A[(size_t)j * ld + i]; a.x *= s[j]; a.y *= s[j];
}
__global__ void k_set_identity(int m, int n, cuDoubleComplex* A, int ld) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= (size_t)m * n) return;
  int i = idx % m, j = idx / m;
  A[(size_t)j * ld + i] = make_cuDoubleComplex(i == j ? 1.0 : 0.0, 0.0);
}
__global__ void k_triu_copy(int m, int n, const cuDoubleComplex* A, int lda, cuDoubleComplex* B, int ldb) {
  size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (idx >= (size_t)m * n) return;
  int i = idx % m, j = idx / m;
  B[(size_t)j * ldb + i] = i <= j ? A[(size_t)j * lda + i] : make_cuDoubleComplex(0, 0);
}
__global__ void k_add_diag(int n, cuDoubleComplex* A, int ld, double s) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) A[(size_t)i * ld + i].x += s;
}

// Own Cholesky of a small Hermitian n x n G (upper used), one thread block, thread j owns column j, 2 barriers per step,
// no host sync.  Works in shared memory (n <= 64) or in a global scratch copy.  On a non-positive pivot it restarts from G
// with the diagonal shift `shift` (attempt 1) and 1e4*shift (attempt 2).  info = attempt used (0 plain, 1, 2), 99 = failed.
// Output: R (upper) in G, zeros below.  If Ri != nullptr also R^-1 (upper, zeros below) by column back substitution.
__global__ void k_chol_col(int n, cuDoubleComplex* G, int ld, cuDoubleComplex* scratch, int* info, double shift,
                           cuDoubleComplex* Ri, int ldr) {
  extern __shared__ cuDoubleComplex smem[];
  cuDoubleComplex* A = scratch ? scratch : smem;
  int j = threadIdx.x;
  bool act = j < n;
  for (int attempt = 0; attempt < 3; attempt++) {
    double s = attempt == 0 ? 0.0 : (attempt == 1 ? shift : 1e4 * shift);
    if (act) for (int i = 0; i < n; i++) {
      cuDoubleComplex v = i <= j ? G[(size_t)j * ld + i] : make_cuDoubleComplex(0, 0);
      if (i == j) { v.x += s; v.y = 0; }
      A[j * n + i] = v;
    }
    __syncthreads();
    bool bad = false;
    for (int k = 0; k < n; k++) {
      double d = A[k * n + k].x;               // uniform: every thread reads the same value
      if (!(d > 0) || !isfinite(d)) { bad = true; break; }
      double r = sqrt(d), ri = 1.0 / r;
      __syncthreads();                          // all have read A(k,k)
      if (act && j > k) { A[j * n + k].x *= ri; A[j * n + k].y *= ri; }
      if (j == k) A[k * n + k] = make_cuDoubleComplex(r, 0);
      __syncthreads();
      if (act && j > k) {
        cuDoubleComplex b = A[j * n + k];
        for (int i = k + 1; i <= j; i++) {      // A(i,j) -= conj(A(k,i)) A(k,j)
          cuDoubleComplex a = A[i * n + k];
          A[j * n + i].x -= a.x * b.x + a.y * b.y;
          A[j * n + i].y -= a.x * b.y - a.y * b.x;
        }
      }
      __syncthreads();
    }
    if (!bad) {
      if (act) {
        for (int i = 0; i < n; i++) G[(size_t)j * ld + i] = A[j * n + i];
        if (Ri) {                               // column j of R^-1: R x = e_j
          cuDoubleComplex* x = Ri + (size_t)j * ldr;
          for (int i = j + 1; i < n; i++) x[i] = make_cuDoubleComplex(0, 0);
          x[j] = make_cuDoubleComplex(1.0 / A[j * n + j].x, 0);
          for (int i = j - 1; i >= 0; i--) {
            double sx = 0, sy = 0;
            for (int k = i + 1; k <= j; k++) { cuDoubleComplex a = A[k * n + i], y = x[k]; sx += a.x * y.x - a.y * y.y; sy += a.x * y.y + a.y * y.x; }
            double rii = 1.0 / A[i * n + i].x;
            x[i] = make_cuDoubleComplex(-sx * rii, -sy * rii);
          }
        }
      }
      if (j == 0) *info = attempt;
      return;
    }
    __syncthreads();
  }
  if (j == 0) *info = 99;
}
// Element-parallel variant: the trailing update of step k is spread over all threads; the division of row k by sqrt(d_k)
// is deferred to step k+1 (row k is not read there), so one barrier per step.  R^-1 (optional) by the same scheme from the
// bottom: rows i < l get X(i,:) -= R(i,l) X(l,:) / R(l,l) while row l+1 is scaled.  X lives in Ri (global).
__global__ void k_chol_elem(int n, cuDoubleComplex* G, int ld, cuDoubleComplex* scratch, int* info, double shift,
                            cuDoubleComplex* X, int ldx) {
  extern __shared__ cuDoubleComplex smem[];
  cuDoubleComplex* A = scratch ? scratch : smem;
  int t = threadIdx.x, nt = blockDim.x;
  for (int attempt = 0; attempt < 3; attempt++) {
    __syncthreads();
    double s = attempt == 0 ? 0.0 : (attempt == 1 ? shift : 1e4 * shift);
    for (int idx = t; idx < n * n; idx += nt) {
      int i = idx % n, j = idx / n;
      cuDoubleComplex v = i <= j ? G[(size_t)j * ld + i] : make_cuDoubleComplex(0, 0);
      if (i == j) { v.x += s; v.y = 0; }
      A[idx] = v;
    }
    __syncthreads();
    bool bad = false;
    double dprev = 1.0;
    for (int k = 0; k <= n; k++) {
      if (k > 0) {   // final row k-1: divide by sqrt(d_{k-1}), diagonal = sqrt(d_{k-1})
        double rp = sqrt(dprev), rip = 1.0 / rp;
        for (int j = k - 1 + t; j < n; j += nt) {
          if (j == k - 1) A[j * n + j] = make_cuDoubleComplex(rp, 0);
          else { A[j * n + k - 1].x *= rip; A[j * n + k - 1].y *= rip; }
        }
      }
      if (k == n) break;
      double d = A[k * n + k].x;
      if (!(d > 0) || !isfinite(d)) { bad = true; break; }
      double di = 1.0 / d;
      int m = n - k - 1;
      for (int idx = t; idx < m * m; idx += nt) {
        int i = k + 1 + idx % m, j = k + 1 + idx / m;
        if (i <= j) {   // A(i,j) -= conj(A(k,i)) A(k,j) / d   (row k still unscaled)
          cuDoubleComplex a = A[i * n + k], b = A[j * n + k];
          A[j * n + i].x -= (a.x * b.x + a.y * b.y) * di;
          A[j * n + i].y -= (a.x * b.y - a.y * b.x) * di;
        }
      }
      dprev = d;
      __syncthreads();
    }
    if (bad) continue;
    __syncthreads();
    for (int idx = t; idx < n * n; idx += nt) { int i = idx % n, j = idx / n; G[(size_t)j * ld + i] = A[idx]; }
    if (X) {
      for (int idx = t; idx < n * n; idx += nt) { int i = idx % n, j = idx / n; X[(size_t)j * ldx + i] = make_cuDoubleComplex(i == j ? 1.0 : 0.0, 0); }
      __syncthreads();
      for (int l = n - 1; l >= -1; l--) {
        if (l < n - 1) {   // final row l+1 of X: divide by R(l+1,l+1)
          double rr = 1.0 / A[(l + 1) * n + l + 1].x;
          for (int j = l + 1 + t; j < n; j += nt) { X[(size_t)j * ldx + l + 1].x *= rr; X[(size_t)j * ldx + l + 1].y *= rr; }
        }
        if (l < 0) break;
        double rl = 1.0 / A[l * n + l].x;
        int w = n - l;
        for (int idx = t; idx < l * w; idx += nt) {
          int i = idx % l, j = l + idx / l;   // X(i,j) -= R(i,l) X(l,j) / R(l,l)
          cuDoubleComplex r = A[l * n + i], x = X[(size_t)j * ldx + l];
          X[(size_t)j * ldx + i].x -= (r.x * x.x - r.y * x.y) * rl;
          X[(size_t)j * ldx + i].y -= (r.x * x.y + r.y * x.x) * rl;
        }
        __syncthreads();
      }
    }
    if (t == 0) *info = attempt;
    return;
  }
  if (t == 0) *info = 99;
}
static cuDoubleComplex* chol_scratch = nullptr;
// variant 1: column owner (k_chol_col), 2: element-parallel (k_chol_elem)
void chol_own(int n, cplx* G, int ld, int* info, double shift, cplx* Ri = nullptr, int ldr = 0, int variant = 1) {
  if (n > 256) { fprintf(stderr, "chol_own: n > 256\n"); exit(2); }
  size_t sh = (size_t)n * n * 16;
  bool smem = sh <= 64 * 1024;
  if (!smem && !chol_scratch) CKE(cudaMalloc(&chol_scratch, (size_t)256 * 256 * 16));
  static bool attr = false;
  if (!attr) {
    CKE(cudaFuncSetAttribute(k_chol_col, cudaFuncAttributeMaxDynamicSharedMemorySize, 64 * 1024));
    CKE(cudaFuncSetAttribute(k_chol_elem, cudaFuncAttributeMaxDynamicSharedMemorySize, 64 * 1024));
    attr = true;
  }
  if (variant == 1) {
    int nt = ((n + 31) / 32) * 32;
    k_chol_col<<<1, nt, smem ? sh : 0, st>>>(n, Z(G), ld, smem ? nullptr : chol_scratch, info, shift, Z(Ri), ldr);
  } else {
    int nt = n <= 64 ? 256 : 512;
    k_chol_elem<<<1, nt, smem ? sh : 0, st>>>(n, Z(G), ld, smem ? nullptr : chol_scratch, info, shift, Z(Ri), ldr);
  }
}
void host_potrf_u(const int* n, cplx* a, const int* lda, int* info) { zpotrf_("U", n, a, lda, info); }
int vendor_fail_count() { return 0; }   // cuSOLVER reports through the info array
static inline int nblk(size_t n) { return (int)((n + 255) / 256); }
void colscale_pow2(int m, int n, cplx* Y, int ld, double* s) { k_colscale_pow2<<<n, 256, 0, st>>>(m, Z(Y), ld, s); }
void rowscale(int m, int n, cplx* A, int ld, const double* s) { k_rowscale<<<nblk((size_t)m * n), 256, 0, st>>>(m, n, Z(A), ld, s); }
void colscale_d(int m, int n, cplx* A, int ld, const double* s) { k_colscale_d<<<nblk((size_t)m * n), 256, 0, st>>>(m, n, Z(A), ld, s); }
void set_identity(int m, int n, cplx* A, int ld) { k_set_identity<<<nblk((size_t)m * n), 256, 0, st>>>(m, n, Z(A), ld); }
void triu_copy(int m, int n, const cplx* A, int lda, cplx* B, int ldb) { k_triu_copy<<<nblk((size_t)m * n), 256, 0, st>>>(m, n, Z(A), lda, Z(B), ldb); }
void add_diag(int n, cplx* A, int ld, double s) { k_add_diag<<<nblk(n), 256, 0, st>>>(n, Z(A), ld, s); }
}  // namespace be

#include "driver.hpp"
