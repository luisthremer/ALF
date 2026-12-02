// P2.16 R&D prototype: CUDA backend (A30).  Kernel body = ALF's Libraries/Modules/alf_vxb_body.h, unchanged.
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <math.h>
#define VX_DEV __device__
#define VX_FABS fabs
#define VX_HYPOT hypot
#define VX_SQRT sqrt
#include "alf_vxb_body.h"   // Libraries/Modules of ALF (-I)
#include "tvb_driver.hpp"

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(3); } } while (0)

static cublasHandle_t H;
static cudaStream_t ST;
static int SYNC = 1;

void be_init(int s) {
  SYNC = s;
  CK(cudaSetDevice(0));
  CK(cudaStreamCreate(&ST));
  if (cublasCreate(&H) != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cublasCreate\n"); exit(3); }
  cublasSetStream(H, ST);
}
std::string be_name() { cudaDeviceProp p; cudaGetDeviceProperties(&p, 0); return std::string("CUDA ") + p.name + " SMs=" + std::to_string(p.multiProcessorCount); }
long be_shm_limit() { int v = 0; cudaDeviceGetAttribute(&v, cudaDevAttrMaxSharedMemoryPerBlockOptin, 0); return v; }
void *be_malloc(size_t n) { void *p; CK(cudaMalloc(&p, n)); CK(cudaMemset(p, 0, n)); return p; }
void be_h2d(void *d, const void *h, size_t n) { CK(cudaMemcpyAsync(d, h, n, cudaMemcpyHostToDevice, ST)); }
void be_d2h(void *h, const void *d, size_t n) { CK(cudaMemcpyAsync(h, d, n, cudaMemcpyDeviceToHost, ST)); CK(cudaStreamSynchronize(ST)); }
void be_sync() { CK(cudaStreamSynchronize(ST)); }
void be_after_launch() { if (SYNC) CK(cudaStreamSynchronize(ST)); }

__global__ void k_gather(int N, int m, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB) {
  const int w = blockIdx.y;
  const long tot = (long)N * m;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    const int i = idx % N, a = idx / N, s = S[a] - 1;
    CT[sCT * w + i + (long)N * a] = G[sG * w + i + (long)N * s];
    RT[sRT * w + a + (long)MB * i] = G[sG * w + s + (long)N * i];
  }
}
// G(:,S(a)) = TC(:,m+a)
__global__ void k_scat_c(int N, int m, const int *S, cplx *G, long sG, const cplx *TC, long sTC) {
  const int w = blockIdx.y;
  const long tot = (long)N * m;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    const int i = idx % N, a = idx / N;
    G[sG * w + i + (long)N * (S[a] - 1)] = TC[sTC * w + i + (long)N * (m + a)];
  }
}
// G(S(a),:) = BR(a,:) except G(S,S) = Gs
__global__ void k_scat_r(int N, int m, const int *S, const int *isl, cplx *G, long sG, const cplx *BR, long sBR, const cplx *Gs,
                         long sGs, int MB) {
  const int w = blockIdx.y;
  const long tot = (long)N * m;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    const int a = idx % m, i = idx / m, c = isl[i];
    G[sG * w + (S[a] - 1) + (long)N * i] = c ? Gs[sGs * w + a + (long)MB * (c - 1)] : BR[sBR * w + a + (long)MB * i];
  }
}

static dim3 grid1(long tot, int nw) { long g = (tot + 255) / 256; if (g > 4096) g = 4096; return dim3((unsigned)g, nw); }

void be_gather(int nw, int N, int m, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB) {
  k_gather<<<grid1((long)N * m, nw), 256, 0, ST>>>(N, m, S, G, sG, CT, sCT, RT, sRT, MB);
}
void be_scatter(int nw, int N, int m, const int *S, const int *isl, cplx *G, long sG, const cplx *TC, long sTC, const cplx *BR,
                long sBR, const cplx *Gs, long sGs, int MB) {
  k_scat_c<<<grid1((long)N * m, nw), 256, 0, ST>>>(N, m, S, G, sG, TC, sTC);
  if (SYNC) CK(cudaStreamSynchronize(ST));   // ALF: two OpenMP target regions
  k_scat_r<<<grid1((long)N * m, nw), 256, 0, ST>>>(N, m, S, isl, G, sG, BR, sBR, Gs, sGs, MB);
}

struct Sync { __device__ void operator()() const { __syncthreads(); } };

__global__ void k_vxb_batch(const alfvxb::Args *args, int b, int m) {
  extern __shared__ cplx sh[];
  alfvxb::Args a = args[blockIdx.x];
  a.b = b; a.m = m;
  alfvxb::block_body(a, sh, nullptr, threadIdx.x, blockDim.x, Sync());
}

void be_block(int nw, const alfvxb::Args *args_d, int b1, int m, int nvb, int nth, int nw_, int nvn) {
  static bool set = false;
  if (!set) { CK(cudaFuncSetAttribute(k_vxb_batch, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)be_shm_limit())); set = true; }
  const size_t shm = (size_t)alfvxb::shared_bytes(m, nvb, nw_, nvn);
  if (m * m > alfvxb::KPT * nth) { fprintf(stderr, "m too large for nth\n"); exit(3); }
  k_vxb_batch<<<nw, nth, shm, ST>>>(args_d, b1, m);
  CK(cudaGetLastError());
}

void be_gemm(int nb, int M, int Nn, int K, const cplx *A, int lda, long sA, const cplx *B, int ldb, long sB, double beta, cplx *C,
             int ldc, long sC) {
  const cuDoubleComplex al = make_cuDoubleComplex(1.0, 0.0), be = make_cuDoubleComplex(beta, 0.0);
  cublasStatus_t s;
  if (nb == 1)
    s = cublasZgemm(H, CUBLAS_OP_N, CUBLAS_OP_N, M, Nn, K, &al, (const cuDoubleComplex *)A, lda, (const cuDoubleComplex *)B, ldb, &be,
                    (cuDoubleComplex *)C, ldc);
  else
    s = cublasZgemmStridedBatched(H, CUBLAS_OP_N, CUBLAS_OP_N, M, Nn, K, &al, (const cuDoubleComplex *)A, lda, sA,
                                  (const cuDoubleComplex *)B, ldb, sB, &be, (cuDoubleComplex *)C, ldc, sC, nb);
  if (s != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cublas gemm %d\n", (int)s); exit(3); }
}

int main(int argc, char **argv) { return tvb::main_driver(argc, argv); }
