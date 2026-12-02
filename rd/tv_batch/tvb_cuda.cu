// P2.16 R&D prototype: CUDA backend (A30).  Kernel body = ALF's Libraries/Modules/alf_vxb_body.h, unchanged.
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <math.h>
#define VX_DEV __device__
#define VX_FABS fabs
#define VX_HYPOT hypot
#define VX_SQRT sqrt
#define VX_EXP exp
#define VX_COS cos
#define VX_SIN sin
#include "tvb_body.h"   // copy of Libraries/Modules/alf_vxb_body.h + K factors (P2.16b)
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

// P2.16b delayed flush: CT, RT from G0; WS = Wp(1:kp, S), US = Up(S, 1:kp)
__global__ void k_gather_d(int N, int m, int kp, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB,
                           const cplx *Up, long sU, const cplx *Wp, long sW, int KM, cplx *WS, long sWS, cplx *US, long sUS) {
  const int w = blockIdx.y;
  const long t1 = (long)N * m, tot = t1 + (long)kp * m;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    if (idx < t1) {
      const int i = idx % N, a = idx / N, s = S[a] - 1;
      CT[sCT * w + i + (long)N * a] = G[sG * w + i + (long)N * s];
      RT[sRT * w + a + (long)MB * i] = G[sG * w + s + (long)N * i];
    } else {
      const long q = idx - t1;
      const int k = q % kp, a = q / kp, s = S[a] - 1;
      WS[sWS * w + k + (long)KM * a] = Wp[sW * w + k + (long)KM * s];
      US[sUS * w + a + (long)MB * k] = Up[sU * w + s + (long)N * k];
    }
  }
}
// pending column block Up(:, kp+a) = CT(:,a) with rows S zeroed; Wp(kp+a, S_c) = A(a,c) - delta; rows S of G0 += new - old
__global__ void k_post_d(int N, int m, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
                         long sRT, const cplx *KA, long sKA, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU,
                         cplx *Wp, long sW, int KM) {
  const int w = blockIdx.y;
  const long tot = (long)N * m;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    const int a = idx % m, j = idx / m, c = isl[j];
    cplx z0; z0.x = 0; z0.y = 0;
    Up[sU * w + j + (long)N * (kp + a)] = c ? z0 : CT[sCT * w + j + (long)N * a];
    cplx nw;
    if (c) {
      cplx av = KA[sKA * w + a + (long)MB * (m + c - 1)];
      if (a == c - 1) av.x -= 1.0;
      Wp[sW * w + (kp + a) + (long)KM * j] = av;
      nw = Gs[sGs * w + a + (long)MB * (c - 1)];
    } else {
      nw = BR[sBR * w + a + (long)MB * j];
    }
    cplx &g = G[sG * w + (S[a] - 1) + (long)N * j];
    const cplx r = RT[sRT * w + a + (long)MB * j];
    g.x += nw.x - r.x; g.y += nw.y - r.y;
  }
}
void be_gather_d(int nw, int N, int m, int kp, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB,
                 const cplx *Up, long sU, const cplx *Wp, long sW, int KM, cplx *WS, long sWS, cplx *US, long sUS) {
  k_gather_d<<<grid1((long)(N + kp) * m, nw), 256, 0, ST>>>(N, m, kp, S, G, sG, CT, sCT, RT, sRT, MB, Up, sU, Wp, sW, KM, WS, sWS, US, sUS);
}
void be_post_d(int nw, int N, int m, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *KA, long sKA, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  k_post_d<<<grid1((long)N * m, nw), 256, 0, ST>>>(N, m, kp, S, isl, G, sG, CT, sCT, RT, sRT, KA, sKA, BR, sBR, Gs, sGs, MB, Up, sU, Wp, sW, KM);
}

__global__ void k_wmats(int nw, int nv, const cplx *gv, const double *pho, cplx *WM, int nwm) {
  const long tot = (long)nw * nv;
  for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
    const int v = idx % nv;
    tvb::wmats_one(gv[v], pho[idx], WM + (long)nwm * idx);
  }
}
void be_wmats(int nw, int nv, const cplx *gv, const double *pho, cplx *WM, int nwm) {
  k_wmats<<<grid1((long)nw * nv, 1), 256, 0, ST>>>(nw, nv, gv, pho, WM, nwm);
  if (SYNC) CK(cudaStreamSynchronize(ST));
}

__global__ void k_post_f(int N, int m, int kb, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *TC, long sTC, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  const int w = blockIdx.y;
  const long t1 = (long)N * m, tot = t1 + (long)kb * m;
    for (long idx = blockIdx.x * (long)blockDim.x + threadIdx.x; idx < tot; idx += (long)gridDim.x * blockDim.x) {
      if (idx < t1) {
        const int x = idx % N, y = idx / N;
        if (!isl[x])   // columns S, rows outside S: += C (A - 1)
          { cplx &g = G[sG * w + x + (long)N * (S[y] - 1)]; const cplx t = TC[sTC * w + x + (long)N * y], c = CT[sCT * w + x + (long)N * y];
            g.x += t.x - c.x; g.y += t.y - c.y; }
        const int c2 = isl[x];   // rows S: += new - old
        const cplx nw_ = c2 ? Gs[sGs * w + y + (long)MB * (c2 - 1)] : BR[sBR * w + y + (long)MB * x];
        const cplx r = RT[sRT * w + y + (long)MB * x];
        cplx &g = G[sG * w + (S[y] - 1) + (long)N * x];
        g.x += nw_.x - r.x; g.y += nw_.y - r.y;
      } else {   // pending block: rows S of Up and columns S of Wp are zero
        const long q = idx - t1;
        const int k = q % kb, c = q / kb;
        cplx z0; z0.x = 0; z0.y = 0;
        Up[sU * w + (S[c] - 1) + (long)N * (kp + k)] = z0;
        Wp[sW * w + (kp + k) + (long)KM * (S[c] - 1)] = z0;
      }
    }
}
void be_post_f(int nw, int N, int m, int kb, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *TC, long sTC, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  k_post_f<<<grid1((long)(N + kb) * m, nw), 256, 0, ST>>>(N, m, kb, kp, S, isl, G, sG, CT, sCT, RT, sRT, TC, sTC, BR, sBR, Gs, sGs, MB, Up, sU, Wp, sW, KM);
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
