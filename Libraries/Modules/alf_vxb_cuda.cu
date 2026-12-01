// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
// P2.13: CUDA backend of the device vertex-block kernel (algorithm: alf_vxb_body.h).  One thread block per vertex block,
// the block state in dynamic shared memory, __syncthreads barriers.  Launched on the stream of the synchronous OpenMP target
// regions (the caller passes acc_get_cuda_stream(acc_async_sync)), so it is ordered with the OpenMP kernels and cuBLAS.
#include <cuda_runtime.h>
#include <math.h>
#define VX_DEV __device__
#define VX_FABS fabs
#define VX_HYPOT hypot
#define VX_SQRT sqrt
#include "alf_vxb_body.h"

using alfvxb::cplx;

struct Sync { __device__ void operator()() const { __syncthreads(); } };

__global__ void k_vxb_block(alfvxb::Args a) {
  extern __shared__ cplx sh[];
  alfvxb::block_body(a, sh, nullptr, threadIdx.x, blockDim.x, Sync());
}

static int shm_max() {
  int dev = 0, v = 0;
  if (cudaGetDevice(&dev) != cudaSuccess) return 0;
  if (cudaDeviceGetAttribute(&v, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev) != cudaSuccess) return 0;
  return v;
}

static int shm_set = 0;   // dynamic shared memory limit raised for k_vxb_block

extern "C" {

// largest block size m whose state fits into the shared memory of one thread block
int alf_vxb_maxm(int nw, int nvn) {
  const long lim = shm_max();
  int m = 1;
  while (m < 64 && alfvxb::shared_bytes(m + 1, m + 1, nw, nvn) <= lim) ++m;
  return m;
}

int alf_vxb_block_c(void *stream, int b, int m, int nt, int nd, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns,
                    int nth, int nvb, const int *vn, const int *vact, int *vacc, const int *vpl, const int *bv, const int *bS,
                    const int *WI, const int *vrk, const void *vex, const void *vhs, const double *vrw, const void *WM,
                    void *ph, void *Gs, void *Bm, void *KA, void *nsig, int pb, int pm, int gld, void *Gf, void *CT, void *RT,
                    const void *TC, const void *BR) {
  alfvxb::Args a;
  a.b = b; a.m = m; a.nt = nt; a.nd = nd; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = bS; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.WM = (const cplx *)WM;
  a.pb = pb; a.pm = pm; a.gld = gld; a.Gf = (cplx *)Gf; a.CT = (cplx *)CT; a.RT = (cplx *)RT; a.TC = (const cplx *)TC;
  a.BR = (const cplx *)BR;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  const size_t shm = (size_t)alfvxb::shared_bytes(m, nvb, nw, nvn);
  if (m * m > alfvxb::KPT * nth) return -3;
  if (!shm_set) {
    cudaError_t e = cudaFuncSetAttribute(k_vxb_block, cudaFuncAttributeMaxDynamicSharedMemorySize, shm_max());
    if (e != cudaSuccess) return (int)e;
    shm_set = 1;
  }
  k_vxb_block<<<1, nth, shm, (cudaStream_t)stream>>>(a);
  return (int)cudaGetLastError();
}

}
