// Copyright (C) 2026 The ALF project. GPL v3 or later (see the Fortran sources).
// HIP backend of the device vertex-block kernel (algorithm: alf_vxb_body.h, shared with the host, CUDA and SYCL backends;
// ticket #23). One work-group per vertex block, the block state in dynamic shared memory (LDS), __syncthreads barriers.
// Launched on stream 0 like the other HIP kernels of this backend; the work is marked pending by alf_hip_fin() and
// synchronised before the next OpenMP kernel or copy (alf_hip_kernels.hip.cpp). Compile-checked on the MI210 only.
#include <hip/hip_runtime.h>
#include <cstdio>
#include <math.h>
#define VX_DEV __device__
#define VX_FABS fabs
#define VX_HYPOT hypot
#define VX_SQRT sqrt
#include "alf_vxb_body.h"

using alfvxb::cplx;

struct Sync { __device__ void operator()() const { __syncthreads(); } };

__global__ void k_vxb_block(alfvxb::Args a) {
  HIP_DYNAMIC_SHARED(cplx, sh)
  alfvxb::block_body(a, sh, nullptr, threadIdx.x, blockDim.x, Sync());
}

extern "C" int alf_hip_fin();

static long shm_max() {
  int dev = 0, v = 0;
  if (hipGetDevice(&dev) != hipSuccess) return 0;
  if (hipDeviceGetAttribute(&v, hipDeviceAttributeMaxSharedMemoryPerBlock, dev) != hipSuccess) return 0;
  return v;
}

extern "C" {

// largest block size m whose state fits into the shared memory of one work-group
int alf_vxb_maxm(int nw, int nvn) {
  const long lim = shm_max();
  int m = 1;
  while (m < 64 && alfvxb::shared_bytes(m + 1, m + 1, nw, nvn) <= lim) ++m;
  return m;
}

int alf_vxb_block_c(void *stream, int b, int m, int nt, int nd, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns,
                    int nth, int nvb, const int *vn, const int *vact, int *vacc, const int *vpl, const int *bv, const int *bS,
                    const int *WI, const int *vrk, const void *vex, const void *vhs, const double *vrw, const void *C,
                    const void *WM, void *ph, void *Gs, void *Bm, void *KA, void *nsig) {
  (void)stream;
  alfvxb::Args a;
  a.b = b; a.m = m; a.nt = nt; a.nd = nd; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = bS; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.C = (const cplx *)C; a.WM = (const cplx *)WM;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  const size_t shm = (size_t)alfvxb::shared_bytes(m, nvb, nw, nvn);
  if (m * m > alfvxb::KPT * nth) return -3;
  hipLaunchKernelGGL(k_vxb_block, dim3(1), dim3(nth), shm, 0, a);
  return alf_hip_fin();
}

}
