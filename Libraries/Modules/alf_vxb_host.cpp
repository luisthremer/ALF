// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
// P2.13: host reference backend of the native vertex-block kernel (algorithm: alf_vxb_body.h) for GPU=host builds: one thread,
// the barriers are no-ops, so every phase completes before the next.  Opt-in (ALF_GPU_DEBUG=1 ALF_GPU_VXB_NAT=1); it checks the
// algorithm and the index arithmetic of the CUDA / SYCL backends on any machine (gpu_e2e case kondo-vxb-nat).
#include <cmath>
#include <cstdlib>
#define VX_DEV
#define VX_FABS std::fabs
#define VX_HYPOT std::hypot
#define VX_SQRT std::sqrt
#include "alf_vxb_body.h"

using alfvxb::cplx;

struct NoSync { void operator()() const {} };

extern "C" {

int alf_vxb_maxm(int nw, int nvn) { (void)nw; (void)nvn; return 64; }

int alf_vxb_block_c(void *stream, int b, int m, int nt, int nd, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns,
                    int nth, int nvb, const int *vn, const int *vact, int *vacc, const int *vpl, const int *bv, const int *bS,
                    const int *WI, const int *vrk, const void *vex, const void *vhs, const double *vrw, const void *WM,
                    void *ph, void *Gs, void *Bm, void *KA, void *nsig, int pb, int pm, int gld, void *Gf, void *CT, void *RT,
                    const void *TC, const void *BR) {
  (void)stream; (void)nth;
  alfvxb::Args a;
  a.b = b; a.m = m; a.nt = nt; a.nd = nd; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = bS; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.WM = (const cplx *)WM;
  a.pb = pb; a.pm = pm; a.gld = gld; a.Gf = (cplx *)Gf; a.CT = (cplx *)CT; a.RT = (cplx *)RT; a.TC = (const cplx *)TC;
  a.BR = (const cplx *)BR;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  cplx *sh = static_cast<cplx *>(std::malloc(alfvxb::shared_bytes(m > 0 ? m : 1, nvb > 0 ? nvb : 1, nw, nvn)));
  cplx *Kx = static_cast<cplx *>(std::calloc((size_t)(m > 0 ? m * m : 1), sizeof(cplx)));
  if (!sh || !Kx) return -1;
  alfvxb::block_body(a, sh, Kx, 0, 1, NoSync());
  std::free(sh);
  std::free(Kx);
  return 0;
}

}
