// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
// Experimental (gpu_vxb_host, default off): the vertex chain of one vertex block on ONE host thread, for every GPU backend.
// The body is alf_vxb_body.h unchanged (the code of the CUDA / SYCL / HIP kernels): one thread, the barriers are no-ops, K in
// memory (as the host reference backend alf_vxb_host.cpp).  The caller (gpu_vxblock_mod, vxb_block_host) has copied the block
// state G0(S,S) to the host and uploads the outputs Gs, B, [K | A] afterwards; vacc, the phase and the accepted fields are
// written to host arrays.  Built with the host C++ compiler, no fast-math (the order of the operations is that of the body).
// alf_vxb_block_host_fast (experimental gpu_vxb_host_fast, with gpu_vxb_host): the same chain by hostfast::block_host_fast of
// alf_vxb_body_hostfast.h (host only; the same operations per element, vectorisable loops); same arguments and outputs.
#include <cmath>
#include <cstdlib>
#define VX_DEV
#define VX_FABS std::fabs
#define VX_HYPOT std::hypot
#define VX_SQRT std::sqrt
#include "alf_vxb_body.h"
#include "alf_vxb_body_hostfast.h"

using alfvxb::cplx;

namespace {
struct NoSync { void operator()() const {} };
}

extern "C" {

// Vertices v1..v2 of the pass (1-based) form the block; G0 = G0(S,S) of the block (m x m, leading dimension mb), all other arrays
// are the host copies of the arrays of the device kernel (alf_vxb_block_c) with the same layout.  Outputs: Gs(mb,*), Bm(mb,*),
// KA(mb,*) = [K | A], vacc(v) = 1 for the accepted vertices, nsig((n-1) + ldns*(nt-1)) = vhs(v) for them, ph = the new phase.
int alf_vxb_block_host(int m, int v1, int v2, int nt, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns, const int *vn,
                       const int *vact, int *vacc, const int *vpl, const int *WI, const int *vrk, const void *vex, const void *vhs,
                       const double *vrw, const void *G0, const void *WM, void *ph, void *Gs, void *Bm, void *KA, void *nsig) {
  // scratch, grown on demand and kept (plain malloc: no C++ runtime needed at the Fortran link); one caller thread
  static cplx *sh = nullptr, *Kx = nullptr;
  static int *ident = nullptr;
  static size_t nsh_cap = 0, nk_cap = 0;
  static int ni_cap = 0;
  if (m < 1 || m > mb || v2 < v1) return -1;
  const int nvb = v2 - v1 + 1;
  const size_t nsh = (size_t)alfvxb::shared_bytes(m, nvb, nw, nvn) / sizeof(cplx) + 1;
  if (nsh > nsh_cap) {
    std::free(sh);
    sh = static_cast<cplx *>(std::malloc(nsh * sizeof(cplx)));
    nsh_cap = sh ? nsh : 0;
  }
  if ((size_t)m * m > nk_cap) {
    std::free(Kx);
    Kx = static_cast<cplx *>(std::malloc((size_t)m * m * sizeof(cplx)));
    nk_cap = Kx ? (size_t)m * m : 0;
  }
  if (mb > ni_cap) {
    std::free(ident);
    ident = static_cast<int *>(std::malloc((size_t)mb * sizeof(int)));
    ni_cap = ident ? mb : 0;
    for (int i = 0; i < ni_cap; ++i) ident[i] = i + 1;
  }
  if (!sh || !Kx || !ident) return -2;
  for (int i = 0; i < m * m; ++i) Kx[i] = alfvxb::mk(0.0, 0.0);
  // block 1 with the sites 1..m: the body reads C(S(i), j) = G0(i, j) (nd = mb), the block's vertices v1..v2 of the pass
  const int bv[2] = {v1, v2};
  alfvxb::Args a;
  a.b = 1; a.m = m; a.nt = nt; a.nd = mb; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = ident; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.C = (const cplx *)G0; a.WM = (const cplx *)WM;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  alfvxb::block_body(a, sh, Kx, 0, 1, NoSync());
  return 0;
}

// gpu_vxb_host_fast: arguments and outputs as alf_vxb_block_host
int alf_vxb_block_host_fast(int m, int v1, int v2, int nt, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns,
                            const int *vn, const int *vact, int *vacc, const int *vpl, const int *WI, const int *vrk, const void *vex,
                            const void *vhs, const double *vrw, const void *G0, const void *WM, void *ph, void *Gs, void *Bm, void *KA,
                            void *nsig) {
  static double *work = nullptr;   // grown on demand and kept; one caller thread
  static long nw_cap = 0;
  static int *ident = nullptr;
  static int ni_cap = 0;
  if (m < 1 || m > mb || v2 < v1) return -1;
  const long nwork = alfvxb::hostfast::work_doubles(m);
  if (nwork > nw_cap) {
    std::free(work);
    work = static_cast<double *>(std::malloc((size_t)nwork * sizeof(double)));
    nw_cap = work ? nwork : 0;
  }
  if (mb > ni_cap) {
    std::free(ident);
    ident = static_cast<int *>(std::malloc((size_t)mb * sizeof(int)));
    ni_cap = ident ? mb : 0;
    for (int i = 0; i < ni_cap; ++i) ident[i] = i + 1;
  }
  if (!work || !ident) return -2;
  const int bv[2] = {v1, v2};
  alfvxb::Args a;
  a.b = 1; a.m = m; a.nt = nt; a.nd = mb; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = ident; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.C = (const cplx *)G0; a.WM = (const cplx *)WM;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  alfvxb::hostfast::block_host_fast(a, work);
  return 0;
}

}
