// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
// P2.13: SYCL backend of the device vertex-block kernel (algorithm: alf_vxb_body.h).  One work-group per vertex block, the
// block state in local memory (SLM), group barriers.  Submitted to the in-order sycl::queue of the OpenMP runtime (handed over
// by om_get_queue) and waited for, so the OpenMP kernels before and after it see a finished block.  Part of libalfsb.so.
#include <sycl/sycl.hpp>
#define VX_DEV
#define VX_FABS sycl::fabs
#define VX_HYPOT sycl::hypot
#define VX_SQRT sycl::sqrt
#include "alf_vxb_body.h"

using alfvxb::cplx;

static sycl::queue *VQ = nullptr;

extern "C" {

int alf_vxb_init(void *q) {
  VQ = static_cast<sycl::queue *>(q);
  return (VQ && VQ->is_in_order()) ? 0 : 1;
}

int alf_vxb_maxm(int nw, int nvn) {
  if (!VQ) return 0;
  const long lim = (long)VQ->get_device().get_info<sycl::info::device::local_mem_size>();
  int m = 1;
  while (m < 64 && alfvxb::shared_bytes(m + 1, m + 1, nw, nvn) <= lim) ++m;
  return m;
}

int alf_vxb_block_c(void *stream, int b, int m, int nt, int nd, int mb, int nvx, int nw, int nvn, int nsun, int fault, int ldns,
                    int nth, int nvb, const int *vn, const int *vact, int *vacc, const int *vpl, const int *bv, const int *bS,
                    const int *WI, const int *vrk, const void *vex, const void *vhs, const double *vrw, const void *WM,
                    void *ph, void *Gs, void *Bm, void *KA, void *nsig, int pb, int pm, int gld, void *Gf, void *CT, void *RT,
                    const void *TC, const void *BR) {
  (void)stream;
  if (!VQ) return -1;
  alfvxb::Args a;
  a.b = b; a.m = m; a.nt = nt; a.nd = nd; a.mb = mb; a.nvx = nvx; a.nw = nw; a.nvn = nvn; a.nsun = nsun; a.fault = fault;
  a.ldns = ldns;
  a.vn = vn; a.vact = vact; a.vacc = vacc; a.vpl = vpl; a.bv = bv; a.bS = bS; a.WI = WI; a.vrk = vrk;
  a.vex = (const cplx *)vex; a.vhs = (const cplx *)vhs; a.vrw = vrw; a.WM = (const cplx *)WM;
  a.pb = pb; a.pm = pm; a.gld = gld; a.Gf = (cplx *)Gf; a.CT = (cplx *)CT; a.RT = (cplx *)RT; a.TC = (const cplx *)TC;
  a.BR = (const cplx *)BR;
  a.ph = (cplx *)ph; a.Gs = (cplx *)Gs; a.Bm = (cplx *)Bm; a.KA = (cplx *)KA; a.nsig = (cplx *)nsig;
  const size_t nsh = (size_t)((alfvxb::shared_bytes(m, nvb, nw, nvn) + 15) / 16);
  if (m * m > alfvxb::KPT * nth) return -3;
  try {
    VQ->submit([&](sycl::handler &h) {
         sycl::local_accessor<cplx, 1> sh(sycl::range<1>(nsh), h);
         h.parallel_for(sycl::nd_range<1>(sycl::range<1>(nth), sycl::range<1>(nth)), [=](sycl::nd_item<1> it) {
           auto sync = [&]() { sycl::group_barrier(it.get_group()); };
           alfvxb::block_body(a, sh.get_multi_ptr<sycl::access::decorated::no>().get(), nullptr, (int)it.get_local_id(0), nth, sync);
         });
       }).wait_and_throw();
  } catch (sycl::exception const &e) {
    return -2;
  }
  return 0;
}

}
