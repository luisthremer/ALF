// rd-night C2 (H11 step 1): stand-alone host timing of the vertex-block kernel body (alf_vxb_body.h, unchanged) on block data
// dumped from a real ALF run (GPU=host build, host backend alf_vxb_host.cpp with a dump hook; format: see dump_hook.patch).
// One thread, barriers are no-ops, K in memory (as alf_vxb_host.cpp).  Checks the outputs against the dumped ones, then times.
// Usage: vxh_replay <dumpfile> [reps=20]
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#define VX_DEV
#define VX_FABS std::fabs
#define VX_HYPOT std::hypot
#define VX_SQRT std::sqrt
#include "alf_vxb_body.h"
using alfvxb::cplx;

struct Blk {
  int m, nvb, nw, nvn, nsun, fault, nvx, mb;
  std::vector<cplx> G0, WM, vex, vhs, ph0, ph1, Gs1, KA1, Bm1;
  std::vector<double> vrw;
  std::vector<int> WI, vpl, vrk, vact, vn, vacc1;
};
template <class T> static bool rd(FILE *f, std::vector<T> &v, size_t n) { v.resize(n); return fread(v.data(), sizeof(T), n, f) == n; }

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s dump [reps]\n", argv[0]); return 2; }
  const int reps = argc > 2 ? atoi(argv[2]) : 20;
  FILE *f = fopen(argv[1], "rb");
  if (!f) { perror(argv[1]); return 1; }
  std::vector<Blk> bl;
  for (;;) {
    int h[8];
    if (fread(h, 4, 8, f) != 8) break;
    Blk b; b.m = h[0]; b.nvb = h[1]; b.nw = h[2]; b.nvn = h[3]; b.nsun = h[4]; b.fault = h[5]; b.nvx = h[6]; b.mb = h[7];
    const int m = b.m, n = b.nvb;
    bool ok = rd(f, b.G0, (size_t)m * m) && rd(f, b.WM, (size_t)n * 6 * b.nw * b.nw) && rd(f, b.vex, 3 * (size_t)n) && rd(f, b.vhs, n) &&
              rd(f, b.vrw, 5 * (size_t)n) && rd(f, b.WI, 9 * (size_t)n) && rd(f, b.vpl, (size_t)n * b.nvn) && rd(f, b.vrk, n) &&
              rd(f, b.vact, n) && rd(f, b.vn, n) && rd(f, b.ph0, 1) && rd(f, b.vacc1, n) && rd(f, b.ph1, 1) &&
              rd(f, b.Gs1, (size_t)m * m) && rd(f, b.KA1, 2 * (size_t)m * m) && rd(f, b.Bm1, (size_t)m * m);
    if (!ok) { fprintf(stderr, "truncated block %zu\n", bl.size()); break; }
    bl.push_back(std::move(b));
  }
  fclose(f);
  if (bl.empty()) return 1;
  long nv = 0, nact = 0, nacc = 0, rsum = 0; int mmax = 0; double msum = 0;
  for (auto &b : bl) {
    nv += b.nvb; msum += b.m; mmax = std::max(mmax, b.m);
    for (int i = 0; i < b.nvb; ++i) { nact += b.vact[i]; nacc += b.vacc1[i]; rsum += b.vrk[i]; }
  }
  printf("# %s: %zu blocks, %ld vertices (%.1f per block), m mean %.1f max %d, mb %d, nw %d, nvn %d, nsun %d, mean rank %.2f, active %ld, acceptance (acc/active) %.4f\n",
         argv[1], bl.size(), nv, (double)nv / bl.size(), msum / bl.size(), mmax, bl[0].mb, bl[0].nw, bl[0].nvn, bl[0].nsun,
         (double)rsum / nv, nact, (double)nacc / std::max(1L, nact));
  int maxvn = 0; for (auto &b : bl) for (int x : b.vn) maxvn = std::max(maxvn, x);
  std::vector<cplx> sh, Gs, Bm, KA, K, nsig(maxvn + 1);
  std::vector<int> vacc, bS(64), bv(2);
  for (int i = 0; i < 64; ++i) bS[i] = i + 1;
  cplx ph;
  auto run = [&](const Blk &b) {
    const int m = b.m;
    alfvxb::Args a;
    a.b = 1; a.m = m; a.nt = 1; a.nd = m; a.mb = m; a.nvx = b.nvx; a.nw = b.nw; a.nvn = b.nvn; a.nsun = b.nsun; a.fault = b.fault; a.ldns = 0;
    bv[0] = 1; bv[1] = b.nvb;
    vacc.assign(b.nvb, 0);
    a.vn = b.vn.data(); a.vact = b.vact.data(); a.vacc = vacc.data(); a.vpl = b.vpl.data(); a.bv = bv.data(); a.bS = bS.data();
    a.WI = b.WI.data(); a.vrk = b.vrk.data(); a.vex = b.vex.data(); a.vhs = b.vhs.data(); a.vrw = b.vrw.data(); a.C = b.G0.data();
    a.WM = b.WM.data(); ph = b.ph0[0]; a.ph = &ph; a.Gs = Gs.data(); a.Bm = Bm.data(); a.KA = KA.data(); a.nsig = nsig.data();
    for (int i = 0; i < m * m; ++i) K[i] = alfvxb::mk(0, 0);
    alfvxb::block_body(a, sh.data(), K.data(), 0, 1, [] {});
  };
  size_t shmax = 0;
  for (auto &b : bl) shmax = std::max(shmax, (size_t)alfvxb::shared_bytes(b.m, b.nvb, b.nw, b.nvn) / 16 + 1);
  sh.resize(shmax); Gs.resize(64 * 64); Bm.resize(64 * 64); KA.resize(2 * 64 * 64); K.resize(64 * 64);
  // check against the dumped outputs of the ALF run
  long accdiff = 0; double dmax = 0, phd = 0; long nbit = 0, ncmp = 0;
  auto cmp = [&](const cplx *x, const cplx *y, size_t n) {
    for (size_t i = 0; i < n; ++i) {
      dmax = std::max(dmax, std::max(std::fabs(x[i].x - y[i].x), std::fabs(x[i].y - y[i].y)));
      nbit += (memcmp(&x[i], &y[i], 16) != 0); ++ncmp;
    }
  };
  for (auto &b : bl) {
    run(b);
    for (int i = 0; i < b.nvb; ++i) accdiff += (vacc[i] != b.vacc1[i]);
    cmp(Gs.data(), b.Gs1.data(), (size_t)b.m * b.m); cmp(KA.data(), b.KA1.data(), 2 * (size_t)b.m * b.m); cmp(Bm.data(), b.Bm1.data(), (size_t)b.m * b.m);
    phd = std::max(phd, std::hypot(ph.x - b.ph1[0].x, ph.y - b.ph1[0].y));
  }
  printf("check vs dumped ALF outputs: accept flags differing %ld, Gs/KA/Bm entries not bitwise equal %ld of %ld (max |diff| %.3e), phase max |diff| %.3e\n",
         accdiff, nbit, ncmp, dmax, phd);
  // timing: all blocks in order, reps times; per-block minimum over reps and the plain mean
  std::vector<double> tmin(bl.size(), 1e30);
  double ttot = 0;
  for (int r = 0; r < reps; ++r)
    for (size_t i = 0; i < bl.size(); ++i) {
      auto t0 = std::chrono::steady_clock::now();
      run(bl[i]);
      double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      tmin[i] = std::min(tmin[i], dt); ttot += dt;
    }
  double smin = 0; for (double x : tmin) smin += x;
  printf("RESULT %s blocks=%zu vertices=%ld m_mean=%.1f us_per_vertex mean=%.3f min=%.3f us_per_block mean=%.1f\n", argv[1], bl.size(), nv,
         msum / bl.size(), 1e6 * ttot / reps / nv, 1e6 * smin / nv, 1e6 * ttot / reps / bl.size());
  return 0;
}
