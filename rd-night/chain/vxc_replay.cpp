// rd-night track V (chain_host.md): replay of dumped vertex blocks (dump format of rd-night/vxhost/dump_hook.patch) through
//  (a) block_body of alf_vxb_body.h (= the gpu_vxb_host executor) and (b) hostfast::block_host_fast (gpu_vxb_host_fast);
//  checks (a) against the dumped ALF outputs and (b) BITWISE against (a) (Gs, KA, Bm, phase, vacc, nsig); times both, interleaved.
// Build with -DPROF (and -I. so that alf_vxb_body_prof.h is found): only (a), with per-phase cycle counters.
// Usage: vxc_replay <dumpfile> [reps=10]
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#ifdef PROF
#if defined(__x86_64__)
#include <x86intrin.h>
static inline uint64_t tick() { return __rdtsc(); }
#else
static inline uint64_t tick() { return (uint64_t)std::chrono::steady_clock::now().time_since_epoch().count(); }
#endif
static double tph[8]; static uint64_t tlast; static int tcur = 7; static long nph[8];
#define PT(k) do { uint64_t _t = tick(); tph[tcur] += (double)(_t - tlast); tlast = _t; tcur = (k); ++nph[k]; } while (0)
#endif
#define VX_DEV
#define VX_FABS std::fabs
#define VX_HYPOT std::hypot
#define VX_SQRT std::sqrt
#ifdef PROF
#include "alf_vxb_body_prof.h"
#else
#include "alf_vxb_body_hostfast.h"
#endif
using alfvxb::cplx;

struct Blk {
  int m, nvb, nw, nvn, nsun, fault, nvx, mb;
  std::vector<cplx> G0, WM, vex, vhs, ph0, ph1, Gs1, KA1, Bm1;
  std::vector<double> vrw;
  std::vector<int> WI, vpl, vrk, vact, vn, vacc1;
};
template <class T> static bool rd(FILE *f, std::vector<T> &v, size_t n) { v.resize(n); return fread(v.data(), sizeof(T), n, f) == n; }
struct Out { std::vector<cplx> Gs, Bm, KA, nsig; std::vector<int> vacc; cplx ph; };

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s dump [reps]\n", argv[0]); return 2; }
  const int reps = argc > 2 ? atoi(argv[2]) : 10;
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
    if (!ok) break;
    bl.push_back(std::move(b));
  }
  fclose(f);
  if (bl.empty()) return 1;
  // trip counts: vertices, ranks, accepted, wraps (type hw, size n1) per vertex
  long nv = 0, nacc = 0, rk[3] = {0, 0, 0}, nwr[3] = {0, 0, 0}, n1s = 0, nwrap = 0; double msum = 0;
  for (auto &b : bl) {
    nv += b.nvb; msum += b.m;
    for (int i = 0; i < b.nvb; ++i) {
      nacc += b.vacc1[i]; rk[std::min(2, b.vrk[i])]++;
      for (int s = 1; s <= 3; ++s) {   // slot 1 (before v) always, slot 2/3 (after v, not accepted / accepted)
        if (s == 2 && b.vacc1[i]) continue; if (s == 3 && !b.vacc1[i]) continue;
        int hw = b.WI[1 + 3 * (s - 1) + 9 * i], n1 = b.WI[0 + 3 * (s - 1) + 9 * i];
        nwr[std::min(2, std::max(0, hw))]++; if (hw) { n1s += n1; ++nwrap; }
      }
    }
  }
  printf("# %s: %zu blocks, %ld vertices (%.1f/block), m mean %.1f, nw %d, accepted %.4f, rank 0/1/2: %ld/%ld/%ld, wraps per vertex: none %.2f diag %.2f full %.2f, mean n1 %.2f\n",
         argv[1], bl.size(), nv, (double)nv / bl.size(), msum / bl.size(), bl[0].nw, (double)nacc / nv, rk[0], rk[1], rk[2],
         (double)nwr[0] / nv, (double)nwr[2] / nv, (double)nwr[1] / nv, (double)n1s / std::max(1L, nwrap));
  int maxvn = 0; for (auto &b : bl) for (int x : b.vn) maxvn = std::max(maxvn, x);
  std::vector<int> bS(64), bv(2);
  for (int i = 0; i < 64; ++i) bS[i] = i + 1;
  size_t shmax = 0;
  for (auto &b : bl) shmax = std::max(shmax, (size_t)alfvxb::shared_bytes(b.m, b.nvb, b.nw, b.nvn) / 16 + 1);
  std::vector<cplx> sh(shmax), K(64 * 64);
  std::vector<double> work(2 * (4 * 64 * 64 + 4 * 64 * 2 + 4 * 64));
  auto run = [&](const Blk &b, int mode, Out &o) {
    const int m = b.m;
    alfvxb::Args a;
    a.b = 1; a.m = m; a.nt = 1; a.nd = m; a.mb = m; a.nvx = b.nvx; a.nw = b.nw; a.nvn = b.nvn; a.nsun = b.nsun; a.fault = b.fault; a.ldns = 0;
    bv[0] = 1; bv[1] = b.nvb;
    o.vacc.assign(b.nvb, 0); o.Gs.resize(64 * 64); o.Bm.resize(64 * 64); o.KA.resize(2 * 64 * 64); o.nsig.assign(maxvn + 1, alfvxb::mk(0, 0));
    a.vn = b.vn.data(); a.vact = b.vact.data(); a.vacc = o.vacc.data(); a.vpl = b.vpl.data(); a.bv = bv.data(); a.bS = bS.data();
    a.WI = b.WI.data(); a.vrk = b.vrk.data(); a.vex = b.vex.data(); a.vhs = b.vhs.data(); a.vrw = b.vrw.data(); a.C = b.G0.data();
    a.WM = b.WM.data(); o.ph = b.ph0[0]; a.ph = &o.ph; a.Gs = o.Gs.data(); a.Bm = o.Bm.data(); a.KA = o.KA.data(); a.nsig = o.nsig.data();
    for (int i = 0; i < m * m; ++i) K[i] = alfvxb::mk(0, 0);
#ifndef PROF
    if (mode == 1) { alfvxb::hostfast::block_host_fast(a, work.data()); return; }
#endif
    alfvxb::block_body(a, sh.data(), K.data(), 0, 1, [] {});
  };
  // checks
  long accdiff = 0, nbit_dump = 0, nbit_fast = 0, ncmp = 0, accdiff_fast = 0; double dmax = 0;
  Out o0, o1;
  for (auto &b : bl) {
    const size_t mm = (size_t)b.m * b.m;
    run(b, 0, o0);
    for (int i = 0; i < b.nvb; ++i) accdiff += (o0.vacc[i] != b.vacc1[i]);
    for (size_t i = 0; i < mm; ++i) {
      nbit_dump += memcmp(&o0.Gs[i], &b.Gs1[i], 16) != 0; nbit_dump += memcmp(&o0.Bm[i], &b.Bm1[i], 16) != 0;
      nbit_dump += memcmp(&o0.KA[i], &b.KA1[i], 16) != 0; nbit_dump += memcmp(&o0.KA[mm + i], &b.KA1[mm + i], 16) != 0;
      dmax = std::max(dmax, std::fabs(o0.Gs[i].x - b.Gs1[i].x));
    }
    nbit_dump += memcmp(&o0.ph, &b.ph1[0], 16) != 0;
#ifndef PROF
    run(b, 1, o1);
    for (int i = 0; i < b.nvb; ++i) accdiff_fast += (o0.vacc[i] != o1.vacc[i]);
    nbit_fast += memcmp(o0.Gs.data(), o1.Gs.data(), 16 * mm) != 0 ? 1 : 0;
    for (size_t i = 0; i < mm; ++i) {
      nbit_fast += memcmp(&o0.Gs[i], &o1.Gs[i], 16) != 0; nbit_fast += memcmp(&o0.Bm[i], &o1.Bm[i], 16) != 0;
      nbit_fast += memcmp(&o0.KA[i], &o1.KA[i], 16) != 0; nbit_fast += memcmp(&o0.KA[mm + i], &o1.KA[mm + i], 16) != 0;
    }
    nbit_fast += memcmp(&o0.ph, &o1.ph, 16) != 0;
    nbit_fast += memcmp(o0.nsig.data(), o1.nsig.data(), 16 * o0.nsig.size()) != 0;
#endif
    ncmp += 4 * mm + 1;
  }
  printf("check body vs dumped ALF outputs: accept flags differing %ld, entries not bitwise equal %ld of %ld (max |dGs| %.2e)\n", accdiff, nbit_dump, ncmp, dmax);
#ifndef PROF
  printf("check FAST vs body: accept flags differing %ld, entries not bitwise equal %ld of %ld (incl. phase, nsig)\n", accdiff_fast, nbit_fast, ncmp);
#endif
  // timing: modes interleaved per repetition
  const int nmode =
#ifdef PROF
      1;
  memset(tph, 0, sizeof tph); memset(nph, 0, sizeof nph);
#else
      2;
#endif
  double tt[2] = {0, 0}; std::vector<double> tr[2];
  for (int r = 0; r < reps; ++r)
    for (int md = 0; md < nmode; ++md) {
      auto t0 = std::chrono::steady_clock::now();
      for (auto &b : bl) run(b, md, md ? o1 : o0);
      double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      tt[md] += dt; tr[md].push_back(dt);
    }
  for (int md = 0; md < nmode; ++md) {
    std::sort(tr[md].begin(), tr[md].end());
    printf("RESULT %s %s us_per_vertex mean=%.3f median=%.3f min=%.3f us_per_block mean=%.1f\n", argv[1], md ? "FAST" : "body",
           1e6 * tt[md] / reps / nv, 1e6 * tr[md][reps / 2] / nv, 1e6 * tr[md][0] / nv, 1e6 * tt[md] / reps / bl.size());
  }
#ifdef PROF
  double s = 0; for (int k = 0; k < 7; ++k) s += tph[k];
  const char *nm[7] = {"block start + staging", "wrap rows (E)", "wrap cols (F) + gp", "decision + X/Tri", "accept 1 (pv)", "accept 2 (rank-r update)", "block end (copy out)"};
  for (int k = 0; k < 7; ++k) printf("PHASE %-26s %5.1f %%  (%.3f us per vertex at the mean time, entries %ld)\n", nm[k], 100 * tph[k] / s, 1e6 * tt[0] / reps / nv * tph[k] / s, nph[k] / reps);
#endif
  return 0;
}
