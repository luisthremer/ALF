// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
//
// Experimental (gpu_vxb_host_fast, default off; only with gpu_vxb_host): the vertex chain of alf_vxb_body.h rewritten for ONE
// host thread.  HOST ONLY: no device kernel includes this file; the device kernels keep alf_vxb_body.h unchanged.
// Same algorithm, same decisions and, for every matrix element, the same floating-point operations in the same order as
// block_body run with one thread: every complex operation of the body is written out with the expression of its operator in
// alf_vxb_body.h (a*b = (a.x b.x - a.y b.y, a.x b.y + a.y b.x), 1 - z = (1 - z.x, 0 - z.y), ...), no sum is reordered, no
// term is dropped (0 + p stays).  So the results are bitwise those of the gpu_vxb_host executor built with the same compiler
// and flags (checked by rd-night/chain/vxc_replay.cpp and the gpu_e2e cases).  What differs is the data layout and the loops:
//   - the block state Gs, A, B, K is kept as separate real and imaginary arrays (m x m each), so the inner loops are plain
//     contiguous double loops that the compiler vectorises (icpx does not vectorise the interleaved {x, y} struct loops);
//   - no work-group emulation: no idx -> (i, j) division / modulo, no per-item branches on e / q / ww, no barrier calls;
//   - the rank-r update (Gs -= c t, A -= aP t, B += c bP, K += aP bP: two thirds of the time of a vertex in block_body) is a
//     column loop over contiguous rows with the rank as a template parameter;
//   - the column wrap (zz F) works on copies of the n1 wrapped columns, again contiguous;
//   - the per-vertex data is read in place (no staging copy into "shared memory").
#pragma once

#include "alf_vxb_body.h"

#if defined(__GNUC__) || defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
#define VXF_RESTRICT __restrict__
#else
#define VXF_RESTRICT
#endif
// the loops marked VXF_SIMD have independent iterations (distinct output elements, inputs not written in the loop): the
// compiler is told so (clang / icpx: assume_safety, GCC: ivdep); vectorising them does not change any element's operations
#if defined(__clang__) || defined(__INTEL_LLVM_COMPILER)
#define VXF_SIMD _Pragma("clang loop vectorize(assume_safety)")
#elif defined(__GNUC__)
#define VXF_SIMD _Pragma("GCC ivdep")
#else
#define VXF_SIMD
#endif

namespace alfvxb {
namespace hostfast {

// split complex matrix (m x m, column-major, ld m)
struct SM { double *VXF_RESTRICT r; double *VXF_RESTRICT i; };

// columns j, rows i (contiguous): cell(i + j m) of block_body for rank R; pv split (pr, pi), pv(i, aa, q) at i + m (aa + RMAX q)
template <int R>
inline void rank_update(int m, SM G, SM A, SM B, SM K, const double *VXF_RESTRICT pr, const double *VXF_RESTRICT pi) {
  for (int j = 0; j < m; ++j) {
    double t2x[R], t2y[R], b4x[R], b4y[R];
    for (int aa = 0; aa < R; ++aa) {
      t2x[aa] = pr[j + m * (aa + RMAX)]; t2y[aa] = pi[j + m * (aa + RMAX)];
      b4x[aa] = pr[j + m * (aa + 3 * RMAX)]; b4y[aa] = pi[j + m * (aa + 3 * RMAX)];
    }
    const long o = (long)m * j;
    double *VXF_RESTRICT Gr = G.r + o, *VXF_RESTRICT Gi = G.i + o, *VXF_RESTRICT Ar = A.r + o, *VXF_RESTRICT Ai = A.i + o;
    double *VXF_RESTRICT Br = B.r + o, *VXF_RESTRICT Bi = B.i + o, *VXF_RESTRICT Kr = K.r + o, *VXF_RESTRICT Ki = K.i + o;
    VXF_SIMD
    for (int i = 0; i < m; ++i) {
      double s0x = 0.0, s0y = 0.0, s1x = 0.0, s1y = 0.0, s2x = 0.0, s2y = 0.0, s3x = 0.0, s3y = 0.0;
      for (int aa = 0; aa < R; ++aa) {
        const double c1x = pr[i + m * aa], c1y = pi[i + m * aa];
        const double c3x = pr[i + m * (aa + 2 * RMAX)], c3y = pi[i + m * (aa + 2 * RMAX)];
        double px, py;
        px = c1x * t2x[aa] - c1y * t2y[aa]; py = c1x * t2y[aa] + c1y * t2x[aa]; s0x = s0x + px; s0y = s0y + py;
        px = c3x * t2x[aa] - c3y * t2y[aa]; py = c3x * t2y[aa] + c3y * t2x[aa]; s1x = s1x + px; s1y = s1y + py;
        px = c1x * b4x[aa] - c1y * b4y[aa]; py = c1x * b4y[aa] + c1y * b4x[aa]; s2x = s2x + px; s2y = s2y + py;
        px = c3x * b4x[aa] - c3y * b4y[aa]; py = c3x * b4y[aa] + c3y * b4x[aa]; s3x = s3x + px; s3y = s3y + py;
      }
      Gr[i] = Gr[i] - s0x; Gi[i] = Gi[i] - s0y;
      Ar[i] = Ar[i] - s1x; Ai[i] = Ai[i] - s1y;
      Br[i] = Br[i] + s2x; Bi[i] = Bi[i] + s2y;
      Kr[i] = Kr[i] + s3x; Ki[i] = Ki[i] + s3y;
    }
  }
}

// the full column wrap for N1 columns (old columns in tr / ti)
template <int N1>
inline void wrap_cols_n(int m, SM X, const int *p, const cplx *F, int nw, const double *VXF_RESTRICT tr,
                        const double *VXF_RESTRICT ti) {
  for (int k = 0; k < N1; ++k) {
    double *VXF_RESTRICT cr = X.r + (long)m * p[k], *VXF_RESTRICT ci = X.i + (long)m * p[k];
    double fx[N1], fy[N1];
    for (int q = 0; q < N1; ++q) { fx[q] = F[q + nw * k].x; fy[q] = F[q + nw * k].y; }
    VXF_SIMD
    for (int i = 0; i < m; ++i) {
      double smx = tr[i] * fx[0] - ti[i] * fy[0], smy = tr[i] * fy[0] + ti[i] * fx[0];
      for (int q = 1; q < N1; ++q) {
        const double zx = tr[i + m * q], zy = ti[i + m * q];
        const double px = zx * fx[q] - zy * fy[q], py = zx * fy[q] + zy * fx[q];
        smx = smx + px; smy = smy + py;
      }
      cr[i] = smx; ci[i] = smy;
    }
  }
}

// columns p_k (k < n1) of X times F = WM(:,:,2,sl,1,v):  X(:,p_k) = sum_q X(:,p_q) F(q,k)
// (block_body: sm = zz[0] F(0,k), sm = sm + zz[q] F(q,k); diagonal hw = 2: zz[k] F(k,k)); tr / ti hold the n1 old columns
inline void wrap_cols(int m, SM X, const int *p, int n1, int hw, const cplx *F, int nw, double *VXF_RESTRICT tr,
                      double *VXF_RESTRICT ti) {
  if (hw == 2) {
    for (int k = 0; k < n1; ++k) {
      const double fx = F[k + nw * k].x, fy = F[k + nw * k].y;
      double *VXF_RESTRICT cr = X.r + (long)m * p[k], *VXF_RESTRICT ci = X.i + (long)m * p[k];
      VXF_SIMD
      for (int i = 0; i < m; ++i) {
        const double zx = cr[i], zy = ci[i];
        cr[i] = zx * fx - zy * fy; ci[i] = zx * fy + zy * fx;
      }
    }
    return;
  }
  for (int k = 0; k < n1; ++k)
    for (int i = 0; i < m; ++i) { tr[i + m * k] = X.r[i + (long)m * p[k]]; ti[i + m * k] = X.i[i + (long)m * p[k]]; }
  switch (n1) {
    case 1: wrap_cols_n<1>(m, X, p, F, nw, tr, ti); break;
    case 2: wrap_cols_n<2>(m, X, p, F, nw, tr, ti); break;
    case 3: wrap_cols_n<3>(m, X, p, F, nw, tr, ti); break;
    default: wrap_cols_n<4>(m, X, p, F, nw, tr, ti); break;   // n1 <= NWS = 4
  }
}

// rows p_k of X times E = WM(:,:,1,sl,1,v) from the left:  X(p_k,:) = sum_q E(k,q) X(p_q,:)  (block_body: sm = E(k,0) zz[0], ...)
inline void wrap_rows(int m, SM X, const int *p, int n1, int hw, const cplx *E, int nw) {
  for (int i = 0; i < m; ++i) {
    double *VXF_RESTRICT cr = X.r + (long)m * i, *VXF_RESTRICT ci = X.i + (long)m * i;
    double zx[NWS], zy[NWS];
    for (int k = 0; k < n1; ++k) { zx[k] = cr[p[k]]; zy[k] = ci[p[k]]; }
    for (int k = 0; k < n1; ++k) {
      double smx, smy;
      if (hw == 2) {
        const cplx e = E[k + nw * k];
        smx = e.x * zx[k] - e.y * zy[k]; smy = e.x * zy[k] + e.y * zx[k];
      } else {
        const cplx e0 = E[k];
        smx = e0.x * zx[0] - e0.y * zy[0]; smy = e0.x * zy[0] + e0.y * zx[0];
        for (int q = 1; q < n1; ++q) {
          const cplx e = E[k + nw * q];
          const double px = e.x * zx[q] - e.y * zy[q], py = e.x * zy[q] + e.y * zx[q];
          smx = smx + px; smy = smy + py;
        }
      }
      cr[p[k]] = smx; ci[p[k]] = smy;
    }
  }
}

// complex number at (i, j) of a split matrix
inline cplx at(const SM &X, int m, int i, int j) { return mk(X.r[i + (long)m * j], X.i[i + (long)m * j]); }

// doubles of scratch needed by block_host_fast for a block of m sites
inline long work_doubles(int m) { return 2L * (4L * m * m + 4L * m * RMAX + (long)NWS * m); }

// The chain of one block on this thread.  Arguments as block_body with b = 1 (a.bS, a.bv: the block); work = scratch of at least
// work_doubles(m) doubles.  Outputs as block_body: Gs, Bm, KA = [K | A] (ld mb), vacc, nsig, ph.
inline void block_host_fast(const Args &a, double *work) {
  const int m = a.m, mb = a.mb, nw = a.nw, nvn = a.nvn;
  const int *S = a.bS + (a.b - 1) * mb;
  const int v1 = a.bv[2 * (a.b - 1)], v2 = a.bv[2 * (a.b - 1) + 1];
  const int nwm = 6 * nw * nw;
  const long mm = (long)m * m;
  SM G{work, work + mm}, A{work + 2 * mm, work + 3 * mm}, B{work + 4 * mm, work + 5 * mm}, K{work + 6 * mm, work + 7 * mm};
  double *VXF_RESTRICT pvr = work + 8 * mm;
  double *VXF_RESTRICT pvi = pvr + 4L * m * RMAX;
  double *VXF_RESTRICT tr = pvi + 4L * m * RMAX;
  double *VXF_RESTRICT ti = tr + (long)NWS * m;   // tr, ti: up to NWS old columns of the column wrap
  cplx gpb[2 * RMAX * RMAX];
  auto WMp = [&](int ef, int sl, int v) -> const cplx * {   // &WM(1,1,ef,sl,1,v)
    return a.WM + (long)nwm * (v - 1) + nw * nw * ((ef - 1) + 2 * (sl - 1));
  };
  auto WIx = [&](int q, int sl, int v) -> int { return a.WI[(q - 1) + 3 * (sl - 1) + 9L * (v - 1)]; };
  auto vplx = [&](int k, int v) -> int { return a.vpl[(k - 1) + (long)nvn * (v - 1)]; };

  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i) {
      const long idx = i + (long)m * j;
      const cplx g = a.C[(S[i] - 1) + (long)a.nd * j];
      G.r[idx] = g.x; G.i[idx] = g.y;
      B.r[idx] = (i == j ? 1.0 : 0.0); B.i[idx] = 0.0;
      A.r[idx] = B.r[idx]; A.i[idx] = 0.0;
      K.r[idx] = 0.0; K.i[idx] = 0.0;
    }
  for (int idx = 0; idx < 2 * RMAX * RMAX; ++idx) gpb[idx] = mk(0.0, 0.0);
  cplx phs = a.ph[0];
  int pacc = 0;

  for (int v = v1; v <= v2 + 1; ++v) {
    const int u = v - 1;
    int hw[2], N1[2], sl[2], vw[2], pq[2][NWS], pr[RMAX];
    vw[0] = u; sl[0] = 2 + pacc; vw[1] = v; sl[1] = 1;
    bool anyw = false;
    for (int w = 0; w < 2; ++w) {
      hw[w] = 0; N1[w] = 0;
      if ((w == 0 && u >= v1) || (w == 1 && v <= v2)) {
        hw[w] = WIx(2, sl[w], vw[w]);
        N1[w] = WIx(1, sl[w], vw[w]);
      }
      if ((a.fault / 2) & 1) hw[w] = 0;
      if (hw[w] == 0) N1[w] = 0;
      if (hw[w] != 0) anyw = true;
      for (int k = 0; k < NWS; ++k) pq[w][k] = (k < N1[w]) ? vplx(k + 1, vw[w]) - 1 : 0;
    }
    const int r = (v <= v2) ? a.vrk[v - 1] : 0;
    for (int k = 0; k < RMAX; ++k) pr[k] = (k < r) ? vplx(k + 1, v) - 1 : -1;
    const int par = v & 1;
    // wrap: rows (E) of B and Gs, then columns (F) of A and Gs; on every row / column w = 0 (after u) before w = 1 (before v)
    if (anyw) {
      for (int w = 0; w < 2; ++w) {
        if (hw[w] == 0) continue;
        const cplx *E = WMp(1, sl[w], vw[w]);
        wrap_rows(m, B, pq[w], N1[w], hw[w], E, nw);
        wrap_rows(m, G, pq[w], N1[w], hw[w], E, nw);
      }
      for (int w = 0; w < 2; ++w) {
        if (hw[w] == 0) continue;
        const cplx *F = WMp(2, sl[w], vw[w]);
        wrap_cols(m, A, pq[w], N1[w], hw[w], F, nw, tr, ti);
        wrap_cols(m, G, pq[w], N1[w], hw[w], F, nw, tr, ti);
      }
    }
    for (int k = 0; k < r; ++k)
      for (int l = 0; l < r; ++l) gpb[par * RMAX * RMAX + k + l * RMAX] = at(G, m, pr[k], pr[l]);
    if (v > v2) break;
    pacc = 0;
    if (a.vact[v - 1] != 1) continue;
    const int n = a.vn[v - 1];
    // ---- decision (block_body verbatim) ----
    cplx gp[RMAX][RMAX];
    for (int k = 0; k < RMAX; ++k)
      for (int l = 0; l < RMAX; ++l) gp[k][l] = gpb[par * RMAX * RMAX + k + l * RMAX];
    const cplx *ex = a.vex + (RMAX + 1) * (long)(v - 1);
    const double *rw = a.vrw + 5L * (v - 1);
    int accf = 0;
    if ((a.fault / 4) & 1) {
      if (rw[4] < 0.3) accf = 1;
    } else {
      cplx D = mk(1.0, 0.0);
      const cplx one = mk(1.0, 0.0);
      if (r == 1) {
        D = ex[0] + (-((ex[0] - one) * gp[0][0]));
      } else if (r == 2) {
        cplx m11 = ex[0] + (-((ex[0] - one) * gp[0][0]));
        cplx m22 = ex[1] + (-((ex[1] - one) * gp[1][1]));
        cplx m12 = -((ex[1] - one) * gp[0][1]);
        cplx m21 = -((ex[0] - one) * gp[1][0]);
        cplx s1 = m11 * m22, s2 = m21 * m12;
        if (cabs_(s1) > cabs_(s2)) D = s1 * (one - s2 / s1);
        else D = s2 * (s1 / s2 - one);
      }
      cplx rt = D * ex[RMAX];
      cplx rn = rt;
      for (int q = 1; q < a.nsun; ++q) rn = rn * rt;
      rt = rn * mk(rw[0], 0.0) / mk(rw[1], 0.0);
      const cplx pr_ = phs * rt;
      const double weight = rw[2] * rw[3] * VX_FABS(pr_.x / phs.x);
      if (weight > rw[4]) {
        accf = 1;
        const cplx nrm = rt * conj(rt);
        phs = phs * rt / mk(VX_SQRT(nrm.x), 0.0);
      }
    }
    if (accf != 1) continue;
    pacc = 1;
    a.vacc[v - 1] = 1;
    a.nsig[(n - 1) + (long)a.ldns * (a.nt - 1)] = a.vhs[v - 1];
    if (r == 0) continue;
    cplx Xr[RMAX][RMAX], Tr[RMAX][RMAX], Vp[RMAX][RMAX], Dl[RMAX];
    for (int k = 0; k < RMAX; ++k) {
      Dl[k] = ex[k] - mk(1.0, 0.0);
      for (int q = 0; q < RMAX; ++q) Vp[q][k] = -gp[k][q];
      Vp[k][k] = mk(1.0, 0.0) - gp[k][k];
    }
    for (int k = 0; k < RMAX; ++k)
      for (int q = 0; q < RMAX; ++q) { Xr[k][q] = mk(0.0, 0.0); Tr[k][q] = mk(0.0, 0.0); }
    Xr[0][0] = Dl[0] / (mk(1.0, 0.0) + Vp[0][0] * Dl[0]);
    Tr[0][0] = mk(1.0, 0.0);
    if (r == 2) {
      Xr[1][1] = Dl[1];
      Tr[1][1] = mk(1.0, 0.0);
      cplx Zx = mk(1.0, 0.0) + Dl[1] * Vp[1][1];
      cplx syu = -((Vp[1][0] * Tr[0][0]) * Dl[1]);
      cplx sxv = -(Xr[0][0] * Vp[0][1]);
      for (int k = 0; k < RMAX; ++k) { Xr[k][1] = Xr[k][1] + Xr[k][0] * syu; Tr[k][1] = Tr[k][1] + Tr[k][0] * sxv; }
      Zx = Zx - syu * sxv;
      Zx = mk(1.0, 0.0) / Zx;
      for (int k = 0; k < RMAX; ++k) Xr[k][1] = Xr[k][1] * Zx;
    }
    if (a.fault & 1)
      for (int k = 0; k < RMAX; ++k)
        for (int q = 0; q < RMAX; ++q) Xr[k][q] = Xr[k][q] * mk(1.0 + 1.0e-6, 0.0);
    if ((a.fault / 8) & 1) continue;
    // ---- accept 1: pv(i, aa, q), q = 0 c = Gs(:,P) X, 1 t = Tri^T (E_P^T - Gs(P,:)), 2 aP = A(:,P) X, 3 bP = Tri^T B(P,:) ----
    for (int q = 0; q < 4; ++q)
      for (int i = 0; i < m; ++i) {
        cplx zz[RMAX];
        for (int k = 0; k < r; ++k) {
          const int j = pr[k];
          if (q == 0) zz[k] = at(G, m, i, j);
          else if (q == 1) zz[k] = (i == j) ? mk(1.0, 0.0) - at(G, m, j, i) : -at(G, m, j, i);
          else if (q == 2) zz[k] = at(A, m, i, j);
          else zz[k] = at(B, m, j, i);
        }
        for (int aa = 0; aa < r; ++aa) {
          cplx sm;
          if (q == 0 || q == 2) {
            sm = zz[0] * Xr[0][aa];
            for (int k = 1; k < r; ++k) sm = sm + zz[k] * Xr[k][aa];
          } else {
            sm = Tr[0][aa] * zz[0];
            for (int k = 1; k < r; ++k) sm = sm + Tr[k][aa] * zz[k];
          }
          pvr[i + m * (aa + RMAX * q)] = sm.x; pvi[i + m * (aa + RMAX * q)] = sm.y;
        }
      }
    // ---- accept 2: rank-r update ----
    if (r == 1) rank_update<1>(m, G, A, B, K, pvr, pvi);
    else rank_update<2>(m, G, A, B, K, pvr, pvi);
  }
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < m; ++i) {
      a.Gs[i + (long)mb * j] = at(G, m, i, j);
      a.Bm[i + (long)mb * j] = at(B, m, i, j);
      a.KA[i + (long)mb * j] = at(K, m, i, j);
      a.KA[i + (long)mb * (m + j)] = at(A, m, i, j);
    }
  a.ph[0] = phs;
}

}  // namespace hostfast
}  // namespace alfvxb
