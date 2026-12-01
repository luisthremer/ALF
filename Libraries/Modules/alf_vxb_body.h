// Copyright (C) 2026 The ALF project. GPL v3 (see the Fortran sources).
//
// P2.13: the vertex loop of one device vertex block (gpu_vxblock_mod, P2.11) as a native kernel body, shared by the CUDA
// (alf_vxb_cuda.cu) and SYCL (alf_vxb_sycl.cpp) backends.  Backend-neutral: the caller supplies the thread index, the
// thread count, a pointer to the work-group / block shared memory and a barrier functor.
//
// Algorithm (the same as the Fortran k_vx2 of P2.13 item 1, validated against the CPU path with gpu_e2e.py): the block
// state G_SS = Gs, A, B (m x m each, A = B = 1 at the start) lives in shared memory, K (= 0 at the start; read only at the
// end) in registers (KPT elements per thread); the small per-vertex data of the block is staged in shared memory at its start.
//   per vertex v:  wrap after v - 1 (slot 2 + accept of v - 1) and wrap before v (slot 1): rows (E) of Gs and B by column
//                  items | barrier | columns (F) of Gs and A by row items, copy of the wrapped Gs(P,P) of v to a parity
//                  buffer | barrier | decision in every thread (Upgrade2's ratio) | if accepted: c = Gs(:,P) X,
//                  t = Tri^T (E_P^T - Gs(P,:)), aP = A(:,P) X, bP = Tri^T B(P,:) | barrier | Gs -= c t, A -= aP t,
//                  B += c bP, K += aP bP | barrier
//   end of the block: Gs, B, K, A to global memory in the layout of the Fortran flush (Gs(mb,mb), Bm(mb,mb), KA(mb,2mb)).
// The kernel of block b also scatters block b - 1 (after its flush GEMMs) and gathers block b, so that a block needs one
// kernel and the three GEMMs; the pass ends with a scatter-only call (b = 0).  Only one flavour (the gate is N_FL = 1).  All indices of the Fortran arrays are 1-based; they are shifted here.
#pragma once

#ifndef VX_DEV
#define VX_DEV
#endif

namespace alfvxb {

struct cplx { double x, y; };

VX_DEV inline cplx mk(double a, double b) { cplx z; z.x = a; z.y = b; return z; }
VX_DEV inline cplx operator+(cplx a, cplx b) { return mk(a.x + b.x, a.y + b.y); }
VX_DEV inline cplx operator-(cplx a, cplx b) { return mk(a.x - b.x, a.y - b.y); }
VX_DEV inline cplx operator-(cplx a) { return mk(-a.x, -a.y); }
VX_DEV inline cplx operator*(cplx a, cplx b) { return mk(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
VX_DEV inline cplx operator*(double s, cplx b) { return mk(s * b.x, s * b.y); }
VX_DEV inline cplx conj(cplx a) { return mk(a.x, -a.y); }
// Smith's division
VX_DEV inline cplx operator/(cplx a, cplx b) {
  if (VX_FABS(b.x) >= VX_FABS(b.y)) {
    double r = b.y / b.x, d = b.x + b.y * r;
    return mk((a.x + a.y * r) / d, (a.y - a.x * r) / d);
  } else {
    double r = b.x / b.y, d = b.x * r + b.y;
    return mk((a.x * r + a.y) / d, (a.y * r - a.x) / d);
  }
}
VX_DEV inline double cabs_(cplx a) { return VX_HYPOT(a.x, a.y); }

constexpr int RMAX = 2;   // largest update rank (gpu_vxblock_mod RMAX)
constexpr int NWS = 4;    // largest operator size (gpu_vxblock_mod NWS)

struct Args {
  // sizes
  int b, m, nt, nd, mb, nvx, nw, nvn, nsun, fault, ldns;
  int pb, pm, gld;     // previous block of the pass (0: none) and its size, leading dimension of G
  cplx *Gf, *CT, *RT;  // G (the flavour's N x N block), gather outputs C = G(:,S), Rr = G(S,:)
  const cplx *TC, *BR; // flush GEMM outputs of the previous block (TC(:,m+1:2m) = C A, BR = B Rr)
  // per pass (device pointers to the Fortran arrays)
  const int *vn, *vact, *vpl, *bv, *bS, *WI, *vrk;
  int *vacc;
  const cplx *vex, *vhs, *WM;
  const double *vrw;
  cplx *ph, *Gs, *Bm, *KA, *nsig;
};

constexpr int KPT = 16;   // K elements per thread, kept in registers: needs m * m <= KPT * threads

// shared memory of a block of m sites and nvb vertices (bytes): Gs, A, B (3 m^2), pv (4 m RMAX), gpb (2 RMAX^2), the staged
// per-vertex data: WM (6 nw^2), vex (RMAX + 1) complex; vrw (5) double; WI (9), vpl (nvn), rank, active flag, vertex int
inline long shared_bytes(int m, int nvb, int nw, int nvn) {
  return 16L * (3L * m * m + 4L * m * RMAX + 2L * RMAX * RMAX + (long)nvb * (6L * nw * nw + RMAX + 1)) + 8L * 5 * nvb +
         4L * nvb * (12 + nvn);
}

// Kx: K in memory (m x m, zero on entry) for a backend whose threads hold more than KPT elements (host reference); else nullptr
template <class SYNC>
VX_DEV inline void block_body(const Args &a, cplx *sh, cplx *Kx, int tid, int nt_, SYNC sync) {
  const int m = a.m, mb = a.mb, nw = a.nw, nvn = a.nvn;
  const int nd = a.nd, gld = a.gld;
  // ---- scatter of the previous block (k_scatter): G(:,S') = C A, G(S',:) = B Rr, G(S',S') = Gs ----
  if (a.pb > 0) {
    const int *Sp = a.bS + (a.pb - 1) * mb, pm = a.pm;
    for (long idx = tid; idx < (long)nd * pm; idx += nt_) {
      const int i = idx % nd, c = idx / nd;
      a.Gf[i + (long)gld * (Sp[c] - 1)] = a.TC[i + (long)nd * (pm + c)];
    }
    sync();
    for (long idx = tid; idx < (long)nd * pm; idx += nt_) {
      const int c = idx % pm, i = idx / pm;
      a.Gf[(Sp[c] - 1) + (long)gld * i] = a.BR[c + (long)mb * i];
    }
    sync();
    for (int idx = tid; idx < pm * pm; idx += nt_) {
      const int c = idx % pm, d = idx / pm;
      a.Gf[(Sp[c] - 1) + (long)gld * (Sp[d] - 1)] = a.Gs[c + (long)mb * d];
    }
    sync();
  }
  if (a.b == 0) return;   // scatter only (end of the pass)
  const int *S = a.bS + (a.b - 1) * mb;
  const int v1 = a.bv[2 * (a.b - 1)], v2 = a.bv[2 * (a.b - 1) + 1], nvb = v2 - v1 + 1;
  // ---- gather of this block (k_gather): C = G(:,S), Rr = G(S,:) for the flush GEMMs ----
  for (long idx = tid; idx < (long)nd * m; idx += nt_) {
    const int i = idx % nd, c = idx / nd;
    a.CT[i + (long)nd * c] = a.Gf[i + (long)gld * (S[c] - 1)];
    a.RT[c + (long)mb * i] = a.Gf[(S[c] - 1) + (long)gld * i];
  }
  const int nwm = 6 * nw * nw;
  cplx *G = sh, *A = sh + m * m, *B = sh + 2 * m * m, *pv = sh + 3 * m * m;
  cplx *gpb = pv + 4 * m * RMAX;
  cplx *sWM = gpb + 2 * RMAX * RMAX, *sex = sWM + nvb * nwm;
  double *srw = (double *)(sex + nvb * (RMAX + 1));
  int *sWI = (int *)(srw + 5 * nvb), *spl = sWI + 9 * nvb, *srk = spl + nvn * nvb, *sact = srk + nvb, *svn = sact + nvb;
  // index helpers (1-based arguments, v = vertex of the pass) on the staged copies
  auto WMx = [&](int i, int l, int ef, int sl, int v) -> cplx {    // WM(i,l,ef,sl,1,v)
    return sWM[(i - 1) + nw * ((l - 1) + nw * ((ef - 1) + 2 * (sl - 1))) + nwm * (v - v1)];
  };
  auto WIx = [&](int q, int sl, int v) -> int { return sWI[(q - 1) + 3 * (sl - 1) + 9 * (v - v1)]; };
  auto vplx = [&](int k, int v) -> int { return spl[(k - 1) + nvn * (v - v1)]; };

  // block start: Gs = G0(S,S), A = B = 1 (K = 0 in registers); stage the small per-vertex data of the block (one latency)
  for (int idx = tid; idx < m * m; idx += nt_) {
    int i = idx % m, j = idx / m;
    G[idx] = a.Gf[(S[i] - 1) + (long)gld * (S[j] - 1)];
    B[idx] = mk(i == j ? 1.0 : 0.0, 0.0);
    A[idx] = B[idx];
  }
  for (int idx = tid; idx < nvb * nwm; idx += nt_) sWM[idx] = a.WM[(long)nwm * (v1 - 1) + idx];   // WM(nw,nw,2,3,1,nvx)
  for (int idx = tid; idx < nvb * (RMAX + 1); idx += nt_) sex[idx] = a.vex[(RMAX + 1) * (v1 - 1) + idx];
  for (int idx = tid; idx < nvb * 5; idx += nt_) srw[idx] = a.vrw[5 * (v1 - 1) + idx];
  for (int idx = tid; idx < nvb * 9; idx += nt_) sWI[idx] = a.WI[9 * (v1 - 1) + idx];
  for (int idx = tid; idx < nvb * nvn; idx += nt_) spl[idx] = a.vpl[nvn * (v1 - 1) + idx];
  for (int idx = tid; idx < nvb; idx += nt_) {
    srk[idx] = a.vrk[v1 - 1 + idx];
    sact[idx] = a.vact[v1 - 1 + idx];
    svn[idx] = a.vn[v1 - 1 + idx];
  }
  cplx Kr[KPT];   // K(idx), idx = tid + c * nt_: fixed-bound loops below, so that Kr stays in registers
#pragma unroll
  for (int c = 0; c < KPT; ++c) Kr[c] = mk(0.0, 0.0);
  cplx phs = a.ph[0];
  int pacc = 0;
  sync();

  for (int v = v1; v <= v2 + 1; ++v) {
    const int u = v - 1;
    int hw[2], N1[2], sl[2], vw[2], pq[NWS][2], pr[RMAX];
    vw[0] = u; sl[0] = 2 + pacc; vw[1] = v; sl[1] = 1;
    bool anyw = false;
#pragma unroll
    for (int w = 0; w < 2; ++w) {
      hw[w] = 0; N1[w] = 0;
      if ((w == 0 && u >= v1) || (w == 1 && v <= v2)) {
        hw[w] = WIx(2, sl[w], vw[w]);
        N1[w] = WIx(1, sl[w], vw[w]);
      }
      if ((a.fault / 2) & 1) hw[w] = 0;
      if (hw[w] == 0) N1[w] = 0;
      if (hw[w] != 0) anyw = true;
#pragma unroll
      for (int k = 0; k < NWS; ++k) pq[k][w] = (k < N1[w]) ? vplx(k + 1, vw[w]) - 1 : 0;
    }
    const int r = (v <= v2) ? srk[v - v1] : 0;
#pragma unroll
    for (int k = 0; k < RMAX; ++k) pr[k] = (k < r) ? vplx(k + 1, v) - 1 : -1;
    const int par = v & 1;
    for (int ww = 0; ww < 2; ++ww) {
      if (ww == 0 && !anyw) continue;
      for (int idx = tid; idx < 2 * m; idx += nt_) {
        const int e = idx / m, i = idx % m;   // e = 0: B / A, e = 1: Gs
#pragma unroll
        for (int w = 0; w < 2; ++w) {
          if (hw[w] == 0) continue;
          cplx zz[NWS];
          const int n1 = N1[w];
#pragma unroll
          for (int k = 0; k < NWS; ++k) {
            if (k >= n1) break;
            const int p = pq[k][w];
            if (ww == 0) zz[k] = (e == 0) ? B[p + i * m] : G[p + i * m];
            else         zz[k] = (e == 0) ? A[i + p * m] : G[i + p * m];
          }
#pragma unroll
          for (int k = 0; k < NWS; ++k) {
            if (k >= n1) break;
            cplx sm;
            if (ww == 0) {     // rows: E zz
              if (hw[w] == 2) sm = WMx(k + 1, k + 1, 1, sl[w], vw[w]) * zz[k];
              else {
                sm = WMx(k + 1, 1, 1, sl[w], vw[w]) * zz[0];
#pragma unroll
                for (int q = 1; q < NWS; ++q) if (q < n1) sm = sm + WMx(k + 1, q + 1, 1, sl[w], vw[w]) * zz[q];
              }
              const int p = pq[k][w];
              if (e == 0) B[p + i * m] = sm; else G[p + i * m] = sm;
            } else {           // columns: zz F
              if (hw[w] == 2) sm = zz[k] * WMx(k + 1, k + 1, 2, sl[w], vw[w]);
              else {
                sm = zz[0] * WMx(1, k + 1, 2, sl[w], vw[w]);
#pragma unroll
                for (int q = 1; q < NWS; ++q) if (q < n1) sm = sm + zz[q] * WMx(q + 1, k + 1, 2, sl[w], vw[w]);
              }
              const int p = pq[k][w];
              if (e == 0) A[i + p * m] = sm; else G[i + p * m] = sm;
            }
          }
        }
        if (ww == 1 && e == 1) {
#pragma unroll
          for (int k = 0; k < RMAX; ++k) {
            if (k >= r || pr[k] != i) continue;
#pragma unroll
            for (int l = 0; l < RMAX; ++l) if (l < r) gpb[par * RMAX * RMAX + k + l * RMAX] = G[i + pr[l] * m];
          }
        }
      }
      sync();
    }
    if (v > v2) break;
    pacc = 0;
    if (sact[v - v1] != 1) continue;
    const int n = svn[v - v1];
    // ---- decision, every thread ----
    cplx gp[RMAX][RMAX];
#pragma unroll
    for (int k = 0; k < RMAX; ++k)
#pragma unroll
      for (int l = 0; l < RMAX; ++l) gp[k][l] = gpb[par * RMAX * RMAX + k + l * RMAX];
    const cplx *ex = sex + (RMAX + 1) * (v - v1);
    const double *rw = srw + 5 * (v - v1);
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
      cplx rn = rt;                                   // rt ** N_SUN (integer power; the CPU path uses ** dble(N_SUN))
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
    if (tid == 0) {
      a.vacc[v - 1] = 1;
      a.nsig[(n - 1) + (long)a.ldns * (a.nt - 1)] = a.vhs[v - 1];
    }
    if (r == 0) continue;
    // Upgrade2's X and Tri (rk_xtri)
    cplx Xr[RMAX][RMAX], Tr[RMAX][RMAX], Vp[RMAX][RMAX], Dl[RMAX];
#pragma unroll
    for (int k = 0; k < RMAX; ++k) {
      Dl[k] = ex[k] - mk(1.0, 0.0);
#pragma unroll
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
        for (int q = 0; q < RMAX; ++q) Xr[k][q] = Xr[k][q] * mk(1.0 + 1.0e-6, 0.0);   // negative control ALF_GPU_FAULT=upd
    if ((a.fault / 8) & 1) continue;
    // ---- accept 1: q = 0 c, 1 t, 2 aP, 3 bP -> pv(i, a, q) ----
    for (int idx = tid; idx < 4 * m; idx += nt_) {
      const int q = idx / m, i = idx % m;
      cplx zz[RMAX];
#pragma unroll
      for (int k = 0; k < RMAX; ++k) {
        if (k >= r) break;
        const int j = pr[k];
        if (q == 0) zz[k] = G[i + j * m];
        else if (q == 1) zz[k] = (i == j) ? mk(1.0, 0.0) - G[j + i * m] : -G[j + i * m];
        else if (q == 2) zz[k] = A[i + j * m];
        else zz[k] = B[j + i * m];
      }
#pragma unroll
      for (int aa = 0; aa < RMAX; ++aa) {
        if (aa >= r) break;
        cplx sm;
        if (q == 0 || q == 2) {
          sm = zz[0] * Xr[0][aa];
#pragma unroll
          for (int k = 1; k < RMAX; ++k) if (k < r) sm = sm + zz[k] * Xr[k][aa];
        } else {
          sm = Tr[0][aa] * zz[0];
#pragma unroll
          for (int k = 1; k < RMAX; ++k) if (k < r) sm = sm + Tr[k][aa] * zz[k];
        }
        pv[i + m * (aa + RMAX * q)] = sm;
      }
    }
    sync();
    // ---- accept 2: rank-r update ----
    auto cell = [&](int idx) -> cplx {     // updates Gs, A, B at idx, returns the increment of K
      const int i = idx % m, j = idx / m;
      cplx s0 = mk(0.0, 0.0), s1 = s0, s2 = s0, s3 = s0;
#pragma unroll
      for (int aa = 0; aa < RMAX; ++aa) {
        if (aa >= r) break;
        const cplx c1 = pv[i + m * (aa)], t2 = pv[j + m * (aa + RMAX)];
        const cplx c3 = pv[i + m * (aa + 2 * RMAX)], b4 = pv[j + m * (aa + 3 * RMAX)];
        s0 = s0 + c1 * t2; s1 = s1 + c3 * t2; s2 = s2 + c1 * b4; s3 = s3 + c3 * b4;
      }
      G[idx] = G[idx] - s0;
      A[idx] = A[idx] - s1;
      B[idx] = B[idx] + s2;
      return s3;
    };
    if (Kx) {
      for (int idx = tid; idx < m * m; idx += nt_) Kx[idx] = Kx[idx] + cell(idx);
    } else {
#pragma unroll
      for (int c = 0; c < KPT; ++c) {
        const int idx = tid + c * nt_;
        if (idx < m * m) Kr[c] = Kr[c] + cell(idx);
      }
    }
    sync();
  }
  // ---- block state to global memory: Gs(mb,mb), Bm(mb,mb), KA(mb,2mb) = [K | A] ----
  for (int idx = tid; idx < m * m; idx += nt_) {
    const int i = idx % m, j = idx / m;
    a.Gs[i + (long)mb * j] = G[idx];
    a.Bm[i + (long)mb * j] = B[idx];
    if (Kx) a.KA[i + (long)mb * j] = Kx[idx];
    a.KA[i + (long)mb * (m + j)] = A[idx];
  }
  if (!Kx) {
#pragma unroll
    for (int c = 0; c < KPT; ++c) {
      const int idx = tid + c * nt_;
      if (idx < m * m) a.KA[(idx % m) + (long)mb * (idx / m)] = Kr[c];
    }
  }
  if (tid == 0) a.ph[0] = phs;
}

}  // namespace alfvxb
