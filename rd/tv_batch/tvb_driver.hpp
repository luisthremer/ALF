// P2.16 R&D prototype (not part of ALF): batching W independent t-V walkers into one launch of the P2.13 vertex-block kernel.
//
// Host driver shared by the CUDA (tvb_cuda.cu) and SYCL (tvb_sycl.cpp) backends.  It rebuilds, for the spinless t-V model on
// the L x L square lattice (FT, N_FL = 1, N_SUN = 1, Ltau = 0), exactly the data the device vertex-block pass of ALF
// (Prog/gpu_vxblock_mod.F90, gpu_vxb_pass, direction up) hands to the native kernel (Libraries/Modules/alf_vxb_body.h, used
// unchanged): the checkerboard bond vertices in ALF's order (4 families, Predefined_Hop_mod), rank-2 operators O = [[0,1],[1,0]]
// (U, E = -1, +1, g = sqrt(-dtau T Prop) with T = -V), Symm = .T. (7 families, as the sng2 harness), type-2 fields (eta, Gama of Fields_mod), the block partition of gpu_vxb_pass (<= MB sites,
// <= MB pending columns), the wrap matrices of Op_Wrapup (slot 1: e^{g phi E} U^T rows, U e^{-g phi E} columns; slots 2, 3: U, U^T).
// G starts as the free Green function G = <c c^dagger> = 1 - f(T) of the hopping at beta0, a valid Green function, so ratios and
// acceptance are realistic.  Not rebuilt: the propagation by Op_T between slices, stabilisation, measurements (they do not
// depend on the batching question and are taken from the ALF timers).
//
// Per pass (one time slice): host proposals and ratio scalars per walker (as gpu_vxb_pass) -> upload -> per block: gather,
// block kernel, three flush GEMMs, scatter (as vxb_block) -> download of the accept flags and the phase.
//   unbatched (ALF today, T12 B1): for each walker, for each block, launches for that walker alone
//   batched:                        for each block, one launch of each kernel for all W walkers (one work-group per walker),
//                                   GEMMs as strided-batched GEMMs
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

using zc = std::complex<double>;
using alfvxb::cplx;

// ---------------- backend interface (implemented in tvb_cuda.cu / tvb_sycl.cpp) ----------------
void be_init(int sync_each);
std::string be_name();
long be_shm_limit();
void *be_malloc(size_t bytes);
void be_h2d(void *d, const void *h, size_t bytes);
void be_d2h(void *h, const void *d, size_t bytes);
void be_sync();
void be_after_launch();   // waits if sync_each (the OpenMP target regions and the SYCL launcher of ALF are synchronous)
// gather / scatter for walkers w0 .. w0+nw-1 of block b (0-based); per-walker strides in elements
void be_gather(int nw, int N, int m, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB);
void be_scatter(int nw, int N, int m, const int *S, const int *islot, cplx *G, long sG, const cplx *TC, long sTC,
                const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB);
void be_block(int nw, const alfvxb::Args *args_d, int b1, int m, int nvb, int nth, int nw_, int nvn);
// block-level delayed flush (kmax > 0): gather from G0 plus pending kp columns Up / rows Wp; post: pending terms of one block
void be_gather_d(int nw, int N, int m, int kp, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB,
                 const cplx *Up, long sU, const cplx *Wp, long sW, int KM, cplx *WS, long sWS, cplx *US, long sUS);
void be_post_d(int nw, int N, int m, int kp, const int *S, const int *islot, cplx *G, long sG, const cplx *CT, long sCT,
               const cplx *RT, long sRT, const cplx *KA, long sKA, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB,
               cplx *Up, long sU, cplx *Wp, long sW, int KM);
// wrap matrices of every vertex of every walker (as k_wmats): slot 1 from g and eta(old field), slots 2, 3 constant
void be_wmats(int nw, int nv, const cplx *gv, const double *pho, cplx *WM, int nwm);
// factored variant: G(:,S) rows outside S += TC - CT (TC = CT A); rows S += new - old; zero rows S of Up and columns S of Wp
// in the new pending block of kb columns
void be_post_f(int nw, int N, int m, int kb, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT,
               const cplx *RT, long sRT, const cplx *TC, long sTC, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up,
               long sU, cplx *Wp, long sW, int KM);
// C(i) = alpha A(i) B(i) + beta C(i), column major, no transposes, i = 0 .. nb-1
void be_gemm(int nb, int M, int Nn, int K, const cplx *A, int lda, long sA, const cplx *B, int ldb, long sB, double beta,
             cplx *C, int ldc, long sC);

// ---------------- model ----------------
namespace tvb {

constexpr int RMAX = alfvxb::RMAX, NWS = 4, NW = 2, NVN = 2;

struct Opts {
  int L = 8, W = 1, batched = 1, npass = 8, warm = 2, sync_each = 1, check = 0, mb = 0, nth = 256, proc = 0, seed = 1;
  double beta0 = 2.0, V = -1.0, dtau = 0.1;   // harness: ham_V = -1, Dtau = 0.1, Symm = .T.
  int symm = 1;
  int kmax = 0;
  int fact = 0;   // with kmax > 0: pending rank = 2 x accepted vertices (K factors from the kernel), columns S applied at once   // > 0: block-level delayed flush, pending rank up to kmax (P2.16b)
  long long t0_ms = 0;   // start barrier (epoch ms) for several processes on one device
};

inline double now_s() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Model {
  int L, N, nv;
  std::vector<int> P1, P2;   // sites (1-based) of vertex v (0-based)
  std::vector<zc> gv;        // coupling g of vertex v: sqrt(-dtau T prop), T = -V (Bond_Matrix of Ham_Vint), complex for V < 0
  double eta[5], gama[5];    // index f + 2, f = -2, -1, 1, 2
  double U[2][2];            // eigenvectors (columns) of O, E = -1, +1
  double E[2] = {-1.0, 1.0};
  void build(int L_, double V, double dtau, bool symm) {
    L = L_; N = L * L;
    auto site = [&](int x, int y) { return ((x + L) % L) + L * ((y + L) % L); };
    // Set_Default_hopping_parameters_square: families 1: even sites bond (0,1), 2: even (1,0), 3: odd (0,1), 4: odd (1,0).
    // Symm (Symmetrize_Families, all families of equal length): order 4,2,3,1,3,2,4, Prop 1/2 except the middle one (1).
    std::vector<int> fams = {1, 2, 3, 4};
    std::vector<double> prop = {1, 1, 1, 1};
    if (symm) { fams = {4, 2, 3, 1, 3, 2, 4}; prop = {0.5, 0.5, 0.5, 1.0, 0.5, 0.5, 0.5}; }
    for (size_t q = 0; q < fams.size(); ++q) {
      const int fam = fams[q];
      for (int I = 0; I < N; ++I) {
        int x = I % L, y = I / L;
        bool even = ((x + y) % 2 == 0);
        if ((fam <= 2) != even) continue;
        int J = (fam % 2 == 1) ? site(x, y + 1) : site(x + 1, y);
        P1.push_back(I + 1); P2.push_back(J + 1);
        gv.push_back(std::sqrt(zc(-dtau * (-V) * prop[q], 0.0)));
      }
    }
    nv = (int)P1.size();
    const double s6 = std::sqrt(6.0);
    double e1 = std::sqrt(2.0 * (3.0 - s6)), e2 = std::sqrt(2.0 * (3.0 + s6));
    eta[0] = -e2; eta[1] = -e1; eta[2] = 0; eta[3] = e1; eta[4] = e2;
    gama[0] = 1.0 - s6 / 3.0; gama[1] = 1.0 + s6 / 3.0; gama[2] = 0; gama[3] = 1.0 + s6 / 3.0; gama[4] = 1.0 - s6 / 3.0;
    const double r = 1.0 / std::sqrt(2.0);
    U[0][0] = r; U[1][0] = -r;   // eigenvector of -1
    U[0][1] = r; U[1][1] = r;    // eigenvector of +1
  }
};

// free Green function <c_i c_j^dagger> = (1/N) sum_k e^{ik(ri-rj)} (1 - f(eps_k)), eps_k = -2 (cos kx + cos ky), mu = 0
inline void free_G(int L, double beta0, std::vector<zc> &G) {
  int N = L * L;
  std::vector<double> tab(N, 0.0);
  for (int dx = 0; dx < L; ++dx)
    for (int dy = 0; dy < L; ++dy) {
      double s = 0;
      for (int a = 0; a < L; ++a)
        for (int b = 0; b < L; ++b) {
          double kx = 2 * M_PI * a / L, ky = 2 * M_PI * b / L;
          double eps = -2.0 * (std::cos(kx) + std::cos(ky));
          s += std::cos(kx * dx + ky * dy) * (1.0 - 1.0 / (1.0 + std::exp(beta0 * eps)));
        }
      tab[dx + L * dy] = s / N;
    }
  G.assign((size_t)N * N, zc(0, 0));
  for (int j = 0; j < N; ++j)
    for (int i = 0; i < N; ++i) {
      int dx = ((i % L) - (j % L) + L) % L, dy = ((i / L) - (j / L) + L) % L;
      G[i + (size_t)N * j] = tab[dx + L * dy];
    }
}

// block partition of gpu_vxb_pass (one flavour): new block if m + nin > MB, ksum + rk > MB or more than MB vertices
struct Blocks {
  int nb = 0;
  std::vector<int> bv, bS, bsz, islot;   // bv(2,nb), bS(MB,nb) 1-based as in Fortran; islot(N,nb): slot (1-based) or 0
  void build(const Model &md, int MB) {
    std::vector<int> slot(md.N + 1, 0);
    int m = 0, ksum = 0;
    nb = 0;
    std::vector<std::vector<int>> S;
    for (int v = 1; v <= md.nv; ++v) {
      int p[2] = {md.P1[v - 1], md.P2[v - 1]}, nin = 0, rk = 2;
      for (int k = 0; k < 2; ++k) if (slot[p[k]] == 0) ++nin;
      if (nb == 0 || m + nin > MB || ksum + rk > MB || v - bv[2 * (nb - 1)] + 1 > MB) {
        if (nb > 0) { for (int s : S.back()) slot[s] = 0; bsz.push_back(m); }
        ++nb; bv.push_back(v); bv.push_back(v); S.emplace_back(); m = 0; ksum = 0;
      }
      ksum += rk;
      bv[2 * (nb - 1) + 1] = v;
      for (int k = 0; k < 2; ++k)
        if (slot[p[k]] == 0) { ++m; S.back().push_back(p[k]); slot[p[k]] = m; }
    }
    bsz.push_back(m);
    bS.assign((size_t)MB * nb, 0);
    islot.assign((size_t)md.N * nb, 0);
    for (int b = 0; b < nb; ++b)
      for (int a = 0; a < (int)S[b].size(); ++a) {
        bS[a + (size_t)MB * b] = S[b][a];
        islot[(S[b][a] - 1) + (size_t)md.N * b] = a + 1;
      }
  }
  // vpl(k, v): slot of site P_k of vertex v in its block
  void vpl(const Model &md, std::vector<int> &out) const {
    out.assign((size_t)NVN * md.nv, 0);
    for (int b = 0; b < nb; ++b)
      for (int v = bv[2 * b]; v <= bv[2 * b + 1]; ++v) {
        out[0 + NVN * (v - 1)] = islot[(md.P1[v - 1] - 1) + (size_t)md.N * b];
        out[1 + NVN * (v - 1)] = islot[(md.P2[v - 1] - 1) + (size_t)md.N * b];
      }
  }
};

// per-walker state and the per-pass data of gpu_vxb_pass
struct Walker {
  std::vector<int> f;        // field per vertex (-2, -1, 1, 2)
  std::mt19937_64 rng;
  zc phase{1.0, 0.0};
  double ranf() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }
  void init(const Model &md, unsigned long long seed) {
    rng.seed(seed);
    f.resize(md.nv);
    const int vals[4] = {-2, -1, 1, 2};
    for (auto &x : f) x = vals[std::min(3, (int)(4 * ranf()))];
  }
};

// pass data of one walker: vex(RMAX+1, nv), vhs(nv), vrw(5, nv), WM(nw,nw,2,3,nv)
struct PassData {
  std::vector<cplx> vex, vhs, WM;
  std::vector<double> vrw;
};

inline cplx C(double x) { cplx z; z.x = x; z.y = 0; return z; }
inline cplx CZ(zc a) { cplx z; z.x = a.real(); z.y = a.imag(); return z; }

// proposals in ALF's order (per vertex: flip, S0 = 1, T0 draw (always active, Propose_S0 false), acceptance draw); wrap matrices
// WMo = nullptr: no wrap matrices (computed on the device from pho = eta(old field), as ALF's k_wmats)
inline void make_pass_raw(const Model &md, Walker &w, std::vector<int> &fnew, cplx *vexo, cplx *vhso, double *vrwo, cplx *WMo,
                          double *pho) {
  const int nv = md.nv, nwm = 6 * NW * NW;
  fnew.resize(nv);
  const int vals[4] = {-2, -1, 1, 2};
  for (int v = 0; v < nv; ++v) {
    int fo = w.f[v], fn;
    do { fn = vals[std::min(3, (int)(4 * w.ranf()))]; } while (fn == fo);   // type-2 flip: one of the three other values
    fnew[v] = fn;
    (void)w.ranf();   // T0 draw (T0_proposal = 1.5 > ranf: always active)
    const zc g = md.gv[v], Z1 = g * (md.eta[fn + 2] - md.eta[fo + 2]);
    for (int k = 0; k < 2; ++k) vexo[k + (RMAX + 1) * v] = CZ(std::exp(Z1 * md.E[k]));
    vexo[RMAX + (RMAX + 1) * v] = C(1.0);   // alpha = 0
    vhso[v] = C((double)fn);
    vrwo[0 + 5 * v] = md.gama[fn + 2];
    vrwo[1 + 5 * v] = md.gama[fo + 2];
    vrwo[2 + 5 * v] = 1.0;
    vrwo[3 + 5 * v] = 1.0;
    vrwo[4 + 5 * v] = w.ranf();
    if (pho) pho[v] = md.eta[fo + 2];
    if (!WMo) continue;
    // wrap matrices: WM(i,l,ef,sl) at (i-1) + NW*((l-1) + NW*((ef-1) + 2*(sl-1)))
    auto wm = [&](int i, int l, int ef, int sl) -> cplx & {
      return WMo[(i - 1) + NW * ((l - 1) + NW * ((ef - 1) + 2 * (sl - 1))) + (size_t)nwm * v];
    };
    double ph = md.eta[fo + 2];
    for (int i = 1; i <= 2; ++i)
      for (int l = 1; l <= 2; ++l) {
        // slot 1 (before): rows E = e^{g phi E} U^T, columns F = U e^{-g phi E}
        wm(i, l, 1, 1) = CZ(std::exp(g * ph * md.E[i - 1]) * md.U[l - 1][i - 1]);
        wm(i, l, 2, 1) = CZ(md.U[i - 1][l - 1] * std::exp(-g * ph * md.E[l - 1]));
        for (int sl = 2; sl <= 3; ++sl) {   // after (rejected / accepted): rows U, columns U^T
          wm(i, l, 1, sl) = C(md.U[i - 1][l - 1]);
          wm(i, l, 2, sl) = C(md.U[l - 1][i - 1]);
        }
      }
  }
}

inline void make_pass(const Model &md, Walker &w, std::vector<int> &fnew, PassData &pd) {
  const int nv = md.nv, nwm = 6 * NW * NW;
  pd.vex.assign((size_t)(RMAX + 1) * nv, C(0)); pd.vhs.assign(nv, C(0)); pd.vrw.assign((size_t)5 * nv, 0.0);
  pd.WM.assign((size_t)nwm * nv, C(0));
  make_pass_raw(md, w, fnew, pd.vex.data(), pd.vhs.data(), pd.vrw.data(), pd.WM.data(), nullptr);
}

// device wrap matrices of vertex v (same values as make_pass_raw; complex exp written out, so bits may differ from std::exp)
VX_DEV inline void wmats_one(cplx g, double ph, cplx *WMv) {
  const double r = 0.70710678118654752440;
  const double U[2][2] = {{r, r}, {-r, r}};   // U[row][col]: columns = eigenvectors of -1, +1
  const double E[2] = {-1.0, 1.0};
  for (int i = 1; i <= 2; ++i)
    for (int l = 1; l <= 2; ++l) {
      // e^{g ph E_i}: g = gx + i gy
      const double ar = g.x * ph * E[i - 1], ai = g.y * ph * E[i - 1], er = VX_EXP(ar);
      const double br = -g.x * ph * E[l - 1], bi = -g.y * ph * E[l - 1], fr = VX_EXP(br);
      const double u1 = U[l - 1][i - 1], u2 = U[i - 1][l - 1];
      WMv[(i - 1) + NW * ((l - 1) + NW * 0)] = alfvxb::mk(er * VX_COS(ai) * u1, er * VX_SIN(ai) * u1);
      WMv[(i - 1) + NW * ((l - 1) + NW * 1)] = alfvxb::mk(u2 * fr * VX_COS(bi), u2 * fr * VX_SIN(bi));
      for (int sl = 2; sl <= 3; ++sl) {
        WMv[(i - 1) + NW * ((l - 1) + NW * (0 + 2 * (sl - 1)))] = alfvxb::mk(u2, 0.0);
        WMv[(i - 1) + NW * ((l - 1) + NW * (1 + 2 * (sl - 1)))] = alfvxb::mk(u1, 0.0);
      }
    }
}

// ---------------- host reference: vertex by vertex on the full G (Upgrade2 order, no blocks) ----------------
inline zc Z(cplx a) { return zc(a.x, a.y); }

inline void ref_pass(const Model &md, std::vector<zc> &G, const PassData &pd, zc &phase, std::vector<int> &acc) {
  const int N = md.N, nv = md.nv, nwm = 6 * NW * NW;
  acc.assign(nv, 0);
  auto wrap = [&](int v, int sl) {
    const int p[2] = {md.P1[v] - 1, md.P2[v] - 1};
    auto W_ = [&](int i, int l, int ef) { return Z(pd.WM[(i - 1) + NW * ((l - 1) + NW * ((ef - 1) + 2 * (sl - 1))) + (size_t)nwm * v]); };
    for (int j = 0; j < N; ++j) {   // rows
      zc a = G[p[0] + (size_t)N * j], b = G[p[1] + (size_t)N * j];
      G[p[0] + (size_t)N * j] = W_(1, 1, 1) * a + W_(1, 2, 1) * b;
      G[p[1] + (size_t)N * j] = W_(2, 1, 1) * a + W_(2, 2, 1) * b;
    }
    for (int i = 0; i < N; ++i) {   // columns
      zc a = G[i + (size_t)N * p[0]], b = G[i + (size_t)N * p[1]];
      G[i + (size_t)N * p[0]] = a * W_(1, 1, 2) + b * W_(2, 1, 2);
      G[i + (size_t)N * p[1]] = a * W_(1, 2, 2) + b * W_(2, 2, 2);
    }
  };
  int pacc = 0;
  for (int v = 0; v < nv; ++v) {
    if (v > 0) wrap(v - 1, 2 + pacc);
    wrap(v, 1);
    pacc = 0;
    const int p[2] = {md.P1[v] - 1, md.P2[v] - 1};
    zc gp[2][2];
    for (int k = 0; k < 2; ++k) for (int l = 0; l < 2; ++l) gp[k][l] = G[p[k] + (size_t)N * p[l]];
    const cplx *exc = &pd.vex[(RMAX + 1) * v];
    zc ex[3] = {Z(exc[0]), Z(exc[1]), Z(exc[2])};
    const double *rw = &pd.vrw[5 * v];
    zc one(1, 0);
    zc m11 = ex[0] - (ex[0] - one) * gp[0][0], m22 = ex[1] - (ex[1] - one) * gp[1][1];
    zc m12 = -((ex[1] - one) * gp[0][1]), m21 = -((ex[0] - one) * gp[1][0]);
    zc s1 = m11 * m22, s2 = m21 * m12, D = (std::abs(s1) > std::abs(s2)) ? s1 * (one - s2 / s1) : s2 * (s1 / s2 - one);
    zc rt = D * ex[2];
    rt = rt * rw[0] / rw[1];
    zc pr = phase * rt;
    double weight = rw[2] * rw[3] * std::fabs(pr.real() / phase.real());
    if (!(weight > rw[4])) continue;
    phase = phase * rt / std::sqrt((rt * std::conj(rt)).real());
    acc[v] = 1; pacc = 1;
    // Upgrade2's X and Tri (rk_xtri, rank 2)
    zc Dl[2] = {ex[0] - one, ex[1] - one}, Vp[2][2], X[2][2] = {}, T[2][2] = {};
    for (int k = 0; k < 2; ++k) { for (int q = 0; q < 2; ++q) Vp[q][k] = -gp[k][q]; Vp[k][k] = one - gp[k][k]; }
    X[0][0] = Dl[0] / (one + Vp[0][0] * Dl[0]); T[0][0] = one;
    X[1][1] = Dl[1]; T[1][1] = one;
    zc Zx = one + Dl[1] * Vp[1][1], syu = -((Vp[1][0] * T[0][0]) * Dl[1]), sxv = -(X[0][0] * Vp[0][1]);
    for (int k = 0; k < 2; ++k) { X[k][1] += X[k][0] * syu; T[k][1] += T[k][0] * sxv; }
    Zx = one / (Zx - syu * sxv);
    for (int k = 0; k < 2; ++k) X[k][1] *= Zx;
    // G -= c t, c = G(:,P) X, t = Tri^T (E_P^T - G(P,:))
    std::vector<zc> c(2 * (size_t)N), t(2 * (size_t)N);
    for (int i = 0; i < N; ++i)
      for (int a = 0; a < 2; ++a) {
        c[i + (size_t)N * a] = G[i + (size_t)N * p[0]] * X[0][a] + G[i + (size_t)N * p[1]] * X[1][a];
        zc z0 = (i == p[0] ? one : zc(0, 0)) - G[p[0] + (size_t)N * i];
        zc z1 = (i == p[1] ? one : zc(0, 0)) - G[p[1] + (size_t)N * i];
        t[i + (size_t)N * a] = T[0][a] * z0 + T[1][a] * z1;
      }
    for (int j = 0; j < N; ++j)
      for (int i = 0; i < N; ++i)
        G[i + (size_t)N * j] -= c[i] * t[j] + c[i + (size_t)N] * t[j + (size_t)N];
  }
  wrap(nv - 1, 2 + pacc);
}

// ---------------- device run ----------------
struct Run {
  const Model &md;
  const Blocks &bk;
  Opts o;
  int MB, W, N, nv, nwm;
  long sG, sCT, sRT, sTC, sBR, sGs, sKA, sU = 0, sW = 0, sWS = 0, sUS = 0;
  int KM = 0, kp = 0;
  cplx *Up = nullptr, *Wp = nullptr, *WS = nullptr, *US = nullptr, *Xo = nullptr, *Yt = nullptr;
  int *ko_d = nullptr;
  std::vector<int> hko;
  // device
  cplx *G, *CT, *RT, *TC, *BR, *Gs, *Bm, *KA, *vex, *vhs, *WM, *WMd, *ph, *nsig;
  double *vrw;
  int *vn, *vact, *vacc, *vpl, *bv, *bS, *WI, *vrk, *islot;
  alfvxb::Args *args_d;
  std::vector<Walker> wk;
  std::vector<cplx> hvex, hvhs;
  std::vector<double> hvrw, hpho;
  double *pho_d = nullptr;
  cplx *gv_d = nullptr;
  std::vector<std::vector<int>> fnew;
  std::vector<int> hacc;
  std::vector<cplx> hph;
  double t_host = 0, t_up = 0, t_dev = 0, t_down = 0;
  long n_acc = 0, n_prop = 0;

  Run(const Model &m_, const Blocks &b_, const Opts &o_, int MB_) : md(m_), bk(b_), o(o_), MB(MB_) {
    W = o.W; N = md.N; nv = md.nv; nwm = 6 * NW * NW;
    sG = (long)N * N; sCT = (long)N * MB; sRT = (long)MB * N; sTC = (long)N * 2 * MB; sBR = (long)MB * N;
    sGs = (long)MB * MB; sKA = (long)MB * 2 * MB;
    auto zal = [&](long n) { return (cplx *)be_malloc(sizeof(cplx) * (size_t)n); };
    auto ial = [&](long n) { return (int *)be_malloc(sizeof(int) * (size_t)n); };
    G = zal(sG * W); CT = zal(sCT * W); RT = zal(sRT * W); TC = zal(sTC * W); BR = zal(sBR * W);
    Gs = zal(sGs * W); Bm = zal(sGs * W); KA = zal(sKA * W);
    vex = zal((long)(RMAX + 1) * nv * W); vhs = zal((long)nv * W); WM = zal((long)nwm * nv * W); ph = zal(W); nsig = zal((long)nv * W);
    vrw = (double *)be_malloc(sizeof(double) * 5 * (size_t)nv * W);
    vn = ial(nv); vact = ial(nv); vacc = ial((long)nv * W); vpl = ial((long)NVN * nv); bv = ial(2 * bk.nb);
    bS = ial((long)MB * bk.nb); WI = ial(9L * nv); vrk = ial(nv); islot = ial((long)N * bk.nb);
    // shared per-pass data (identical for all walkers: the vertex list and the partition do not depend on the fields)
    std::vector<int> h(nv);
    for (int v = 0; v < nv; ++v) h[v] = v + 1;
    be_h2d(vn, h.data(), sizeof(int) * nv);
    std::fill(h.begin(), h.end(), 1); be_h2d(vact, h.data(), sizeof(int) * nv);
    std::fill(h.begin(), h.end(), 2); be_h2d(vrk, h.data(), sizeof(int) * nv);
    std::vector<int> vp; bk.vpl(md, vp); be_h2d(vpl, vp.data(), sizeof(int) * vp.size());
    be_h2d(bv, bk.bv.data(), sizeof(int) * bk.bv.size());
    be_h2d(bS, bk.bS.data(), sizeof(int) * bk.bS.size());
    be_h2d(islot, bk.islot.data(), sizeof(int) * bk.islot.size());
    std::vector<int> wi(9L * nv, 0);
    for (int v = 0; v < nv; ++v)
      for (int sl = 0; sl < 3; ++sl) { wi[0 + 3 * sl + 9 * v] = 2; wi[1 + 3 * sl + 9 * v] = 1; }
    be_h2d(WI, wi.data(), sizeof(int) * wi.size());
    if (o.kmax > 0) {   // pending low-rank terms: Up (N x KM), Wp (KM x N), and their gathered pieces WS = Wp(:,S), US = Up(S,:)
      KM = std::max(o.kmax, MB);
      sU = (long)N * KM; sW = (long)KM * N; sWS = (long)KM * MB; sUS = (long)MB * KM;
      Up = zal(sU * W); Wp = zal(sW * W); WS = zal(sWS * W); US = zal(sUS * W);
      if (o.fact) { Xo = zal(sGs * W); Yt = zal(sGs * W); ko_d = ial(W); hko.resize(W); }
    }
    std::vector<alfvxb::Args> ar(W);
    for (int w = 0; w < W; ++w) {
      alfvxb::Args &a = ar[w];
      a.b = 0; a.m = 0; a.nt = 1; a.nd = N; a.mb = MB; a.nvx = nv; a.nw = NW; a.nvn = NVN; a.nsun = 1; a.fault = 0; a.ldns = nv;
      a.vn = vn; a.vact = vact; a.vpl = vpl; a.bv = bv; a.bS = bS; a.WI = WI; a.vrk = vrk;
      a.vacc = vacc + (long)nv * w;
      a.vex = vex + (long)(RMAX + 1) * nv * w; a.vhs = vhs + (long)nv * w; a.C = CT + sCT * w; a.WM = WM + (long)nwm * nv * w;
      a.vrw = vrw + 5L * nv * w;
      a.Xo = nullptr; a.Yt = nullptr; a.ko = nullptr;
      if (Xo) { a.Xo = Xo + sGs * w; a.Yt = Yt + sGs * w; a.ko = ko_d + w; }
      a.ph = ph + w; a.Gs = Gs + sGs * w; a.Bm = Bm + sGs * w; a.KA = KA + sKA * w; a.nsig = nsig + (long)nv * w;
    }
    args_d = (alfvxb::Args *)be_malloc(sizeof(alfvxb::Args) * W);
    be_h2d(args_d, ar.data(), sizeof(alfvxb::Args) * W);
    hacc.resize((size_t)nv * W); hph.resize(W);
    fnew.resize(W);
    hvex.resize((size_t)(RMAX + 1) * nv * W); hvhs.resize((size_t)nv * W); hvrw.resize((size_t)5 * nv * W); hpho.resize((size_t)nv * W);
    pho_d = (double *)be_malloc(sizeof(double) * (size_t)nv * W);
    gv_d = zal(nv);
    std::vector<cplx> g(nv);
    for (int v = 0; v < nv; ++v) g[v] = CZ(md.gv[v]);
    be_h2d(gv_d, g.data(), sizeof(cplx) * nv);
  }

  // walkers start from the same free G with their own fields and random stream
  void reset(const std::vector<zc> &G0) {
    wk.assign(W, Walker());
    for (int w = 0; w < W; ++w) {
      wk[w].init(md, 1000003ULL * (o.seed + 7919ULL * o.proc) + 17ULL * w);
      be_h2d(G + sG * w, G0.data(), sizeof(cplx) * sG);
    }
    be_sync();
    n_acc = n_prop = 0;
  }

  // apply the pending terms: G0 += Up(:,1:kp) Wp(1:kp,:)
  void flush_d(int w0, int nw) {
    if (kp == 0) return;
    be_gemm(nw, N, N, kp, Up + sU * w0, N, sU, Wp + sW * w0, KM, sW, 1.0, G + sG * w0, N, sG); be_after_launch();
    kp = 0;
  }

  // P2.16b: one block with the flush delayed.  The block changes G by  Delta = Ct W + E_S Z  (Ct = G(:,S) with rows S zeroed;
  // W = K R with columns S replaced by A - 1; Z = new rows S - old rows S).  E_S Z is added to the rows S of G0 at once (m x N),
  // Ct W is kept pending (Up, Wp) and applied by one GEMM of rank kp when kp + m would exceed KM, and at the end of the pass.
  // Every later gather reads G = G0 + Up Wp.  Same operations for every walker, so batched = unbatched.
  void block_d(int b, int w0, int nw) {
    const int m = bk.bsz[b], nvb = bk.bv[2 * b + 1] - bk.bv[2 * b] + 1;
    const int *S = bS + (long)MB * b, *isl = islot + (long)N * b;
    if (kp + (o.fact ? MB : m) > KM) flush_d(w0, nw);
    be_gather_d(nw, N, m, kp, S, G + sG * w0, sG, CT + sCT * w0, sCT, RT + sRT * w0, sRT, MB, Up + sU * w0, sU, Wp + sW * w0, sW, KM,
                WS + sWS * w0, sWS, US + sUS * w0, sUS); be_after_launch();
    if (kp > 0) {   // CT += Up WS;  RT += US Wp
      be_gemm(nw, N, m, kp, Up + sU * w0, N, sU, WS + sWS * w0, KM, sWS, 1.0, CT + sCT * w0, N, sCT); be_after_launch();
      be_gemm(nw, m, N, kp, US + sUS * w0, MB, sUS, Wp + sW * w0, KM, sW, 1.0, RT + sRT * w0, MB, sRT); be_after_launch();
    }
    be_block(nw, args_d + w0, b + 1, m, nvb, o.nth, NW, NVN); be_after_launch();
    if (o.fact) {   // pending rank kb = 2 x accepted vertices (max over the walkers of this launch; unused columns are zero)
      be_d2h(hko.data(), ko_d + w0, sizeof(int) * nw);
      int kb = 0;
      for (int q = 0; q < nw; ++q) kb = std::max(kb, hko[q]);
      if (kb > 0) {   // Up(:, kp+1:kp+kb) = C Xo;  Wp(kp+1:kp+kb, :) = Yt R
        be_gemm(nw, N, kb, m, CT + sCT * w0, N, sCT, Xo + sGs * w0, MB, sGs, 0.0, Up + sU * w0 + (long)N * kp, N, sU); be_after_launch();
        be_gemm(nw, kb, N, m, Yt + sGs * w0, MB, sGs, RT + sRT * w0, MB, sRT, 0.0, Wp + sW * w0 + kp, KM, sW); be_after_launch();
      }
      be_gemm(nw, m, N, m, Bm + sGs * w0, MB, sGs, RT + sRT * w0, MB, sRT, 0.0, BR + sBR * w0, MB, sBR); be_after_launch();
      be_gemm(nw, N, m, m, CT + sCT * w0, N, sCT, KA + sKA * w0 + (long)MB * m, MB, sKA, 0.0, TC + sTC * w0, N, sTC); be_after_launch();
      be_post_f(nw, N, m, kb, kp, S, isl, G + sG * w0, sG, CT + sCT * w0, sCT, RT + sRT * w0, sRT, TC + sTC * w0, sTC, BR + sBR * w0, sBR,
                Gs + sGs * w0, sGs, MB, Up + sU * w0, sU, Wp + sW * w0, sW, KM); be_after_launch();
      kp += kb;
      return;
    }
    // Wp(kp+1:kp+m, :) = K R;  BR = B R
    be_gemm(nw, m, N, m, KA + sKA * w0, MB, sKA, RT + sRT * w0, MB, sRT, 0.0, Wp + sW * w0 + kp, KM, sW); be_after_launch();
    be_gemm(nw, m, N, m, Bm + sGs * w0, MB, sGs, RT + sRT * w0, MB, sRT, 0.0, BR + sBR * w0, MB, sBR); be_after_launch();
    be_post_d(nw, N, m, kp, S, isl, G + sG * w0, sG, CT + sCT * w0, sCT, RT + sRT * w0, sRT, KA + sKA * w0, sKA, BR + sBR * w0, sBR,
              Gs + sGs * w0, sGs, MB, Up + sU * w0, sU, Wp + sW * w0, sW, KM); be_after_launch();
    kp += m;
  }

  void block(int b, int w0, int nw) {
    if (o.kmax > 0) { block_d(b, w0, nw); return; }
    const int m = bk.bsz[b], nvb = bk.bv[2 * b + 1] - bk.bv[2 * b] + 1;
    const int *S = bS + (long)MB * b, *isl = islot + (long)N * b;
    be_gather(nw, N, m, S, G + sG * w0, sG, CT + sCT * w0, sCT, RT + sRT * w0, sRT, MB); be_after_launch();
    be_block(nw, args_d + w0, b + 1, m, nvb, o.nth, NW, NVN); be_after_launch();
    // TC = C [K | A];  G += (C K) Rr;  BR = B Rr
    be_gemm(nw, N, 2 * m, m, CT + sCT * w0, N, sCT, KA + sKA * w0, MB, sKA, 0.0, TC + sTC * w0, N, sTC); be_after_launch();
    be_gemm(nw, N, N, m, TC + sTC * w0, N, sTC, RT + sRT * w0, MB, sRT, 1.0, G + sG * w0, N, sG); be_after_launch();
    be_gemm(nw, m, N, m, Bm + sGs * w0, MB, sGs, RT + sRT * w0, MB, sRT, 0.0, BR + sBR * w0, MB, sBR); be_after_launch();
    be_scatter(nw, N, m, S, isl, G + sG * w0, sG, TC + sTC * w0, sTC, BR + sBR * w0, sBR, Gs + sGs * w0, sGs, MB); be_after_launch();
  }

  // one time slice for all walkers
  void pass(std::vector<std::vector<int>> *acc_out = nullptr) {
    double t = now_s();
#pragma omp parallel for schedule(static)
    for (int w = 0; w < W; ++w)
      make_pass_raw(md, wk[w], fnew[w], &hvex[(size_t)(RMAX + 1) * nv * w], &hvhs[(size_t)nv * w], &hvrw[(size_t)5 * nv * w], nullptr,
                    &hpho[(size_t)nv * w]);
    double t1 = now_s(); t_host += t1 - t;
    be_h2d(vex, hvex.data(), sizeof(cplx) * hvex.size());
    be_h2d(vhs, hvhs.data(), sizeof(cplx) * hvhs.size());
    be_h2d(vrw, hvrw.data(), sizeof(double) * hvrw.size());
    be_h2d(pho_d, hpho.data(), sizeof(double) * hpho.size());
    for (int w = 0; w < W; ++w) { hph[w].x = wk[w].phase.real(); hph[w].y = wk[w].phase.imag(); }
    std::fill(hacc.begin(), hacc.end(), 0);
    be_h2d(vacc, hacc.data(), sizeof(int) * hacc.size());
    be_h2d(ph, hph.data(), sizeof(cplx) * W);
    be_sync();
    be_wmats(W, nv, gv_d, pho_d, WM, nwm);
    double t2 = now_s(); t_up += t2 - t1;
    if (o.batched) {
      for (int b = 0; b < bk.nb; ++b) block(b, 0, W);
      if (o.kmax > 0) flush_d(0, W);
    } else {
      for (int w = 0; w < W; ++w) {
        for (int b = 0; b < bk.nb; ++b) block(b, w, 1);
        if (o.kmax > 0) flush_d(w, 1);
      }
    }
    be_sync();
    double t3 = now_s(); t_dev += t3 - t2;
    be_d2h(hacc.data(), vacc, sizeof(int) * hacc.size());
    be_d2h(hph.data(), ph, sizeof(cplx) * W);
    for (int w = 0; w < W; ++w) {
      wk[w].phase = zc(hph[w].x, hph[w].y);
      for (int v = 0; v < nv; ++v) {
        ++n_prop;
        if (hacc[(size_t)nv * w + v]) { wk[w].f[v] = fnew[w][v]; ++n_acc; }
      }
      if (acc_out) (*acc_out)[w].assign(hacc.begin() + (size_t)nv * w, hacc.begin() + (size_t)nv * (w + 1));
    }
    t_down += now_s() - t3;
  }

  void getG(int w, std::vector<cplx> &h) { h.resize(sG); be_d2h(h.data(), G + sG * w, sizeof(cplx) * sG); }
};

inline int pick_mb(int mb_opt) {
  if (mb_opt > 0) return mb_opt;
  const long lim = be_shm_limit();
  int m = 1;
  while (m < 64 && alfvxb::shared_bytes(m + 1, m + 1, NW, NVN) <= lim) ++m;   // gpu_vxblock_mod native_setup
  return std::min(64, 8 * (m / 8));
}

inline int main_driver(int argc, char **argv) {
  Opts o;
  for (int i = 1; i + 1 < argc; i += 2) {
    std::string k = argv[i];
    double v = atof(argv[i + 1]);
    if (k == "-L") o.L = (int)v; else if (k == "-W") o.W = (int)v; else if (k == "-batched") o.batched = (int)v;
    else if (k == "-npass") o.npass = (int)v; else if (k == "-warm") o.warm = (int)v; else if (k == "-sync") o.sync_each = (int)v;
    else if (k == "-check") o.check = (int)v; else if (k == "-mb") o.mb = (int)v; else if (k == "-nth") o.nth = (int)v;
    else if (k == "-proc") o.proc = (int)v; else if (k == "-seed") o.seed = (int)v; else if (k == "-beta0") o.beta0 = v;
    else if (k == "-V") o.V = v; else if (k == "-kmax") o.kmax = (int)v; else if (k == "-fact") o.fact = (int)v; else if (k == "-symm") o.symm = (int)v;
    else if (k == "-t0") o.t0_ms = atoll(argv[i + 1]);
    else { fprintf(stderr, "unknown option %s\n", k.c_str()); return 2; }
  }
  be_init(o.sync_each);
  Model md; md.build(o.L, o.V, o.dtau, o.symm != 0);
  const int MB = pick_mb(o.mb);
  Blocks bk; bk.build(md, MB);
  std::vector<zc> G0; free_G(o.L, o.beta0, G0);
  printf("# tvb %s kmax=%d V=%g symm=%d L=%d N=%d nv=%d MB=%d nb=%d W=%d batched=%d sync=%d nth=%d proc=%d\n", be_name().c_str(), o.kmax, o.V, o.symm, o.L, md.N, md.nv, MB,
         bk.nb, o.W, o.batched, o.sync_each, o.nth, o.proc);
  fflush(stdout);
  printf("# proc %d initialised\n", o.proc);
  fflush(stdout);

  if (o.check) {
    // (1) unbatched vs batched, every walker, bitwise; (2) both vs the host vertex-by-vertex reference
    const int np = o.npass;
    std::vector<std::vector<cplx>> Gu(o.W), Gb(o.W);
    std::vector<std::vector<std::vector<int>>> au(np, std::vector<std::vector<int>>(o.W)), ab = au;
    std::vector<zc> phu(o.W), phb(o.W);
    for (int mode = 0; mode < 2; ++mode) {
      Opts oo = o; oo.batched = mode;
      Run r(md, bk, oo, MB);
      r.reset(G0);
      for (int p = 0; p < np; ++p) r.pass(mode ? &ab[p] : &au[p]);
      for (int w = 0; w < o.W; ++w) { r.getG(w, mode ? Gb[w] : Gu[w]); (mode ? phb : phu)[w] = r.wk[w].phase; }
    }
    int fail = 0;
    long nacc = 0, ntot = 0;
    for (int w = 0; w < o.W; ++w) {
      bool same = (memcmp(Gu[w].data(), Gb[w].data(), sizeof(cplx) * Gu[w].size()) == 0);
      double dmax = 0;
      for (size_t i = 0; i < Gu[w].size(); ++i) dmax = std::max(dmax, std::abs(Z(Gu[w][i]) - Z(Gb[w][i])));
      bool accsame = true;
      for (int p = 0; p < np; ++p) { accsame &= (au[p][w] == ab[p][w]); for (int x : au[p][w]) { nacc += x; ++ntot; } }
      printf("check walker %d: unbatched vs batched G bitwise %s (max |diff| %.3e), accept flags %s, phase %s\n", w,
             same ? "IDENTICAL" : "different", dmax, accsame ? "equal" : "DIFFER", (phu[w] == phb[w]) ? "equal" : "differs");
      if (!accsame) fail = 1;
    }
    printf("check acceptance rate %.4f over %ld proposals\n", (double)nacc / ntot, ntot);
    if (md.N <= 400) {
      // host reference, same random streams
      std::vector<Walker> wk(o.W);
      for (int w = 0; w < o.W; ++w) {
        wk[w].init(md, 1000003ULL * (o.seed + 7919ULL * o.proc) + 17ULL * w);
        std::vector<zc> G = G0;
        PassData pd; std::vector<int> fn, acc;
        int accdiff = 0;
        for (int p = 0; p < np; ++p) {
          make_pass(md, wk[w], fn, pd);
          ref_pass(md, G, pd, wk[w].phase, acc);
          // follow the device's decisions so that one flip at rounding level does not change the rest of the chain
          for (int v = 0; v < md.nv; ++v) {
            if (acc[v] != au[p][w][v]) ++accdiff;
            if (au[p][w][v]) wk[w].f[v] = fn[v];
          }
        }
        double dmax = 0, gmax = 0;
        for (size_t i = 0; i < G.size(); ++i) { dmax = std::max(dmax, std::abs(G[i] - Z(Gu[w][i]))); gmax = std::max(gmax, std::abs(G[i])); }
        printf("check walker %d: device vs host vertex-by-vertex reference: max |dG| %.3e (max |G| %.3f), accept flags differing %d\n",
               w, dmax, gmax, accdiff);
        if (dmax > 1e-8 || accdiff) fail = 1;
      }
    }
    printf("CHECK %s\n", fail ? "FAILED" : "PASSED");
    return fail;
  }

  Run r(md, bk, o, MB);
  r.reset(G0);
  for (int p = 0; p < o.warm; ++p) r.pass();
  be_sync();
  printf("# proc %d ready after warm-up\n", o.proc);
  fflush(stdout);
  if (o.t0_ms > 0) {   // start barrier for several processes on one device
    while (std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() < o.t0_ms)
      std::this_thread::sleep_for(std::chrono::milliseconds(1));
  }
  r.t_host = r.t_up = r.t_dev = r.t_down = 0; r.n_acc = r.n_prop = 0;
  double t = now_s();
  for (int p = 0; p < o.npass; ++p) r.pass();
  be_sync();
  double tw = now_s() - t;
  const double ws = (double)o.npass * o.W;
  printf("RESULT kmax=%d L=%d W=%d batched=%d sync=%d proc=%d MB=%d nb=%d wall=%.4f s per_walker_slice: total=%.3f ms dev=%.3f ms host=%.3f up=%.3f down=%.3f acc=%.3f\n",
         o.kmax, o.L, o.W, o.batched, o.sync_each, o.proc, MB, bk.nb, tw, 1e3 * tw / ws, 1e3 * r.t_dev / ws, 1e3 * r.t_host / ws,
         1e3 * r.t_up / ws, 1e3 * r.t_down / ws, (double)r.n_acc / std::max(1L, r.n_prop));
  return 0;
}

}  // namespace tvb
