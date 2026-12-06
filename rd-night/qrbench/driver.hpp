// driver.hpp -- backend-agnostic QR benchmark for the ALF stabilisation (R&D night 2026-12-06, track D step 1).
// Included at the end of be_cuda.cu (cuBLAS/cuSOLVER) and be_sycl.cpp (oneMKL SYCL); the backend defines namespace be.
//
// What is measured, per N, test matrix and method: explicit Q (N x N) and R (N x N upper) of A P (P = column-norm pre-pivot,
// done once on the host and excluded from all timings, as it is common to every method).
//   ref_unmqr : geqrf + triu(R) + identity + unmqr('L','N') on the identity    (what gpu_stab_mod.F90 dev_decompose does)
//   ref_ungqr : geqrf + triu(R) + ungqr
//   bgs       : block Gram-Schmidt, panels of b columns left to right, the panel op string is applied in order:
//                 P = project against the finished Q (W = Q1^H Y; Y -= Q1 W; R12 += W T)
//                 C = scaled CholeskyQR pass (columns of Y scaled by powers of 2 to norm in [0.5,1), G = Y^H Y (gemm),
//                     G = Rc^H Rc (potrf), Y = Y Rc^-1 (trsm), T = Rc S T)
//                 S = as C with the shift s = 11 (N nb + nb (nb+1)) u nb of shifted CholeskyQR3 (Fukaya et al. 2020)
//                 H = Householder of the N x nb panel (geqrf + ungqr), T = Rh T
//               A_p = Q1 R12 + Y T holds after every op; at the end Q_p = Y, R_pp = T.
//               "PCPC" = BCGS2 (Barlow/Smoktunowicz order) with CholQR intra; "PPCC" = project twice then CholQR2 (lead's H5).
//               chol = dev: device potrf, info per panel in a device array, read once at the end (inside the timing);
//               chol = host: G D->H, LAPACK zpotrf on the host, on failure retried with the shift (counted), H->D.
// Accuracy (on the output of the last timed run): ||Q^H Q - I|| max and Frobenius, ||AP - QR||_F / ||AP||_F,
// max_j ||(AP - QR)_j|| / ||(AP)_j||, max_i ||R_ii| - |R_ii^ref|| / |R_ii^ref| (ref = ref_unmqr), det-phase test, Q difference.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <complex>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <random>
#include <numeric>

using cplx = std::complex<double>;

static double wall_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Stat { double med, mn, mx; };
static Stat stat_of(std::vector<double> t) {
  std::sort(t.begin(), t.end());
  return {t[t.size() / 2], t.front(), t.back()};
}

// ---------------------------------------------------------------- context
struct Ctx {
  int N = 0, bmax = 0;
  cplx *AP = nullptr, *Q = nullptr, *R = nullptr, *Wk = nullptr, *W = nullptr, *T = nullptr, *G = nullptr;
  cplx *tauN = nullptr, *tauP = nullptr, *tmp1 = nullptr, *tmp2 = nullptr, *Ri = nullptr;
  double* svec = nullptr; int* infos = nullptr; int* ipiv = nullptr; int* dinfo = nullptr;
  int ninfo = 0;
  std::vector<cplx> hG, hG0;
  std::vector<int> hinf;
  long host_fail_plain = 0, host_fail_shift = 0;   // host Cholesky failures (plain pass, and after the shift)
  std::vector<double> apnorm;                     // column norms of AP (host)
  std::vector<cplx> hAP;                          // AP on the host (for the extended-precision truth)
  std::vector<long double> rtrue;                 // |R_ii| from a long-double Householder QR of AP (empty: not computed)
  double apF = 0;
};

static void ctx_alloc(Ctx& c, int N, int bmax) {
  c.N = N; c.bmax = bmax;
  size_t n2 = (size_t)N * N;
  c.AP = be::dalloc(n2); c.Q = be::dalloc(n2); c.R = be::dalloc(n2); c.Wk = be::dalloc(n2);
  c.tmp1 = be::dalloc(n2); c.tmp2 = be::dalloc(n2);
  c.W = be::dalloc((size_t)N * bmax);
  c.T = be::dalloc((size_t)bmax * bmax); c.G = be::dalloc((size_t)bmax * bmax); c.Ri = be::dalloc((size_t)bmax * bmax);
  c.tauN = be::dalloc(N); c.tauP = be::dalloc(bmax);
  c.svec = be::dalloc_d(bmax);
  c.ninfo = 8 * (N + 1);
  c.infos = be::dalloc_i(c.ninfo); c.ipiv = be::dalloc_i(N); c.dinfo = be::dalloc_i(1);
  c.hG.resize((size_t)bmax * bmax); c.hG0.resize((size_t)bmax * bmax); c.hinf.resize(c.ninfo);
  // workspaces of every vendor call used below
  be::ws_prepare(N, bmax, c.Wk, c.tauN, c.Q, c.G, c.ipiv);
}
static void ctx_free(Ctx& c) {
  for (void* p : {(void*)c.AP, (void*)c.Q, (void*)c.R, (void*)c.Wk, (void*)c.tmp1, (void*)c.tmp2, (void*)c.W, (void*)c.T,
                  (void*)c.G, (void*)c.Ri, (void*)c.tauN, (void*)c.tauP, (void*)c.svec, (void*)c.infos, (void*)c.ipiv, (void*)c.dinfo})
    be::dfree(p);
}

// ---------------------------------------------------------------- methods
static void ref_qr(Ctx& c, bool use_ungqr) {   // input: Wk = AP; output: Q, R
  int N = c.N;
  be::geqrf(N, N, c.Wk, N, c.tauN, c.dinfo);
  be::triu_copy(N, N, c.Wk, N, c.R, N);
  if (use_ungqr) {
    be::ungqr(N, N, N, c.Wk, N, c.tauN, c.dinfo);   // Q left in Wk (copied to Q outside the timing)
  } else {
    be::set_identity(N, N, c.Q, N);
    be::unmqr('L', 'N', N, N, N, c.Wk, N, c.tauN, c.Q, N, c.dinfo);
  }
}

static void host_chol(Ctx& c, int nb, bool shifted, double shift) {
  int ld = c.bmax, info = 0;
  be::d2h_2d(nb, nb, c.G, ld, c.hG.data(), ld);   // synchronous
  c.hG0 = c.hG;
  be::host_potrf_u(&nb, c.hG.data(), &ld, &info);
  if (info != 0) {
    c.host_fail_plain++;
    c.hG = c.hG0;
    double s = shifted ? 10 * shift : shift;
    for (int i = 0; i < nb; i++) c.hG[(size_t)i * ld + i] += s;
    be::host_potrf_u(&nb, c.hG.data(), &ld, &info);
    if (info != 0) c.host_fail_shift++;   // production fallback would be the Householder of the N x nb panel (op H)
  }
  be::h2d_2d(nb, nb, c.hG.data(), ld, c.G, ld);
}

// input: Q = AP; output: Q, R.  Returns the number of failed device Cholesky factorisations (dev mode).
// chol: 0 = vendor device potrf, 1 = host LAPACK, 2 = own one-block kernel with in-kernel shift retry (+ trsm),
//       3 = own column-owner kernel that also returns R^-1, and Y R^-1 as a GEMM (+ copy back) instead of the trsm,
//       4 = own element-parallel kernel + R^-1 + GEMM, 5 = own element-parallel kernel + trsm.
// Returns fails; nshift (own kernel) = panels that needed the shift.
static int bgs(Ctx& c, int b, const std::string& ops, int chol, int* nshift = nullptr) {
  bool hostchol = (chol == 1);
  int N = c.N, ld = c.bmax;
  int nops = (int)ops.size();
  int npan = (N + b - 1) / b;
  be::zero(c.R, (size_t)N * N);
  if (!hostchol) be::zeroi(c.infos, (size_t)npan * nops);
  if (chol == 0) be::vendor_fail_count();   // reset
  for (int p = 0; p < npan; p++) {
    int c0 = p * b, nb = std::min(b, N - c0);
    cplx* Y = c.Q + (size_t)c0 * N;
    cplx* R12 = c.R + (size_t)c0 * N;
    be::set_identity(nb, nb, c.T, ld);
    for (int o = 0; o < nops; o++) {
      char op = ops[o];
      int* inf = c.infos + p * nops + o;
      if (op == 'P') {
        if (c0 == 0) continue;
        be::gemm('C', 'N', c0, nb, N, 1.0, c.Q, N, Y, N, 0.0, c.W, N);
        be::gemm('N', 'N', N, nb, c0, -1.0, c.Q, N, c.W, N, 1.0, Y, N);
        be::gemm('N', 'N', c0, nb, nb, 1.0, c.W, N, c.T, ld, 1.0, R12, N);
      } else if (op == 'C' || op == 'S') {
        double shift = 11.0 * ((double)N * nb + (double)nb * (nb + 1)) * std::ldexp(1.0, -53) * nb;
        be::colscale_pow2(N, nb, Y, N, c.svec);
        be::gemm('C', 'N', nb, nb, N, 1.0, Y, N, Y, N, 0.0, c.G, ld);   // Gram; cuBLAS zherk N x b took ~157 us at any b (A30)
        if (hostchol) {
          if (op == 'S') be::add_diag(nb, c.G, ld, shift);
          host_chol(c, nb, op == 'S', shift);
        } else if (chol == 0) {
          if (op == 'S') be::add_diag(nb, c.G, ld, shift);
          be::potrf_u(nb, c.G, ld, inf);
        } else {
          if (op == 'S') be::add_diag(nb, c.G, ld, shift);
          bool inv = (chol == 3 || chol == 4);
          be::chol_own(nb, c.G, ld, inf, shift, inv ? c.Ri : nullptr, ld, chol >= 4 ? 2 : 1);
        }
        if (chol == 3 || chol == 4) {
          be::gemm('N', 'N', N, nb, nb, 1.0, Y, N, c.Ri, ld, 0.0, c.W, N);
          be::copy(Y, c.W, (size_t)N * nb);
        } else {
          be::trsm('R', 'U', 'N', N, nb, c.G, ld, Y, N);
        }
        be::rowscale(nb, nb, c.T, ld, c.svec);
        be::trmm_lun(nb, nb, c.G, ld, c.T, ld);
      } else if (op == 'H') {
        be::geqrf(N, nb, Y, N, c.tauP, inf);
        be::triu_copy(nb, nb, Y, N, c.G, ld);
        be::ungqr(N, nb, nb, Y, N, c.tauP, inf);
        be::trmm_lun(nb, nb, c.G, ld, c.T, ld);
      }
    }
    be::copy2d(nb, nb, c.T, ld, c.R + (size_t)c0 * N + c0, N);
  }
  int fails = 0;
  if (!hostchol) {
    be::d2h_i(c.hinf.data(), c.infos, (size_t)npan * nops);   // the one D->H of the failure flags (inside the timing)
    int ns = 0;
    for (int i = 0; i < npan * nops; i++) {
      if (chol >= 2) { fails += (c.hinf[i] == 99); ns += (c.hinf[i] == 1 || c.hinf[i] == 2); }
      else fails += (c.hinf[i] != 0);
    }
    if (nshift) *nshift = ns;
    if (chol == 0) fails += be::vendor_fail_count();   // SYCL: oneMKL potrf failures come as exceptions
  }
  return fails;
}

// ---------------------------------------------------------------- accuracy
struct Acc { double omax, ofro, resF, rescol, ddiff, detdiff, qdiff, dtrue; };
struct Ref { std::vector<cplx> Q, Rd; cplx phtau; bool ok = false; };

static cplx uphase(cplx z) { double a = std::abs(z); return a > 0 ? z / a : cplx(1, 0); }

// phase of det(X) by LU (getrf of a copy in tmp1): prod U_ii/|U_ii| times the pivot sign
static cplx det_phase_lu(Ctx& c, const cplx* X) {
  int N = c.N;
  be::copy(c.tmp1, X, (size_t)N * N);
  be::getrf(N, c.tmp1, N, c.ipiv, c.dinfo);
  std::vector<cplx> d(N); std::vector<int> ip(N);
  be::d2h_diag(N, c.tmp1, N, d.data());
  be::d2h_i(ip.data(), c.ipiv, N);
  cplx ph(1, 0);
  for (int i = 0; i < N; i++) { ph *= uphase(d[i]); if (ip[i] != i + 1) ph = -ph; }
  return ph;
}

static Acc accuracy(Ctx& c, Ref& ref, bool is_ref, const cplx* tauN_dev) {
  int N = c.N; size_t n2 = (size_t)N * N;
  Acc a{};
  std::vector<cplx> h(n2);
  // orthogonality
  be::gemm('C', 'N', N, N, N, 1.0, c.Q, N, c.Q, N, 0.0, c.tmp1, N);
  be::d2h(h.data(), c.tmp1, n2);
  double mx = 0, fr = 0;
  for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) {
    cplx e = h[(size_t)j * N + i] - (i == j ? 1.0 : 0.0);
    double v = std::abs(e); if (!(v <= mx)) mx = v; fr += v * v;
  }
  a.omax = mx; a.ofro = std::sqrt(fr);
  // residual AP - Q R
  be::copy(c.tmp2, c.AP, n2);
  be::gemm('N', 'N', N, N, N, -1.0, c.Q, N, c.R, N, 1.0, c.tmp2, N);
  be::d2h(h.data(), c.tmp2, n2);
  double tot = 0, cm = 0;
  for (int j = 0; j < N; j++) {
    double s = 0;
    for (int i = 0; i < N; i++) s += std::norm(h[(size_t)j * N + i]);
    tot += s;
    double r = std::sqrt(s) / c.apnorm[j];
    if (!(r <= cm)) cm = r;
  }
  a.resF = std::sqrt(tot) / c.apF; a.rescol = cm;
  // diag R, Q
  std::vector<cplx> Rd(N);
  be::d2h_diag(N, c.R, N, Rd.data());
  a.dtrue = -1;
  if (!c.rtrue.empty()) {
    long double m = 0;
    for (int i = 0; i < N; i++) { long double v = fabsl((long double)std::abs(Rd[i]) - c.rtrue[i]) / c.rtrue[i]; if (!(v <= m)) m = v; }
    a.dtrue = (double)m;
  }
  std::vector<cplx> hQ(n2);
  be::d2h(hQ.data(), c.Q, n2);
  cplx phlu = det_phase_lu(c, c.Q);
  if (is_ref) {
    std::vector<cplx> tau(N);
    be::d2h(tau.data(), tauN_dev, N);
    cplx ph(1, 0);
    for (int i = 0; i < N; i++) if (std::abs(tau[i]) > 0) ph *= -tau[i] / std::conj(tau[i]);
    ref.phtau = uphase(ph); ref.Q = hQ; ref.Rd = Rd; ref.ok = true;
    a.ddiff = 0; a.qdiff = 0;
    a.detdiff = std::abs(phlu - ref.phtau);                 // LU phase of Q vs phase from the Householder taus
    return a;
  }
  double dd = 0, qd = 0;
  cplx expect = ref.phtau;
  for (int i = 0; i < N; i++) {
    double r0 = std::abs(ref.Rd[i]), r1 = std::abs(Rd[i]);
    double v = std::abs(r1 - r0) / r0; if (!(v <= dd)) dd = v;
    cplx ph = uphase(ref.Rd[i]) / uphase(Rd[i]);
    expect *= ph;
    double s = 0;
    for (int k = 0; k < N; k++) s += std::norm(hQ[(size_t)i * N + k] - ref.Q[(size_t)i * N + k] * ph);
    s = std::sqrt(s); if (!(s <= qd)) qd = s;
  }
  a.ddiff = dd; a.qdiff = qd;
  a.detdiff = std::abs(phlu - uphase(expect));            // LU phase of the new Q vs the phase implied by Q_ref R_ref = Q R
  return a;
}

// ---------------------------------------------------------------- test matrices
static double f_hop(int d, int L, double dtau) {   // exp(-dtau K)_{r r'} = f(dx) f(dy) on the periodic L x L lattice, t = 1
  double s = 0;
  for (int m = 0; m < L; m++) s += std::exp(2 * dtau * std::cos(2 * M_PI * m / L)) * std::cos(2 * M_PI * m * d / L);
  return s / L;
}
static void selftest_expK() {   // compares the closed form with a 40-term Taylor series of exp(-dtau K) at L = 4
  int L = 4, N = 16; double dt = 0.1;
  std::vector<double> K(N * N, 0), E(N * N, 0), P(N * N, 0), P2(N * N);
  for (int x = 0; x < L; x++) for (int y = 0; y < L; y++) {
    int i = x + L * y; int js[2] = {(x + 1) % L + L * y, x + L * ((y + 1) % L)};
    for (int j : js) { K[i * N + j] -= 1; K[j * N + i] -= 1; }
  }
  for (int i = 0; i < N; i++) P[i * N + i] = 1;
  E = P;
  for (int t = 1; t < 40; t++) {
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) { double s = 0; for (int k = 0; k < N; k++) s += P[i * N + k] * (-dt * K[k * N + j]); P2[i * N + j] = s / t; }
    P = P2; for (int i = 0; i < N * N; i++) E[i] += P[i];
  }
  double mx = 0;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    int dx = (i % L) - (j % L), dy = (i / L) - (j / L);
    mx = std::max(mx, std::abs(E[i * N + j] - f_hop(dx, L, dt) * f_hop(dy, L, dt)));
  }
  printf("# selftest exp(-dtau K) closed form vs Taylor (L=4): max diff %.2e\n", mx);
}

// kind: 0 random complex uniform(-0.5,0.5); k > 0: A = B_k ... B_1 U_old D, B_i = exp(-dtau K) exp(diag(sigma lambda)),
// U_old a random unitary, D_j = 10^(30 - 60 j/(N-1)).  Then the column-norm pre-pivot (stable, decreasing) on the host.
static void make_matrix(Ctx& c, int L, int k, unsigned seed) {
  int N = c.N; size_t n2 = (size_t)N * N;
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> U(-0.5, 0.5);
  std::vector<cplx> h(n2);
  for (auto& x : h) { double re = U(rng); x = cplx(re, U(rng)); }
  if (k > 0) {
    const double dtau = 0.1, Uh = 5.25;
    double lam = std::acosh(std::exp(dtau * Uh / 2));
    // U_old: Q of the random matrix (geqrf + ungqr on the device), into tmp2
    be::h2d(c.tmp2, h.data(), n2);
    be::geqrf(N, N, c.tmp2, N, c.tauN, c.dinfo);
    be::ungqr(N, N, N, c.tmp2, N, c.tauN, c.dinfo);
    // E = exp(-dtau K) into Wk
    std::vector<double> f(L);
    for (int d = 0; d < L; d++) f[d] = f_hop(d, L, dtau);
    for (int j = 0; j < N; j++) for (int i = 0; i < N; i++) {
      int dx = ((i % L) - (j % L) + L) % L, dy = ((i / L) - (j / L) + L) % L;
      h[(size_t)j * N + i] = cplx(f[dx] * f[dy], 0);
    }
    be::h2d(c.Wk, h.data(), n2);
    std::vector<double> ev(N);
    double* dev_ev = be::dalloc_d(N);
    cplx* M = c.tmp2; cplx* M2 = c.tmp1;
    for (int s = 0; s < k; s++) {
      for (int i = 0; i < N; i++) ev[i] = std::exp((rng() & 1 ? 1.0 : -1.0) * lam);
      be::h2d_d(dev_ev, ev.data(), N);
      be::rowscale(N, N, M, N, dev_ev);
      be::gemm('N', 'N', N, N, N, 1.0, c.Wk, N, M, N, 0.0, M2, N);
      std::swap(M, M2);
    }
    for (int j = 0; j < N; j++) ev[j] = std::pow(10.0, 30.0 - 60.0 * j / (N - 1));
    be::h2d_d(dev_ev, ev.data(), N);
    be::colscale_d(N, N, M, N, dev_ev);
    be::d2h(h.data(), M, n2);
    be::dfree(dev_ev);
  }
  // pre-pivot
  std::vector<double> nr(N);
  for (int j = 0; j < N; j++) { double s = 0; for (int i = 0; i < N; i++) s += std::norm(h[(size_t)j * N + i]); nr[j] = std::sqrt(s); }
  std::vector<int> p(N); std::iota(p.begin(), p.end(), 0);
  std::stable_sort(p.begin(), p.end(), [&](int a, int b) { return nr[a] > nr[b]; });
  std::vector<cplx> hp(n2);
  c.apnorm.resize(N); double F = 0;
  for (int j = 0; j < N; j++) {
    std::copy(h.begin() + (size_t)p[j] * N, h.begin() + (size_t)(p[j] + 1) * N, hp.begin() + (size_t)j * N);
    c.apnorm[j] = nr[p[j]]; F += nr[p[j]] * nr[p[j]];
  }
  c.apF = std::sqrt(F);
  be::h2d(c.AP, hp.data(), n2);
  c.hAP = hp; c.rtrue.clear();
  printf("# matrix L=%d k=%d: column norms after pre-pivot %.3e .. %.3e\n", L, k, c.apnorm[0], c.apnorm[N - 1]);
}


// ---------------------------------------------------------------- primitive self-test (small sizes, host loops as reference)
static double maxdiff(const std::vector<cplx>& a, const std::vector<cplx>& b) {
  double m = 0; for (size_t i = 0; i < a.size(); i++) { double v = std::abs(a[i] - b[i]); if (!(v <= m)) m = v; } return m;
}
static void selftest_prims() {
  const int m = 40, n = 8;
  std::mt19937_64 rng(7); std::uniform_real_distribution<double> U(-0.5, 0.5);
  auto rnd = [&](size_t k) { std::vector<cplx> v(k); for (auto& x : v) { double r = U(rng); x = cplx(r, U(rng)); } return v; };
  std::vector<cplx> A = rnd(m * n), B = rnd(m * n), C(n * n), Cr(n * n), X;
  cplx *dA = be::dalloc(m * m), *dB = be::dalloc(m * m), *dC = be::dalloc(m * m), *dt = be::dalloc(m);
  int* di = be::dalloc_i(m); int* dinf = be::dalloc_i(1); double* ds = be::dalloc_d(m);
  be::ws_prepare(m, n, dA, dt, dB, dC, di);
  bool ok = true;
  auto rep = [&](const char* what, double v, double tol) { printf("# selftest %-28s %.2e %s\n", what, v, v <= tol ? "ok" : "FAIL"); if (!(v <= tol)) ok = false; };
  // gemm C N: C = A^H B (n x n)
  be::h2d(dA, A.data(), m * n); be::h2d(dB, B.data(), m * n);
  be::gemm('C', 'N', n, n, m, 1.0, dA, m, dB, m, 0.0, dC, n); be::sync();
  be::d2h(C.data(), dC, n * n);
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = 0; k < m; k++) s += std::conj(A[i * m + k]) * B[j * m + k]; Cr[j * n + i] = s; }
  rep("gemm C,N", maxdiff(C, Cr), 1e-13);
  // gemm N N: B = B - A W (W = C n x n)
  be::gemm('N', 'N', m, n, n, -1.0, dA, m, dC, n, 1.0, dB, m); be::sync();
  X.resize(m * n); be::d2h(X.data(), dB, m * n);
  std::vector<cplx> Br = B;
  for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = 0; k < n; k++) s += A[k * m + i] * Cr[j * n + k]; Br[j * m + i] -= s; }
  rep("gemm N,N beta=1", maxdiff(X, Br), 1e-13);
  {  // extra gemm shapes (diagnostics): N,N alpha=1 beta=0 for (m,n,k) = (40,8,8), (8,8,40)^T-free, (40,40,8)
    int sh[3][3] = {{m, n, n}, {n, n, n}, {m, m, n}};
    for (auto& t : sh) {
      int M = t[0], Nn = t[1], K = t[2];
      std::vector<cplx> P = rnd((size_t)M * K), Qm = rnd((size_t)K * Nn), O((size_t)M * Nn), Or((size_t)M * Nn);
      cplx *dP = be::dalloc(P.size()), *dQ = be::dalloc(Qm.size()), *dO = be::dalloc(O.size());
      be::h2d(dP, P.data(), P.size()); be::h2d(dQ, Qm.data(), Qm.size());
      be::gemm('N', 'N', M, Nn, K, 1.0, dP, M, dQ, K, 0.0, dO, M); be::sync(); be::d2h(O.data(), dO, O.size());
      for (int i = 0; i < M; i++) for (int j = 0; j < Nn; j++) { cplx s2 = 0; for (int l = 0; l < K; l++) s2 += P[(size_t)l * M + i] * Qm[(size_t)j * K + l]; Or[(size_t)j * M + i] = s2; }
      char w[64]; snprintf(w, sizeof w, "gemm N,N %dx%dx%d a=1 b=0", M, Nn, K); rep(w, maxdiff(O, Or), 1e-13);
      be::dfree(dP); be::dfree(dQ); be::dfree(dO);
    }
  }
  // herk upper: G = A^H A (compare upper)
  be::herk_uc(n, m, dA, m, dC, n); be::sync(); be::d2h(C.data(), dC, n * n);
  double hm = 0;
  for (int i = 0; i < n; i++) for (int j = i; j < n; j++) { cplx s = 0; for (int k = 0; k < m; k++) s += std::conj(A[i * m + k]) * A[j * m + k]; hm = std::max(hm, std::abs(C[j * n + i] - s)); }
  rep("herk upper", hm, 1e-13);
  // own chol vs host potrf
  std::vector<cplx> G = C, Gh = C; int nn = n, ld = n, info = 0;
  be::host_potrf_u(&nn, Gh.data(), &ld, &info);
  be::chol_own(n, dC, n, dinf, 0.0); be::sync(); be::d2h(G.data(), dC, n * n);
  double cm = 0; for (int i = 0; i < n; i++) for (int j = i; j < n; j++) cm = std::max(cm, std::abs(G[j * n + i] - Gh[j * n + i]));
  rep("own chol vs host potrf", cm, 1e-13);
  {
    be::h2d(dC, C.data(), n * n); be::chol_own(n, dC, n, dinf, 0.0, dB, n); be::sync();
    std::vector<cplx> Ri(n * n); be::d2h(Ri.data(), dB, n * n);
    double im = 0;   // R Ri = I with R = Gh (upper)
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { cplx s2 = 0; for (int k = i; k <= j; k++) s2 += Gh[k * n + i] * Ri[j * n + k]; if (j < i) s2 = Ri[j * n + i]; im = std::max(im, std::abs(s2 - (i == j ? 1.0 : 0.0))); }
    rep("own chol R^-1", im, 1e-12);
  }
  {
    be::h2d(dC, C.data(), n * n); be::chol_own(n, dC, n, dinf, 0.0, dB, n, 2); be::sync();
    std::vector<cplx> Ri(n * n), G2(n * n); be::d2h(Ri.data(), dB, n * n); be::d2h(G2.data(), dC, n * n);
    double im = 0, cm2 = 0;
    for (int i = 0; i < n; i++) for (int j = i; j < n; j++) cm2 = std::max(cm2, std::abs(G2[j * n + i] - Gh[j * n + i]));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { cplx s2 = 0; for (int k = i; k <= j; k++) s2 += Gh[k * n + i] * Ri[j * n + k]; if (j < i) s2 = Ri[j * n + i]; im = std::max(im, std::abs(s2 - (i == j ? 1.0 : 0.0))); }
    rep("elem chol vs host potrf", cm2, 1e-13); rep("elem chol R^-1", im, 1e-12);
  }
  // vendor potrf
  be::h2d(dC, C.data(), n * n); be::potrf_u(n, dC, n, dinf); be::sync(); be::d2h(G.data(), dC, n * n);
  cm = 0; for (int i = 0; i < n; i++) for (int j = i; j < n; j++) cm = std::max(cm, std::abs(G[j * n + i] - Gh[j * n + i]));
  rep("vendor potrf vs host potrf", cm, 1e-13);
  // trsm R U N: Y = A R^-1, check Y R = A ;  trmm: T = R T
  be::h2d(dA, A.data(), m * n); be::h2d(dC, Gh.data(), n * n);
  be::trsm('R', 'U', 'N', m, n, dC, n, dA, m); be::sync(); X.resize(m * n); be::d2h(X.data(), dA, m * n);
  double tm = 0;
  for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = 0; k <= j; k++) s += X[k * m + i] * Gh[j * n + k]; tm = std::max(tm, std::abs(s - A[j * m + i])); }
  rep("trsm R,U,N", tm, 1e-12);
  std::vector<cplx> T = rnd(n * n), Tr(n * n);
  be::h2d(dB, T.data(), n * n); be::trmm_lun(n, n, dC, n, dB, n); be::sync(); X.resize(n * n); be::d2h(X.data(), dB, n * n);
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = i; k < n; k++) s += Gh[k * n + i] * T[j * n + k]; Tr[j * n + i] = s; }
  rep("trmm L,U,N", maxdiff(X, Tr), 1e-13);
  // geqrf + triu + ungqr on m x n: Q^H Q = I, Q R = A ; unmqr L N on identity (m x m) first n columns = Q
  be::h2d(dA, A.data(), m * n); be::geqrf(m, n, dA, m, dt, dinf);
  be::triu_copy(n, n, dA, m, dC, n);
  be::copy(dB, dA, m * n);
  be::ungqr(m, n, n, dA, m, dt, dinf); be::sync();
  std::vector<cplx> Q(m * n), R(n * n); be::d2h(Q.data(), dA, m * n); be::d2h(R.data(), dC, n * n);
  double om = 0, rm = 0;
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = 0; k < m; k++) s += std::conj(Q[i * m + k]) * Q[j * m + k]; om = std::max(om, std::abs(s - (i == j ? 1.0 : 0.0))); }
  for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) { cplx s = 0; for (int k = 0; k <= j; k++) s += Q[k * m + i] * R[j * n + k]; rm = std::max(rm, std::abs(s - A[j * m + i])); }
  rep("geqrf+ungqr orth", om, 1e-13); rep("geqrf+ungqr QR=A", rm, 1e-13);
  be::set_identity(m, m, dC, m); be::unmqr('L', 'N', m, m, n, dB, m, dt, dC, m, dinf); be::sync();
  X.resize(m * m); be::d2h(X.data(), dC, m * m);
  double um = 0; for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) um = std::max(um, std::abs(X[j * m + i] - Q[j * m + i]));
  rep("unmqr(I) = ungqr", um, 1e-13);
  // getrf of a random square m x m, det phase vs host LU without pivoting is not comparable: check P L U = A instead (via residual)
  std::vector<cplx> S = rnd(m * m); be::h2d(dA, S.data(), m * m); be::getrf(m, dA, m, di, dinf); be::sync();
  std::vector<cplx> LU(m * m); std::vector<int> ip(m); be::d2h(LU.data(), dA, m * m); be::d2h_i(ip.data(), di, m);
  std::vector<cplx> PA = S;
  for (int i = 0; i < m; i++) { int p = ip[i] - 1; if (p != i) for (int j = 0; j < m; j++) std::swap(PA[j * m + i], PA[j * m + p]); }
  double lm = 0;
  for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) { cplx s = 0; for (int k = 0; k <= std::min(i, j); k++) s += (k == i ? 1.0 : LU[k * m + i]) * LU[j * m + k]; lm = std::max(lm, std::abs(s - PA[j * m + i])); }
  rep("getrf P A = L U", lm, 1e-13);
  // colscale_pow2
  std::vector<cplx> Y = rnd(m * n); for (int j = 0; j < n; j++) for (int i = 0; i < m; i++) Y[j * m + i] *= std::pow(10.0, 40.0 * j - 150);
  be::h2d(dA, Y.data(), m * n); be::colscale_pow2(m, n, dA, m, ds); be::sync(); X.resize(m * n); be::d2h(X.data(), dA, m * n);
  double sm = 0; for (int j = 0; j < n; j++) { double s2 = 0; for (int i = 0; i < m; i++) s2 += std::norm(X[j * m + i]); double nr = std::sqrt(s2); if (!(nr >= 0.5 && nr < 1)) sm = 1; }
  rep("colscale_pow2 norms in [.5,1)", sm, 0);
  printf("# selftest primitives: %s\n", ok ? "ALL OK" : "FAILURES");
  for (void* p : {(void*)dA, (void*)dB, (void*)dC, (void*)dt, (void*)di, (void*)dinf, (void*)ds}) be::dfree(p);
}


// |R_ii| of AP by an unblocked Householder QR in long double (x86: 64-bit mantissa, u = 5.4e-20): the reference for the
// D scales.  O(16/3 N^3) long-double operations on one host core.
static void truth_rdiag(Ctx& c) {
  typedef std::complex<long double> L;
  int N = c.N;
  std::vector<L> A((size_t)N * N);
  for (size_t i = 0; i < A.size(); i++) A[i] = L(c.hAP[i].real(), c.hAP[i].imag());
  c.rtrue.assign(N, 0);
  std::vector<L> v(N);
  for (int k = 0; k < N; k++) {
    L* a = &A[(size_t)k * N];
    long double nr = 0; for (int i = k; i < N; i++) nr += std::norm(a[i]);
    nr = sqrtl(nr);
    long double ak = std::abs(a[k]);
    L ph = ak > 0 ? a[k] / ak : L(1);
    L alpha = -ph * nr;
    c.rtrue[k] = nr;
    for (int i = k; i < N; i++) v[i] = a[i];
    v[k] -= alpha;
    long double vv = 0; for (int i = k; i < N; i++) vv += std::norm(v[i]);
    if (vv == 0) continue;
    for (int j = k + 1; j < N; j++) {
      L* b = &A[(size_t)j * N];
      L w = 0; for (int i = k; i < N; i++) w += std::conj(v[i]) * b[i];
      w *= 2.0L / vv;
      for (int i = k; i < N; i++) b[i] -= v[i] * w;
    }
  }
}

// ---------------------------------------------------------------- main
struct Method { std::string name; int b; std::string ops; int chol; };

static std::vector<int> parse_ints(const char* s) {
  std::vector<int> v; std::string t(s); size_t p = 0;
  while (p < t.size()) { size_t q = t.find(',', p); if (q == std::string::npos) q = t.size(); v.push_back(atoi(t.substr(p, q - p).c_str())); p = q + 1; }
  return v;
}

static void extras(Ctx& c) {   // rand matrix assumed in AP; Wk/tauN get the geqrf factors
  int N = c.N; size_t n2 = (size_t)N * N;
  auto tm = [&](auto prep, auto run) { std::vector<double> t; for (int r = -1; r < 5; r++) { prep(); be::sync(); double t0 = wall_ms(); run(); be::sync(); double t1 = wall_ms(); if (r >= 0) t.push_back(t1 - t0); } return stat_of(t); };
  be::copy(c.Wk, c.AP, n2); be::geqrf(N, N, c.Wk, N, c.tauN, c.dinfo); be::triu_copy(N, N, c.Wk, N, c.R, N);
  be::set_identity(N, N, c.Q, N); be::unmqr('L', 'N', N, N, N, c.Wk, N, c.tauN, c.Q, N, c.dinfo); be::sync();
  Stat s1 = tm([&] { be::copy(c.tmp2, c.AP, n2); }, [&] { be::unmqr('L', 'C', N, N, N, c.Wk, N, c.tauN, c.tmp2, N, c.dinfo); });
  Stat s2 = tm([&] {}, [&] { be::gemm('C', 'N', N, N, N, 1.0, c.Q, N, c.AP, N, 0.0, c.tmp2, N); });
  Stat s3 = tm([&] { be::copy(c.tmp2, c.AP, n2); }, [&] { be::trsm('L', 'U', 'N', N, N, c.R, N, c.tmp2, N); });
  Stat s4 = tm([&] { be::copy(c.tmp1, c.Q, n2); }, [&] { be::getrf(N, c.tmp1, N, c.ipiv, c.dinfo); });
  std::vector<cplx> d(N);
  Stat s5 = tm([&] { be::copy(c.tmp1, c.Q, n2); }, [&] { be::getrf(N, c.tmp1, N, c.ipiv, c.dinfo); be::d2h_diag(N, c.tmp1, N, d.data()); });
  printf("| %d | unmqr('L','C') N x N | %.3f | %.3f | %.3f |\n", N, s1.med, s1.mn, s1.mx);
  printf("| %d | zgemm('C','N') Q^H X | %.3f | %.3f | %.3f |\n", N, s2.med, s2.mn, s2.mx);
  printf("| %d | trsm('L','U','N') N x N | %.3f | %.3f | %.3f |\n", N, s3.med, s3.mn, s3.mx);
  printf("| %d | getrf(Q) | %.3f | %.3f | %.3f |\n", N, s4.med, s4.mn, s4.mx);
  printf("| %d | getrf(Q) + D->H diag (det phase) | %.3f | %.3f | %.3f |\n", N, s5.med, s5.mn, s5.mx);
  // small Cholesky alone (launch-bound part of a panel), and host round trip
  for (int b : {32, 64, 128}) {
    if (b > c.bmax || b > N) continue;
    std::vector<cplx> g((size_t)c.bmax * c.bmax);
    auto prep = [&] { be::herk_uc(b, N, c.Q, N, c.G, c.bmax); };
    Stat d1 = tm(prep, [&] { be::potrf_u(b, c.G, c.bmax, c.dinfo); });
    Stat d2 = tm(prep, [&] { int info, n = b, ld = c.bmax; be::d2h_2d(b, b, c.G, ld, g.data(), ld); be::host_potrf_u(&n, g.data(), &ld, &info); be::h2d_2d(b, b, g.data(), ld, c.G, ld); });
    Stat d3 = tm([] {}, [&] { be::herk_uc(b, N, c.Q, N, c.G, c.bmax); });
    Stat d3g = tm([] {}, [&] { be::gemm('C', 'N', b, b, N, 1.0, c.Q, N, c.Q, N, 0.0, c.G, c.bmax); });
    printf("| %d | gemm C,N Gram b x b x N, b=%d | %.3f | %.3f | %.3f |\n", N, b, d3g.med, d3g.mn, d3g.mx);
    Stat d4 = tm([] {}, [&] { be::trsm('R', 'U', 'N', N, b, c.G, c.bmax, c.tmp2, N); });
    Stat d5 = tm(prep, [&] { be::chol_own(b, c.G, c.bmax, c.dinfo, 0.0); });
    Stat d6 = tm(prep, [&] { be::chol_own(b, c.G, c.bmax, c.dinfo, 0.0, c.Ri, c.bmax); });
    Stat d8 = tm(prep, [&] { be::chol_own(b, c.G, c.bmax, c.dinfo, 0.0, nullptr, 0, 2); });
    Stat d9 = tm(prep, [&] { be::chol_own(b, c.G, c.bmax, c.dinfo, 0.0, c.Ri, c.bmax, 2); });
    printf("| %d | elem chol kernel, b=%d (sync each) | %.3f | %.3f | %.3f |\n", N, b, d8.med, d8.mn, d8.mx);
    printf("| %d | elem chol kernel + R^-1, b=%d (sync each) | %.3f | %.3f | %.3f |\n", N, b, d9.med, d9.mn, d9.mx);
    Stat d7 = tm([] {}, [&] { be::gemm('N', 'N', N, b, b, 1.0, c.tmp2, N, c.Ri, c.bmax, 0.0, c.W, N); be::copy(c.tmp2, c.W, (size_t)N * b); });
    printf("| %d | own chol kernel + R^-1, b=%d (sync each) | %.3f | %.3f | %.3f |\n", N, b, d6.med, d6.mn, d6.mx);
    printf("| %d | gemm N x b x b + copy (Y R^-1), b=%d | %.3f | %.3f | %.3f |\n", N, b, d7.med, d7.mn, d7.mx);
    printf("| %d | own chol kernel b=%d (sync each) | %.3f | %.3f | %.3f |\n", N, b, d5.med, d5.mn, d5.mx);
    printf("| %d | potrf b=%d device (sync each) | %.3f | %.3f | %.3f |\n", N, b, d1.med, d1.mn, d1.mx);
    printf("| %d | potrf b=%d host (D->H, zpotrf, H->D) | %.3f | %.3f | %.3f |\n", N, b, d2.med, d2.mn, d2.mx);
    printf("| %d | herk N x b, b=%d | %.3f | %.3f | %.3f |\n", N, b, d3.med, d3.mn, d3.mx);
    printf("| %d | trsm N x b, b=%d | %.3f | %.3f | %.3f |\n", N, b, d4.med, d4.mn, d4.mx);
  }
}

int main(int argc, char** argv) {
  // usage: qrbench [Ns=784,1024,1600,2304] [ks=0,10,20,40] [set=full|quick] [extras=1] [truth_max=0]
  std::vector<int> Ns = parse_ints(argc > 1 ? argv[1] : "784,1024,1600,2304");
  std::vector<int> ks = parse_ints(argc > 2 ? argv[2] : "0,10,20,40");
  std::string set = argc > 3 ? argv[3] : "full";
  int do_extras = argc > 4 ? atoi(argv[4]) : 1;
  int truth_max = argc > 5 ? atoi(argv[5]) : 0;   // long-double truth of the D scales for N <= truth_max
  be::init();
  printf("# backend %s, device %s\n", be::name(), be::device_name().c_str());
  selftest_expK();
  selftest_prims();
  for (int N : Ns) {
    int L = (int)std::lround(std::sqrt((double)N));
    if (L * L != N) { printf("# N=%d not a square, skipped\n", N); continue; }
    // method list: set "full" | "quick" | "own" (own kernel only) ; chol 0 vendor, 1 host, 2 own
    std::vector<Method> ms = {{"ref_unmqr", 0, "", 0}, {"ref_ungqr", 0, "", 0}};
    std::vector<int> bs = {32, 64, 128};
    for (int b : bs) ms.push_back({"bgs", b, "PCPC", 4});
    for (int b : bs) ms.push_back({"bgs", b, "PCPC", 5});
    for (int b : bs) ms.push_back({"bgs", b, "PCPC", 3});
    for (int b : bs) ms.push_back({"bgs", b, "PSPC", 4});
    ms.push_back({"bgs", 64, "PPCC", 4});
    if (set == "full" || set == "quick") {
      for (int b : {64, 128}) ms.push_back({"bgs", b, "PCPC", 0});
    }
    if (set == "full") {
      for (int b : {32, 128}) ms.push_back({"bgs", b, "PPCC", 4});
      ms.push_back({"bgs", 64, "PSCPC", 4});
      ms.push_back({"bgs", 32, "PCPC", 1});
      ms.push_back({"bgs", 64, "PCPC", 1});
      ms.push_back({"bgs", 32, "PHPH", 0});
      ms.push_back({"bgs", 64, "PHPH", 0});
      ms.push_back({"bgs", 128, "PHPH", 0});
      ms.push_back({"cholqr_whole", N, "CC", 0});
      ms.push_back({"cholqr_whole", N, "SCC", 0});
    }
    int bmax = 0; for (auto& m : ms) bmax = std::max(bmax, m.b);
    Ctx c; ctx_alloc(c, N, bmax);
    printf("\n## N = %d (L = %d)\n", N, L);
    for (int k : ks) {
      make_matrix(c, L, k, 1234 + 17 * k + N);
      if (N <= truth_max) { double t0 = wall_ms(); truth_rdiag(c); printf("# long-double Householder truth of |R_ii| computed (%.1f s)\n", (wall_ms() - t0) / 1e3); }
      printf("| N | matrix | method | b | ops | chol | ms med | min | max | speed-up vs ref_unmqr | orth max | orth F | res F | res col max | D-scale diff | D-scale err (ld truth) | det-phase diff | Q diff | chol fails |\n");
      printf("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n");
      {   // GPU clock warm-up: the A30 timed the first method 50 % slow (10.2 vs 6.7 ms) with a single warm-up call
        double tw = wall_ms(); int nw = 0;
        while (wall_ms() - tw < 500 || nw < 3) { be::copy(c.Wk, c.AP, (size_t)N * N); ref_qr(c, false); be::sync(); nw++; }
      }
      Ref ref; double tref = 0;
      for (auto& m : ms) {
        std::vector<double> t; int fails = 0, nshift = 0;
        c.host_fail_plain = c.host_fail_shift = 0;
        for (int r = -1; r < 5; r++) {
          if (m.name == "ref_unmqr" || m.name == "ref_ungqr") be::copy(c.Wk, c.AP, (size_t)N * N);
          else be::copy(c.Q, c.AP, (size_t)N * N);
          if (r == 4) c.host_fail_plain = c.host_fail_shift = 0;
          be::sync();
          double t0 = wall_ms();
          if (m.name == "ref_unmqr") ref_qr(c, false);
          else if (m.name == "ref_ungqr") ref_qr(c, true);
          else fails = bgs(c, m.b, m.ops, m.chol, &nshift);
          be::sync();
          double t1 = wall_ms();
          if (r >= 0) t.push_back(t1 - t0);
        }
        if (m.name == "ref_ungqr") be::copy(c.Q, c.Wk, (size_t)N * N);
        Stat s = stat_of(t);
        bool isref = (m.name == "ref_unmqr");
        if (isref) tref = s.med;
        Acc a = accuracy(c, ref, isref, c.tauN);
        char fl[64];
        if (m.chol == 1) snprintf(fl, sizeof fl, "%ld plain, %ld after shift", c.host_fail_plain, c.host_fail_shift);
        else if (m.chol >= 2 && m.ops.find_first_of("CS") != std::string::npos) snprintf(fl, sizeof fl, "%d (shift used %d)", fails, nshift);
        else if (m.name.rfind("ref", 0) == 0 || m.ops.find_first_of("CS") == std::string::npos) snprintf(fl, sizeof fl, "-");
        else snprintf(fl, sizeof fl, "%d", fails);
        char dt[16]; if (a.dtrue < 0) snprintf(dt, sizeof dt, "-"); else snprintf(dt, sizeof dt, "%.1e", a.dtrue);
        const char* mat = k == 0 ? "rand" : (k == 10 ? "g10" : (k == 20 ? "g20" : (k == 40 ? "g40" : "g?")));
        printf("| %d | %s | %s | %s | %s | %s | %.3f | %.3f | %.3f | %.2f | %.1e | %.1e | %.1e | %.1e | %.1e | %s | %.1e | %.1e | %s |\n",
               N, mat, m.name.c_str(), m.b ? std::to_string(m.b).c_str() : "-", m.ops.empty() ? "-" : m.ops.c_str(),
               m.name.rfind("ref", 0) == 0 ? "-" : (m.chol == 1 ? "host" : (m.chol == 2 ? "col+trsm" : (m.chol == 3 ? "col+inv" : (m.chol == 4 ? "elem+inv" : (m.chol == 5 ? "elem+trsm" : "vendor"))))), s.med, s.mn, s.mx, tref / s.med,
               a.omax, a.ofro, a.resF, a.rescol, a.ddiff, dt, a.detdiff, a.qdiff, fl);
        fflush(stdout);
      }
    }
    if (do_extras) {
      make_matrix(c, L, 0, 99 + N);
      printf("\n| N | kernel | ms med | min | max |\n|---|---|---|---|---|\n");
      extras(c);
    }
    ctx_free(c);
  }
  be::fin();
  return 0;
}
