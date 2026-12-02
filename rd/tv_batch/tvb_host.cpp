// P2.16 R&D prototype: one-thread host backend (checks the driver and the indices on any machine, no timing value).
// The kernel body runs with one thread and K in memory, as ALF's alf_vxb_host.cpp.
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>
#define VX_DEV
#define VX_FABS std::fabs
#define VX_HYPOT std::hypot
#define VX_SQRT std::sqrt
#define VX_EXP std::exp
#define VX_COS std::cos
#define VX_SIN std::sin
#include "tvb_body.h"   // copy of Libraries/Modules/alf_vxb_body.h + K factors (P2.16b)
#include "tvb_driver.hpp"

void be_init(int) {}
std::string be_name() { return "host (1 thread)"; }
long be_shm_limit() { return 98304; }   // pretend 96 KB: MB = 40 as on the Max 1550
void *be_malloc(size_t n) { return calloc(n, 1); }
void be_h2d(void *d, const void *h, size_t n) { memcpy(d, h, n); }
void be_d2h(void *h, const void *d, size_t n) { memcpy(h, d, n); }
void be_sync() {}
void be_after_launch() {}

void be_gather(int nw, int N, int m, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB) {
  for (int w = 0; w < nw; ++w)
    for (int a = 0; a < m; ++a)
      for (int i = 0; i < N; ++i) {
        const int s = S[a] - 1;
        CT[sCT * w + i + (long)N * a] = G[sG * w + i + (long)N * s];
        RT[sRT * w + a + (long)MB * i] = G[sG * w + s + (long)N * i];
      }
}
void be_scatter(int nw, int N, int m, const int *S, const int *isl, cplx *G, long sG, const cplx *TC, long sTC, const cplx *BR,
                long sBR, const cplx *Gs, long sGs, int MB) {
  for (int w = 0; w < nw; ++w) {
    for (int a = 0; a < m; ++a)
      for (int i = 0; i < N; ++i) G[sG * w + i + (long)N * (S[a] - 1)] = TC[sTC * w + i + (long)N * (m + a)];
    for (int i = 0; i < N; ++i)
      for (int a = 0; a < m; ++a) {
        const int c = isl[i];
        G[sG * w + (S[a] - 1) + (long)N * i] = c ? Gs[sGs * w + a + (long)MB * (c - 1)] : BR[sBR * w + a + (long)MB * i];
      }
  }
}
void be_gather_d(int nw, int N, int m, int kp, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB,
                 const cplx *Up, long sU, const cplx *Wp, long sW, int KM, cplx *WS, long sWS, cplx *US, long sUS) {
  be_gather(nw, N, m, S, G, sG, CT, sCT, RT, sRT, MB);
  for (int w = 0; w < nw; ++w)
    for (int a = 0; a < m; ++a)
      for (int k = 0; k < kp; ++k) {
        const int s = S[a] - 1;
        WS[sWS * w + k + (long)KM * a] = Wp[sW * w + k + (long)KM * s];
        US[sUS * w + a + (long)MB * k] = Up[sU * w + s + (long)N * k];
      }
}
void be_post_d(int nw, int N, int m, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *KA, long sKA, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  for (int w = 0; w < nw; ++w)
    for (int j = 0; j < N; ++j)
      for (int a = 0; a < m; ++a) {
        const int c = isl[j];
        Up[sU * w + j + (long)N * (kp + a)] = c ? alfvxb::mk(0, 0) : CT[sCT * w + j + (long)N * a];
        cplx nw_;
        if (c) {
          cplx av = KA[sKA * w + a + (long)MB * (m + c - 1)];
          if (a == c - 1) av.x -= 1.0;
          Wp[sW * w + (kp + a) + (long)KM * j] = av;
          nw_ = Gs[sGs * w + a + (long)MB * (c - 1)];
        } else {
          nw_ = BR[sBR * w + a + (long)MB * j];
        }
        cplx &g = G[sG * w + (S[a] - 1) + (long)N * j];
        const cplx r = RT[sRT * w + a + (long)MB * j];
        g.x += nw_.x - r.x; g.y += nw_.y - r.y;
      }
}

void be_wmats(int nw, int nv, const cplx *gv, const double *pho, cplx *WM, int nwm) {
  for (long idx = 0; idx < (long)nw * nv; ++idx) tvb::wmats_one(gv[idx % nv], pho[idx], WM + (long)nwm * idx);
}

void be_post_f(int nw, int N, int m, int kb, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *TC, long sTC, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  const long t1 = (long)N * m, tot = t1 + (long)kb * m;
  for (int w = 0; w < nw; ++w) {
    for (long idx = 0; idx < tot; idx += 1) {
      if (idx < t1) {
        const int x = idx % N, y = idx / N;
        if (!isl[x])   // columns S, rows outside S: += C (A - 1)
          { cplx &g = G[sG * w + x + (long)N * (S[y] - 1)]; const cplx t = TC[sTC * w + x + (long)N * y], c = CT[sCT * w + x + (long)N * y];
            g.x += t.x - c.x; g.y += t.y - c.y; }
        const int c2 = isl[x];   // rows S: += new - old
        const cplx nw_ = c2 ? Gs[sGs * w + y + (long)MB * (c2 - 1)] : BR[sBR * w + y + (long)MB * x];
        const cplx r = RT[sRT * w + y + (long)MB * x];
        cplx &g = G[sG * w + (S[y] - 1) + (long)N * x];
        g.x += nw_.x - r.x; g.y += nw_.y - r.y;
      } else {   // pending block: rows S of Up and columns S of Wp are zero
        const long q = idx - t1;
        const int k = q % kb, c = q / kb;
        cplx z0; z0.x = 0; z0.y = 0;
        Up[sU * w + (S[c] - 1) + (long)N * (kp + k)] = z0;
        Wp[sW * w + (kp + k) + (long)KM * (S[c] - 1)] = z0;
      }
    }
  }
}

void be_block(int nw, const alfvxb::Args *args_d, int b1, int m, int nvb, int, int nw_, int nvn) {
  std::vector<cplx> sh(alfvxb::shared_bytes(m, nvb, nw_, nvn) / 16 + 1), K((size_t)m * m);
  for (int w = 0; w < nw; ++w) {
    alfvxb::Args a = args_d[w];
    a.b = b1; a.m = m;
    for (auto &k : K) k = alfvxb::mk(0, 0);
    alfvxb::block_body(a, sh.data(), K.data(), 0, 1, [] {});
  }
}
void be_gemm(int nb, int M, int Nn, int K, const cplx *A, int lda, long sA, const cplx *B, int ldb, long sB, double beta, cplx *C,
             int ldc, long sC) {
  for (int q = 0; q < nb; ++q)
    for (int j = 0; j < Nn; ++j)
      for (int i = 0; i < M; ++i) {
        zc s(0, 0);
        for (int k = 0; k < K; ++k) s += tvb::Z(A[sA * q + i + (long)lda * k]) * tvb::Z(B[sB * q + k + (long)ldb * j]);
        cplx &c = C[sC * q + i + (long)ldc * j];
        zc r = s + beta * tvb::Z(c);
        c.x = r.real(); c.y = r.imag();
      }
}

int main(int argc, char **argv) { return tvb::main_driver(argc, argv); }
