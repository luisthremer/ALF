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
#include "alf_vxb_body.h"   // Libraries/Modules of ALF (-I)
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
