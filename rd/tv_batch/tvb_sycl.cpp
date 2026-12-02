// P2.16 R&D prototype: SYCL + oneMKL backend (Max 1550).  Kernel body = ALF's Libraries/Modules/alf_vxb_body.h, unchanged.
#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#define VX_DEV
#define VX_FABS sycl::fabs
#define VX_HYPOT sycl::hypot
#define VX_SQRT sycl::sqrt
#define VX_EXP sycl::exp
#define VX_COS sycl::cos
#define VX_SIN sycl::sin
#include "tvb_body.h"   // copy of Libraries/Modules/alf_vxb_body.h + K factors (P2.16b)
#include "tvb_driver.hpp"

static sycl::queue *Q = nullptr;
static int SYNC = 1;

#ifdef TVB_OMP_QUEUE
#include <omp.h>
#endif

// TVB_OMP_QUEUE: take the in-order sycl::queue of the OpenMP offload runtime (OpenMP interop), as ALF does
// (linalg_onemkl_mod om_init).  On SuperMUC-NG Phase 2 a stand-alone SYCL queue fails at Level Zero init (UR error 37),
// the OpenMP runtime's queue works; it is also the queue ALF's native kernel runs on.
void be_init(int s) {
  SYNC = s;
#ifdef TVB_OMP_QUEUE
  omp_interop_t iop = omp_interop_none;
  const int dev = omp_get_default_device();
#pragma omp interop init(prefer_type("sycl"), targetsync : iop) device(dev)
  int rc = 0;
  void *qh = nullptr;
  if (iop != omp_interop_none && omp_get_interop_int(iop, omp_ipr_fr_id, &rc) == omp_ifr_sycl && rc == 0)
    qh = omp_get_interop_ptr(iop, omp_ipr_targetsync, &rc);
  if (!qh) { fprintf(stderr, "no sycl::queue from OpenMP interop\n"); exit(3); }
  Q = static_cast<sycl::queue *>(qh);
  if (!Q->is_in_order()) { fprintf(stderr, "OpenMP interop queue is not in order\n"); exit(3); }
#else
  Q = new sycl::queue(sycl::gpu_selector_v, sycl::property::queue::in_order());
#endif
}
std::string be_name() {
  auto d = Q->get_device();
  return "SYCL " + d.get_info<sycl::info::device::name>() + " CUs=" + std::to_string(d.get_info<sycl::info::device::max_compute_units>());
}
long be_shm_limit() { return (long)Q->get_device().get_info<sycl::info::device::local_mem_size>(); }
void *be_malloc(size_t n) { void *p = sycl::malloc_device(n, *Q); Q->memset(p, 0, n).wait(); return p; }
void be_h2d(void *d, const void *h, size_t n) { Q->memcpy(d, h, n); }
void be_d2h(void *h, const void *d, size_t n) { Q->memcpy(h, d, n).wait(); }
void be_sync() { Q->wait_and_throw(); }
void be_after_launch() { if (SYNC) Q->wait(); }

static sycl::nd_range<2> rng2(long tot, int nw) {
  long g = (tot + 255) / 256; if (g > 4096) g = 4096;
  return sycl::nd_range<2>(sycl::range<2>(nw, g * 256), sycl::range<2>(1, 256));
}

void be_gather(int nw, int N, int m, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB) {
  const long tot = (long)N * m;
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      const int i = idx % N, a = idx / N, s = S[a] - 1;
      CT[sCT * w + i + (long)N * a] = G[sG * w + i + (long)N * s];
      RT[sRT * w + a + (long)MB * i] = G[sG * w + s + (long)N * i];
    }
  });
}

void be_scatter(int nw, int N, int m, const int *S, const int *isl, cplx *G, long sG, const cplx *TC, long sTC, const cplx *BR,
                long sBR, const cplx *Gs, long sGs, int MB) {
  const long tot = (long)N * m;
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {   // G(:,S(a)) = TC(:,m+a)
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      const int i = idx % N, a = idx / N;
      G[sG * w + i + (long)N * (S[a] - 1)] = TC[sTC * w + i + (long)N * (m + a)];
    }
  });
  if (SYNC) Q->wait();   // ALF: two OpenMP target regions
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {   // G(S(a),:) = BR(a,:) except G(S,S) = Gs
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      const int a = idx % m, i = idx / m, c = isl[i];
      G[sG * w + (S[a] - 1) + (long)N * i] = c ? Gs[sGs * w + a + (long)MB * (c - 1)] : BR[sBR * w + a + (long)MB * i];
    }
  });
}

void be_gather_d(int nw, int N, int m, int kp, const int *S, const cplx *G, long sG, cplx *CT, long sCT, cplx *RT, long sRT, int MB,
                 const cplx *Up, long sU, const cplx *Wp, long sW, int KM, cplx *WS, long sWS, cplx *US, long sUS) {
  const long t1 = (long)N * m, tot = t1 + (long)kp * m;
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      if (idx < t1) {
        const int i = idx % N, a = idx / N, s = S[a] - 1;
        CT[sCT * w + i + (long)N * a] = G[sG * w + i + (long)N * s];
        RT[sRT * w + a + (long)MB * i] = G[sG * w + s + (long)N * i];
      } else {
        const long q = idx - t1;
        const int k = q % kp, a = q / kp, s = S[a] - 1;
        WS[sWS * w + k + (long)KM * a] = Wp[sW * w + k + (long)KM * s];
        US[sUS * w + a + (long)MB * k] = Up[sU * w + s + (long)N * k];
      }
    }
  });
}
void be_post_d(int nw, int N, int m, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *KA, long sKA, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  const long tot = (long)N * m;
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      const int a = idx % m, j = idx / m, c = isl[j];
      cplx z0; z0.x = 0; z0.y = 0;
      Up[sU * w + j + (long)N * (kp + a)] = c ? z0 : CT[sCT * w + j + (long)N * a];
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
  });
}

void be_wmats(int nw, int nv, const cplx *gv, const double *pho, cplx *WM, int nwm) {
  const long tot = (long)nw * nv;
  Q->parallel_for(rng2(tot, 1), [=](sycl::nd_item<2> it) {
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
      const int v = idx % nv;
      tvb::wmats_one(gv[v], pho[idx], WM + (long)nwm * idx);
    }
  });
  if (SYNC) Q->wait();
}

void be_post_f(int nw, int N, int m, int kb, int kp, const int *S, const int *isl, cplx *G, long sG, const cplx *CT, long sCT, const cplx *RT,
               long sRT, const cplx *TC, long sTC, const cplx *BR, long sBR, const cplx *Gs, long sGs, int MB, cplx *Up, long sU, cplx *Wp,
               long sW, int KM) {
  const long t1 = (long)N * m, tot = t1 + (long)kb * m;
  Q->parallel_for(rng2(tot, nw), [=](sycl::nd_item<2> it) {
    const int w = it.get_global_id(0);
    for (long idx = it.get_global_id(1); idx < tot; idx += it.get_global_range(1)) {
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
  });
}

void be_block(int nw, const alfvxb::Args *args_d, int b1, int m, int nvb, int nth, int nw_, int nvn) {
  const size_t nsh = (size_t)((alfvxb::shared_bytes(m, nvb, nw_, nvn) + 15) / 16);
  if (m * m > alfvxb::KPT * nth) { fprintf(stderr, "m too large for nth\n"); exit(3); }
  Q->submit([&](sycl::handler &h) {
    sycl::local_accessor<cplx, 1> sh(sycl::range<1>(nsh), h);
    h.parallel_for(sycl::nd_range<1>(sycl::range<1>((size_t)nth * nw), sycl::range<1>(nth)), [=](sycl::nd_item<1> it) {
      alfvxb::Args a = args_d[it.get_group(0)];
      a.b = b1; a.m = m;
      auto sync = [&]() { sycl::group_barrier(it.get_group()); };
      alfvxb::block_body(a, sh.get_multi_ptr<sycl::access::decorated::no>().get(), nullptr, (int)it.get_local_id(0), nth, sync);
    });
  });
}

void be_gemm(int nb, int M, int Nn, int K, const cplx *A, int lda, long sA, const cplx *B, int ldb, long sB, double beta, cplx *C,
             int ldc, long sC) {
  using namespace oneapi::mkl;
  using Z = std::complex<double>;
  const Z al(1.0, 0.0), be(beta, 0.0);
  if (nb == 1)
    blas::column_major::gemm(*Q, transpose::nontrans, transpose::nontrans, M, Nn, K, al, (const Z *)A, lda, (const Z *)B, ldb, be,
                             (Z *)C, ldc);
  else
    blas::column_major::gemm_batch(*Q, transpose::nontrans, transpose::nontrans, M, Nn, K, al, (const Z *)A, lda, sA, (const Z *)B,
                                   ldb, sB, be, (Z *)C, ldc, sC, nb);
}

int main(int argc, char **argv) { return tvb::main_driver(argc, argv); }
