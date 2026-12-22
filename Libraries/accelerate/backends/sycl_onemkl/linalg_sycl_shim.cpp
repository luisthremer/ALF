// Copyright (C) 2026 The ALF project. GPL v3 or later (see linalg_mod.F90 for the full notice).
//
// SYCL shim of the oneMKL device backend of linalg_mod (GPU=intel, P2.4 step 2): oneMKL LAPACK (USM API) on the
// sycl::queue of the OpenMP offload runtime (handed over by linalg_onemkl_mod through OpenMP interop). Every call waits
// for its queue, so it is ordered with the synchronous OpenMP target regions and dispatched BLAS calls of the Fortran
// side, and its LAPACK info is known when it returns (no info slots). Return value: 0 = success, > 0 = the LAPACK info
// (e.g. a zero pivot of getrf), < 0 = an illegal argument (-i) or -1 for any other error (message on stderr).
// Ported from fork/gpu-port Libraries/Modules/alf_la_sycl_shim.cpp without its device QR, timing table and test hooks;
// getri is new (gpu-port inverted with getrf + getrs).
#include <sycl/sycl.hpp>
#include <oneapi/mkl/lapack.hpp>
#include <oneapi/mkl/blas.hpp>
#include <omp.h>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <stdexcept>

namespace {
using cd = std::complex<double>;
namespace lp = oneapi::mkl::lapack;

sycl::queue *g_q = nullptr;   // the queue of the OpenMP runtime (not owned)

oneapi::mkl::transpose tr(int t) {  // 0 = N, 1 = T, 2 = C
  return t == 0 ? oneapi::mkl::transpose::nontrans
                : (t == 1 ? oneapi::mkl::transpose::trans : oneapi::mkl::transpose::conjtrans);
}
oneapi::mkl::side sd(int s) { return s == 0 ? oneapi::mkl::side::left : oneapi::mkl::side::right; }

template <class F> int guarded(const char *what, F &&f) {
  try {
    if (!g_q) throw std::runtime_error("no queue (alfsh_init not called)");
    f();
    return 0;
  } catch (lp::exception &e) {
    if (e.info() <= 0)
      std::fprintf(stderr, "alfsh: %s: oneMKL LAPACK exception info=%lld: %s\n", what, (long long)e.info(), e.what());
    return e.info() != 0 ? (int)e.info() : -1;
  } catch (sycl::exception &e) {
    std::fprintf(stderr, "alfsh: %s: SYCL exception: %s\n", what, e.what());
    return -1;
  } catch (std::exception &e) {
    std::fprintf(stderr, "alfsh: %s: exception: %s\n", what, e.what());
    return -1;
  }
}
sycl::queue &Q() { return *g_q; }
// For a batched factorization, LAPACK info in the outer exception is the
// number of failures, not a pivot. Only a zero U diagonal is recoverable.
template <class F> void factor_batch(int n, int count, int *info, F &&submit) {
  try {
    submit().wait_and_throw();
  } catch (const lp::batch_error &e) {
    const auto &ids = e.ids();
    const auto &errors = e.exceptions();
    if (ids.empty() || errors.size() != ids.size() || e.info() != (int64_t)ids.size()) throw;
    for (size_t i = 0; i < ids.size(); ++i) {
      auto id = ids[i];
      if (!errors[i] || id < 0 || id >= count || info[id] != 0) throw;
      try {
        std::rethrow_exception(errors[i]);
      } catch (const lp::computation_error &failure) {
        if (failure.info() < 1 || failure.info() > n) throw;
        info[id] = static_cast<int>(failure.info());
      }
    }
  }
}
}  // namespace

extern "C" {

int alfsh_init(void *q) {
  g_q = static_cast<sycl::queue *>(q);
  return g_q ? 0 : -1;
}

void alfsh_finalize() { g_q = nullptr; }

// device name into buf; *is_l0 = 1 for a Level Zero GPU
int alfsh_device_info(char *buf, int n, int *is_l0) {
  return guarded("device_info", [&] {
    auto d = Q().get_device();
    std::snprintf(buf, (size_t)n, "%s", d.get_info<sycl::info::device::name>().c_str());
    *is_l0 = (d.get_backend() == sycl::backend::ext_oneapi_level_zero && d.is_gpu()) ? 1 : 0;
  });
}

// 1 host USM, 2 device USM of the queue's own device, 3 shared, 4 device USM of another device, 0 unknown, -1 error
int alfsh_ptr_kind(const void *p) {
  int r = -1;
  guarded("ptr_kind", [&] {
    switch (sycl::get_pointer_type(p, Q().get_context())) {
      case sycl::usm::alloc::host: r = 1; break;
      case sycl::usm::alloc::device:
        r = (sycl::get_pointer_device(p, Q().get_context()) == Q().get_device()) ? 2 : 4;
        break;
      case sycl::usm::alloc::shared: r = 3; break;
      default: r = 0;
    }
  });
  return r;
}

int alfsh_wait() {
  return guarded("wait", [&] { Q().wait_and_throw(); });
}

int alfsh_zgeqrf_ws(int64_t m, int64_t n, int64_t lda, int64_t *ws) {
  return guarded("geqrf_ws", [&] { *ws = lp::geqrf_scratchpad_size<cd>(Q(), m, n, lda); });
}
int alfsh_zgeqrf(int64_t m, int64_t n, void *a, int64_t lda, void *tau, void *work, int64_t lwork) {
  return guarded("geqrf", [&] {
    lp::geqrf(Q(), m, n, (cd *)a, lda, (cd *)tau, (cd *)work, lwork).wait_and_throw();
  });
}

int alfsh_zunmqr_ws(int side, int trans, int64_t m, int64_t n, int64_t k, int64_t lda, int64_t ldc, int64_t *ws) {
  return guarded("unmqr_ws", [&] { *ws = lp::unmqr_scratchpad_size<cd>(Q(), sd(side), tr(trans), m, n, k, lda, ldc); });
}
int alfsh_zunmqr(int side, int trans, int64_t m, int64_t n, int64_t k, void *a, int64_t lda, void *tau, void *c,
                 int64_t ldc, void *work, int64_t lwork) {
  return guarded("unmqr", [&] {
    lp::unmqr(Q(), sd(side), tr(trans), m, n, k, (cd *)a, lda, (cd *)tau, (cd *)c, ldc, (cd *)work, lwork)
        .wait_and_throw();
  });
}

int alfsh_zgetrf_ws(int64_t m, int64_t n, int64_t lda, int64_t *ws) {
  return guarded("getrf_ws", [&] { *ws = lp::getrf_scratchpad_size<cd>(Q(), m, n, lda); });
}
int alfsh_zgetrf(int64_t m, int64_t n, void *a, int64_t lda, int64_t *ipiv, void *work, int64_t lwork) {
  return guarded("getrf", [&] { lp::getrf(Q(), m, n, (cd *)a, lda, ipiv, (cd *)work, lwork).wait_and_throw(); });
}

int alfsh_zgetri_ws(int64_t n, int64_t lda, int64_t *ws) {
  return guarded("getri_ws", [&] { *ws = lp::getri_scratchpad_size<cd>(Q(), n, lda); });
}
int alfsh_zgetri(int64_t n, void *a, int64_t lda, int64_t *ipiv, void *work, int64_t lwork) {
  return guarded("getri", [&] { lp::getri(Q(), n, (cd *)a, lda, ipiv, (cd *)work, lwork).wait_and_throw(); });
}

// Use the very same device as the OpenMP interop queue, including its
// subdevice selection. Total memory alone is not a usable capacity bound.
int alfsh_free_bytes(int64_t *bytes) {
  return guarded("free_bytes", [&] {
    auto d = Q().get_device();
    if (!d.has(sycl::aspect::ext_intel_free_memory))
      throw std::runtime_error("device free memory unavailable (enable ZES_ENABLE_SYSMAN before launch)");
    auto available = d.get_info<sycl::ext::intel::info::device::free_memory>();
    if (available > d.get_info<sycl::info::device::global_mem_size>() || available > INT64_MAX)
      throw std::runtime_error("inconsistent free memory");
    *bytes = static_cast<int64_t>(available);
  });
}

// All operands are contiguous sections of a mapping. The first element can
// itself be inside a larger array. Reject partial or split mappings.
void *alfsh_span(const void *first, const void *last) {
  int device = omp_get_default_device();
  void *a = omp_get_mapped_ptr(first, device);
  void *b = omp_get_mapped_ptr(last, device);
  if (!a || !b || uintptr_t(b) - uintptr_t(a) != uintptr_t(last) - uintptr_t(first)) return nullptr;
  return a;
}

int alfsh_gemm_batch(int ta, int tb, int m, int n, int k, const cd *alpha, const cd *a, int lda, int64_t sa,
                     const cd *b, int ldb, int64_t sb, const cd *beta, cd *c, int ldc, int64_t sc, int count) {
  return guarded("gemm_batch", [&] {
    oneapi::mkl::blas::column_major::gemm_batch(Q(), tr(ta), tr(tb), m, n, k, *alpha, a, lda, sa, b, ldb, sb,
                                                *beta, c, ldc, sc, count).wait_and_throw();
  });
}

int alfsh_trsm_batch(int side, int trans, int n, const cd *a, int lda, int64_t sa, cd *b, int ldb,
                     int64_t sb, int count) {
  return guarded("trsm_batch", [&] {
    oneapi::mkl::blas::column_major::trsm_batch(Q(), sd(side), oneapi::mkl::uplo::upper, tr(trans),
                                                oneapi::mkl::diag::nonunit, n, n, cd(1), a, lda, sa,
                                                b, ldb, sb, count).wait_and_throw();
  });
}

// Each query takes the actual leading dimensions and strides. For QR, sc
// denotes the stride of tau. All sizes are in complex elements.
int alfsh_batch_ws(int op, int n, int lda, int64_t sa, int ldc, int64_t sc, int count, int64_t *ws) {
  return guarded("batch_ws", [&] {
    switch (op) {
      case 1: *ws = lp::geqrf_batch_scratchpad_size<cd>(Q(), n, n, lda, sa, sc, count); break;
      case 2: *ws = lp::getrf_batch_scratchpad_size<cd>(Q(), n, n, lda, sa, n, count); break;
      case 3: *ws = lp::getri_batch_scratchpad_size<cd>(Q(), n, lda, sa, n, ldc, sc, count); break;
      default: throw std::runtime_error("invalid factorization");
    }
    if (*ws < 0 || *ws > INT64_MAX / sizeof(cd)) throw std::runtime_error("invalid scratchpad size");
  });
}

int alfsh_geqrf_batch(int n, cd *a, int lda, int64_t sa, cd *tau, int64_t st, int count, cd *work, int64_t lwork) {
  return guarded("geqrf_batch", [&] {
    lp::geqrf_batch(Q(), n, n, a, lda, sa, tau, st, count, work, lwork).wait_and_throw();
  });
}

int alfsh_getrf_batch(int n, cd *a, int lda, int64_t sa, int64_t *piv, int count, cd *work, int64_t lwork, int *info) {
  return guarded("getrf_batch", [&] {
    factor_batch(n, count, info, [&] {
      return lp::getrf_batch(Q(), n, n, a, lda, sa, piv, n, count, work, lwork);
    });
  });
}

int alfsh_getri_batch(int n, cd *a, int lda, int64_t sa, const int64_t *piv, cd *c, int ldc, int64_t sc,
                      int count, cd *work, int64_t lwork, int *info) {
  return guarded("getri_batch", [&] {
    factor_batch(n, count, info, [&] {
      return lp::getri_batch(Q(), n, a, lda, sa, piv, n, c, ldc, sc, count, work, lwork);
    });
  });
}

}  // extern "C"
