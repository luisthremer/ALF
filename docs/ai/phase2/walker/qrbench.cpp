// QR microbenchmark on one Max 1550 tile: oneMKL zgeqrf (hybrid host+device) single vs geqrf_batch, N x N complex<double>.
// build: icpx -fsycl -O2 qrbench.cpp -o qrbench -qmkl ; run: ZE_AFFINITY_MASK=0 ./qrbench 784
#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#include <complex>
#include <chrono>
#include <cstdio>
#include <vector>
#include <random>
namespace lp = oneapi::mkl::lapack;
using cd = std::complex<double>;
int run(int argc, char **argv);
int main(int argc, char **argv) {
  try { return run(argc, argv); } catch (sycl::exception &e) { std::printf("sycl exception: %s\n", e.what()); return 1; }
}
int run(int argc, char **argv) {
  int64_t n = argc > 1 ? atoll(argv[1]) : 784;
  sycl::queue q{sycl::gpu_selector_v, sycl::property::queue::in_order{}};
  std::printf("device %s\n", q.get_device().get_info<sycl::info::device::name>().c_str());
  const int maxb = 8;
  std::vector<cd> h((size_t)n * n);
  std::mt19937_64 g(1); std::normal_distribution<double> d;
  for (auto &x : h) x = cd(d(g), d(g));
  cd *A = sycl::malloc_device<cd>((size_t)n * n * maxb, q);
  cd *T = sycl::malloc_device<cd>((size_t)n * maxb, q);
  for (int b = 0; b < maxb; b++) q.memcpy(A + (size_t)b * n * n, h.data(), h.size() * sizeof(cd));
  q.wait();
  auto now = [] { return std::chrono::steady_clock::now(); };
  auto el = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
  // single
  int64_t ws = lp::geqrf_scratchpad_size<cd>(q, n, n, n);
  cd *W = sycl::malloc_device<cd>(ws * maxb, q);
  for (int rep = 0; rep < 4; rep++) {
    for (int b = 0; b < maxb; b++) q.memcpy(A + (size_t)b * n * n, h.data(), h.size() * sizeof(cd));
    q.wait();
    auto t0 = now();
    lp::geqrf(q, n, n, A, n, T, W, ws).wait_and_throw();
    if (rep) std::printf("geqrf single           %8.2f ms\n", 1e3 * el(t0, now()));
  }
  // 4 single back to back
  for (int rep = 0; rep < 2; rep++) {
    for (int b = 0; b < maxb; b++) q.memcpy(A + (size_t)b * n * n, h.data(), h.size() * sizeof(cd));
    q.wait();
    auto t0 = now();
    for (int b = 0; b < 4; b++) lp::geqrf(q, n, n, A + (size_t)b * n * n, n, T + (size_t)b * n, W + (size_t)b * ws, ws).wait_and_throw();
    if (rep) std::printf("geqrf 4 sequential     %8.2f ms\n", 1e3 * el(t0, now()));
  }
  // batched, strided
  for (int bs : {2, 4, 8}) {
    int64_t wsb = lp::geqrf_batch_scratchpad_size<cd>(q, n, n, n, n * n, n, bs);
    cd *Wb = sycl::malloc_device<cd>(wsb, q);
    for (int rep = 0; rep < 3; rep++) {
      for (int b = 0; b < maxb; b++) q.memcpy(A + (size_t)b * n * n, h.data(), h.size() * sizeof(cd));
      q.wait();
      auto t0 = now();
      try {
        lp::geqrf_batch(q, n, n, A, n, n * n, T, n, bs, Wb, wsb).wait_and_throw();
      } catch (std::exception &e) { std::printf("batch %d: exception %s\n", bs, e.what()); break; }
      if (rep) std::printf("geqrf_batch %d          %8.2f ms (scratch %ld)\n", bs, 1e3 * el(t0, now()), (long)wsb);
    }
    sycl::free(Wb, q);
  }
  return 0;
}
