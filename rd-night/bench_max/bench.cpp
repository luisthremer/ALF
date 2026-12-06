// Machine constants on one Max 1550 tile: launch delay, ZGEMM, geqrf/ungqr (SYCL + oneMKL, double complex).
#include <sycl/sycl.hpp>
#include <oneapi/mkl.hpp>
#include <complex>
#include <vector>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <cstdio>
using namespace std;
using cd = complex<double>;
using clk = chrono::steady_clock;
static double now() { return chrono::duration<double>(clk::now().time_since_epoch()).count(); }
static double cpu() { return (double)clock() / CLOCKS_PER_SEC; }
struct St { double med, mn, mx; };
template <class F> St rep5(F f) {   // f returns seconds per op; 1 warmup + 5
  f(); vector<double> v;
  for (int i = 0; i < 5; i++) v.push_back(f());
  sort(v.begin(), v.end()); return {v[2], v[0], v[4]};
}
static int real_main(int argc);
int main(int argc, char**) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  try { return real_main(argc); }
  catch (sycl::exception& e) { printf("SYCL EXC: %s code %d\n", e.what(), e.code().value()); return 1; }
  catch (std::exception& e) { printf("EXC: %s\n", e.what()); return 1; }
}
static int real_main(int argc) {
  bool only = argc > 1;   // any arg: only geqrf N=784 (for verbose logs)
  sycl::queue q{sycl::gpu_selector_v, sycl::property::queue::in_order{}};
  printf("NGPU_visible %zu\n", sycl::device::get_devices(sycl::info::device_type::gpu).size());
  printf("DEVICE %s\n", q.get_device().get_info<sycl::info::device::name>().c_str());
  printf("DRIVER %s\n", q.get_device().get_info<sycl::info::device::driver_version>().c_str());
  if (!only) {
  // M1
  const int NL = 10000;
  auto s = rep5([&] { double t = now(); for (int i = 0; i < NL; i++) q.single_task([]{}); q.wait(); return (now() - t) / NL; });
  printf("M1a launch(10k submits, one wait) us: med %.2f min %.2f max %.2f\n", s.med*1e6, s.mn*1e6, s.mx*1e6);
  s = rep5([&] { double t = now(); for (int i = 0; i < NL; i++) { q.single_task([]{}); q.wait(); } return (now() - t) / NL; });
  printf("M1b launch+sync us: med %.2f min %.2f max %.2f\n", s.med*1e6, s.mn*1e6, s.mx*1e6);
  // M2
  auto gemm = [&](int M, int N, int K, const char* tag) {
    cd *A = sycl::malloc_device<cd>((size_t)M*K, q), *B = sycl::malloc_device<cd>((size_t)K*N, q), *C = sycl::malloc_device<cd>((size_t)M*N, q);
    q.fill(A, cd(0.01, 0.02), (size_t)M*K); q.fill(B, cd(0.02, 0.01), (size_t)K*N); q.fill(C, cd(0), (size_t)M*N); q.wait();
    double fl = 8.0*M*N*K; int in = (int)max(1.0, min(200.0, 2e11 / fl));
    auto r = rep5([&] {
      double t = now();
      for (int i = 0; i < in; i++) oneapi::mkl::blas::column_major::gemm(q, oneapi::mkl::transpose::nontrans, oneapi::mkl::transpose::nontrans, M, N, K, cd(1), A, M, B, K, cd(0), C, M);
      q.wait(); return (now() - t) / in; });
    printf("M2 %s M=%d N=%d K=%d TF/s: med %.2f min %.2f max %.2f (t_med %.1f us)\n", tag, M, N, K, fl/r.med/1e12, fl/r.mx/1e12, fl/r.mn/1e12, r.med*1e6);
    sycl::free(A, q); sycl::free(B, q); sycl::free(C, q);
  };
  for (int n : {64,128,256,384,576,784,1024,1600,2304}) gemm(n, n, n, "sq");
  for (int n : {576,1152,2304}) for (int k : {8,16,32,48,64,128}) gemm(n, n, k, "rankk");
  }
  // M3
  vector<int> ns = only ? vector<int>{784} : vector<int>{256,576,784,1024,1600,2304};
  for (int n : ns) {
    cd *A = sycl::malloc_device<cd>((size_t)n*n, q), *tau = sycl::malloc_device<cd>(n, q);
    vector<cd> h((size_t)n*n); srand(1); for (auto& x : h) x = cd(rand()/(double)RAND_MAX - .5, rand()/(double)RAND_MAX - .5);
    cd* A0 = sycl::malloc_device<cd>((size_t)n*n, q); q.memcpy(A0, h.data(), h.size()*sizeof(cd)).wait();
    int64_t ws = oneapi::mkl::lapack::geqrf_scratchpad_size<cd>(q, n, n, n);
    int64_t ws2 = oneapi::mkl::lapack::ungqr_scratchpad_size<cd>(q, n, n, n, n);
    cd *W = sycl::malloc_device<cd>(max(ws, ws2), q);
    double c0 = cpu(), w0 = now(); int cnt = 0;
    auto r = rep5([&] { q.memcpy(A, A0, h.size()*sizeof(cd)).wait(); double t = now(); oneapi::mkl::lapack::geqrf(q, n, n, A, n, tau, W, ws).wait(); cnt++; return now() - t; });
    double cr = (cpu() - c0) / (now() - w0);
    double fl = 16.0/3*n*(double)n*n;   // as specified (real-flop count)
    printf("M3 geqrf N=%d TF/s(16/3N^3): med %.3f (t_med %.2f ms, min %.2f max %.2f) [process cpu/wall incl. memcpy: %.2f]\n", n, fl/r.med/1e12, r.med*1e3, r.mn*1e3, r.mx*1e3, cr);
    printf("M3 geqrf N=%d TF/s(complex 4x: 64/3N^3): med %.3f\n", n, 4*fl/r.med/1e12);
    auto r2 = rep5([&] { q.memcpy(A, A0, h.size()*sizeof(cd)).wait(); oneapi::mkl::lapack::geqrf(q, n, n, A, n, tau, W, ws).wait();
        double t = now(); oneapi::mkl::lapack::ungqr(q, n, n, n, A, n, tau, W, ws2).wait(); return now() - t; });
    printf("M3 ungqr N=%d time ms: med %.2f (min %.2f max %.2f)\n", n, r2.med*1e3, r2.mn*1e3, r2.mx*1e3);
    sycl::free(A, q); sycl::free(A0, q); sycl::free(tau, q); sycl::free(W, q);
  }
  return 0;
}
