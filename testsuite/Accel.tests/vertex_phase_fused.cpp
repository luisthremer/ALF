// The new phase of RULE_VISIT (Libraries/common/vertex_rules.inc) under every way to contract a sum of products into a fused
// multiply-add (#550). A compiler may round either product of a*b + c*d, or both; which one it takes depends on the compiler and
// the device. Here the rule file is compiled for a number type that keeps a product unrounded until it is used, and the program
// chooses the contraction: none, the first product, the second. So any CPU shows what a device compiler may do.
// Demand: for |R| from 1e-300 to 1e300, every tenth R with one part smaller by up to ten decades, the phase is right to 1e-14
// (reference: R scaled first), the same for every contraction to that limit, and phase_ok is true. Control: the zero of the
// phase rule written as im*re - re*im must miss the limit.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

static int contraction = 0;  // 0 none, 1 first product, 2 second product

struct Num;
struct Prod { double a, b; };
struct Num {
  double v;
  Num() : v(0.0) {}
  Num(double x) : v(x) {}
  Num(const Prod &p) : v(p.a * p.b) {}
};
static Prod operator*(const Num &x, const Num &y) { return Prod{x.v, y.v}; }
static Num operator+(const Num &x, const Num &y) { return Num(x.v + y.v); }
static Num operator/(const Num &x, const Num &y) { return Num(x.v / y.v); }
static bool operator>(const Num &x, const Num &y) { return x.v > y.v; }
static bool operator<(const Num &x, const Num &y) { return x.v < y.v; }
static Num sum(const Prod &p, const Prod &q) {
  if (contraction == 1) return Num(std::fma(p.a, p.b, q.a * q.b));
  if (contraction == 2) return Num(std::fma(q.a, q.b, p.a * p.b));
  return Num(p.a * p.b + q.a * q.b);
}
static Num operator+(const Prod &p, const Prod &q) { return sum(p, q); }
static Num operator-(const Prod &p, const Prod &q) { return sum(p, Prod{-q.a, q.b}); }
static Num operator+(const Prod &p, const Num &y) {
  return contraction ? Num(std::fma(p.a, p.b, y.v)) : Num(p.a * p.b + y.v);
}
static Num operator+(const Num &x, const Prod &p) { return p + x; }
static Num operator-(const Num &x, const Prod &p) { return Prod{-p.a, p.b} + x; }

static unsigned long long bits(const Num &x) {
  unsigned long long b;
  std::memcpy(&b, &x.v, sizeof b);
  return b;
}

#define RULE_REAL Num
#define RULE_LET(x, e) x = (e);
#define RULE_ABS(x) Num(std::fabs(Num(x).v))
#define RULE_SQRT(x) Num(std::sqrt(Num(x).v))
#define RULE_IF(c) if (c) {
#define RULE_END_IF }
#define RULE_TRUE true
#define RULE_FALSE false
#define RULE_NAN(x) ((bits(x) & 0x7FFFFFFFFFFFFFFFull) > 0x7FF0000000000000ull)
#define RULE_FINITE(x) ((bits(x) & 0x7FF0000000000000ull) != 0x7FF0000000000000ull)

static bool visit(Num rt_re, Num rt_im, Num &ph_re, Num &ph_im) {
  Num t_re, t_im, modulus, q, weight, s0 = 1.0, t0 = 1.0, draw = -1.0;
  bool accept, phase_ok;
#define RULE_VISIT
#include "../../Libraries/common/vertex_rules.inc"
  return accept && phase_ok;
}

// the control: the phase rule as it stood before #550
static void phase_before(Num rt_re, Num rt_im, Num &ph_re, Num &ph_im) {
  Num t_re = ph_re * rt_re - ph_im * rt_im;
  Num t_im = ph_im * rt_re + ph_re * rt_im;
  Num modulus = std::sqrt(Num(rt_re * rt_re + rt_im * rt_im).v);
  Num q = (rt_im * rt_re - rt_re * rt_im) / modulus;
  ph_re = (t_re + t_im * q) / modulus;
  ph_im = (t_im - t_re * q) / modulus;
}

static double uniform() {
  static long long seed = 20261225;
  seed = seed * 16807 % 2147483647;
  return seed / 2147483647.0;
}

int main() {
  const double limit = 1e-14, two_pi = 2.0 * std::acos(-1.0);
  double worst[3] = {0, 0, 0}, worst_before[3] = {0, 0, 0};
  int lost = 0;
  std::printf("largest error of the phase; contraction: none, first product, second product | before #550\n");
  for (int low = -300; low < 300; low += 10) {
    double now[3] = {0, 0, 0}, before[3] = {0, 0, 0};
    const bool ordinary = low >= -140 && low < 150;  // the range of the old rule
    for (int i = 0; i < 4000; ++i) {
      const double a = two_pi * uniform(), b = two_pi * uniform(), r = std::pow(10.0, low + 10.0 * uniform());
      const double p = std::cos(a), q = std::sin(a), small = i % 10 ? 1.0 : std::pow(10.0, -10.0 * uniform());
      const double x = r * (i % 10 ? std::cos(b) : i % 20 ? 1.0 : small), y = r * (i % 10 ? std::sin(b) : i % 20 ? small : 1.0);
      const double s = std::max(std::fabs(x), std::fabs(y));
      const long double u = (long double)x / s, v = (long double)y / s, m = std::sqrt(u * u + v * v);
      const long double ref_re = (p * u - q * v) / m, ref_im = (p * v + q * u) / m;
      for (contraction = 0; contraction < 3; ++contraction) {
        Num re = p, im = q, re0 = p, im0 = q;
        if (!visit(x, y, re, im)) ++lost;
        now[contraction] = std::max(now[contraction], (double)std::hypot(re.v - ref_re, im.v - ref_im));
        if (!ordinary) continue;
        phase_before(x, y, re0, im0);
        before[contraction] = std::max(before[contraction], (double)std::hypot(re0.v - ref_re, im0.v - ref_im));
      }
    }
    std::printf("1e%-4d to 1e%-4d %8.1e %8.1e %8.1e |", low, low + 10, now[0], now[1], now[2]);
    if (ordinary) std::printf(" %8.1e %8.1e %8.1e", before[0], before[1], before[2]);
    std::printf("\n");
    for (int c = 0; c < 3; ++c) {
      worst[c] = std::max(worst[c], now[c]);
      worst_before[c] = std::max(worst_before[c], before[c]);
    }
  }
  const bool good = lost == 0 && worst[0] <= limit && worst[1] <= limit && worst[2] <= limit;
  const bool control = worst_before[0] <= limit && worst_before[1] > limit && worst_before[2] > limit;
  std::printf("phase_ok false in %d rows\ncontrol (the old zero misses the limit with a contraction): %s\n", lost, control ? "seen" : "NOT SEEN");
  std::printf("vertex-phase-fused: %s\n", good && control ? "OK" : "FAILED");
  return good && control ? 0 : 1;
}
