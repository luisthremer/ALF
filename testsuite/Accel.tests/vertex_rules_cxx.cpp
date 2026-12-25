// C++ side of the test vertex_rules.F90: the rules as backends/shared/vertex_rules.h compiles them.
#include "../../Libraries/accelerate/backends/shared/vertex_rules.h"

// The two sequences of the rule file (RULE_RATIO_TOTAL, RULE_VISIT) as a C++ kernel includes them. No kernel does yet: the block
// from here to the end of the namespace moves into vertex_rules.h with the first one (#550).
#include <cstring>
#define RULE_LET(x, e) x = (e);
#define RULE_ABS(x) VX_FABS(x)
#define RULE_SQRT(x) VX_SQRT(x)
#define RULE_LOOP(k, first, last) for (int k = first; k <= last; ++k) {
#define RULE_END_LOOP }
#define RULE_IF(c) if (c) {
#define RULE_END_IF }
#define RULE_TRUE true
#define RULE_FALSE false
#define RULE_NAN(x) ((bits(x) & 0x7FFFFFFFFFFFFFFFull) > 0x7FF0000000000000ull)
#define RULE_FINITE(x) ((bits(x) & 0x7FF0000000000000ull) != 0x7FF0000000000000ull)
namespace alfrules {

VX_DEV static inline unsigned long long bits(double x) {
  unsigned long long b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

// from the product over the flavours to the ratio of the move: power n_sun, field factor, ratio of the earlier flips
VX_DEV static inline void ratio_total(int n_sun, double gama_new, double gama_old, double prev_re, double prev_im, double &rt_re,
                                      double &rt_im) {
  double fl_re, fl_im, t_re, t_im, q;
#define RULE_RATIO_TOTAL
#include "../../Libraries/common/vertex_rules.inc"
}

// the decision of one visit; phase_ok false: the accepted move left no unit phase, the host must stop the run (issue 526)
VX_DEV static inline void visit(double s0, double t0, double draw, double rt_re, double rt_im, double &ph_re, double &ph_im,
                                double &weight, bool &accept, bool &phase_ok) {
  double t_re, t_im, modulus, q;
#define RULE_VISIT
#include "../../Libraries/common/vertex_rules.inc"
}

}  // namespace alfrules

extern "C" {

void cxx_ratio(int n_fl, int n_sun, const double *det, const double *ex, double gama_new, double gama_old, const double *prev,
               double *rt) {
  rt[0] = 1.0;
  rt[1] = 0.0;
  for (int f = 0; f < n_fl; ++f) alfrules::ratio_flavour(det[2 * f], det[2 * f + 1], ex[2 * f], ex[2 * f + 1], rt[0], rt[1]);
  alfrules::ratio_power(n_sun, rt[0], rt[1]);
  alfrules::ratio_field(gama_new, gama_old, prev[0], prev[1], rt[0], rt[1]);
}

void cxx_decide(double s0, double t0, double draw, const double *rt, double *ph, double *weight, int *accept) {
  *weight = alfrules::weight(s0, t0, ph[0], ph[1], rt[0], rt[1]);
  *accept = alfrules::decide(*weight, draw) ? 1 : 0;
  if (*accept) alfrules::phase(rt[0], rt[1], ph[0], ph[1]);
}

void cxx_ratio_total(int n_sun, double gama_new, double gama_old, const double *prev, double *rt) {
  alfrules::ratio_total(n_sun, gama_new, gama_old, prev[0], prev[1], rt[0], rt[1]);
}

void cxx_visit(double s0, double t0, double draw, const double *rt, double *ph, double *weight, int *accept, int *phase_ok) {
  bool acc, ok;
  alfrules::visit(s0, t0, draw, rt[0], rt[1], ph[0], ph[1], *weight, acc, ok);
  *accept = acc ? 1 : 0;
  *phase_ok = ok ? 1 : 0;
}

void cxx_phase(const double *rt, double *ph) { alfrules::phase(rt[0], rt[1], ph[0], ph[1]); }

}  // extern "C"
