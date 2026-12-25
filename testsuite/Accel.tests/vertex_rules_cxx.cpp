// C++ side of the test vertex_rules.F90: the rules as backends/shared/vertex_rules.h compiles them.
#include "../../Libraries/accelerate/backends/shared/vertex_rules.h"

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

void cxx_phase(const double *rt, double *ph) { alfrules::phase(rt[0], rt[1], ph[0], ph[1]); }

}  // extern "C"
