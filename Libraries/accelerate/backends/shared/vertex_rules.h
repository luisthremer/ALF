//  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
//
// The rules of a local update for the C++ kernels: ratio assembly, acceptance weight, decision, phase. The rules are in
// Libraries/common/vertex_rules.inc, which Fortran includes too (vertex_rules_mod): change a rule there, not here (ADR 0018).
// Plain doubles, no state, no library beyond fabs and sqrt. A kernel source sets VX_DEV, VX_FABS and VX_SQRT for its
// language before the include, as for alf_vxb_body.h; without them this is host C++.
#pragma once

#ifndef VX_DEV
#define VX_DEV
#endif
#if !defined(VX_FABS) || !defined(VX_SQRT)
#include <cmath>
#endif
#ifndef VX_FABS
#define VX_FABS std::fabs
#endif
#ifndef VX_SQRT
#define VX_SQRT std::sqrt
#endif

#define RULE_LET(x, e) x = (e);
#define RULE_ABS(x) VX_FABS(x)
#define RULE_SQRT(x) VX_SQRT(x)
#define RULE_LOOP(q, first, last) for (int q = first; q <= last; ++q) {
#define RULE_END_LOOP }

namespace alfrules {

// ratio *= det * ex, one flavour; start with (1,0)
VX_DEV static inline void ratio_flavour(double det_re, double det_im, double ex_re, double ex_im, double &rt_re, double &rt_im) {
  double fl_re, fl_im, t_re, t_im;
#define RULE_RATIO_FLAVOUR
#include "../../../common/vertex_rules.inc"
}

// ratio **= n_sun, n_sun >= 1
VX_DEV static inline void ratio_power(int n_sun, double &rt_re, double &rt_im) {
  double fl_re, fl_im, t_re, t_im;
#define RULE_RATIO_POWER
#include "../../../common/vertex_rules.inc"
}

// ratio *= gama_new / gama_old * prev; prev = (1,0) if the move has no earlier flips
VX_DEV static inline void ratio_field(double gama_new, double gama_old, double prev_re, double prev_im, double &rt_re,
                                      double &rt_im) {
  double fl_re, fl_im, t_re, t_im, q;
#define RULE_RATIO_FIELD
#include "../../../common/vertex_rules.inc"
}

// acceptance weight; s0, t0: ratio of the bare action weights and of the proposal probabilities
VX_DEV static inline double weight(double s0, double t0, double ph_re, double ph_im, double rt_re, double rt_im) {
  double t_re, weight;
#define RULE_WEIGHT
#include "../../../common/vertex_rules.inc"
  return weight;
}

// the decision
VX_DEV static inline bool decide(double weight, double draw) {
  bool accept;
#define RULE_DECIDE
#include "../../../common/vertex_rules.inc"
  return accept;
}

// phase after an accepted move
VX_DEV static inline void phase(double rt_re, double rt_im, double &ph_re, double &ph_im) {
  double t_re, t_im, modulus, q;
#define RULE_PHASE
#include "../../../common/vertex_rules.inc"
}

}  // namespace alfrules

#undef RULE_LET
#undef RULE_ABS
#undef RULE_SQRT
#undef RULE_LOOP
#undef RULE_END_LOOP
