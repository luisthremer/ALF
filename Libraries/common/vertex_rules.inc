#if 0
   Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

   The rules of a local update, written once (ADR 0018, luisthremer/ALF issue 407).

   This file is not a program unit. Fortran (vertex_rules_mod.F90) and C++ (backends/shared/vertex_rules.h) both include
   it, so a rule changed here changes in both languages. The including file

     1. defines the macros in its language: RULE_LET(x,e) assignment, RULE_ABS(x), RULE_SQRT(x),
        RULE_LOOP(k,first,last) and RULE_END_LOOP, RULE_IF(condition) and RULE_END_IF, RULE_TRUE, RULE_FALSE,
        RULE_NAN(x), true if x is NaN, and RULE_FINITE(x), true if x is neither NaN nor Inf, both read from the bits; for the
        power it may define RULE_POW(x_re,x_im,n), see below. RULE_TRUE, RULE_FALSE, RULE_NAN and
        RULE_FINITE are used by RULE_VISIT only. C++ may leave out RULE_IF and RULE_END_IF: they are defined below;
     2. declares the names a section uses, all real double precision (accept and phase_ok: logical, n_sun and the loop
        index k: integer). r_re and r_im of the phase are declared here for C++, as RULE_REAL (double by default);
     3. defines the name of ONE section and includes this file, once per section. The section undefines its name.

   Complex numbers are written as pairs, x_re and x_im.

   section                  rule
   RULE_RATIO_FLAVOUR       R = R * det * ex             one flavour; start with R = 1
   RULE_FLAVOUR_FACTOR      fl = det * ex                its first half, the ratio of one flavour
   RULE_RATIO_PRODUCT       R = R * fl                   its second half
   RULE_RATIO_POWER         R = R ** n_sun               n_sun at least 1
   RULE_RATIO_FIELD         R = R * gama_new / gama_old * prev
   RULE_WEIGHT              weight = S0 * T0 * abs( Re(phase R) / Re(phase) )
   RULE_DECIDE              accept if weight is larger than the uniform number draw
   RULE_PHASE               phase = phase * R / sqrt(R conj(R)), after an accepted move

   Whole sequences, the only place where the order of the rules is written:
   RULE_RATIO_TOTAL         from the product over the flavours to the ratio of the move: RULE_RATIO_POWER, RULE_RATIO_FIELD
   RULE_VISIT               the decision of one visit: RULE_WEIGHT, RULE_DECIDE; if accepted RULE_PHASE and the check of the
                            new phase. In: s0, t0, draw, the ratio rt, the phase ph. Out: weight, accept, phase_ok, new ph.

   phase_ok tells whether the move left a unit phase. Every valid phase has modulus 1, so after an accepted move it is false if
   the squared modulus of the new phase is NaN or Inf (by the bits: with -ffast-math or -Mfprelaxed a comparison with NaN may go
   either way), below 0.5 or above 2. A rejected move leaves the phase untouched and phase_ok true. The caller MUST act on
   false: the run cannot go on (issue 526). The CPU stops; a device returns the flag to the host, which stops.
   A replay replaces the draw. It needs the weight before that: take it from RULE_WEIGHT, then run RULE_VISIT with the new draw.

   The order of the operations is that of the complex Fortran expressions of Final_decide and Std_ratio (upgrade_mod):
   with strict floating-point flags the bits are the same (test vertex-rules). Two things follow. A real factor g counts as
   the complex number (g, 0), and a division is done by the method of Smith, q = Im / Re of the divisor. The terms with q or
   0.0 look superfluous; they keep the sign of a zero and the NaN of an overflow.

   The two halves of RULE_RATIO_FLAVOUR exist because Std_ratio lets the model fill in flavours it did not compute
   (weight_reconstruction) between them.

   The power. The rule is the power; how it is computed is numerics, and only RULE_POW decides that. Without RULE_POW it is the
   repeated product below: device kernels use it, since a device library need not have a complex power. The CPU default
   (Rule_ratio_power_host of vertex_rules_mod) defines RULE_POW as the Fortran R ** dble(N_SUN), because that gives the bits ALF
   has always given (ADR 0009). The two agree to 1e-14 relative (test vertex-rules).

   The modulus in RULE_PHASE is sqrt(R conj(R)), not abs(R): the bits of every run depend on it. R conj(R) alone overflows for
   abs(R) above about 1e154, and below about 1e-146 it underflows and loses digits: at 1e-154 the square of the larger part, up
   to 1e-146 that of a much smaller part, which a build without subnormal numbers takes as zero. So a ratio outside
   2e-146 ... 1.2e154 (2**-484 and 0.9375 * 2**512, for the sum of the absolute parts) is first multiplied by 2**576 or 2**-516.
   At 2**-484 a part whose square is below the smallest normal number, 2**-1022, is 2**-27 of the other or less, and its square
   is below half a unit in the last place of the sum: nothing is lost any more. A power of two
   changes no digit, and the phase does not depend on abs(R): the new phase is right for every finite ratio but zero (issues 526
   and 550). Inside the range nothing is multiplied and every bit is that of the plain formula. The scaled ratio is chosen in a
   branch, not by a factor 1: -ffast-math may move a factor out of the square and bring the overflow back. A compiler that
   flushes subnormal numbers to zero reads a part of R below 2.2e-308 as zero, before any rule.

   Special values, as in Final_decide before it used this file: a NaN weight is a rejection; Re(phase) = 0 gives an infinite
   weight, an acceptance, or NaN, a rejection; a zero ratio is a rejection. A replay that forces the acceptance of a zero ratio, and
   an accepted infinite ratio, make the phase NaN: they have no phase, and phase_ok is false. RULE_VISIT
   writes out the rejection of a NaN weight, by the bits: with -ffast-math a compiler may compute the same comparison twice, once
   for the value of accept and once for the branch on it, and answer differently for NaN. gfortran 16 did (issue 550): accept
   false, and the phase updated to NaN all the same.

   The term with q in RULE_PHASE. In the method of Smith q is Im / Re of the divisor sqrt(R conj(R)), and the imaginary part of
   R conj(R) is im*re - re*im = 0. Written as that difference it is not zero with fused multiply-add: one product is rounded, the
   other is not, and the difference is the rounding error of im*re, up to about 1e-16 abs(R)**2. Then q is about 1e-16 abs(R) and
   turns the phase by that angle: 1e-14 at abs(R) = 1e2, 1e-8 at 1e8, 8e-5 at 1e12 (measured on an MI210, pull request 549;
   issue 550). So the zero is written as 0.0*(im*re) + 0.0, which every rounding and every contraction leaves at +0. For an
   infinite or NaN ratio it is NaN, as the difference was.

   Do not tidy the order of the terms. In a*b + c*d a compiler with fused multiply-add rounds only one of the two products, and the
   order decides which. In the imaginary parts of the flavour ratio, of the product over the flavours and of the phase, im*re stands
   before re*im: with this order gfortran fuses the same product as in the native complex multiplication it replaced (measured on
   arm64 and with -march=x86-64-v3, pull request 539). The other order moved whole-run outputs by up to 6e-12 on such builds, more
   than the 1e-14 of ADR 0009. The product with prev has the other order: on arm64 that one matches. With strict flags the order does
   not matter, since an IEEE sum commutes. The power has no native counterpart.

   What every preprocessor takes, so please keep to it:
     - comments only between "if 0" and "endif", never behind a statement, and no apostrophe in them (a preprocessor reads
       it as an open string);
     - one macro call per line and nothing else on the line, no line continuation, no token pasting, no space before the
       opening bracket of a macro;
     - expressions with + - * / and brackets, no power, no integer division; no name that differs only by case;
     - constants that single precision holds exactly (0.0, 1.25): Fortran reads them as single precision;
     - at most 100 characters per line (Fortran allows 132 after the expansion).

   ALF_MUTATE_ACCEPT breaks the acceptance on purpose (weight times 1.25 in the comparison), to prove that a test sees a
   wrong rule. Only a test build may define it, together with ALF_RULE_TEST_BUILD.
#endif
#ifdef __cplusplus
#ifndef RULE_IF
#define RULE_IF(c) if (c) {
#define RULE_END_IF }
#endif
#ifndef RULE_REAL
#define RULE_REAL double
#endif
#endif
#if defined(ALF_MUTATE_ACCEPT) && !defined(ALF_RULE_TEST_BUILD)
#error "ALF_MUTATE_ACCEPT breaks the acceptance rule: test builds only"
#endif

#if defined(RULE_RATIO_FLAVOUR) || defined(RULE_FLAVOUR_FACTOR) || defined(RULE_RATIO_PRODUCT)
#ifndef RULE_RATIO_PRODUCT
  RULE_LET(fl_re, det_re*ex_re - det_im*ex_im)
  RULE_LET(fl_im, det_im*ex_re + det_re*ex_im)
#endif
#ifndef RULE_FLAVOUR_FACTOR
  RULE_LET(t_re, rt_re*fl_re - rt_im*fl_im)
  RULE_LET(t_im, rt_im*fl_re + rt_re*fl_im)
  RULE_LET(rt_re, t_re)
  RULE_LET(rt_im, t_im)
#endif
#undef RULE_RATIO_FLAVOUR
#undef RULE_FLAVOUR_FACTOR
#undef RULE_RATIO_PRODUCT

#elif defined(RULE_RATIO_POWER) || defined(RULE_RATIO_FIELD) || defined(RULE_RATIO_TOTAL)
#ifndef RULE_RATIO_FIELD
#ifdef RULE_POW
  RULE_POW(rt_re, rt_im, n_sun)
#else
  RULE_LET(fl_re, rt_re)
  RULE_LET(fl_im, rt_im)
  RULE_LOOP(k, 2, n_sun)
  RULE_LET(t_re, rt_re*fl_re - rt_im*fl_im)
  RULE_LET(t_im, rt_re*fl_im + rt_im*fl_re)
  RULE_LET(rt_re, t_re)
  RULE_LET(rt_im, t_im)
  RULE_END_LOOP
#endif
#endif
#ifndef RULE_RATIO_POWER
  RULE_LET(t_re, rt_re*gama_new - rt_im*0.0)
  RULE_LET(t_im, rt_re*0.0 + rt_im*gama_new)
  RULE_LET(q, 0.0/gama_old)
  RULE_LET(fl_re, (t_re + t_im*q)/gama_old)
  RULE_LET(fl_im, (t_im - t_re*q)/gama_old)
  RULE_LET(rt_re, fl_re*prev_re - fl_im*prev_im)
  RULE_LET(rt_im, fl_re*prev_im + fl_im*prev_re)
#endif
#undef RULE_RATIO_POWER
#undef RULE_RATIO_FIELD
#undef RULE_RATIO_TOTAL

#elif defined(RULE_VISIT) || defined(RULE_WEIGHT) || defined(RULE_DECIDE) || defined(RULE_PHASE)
#if defined(RULE_VISIT) || defined(RULE_WEIGHT)
  RULE_LET(t_re, ph_re*rt_re - ph_im*rt_im)
  RULE_LET(weight, s0*t0*RULE_ABS(t_re/ph_re))
#endif
#if defined(RULE_VISIT) || defined(RULE_DECIDE)
#ifdef ALF_MUTATE_ACCEPT
  RULE_LET(accept, weight*1.25 > draw)
#else
  RULE_LET(accept, weight > draw)
#endif
#endif
#ifdef RULE_VISIT
  RULE_IF(RULE_NAN(weight))
  RULE_LET(accept, RULE_FALSE)
  RULE_END_IF
  RULE_LET(phase_ok, RULE_TRUE)
  RULE_IF(accept)
#endif
#if defined(RULE_VISIT) || defined(RULE_PHASE)
#ifdef __cplusplus
  RULE_REAL r_re, r_im;
#endif
  RULE_LET(r_re, rt_re)
  RULE_LET(r_im, rt_im)
  RULE_LET(q, 18446744073709551616.0)
  RULE_LET(q, q*q)
  RULE_LET(q, q*q)
  RULE_LET(q, q*q)
  RULE_LET(modulus, RULE_ABS(rt_re) + RULE_ABS(rt_im))
  RULE_IF(modulus > 0.9375*q)
  RULE_LET(r_re, (rt_re/q)/16.0)
  RULE_LET(r_im, (rt_im/q)/16.0)
  RULE_END_IF
  RULE_IF(modulus < 268435456.0/q)
  RULE_LET(r_re, (rt_re*q)*18446744073709551616.0)
  RULE_LET(r_im, (rt_im*q)*18446744073709551616.0)
  RULE_END_IF
  RULE_LET(t_re, ph_re*r_re - ph_im*r_im)
  RULE_LET(t_im, ph_im*r_re + ph_re*r_im)
  RULE_LET(modulus, RULE_SQRT(r_re*r_re + r_im*r_im))
  RULE_LET(q, (0.0*(r_im*r_re) + 0.0)/modulus)
  RULE_LET(ph_re, (t_re + t_im*q)/modulus)
  RULE_LET(ph_im, (t_im - t_re*q)/modulus)
#endif
#ifdef RULE_VISIT
  RULE_LET(t_re, ph_re*ph_re + ph_im*ph_im)
  RULE_LET(phase_ok, RULE_FINITE(t_re))
  RULE_IF(t_re < 0.5)
  RULE_LET(phase_ok, RULE_FALSE)
  RULE_END_IF
  RULE_IF(t_re > 2.0)
  RULE_LET(phase_ok, RULE_FALSE)
  RULE_END_IF
  RULE_END_IF
#endif
#undef RULE_VISIT
#undef RULE_WEIGHT
#undef RULE_DECIDE
#undef RULE_PHASE

#else
#error "vertex_rules.inc: define the name of one section before the include"
#endif
