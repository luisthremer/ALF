#if 0
   Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

   The rules of a local update, written once (ADR 0018, luisthremer/ALF issue 407).

   This file is not a program unit. Fortran (vertex_rules_mod.F90) and C++ (backends/shared/vertex_rules.h) both include
   it, so a rule changed here changes in both languages. The including file

     1. defines the macros in its language: RULE_LET(x,e) assignment, RULE_ABS(x), RULE_SQRT(x),
        RULE_LOOP(q,first,last) and RULE_END_LOOP; for the power it may define RULE_POW(x_re,x_im,n), see below;
     2. declares the names a section uses, all real double precision (accept: logical, n_sun and q: integer);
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

   The modulus in RULE_PHASE is sqrt(R conj(R)), not abs(R): the bits of every run depend on it. R conj(R) underflows for abs(R)
   below about 1e-162 (the phase is then 0/0, NaN) and loses digits below about 1e-154; above about 1e154 it overflows. No run
   has reached this. A change needs the owner of the project: issue 526, part 2.
   Outside the two bounds the result is undefined, before Final_decide used this file and after, and it depends on the flags: the
   native complex division it had before is the method of Smith written out below only with strict flags; -ffast-math of gfortran
   (-fcx-limited-range) replaces it by the textbook formula. So production builds gave NaN above 1e154 where this file gives (0,0),
   and (0,0) or NaN just below 1e-154 where this file is still right. Final_decide stops a run whose phase has lost its modulus.

   Special values, as in Final_decide before it used this file: a NaN weight is a rejection; Re(phase) = 0 gives an infinite
   weight, an acceptance, or NaN, a rejection; a zero ratio is a rejection. A replay that forces the acceptance of a zero ratio, and
   an accepted infinite ratio, make the phase NaN.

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

#elif defined(RULE_RATIO_POWER)
#undef RULE_RATIO_POWER
#ifdef RULE_POW
  RULE_POW(rt_re, rt_im, n_sun)
#else
  RULE_LET(fl_re, rt_re)
  RULE_LET(fl_im, rt_im)
  RULE_LOOP(q, 2, n_sun)
  RULE_LET(t_re, rt_re*fl_re - rt_im*fl_im)
  RULE_LET(t_im, rt_re*fl_im + rt_im*fl_re)
  RULE_LET(rt_re, t_re)
  RULE_LET(rt_im, t_im)
  RULE_END_LOOP
#endif

#elif defined(RULE_RATIO_FIELD)
#undef RULE_RATIO_FIELD
  RULE_LET(t_re, rt_re*gama_new - rt_im*0.0)
  RULE_LET(t_im, rt_re*0.0 + rt_im*gama_new)
  RULE_LET(q, 0.0/gama_old)
  RULE_LET(fl_re, (t_re + t_im*q)/gama_old)
  RULE_LET(fl_im, (t_im - t_re*q)/gama_old)
  RULE_LET(rt_re, fl_re*prev_re - fl_im*prev_im)
  RULE_LET(rt_im, fl_re*prev_im + fl_im*prev_re)

#elif defined(RULE_WEIGHT)
#undef RULE_WEIGHT
  RULE_LET(t_re, ph_re*rt_re - ph_im*rt_im)
  RULE_LET(weight, s0*t0*RULE_ABS(t_re/ph_re))

#elif defined(RULE_DECIDE)
#undef RULE_DECIDE
#ifdef ALF_MUTATE_ACCEPT
  RULE_LET(accept, weight*1.25 > draw)
#else
  RULE_LET(accept, weight > draw)
#endif

#elif defined(RULE_PHASE)
#undef RULE_PHASE
  RULE_LET(t_re, ph_re*rt_re - ph_im*rt_im)
  RULE_LET(t_im, ph_im*rt_re + ph_re*rt_im)
  RULE_LET(modulus, RULE_SQRT(rt_re*rt_re + rt_im*rt_im))
  RULE_LET(q, (rt_im*rt_re - rt_re*rt_im)/modulus)
  RULE_LET(ph_re, (t_re + t_im*q)/modulus)
  RULE_LET(ph_im, (t_im - t_re*q)/modulus)

#else
#error "vertex_rules.inc: define the name of one section before the include"
#endif
