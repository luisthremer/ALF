#if 0
   Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.

   The rules of a local update, written once (ADR 0018, luisthremer/ALF issue 407).

   This file is not a program unit. Fortran (vertex_rules_mod.F90) and C++ (backends/shared/vertex_rules.h) both include
   it, so a rule changed here changes in both languages. The including file

     1. defines the macros in its language: RULE_LET(x,e) assignment, RULE_ABS(x), RULE_SQRT(x),
        RULE_LOOP(q,first,last) and RULE_END_LOOP;
     2. declares the names a section uses, all real double precision (accept: logical, n_sun and q: integer);
     3. defines the name of ONE section and includes this file, once per section. The section undefines its name.

   Complex numbers are written as pairs, x_re and x_im.

   section                  rule
   RULE_RATIO_FLAVOUR       R = R * det * ex             one flavour; start with R = 1
   RULE_RATIO_POWER         R = R ** n_sun               as a product, n_sun at least 1
   RULE_RATIO_FIELD         R = R * gama_new / gama_old * prev
   RULE_WEIGHT              weight = S0 * T0 * abs( Re(phase R) / Re(phase) )
   RULE_DECIDE              accept if weight is larger than the uniform number draw
   RULE_PHASE               phase = phase * R / sqrt(R conj(R)), after an accepted move

   The order of the operations is that of the complex Fortran expressions of Final_decide and Std_ratio (upgrade_mod):
   with strict floating-point flags the bits are the same (test vertex-rules). Two things follow. A real factor g counts as
   the complex number (g, 0), and a division is done by the method of Smith, q = Im / Re of the divisor. The terms with q or
   0.0 look superfluous; they keep the sign of a zero and the NaN of an overflow.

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

#if defined(RULE_RATIO_FLAVOUR)
#undef RULE_RATIO_FLAVOUR
  RULE_LET(fl_re, det_re*ex_re - det_im*ex_im)
  RULE_LET(fl_im, det_re*ex_im + det_im*ex_re)
  RULE_LET(t_re, rt_re*fl_re - rt_im*fl_im)
  RULE_LET(t_im, rt_re*fl_im + rt_im*fl_re)
  RULE_LET(rt_re, t_re)
  RULE_LET(rt_im, t_im)

#elif defined(RULE_RATIO_POWER)
#undef RULE_RATIO_POWER
  RULE_LET(fl_re, rt_re)
  RULE_LET(fl_im, rt_im)
  RULE_LOOP(q, 2, n_sun)
  RULE_LET(t_re, rt_re*fl_re - rt_im*fl_im)
  RULE_LET(t_im, rt_re*fl_im + rt_im*fl_re)
  RULE_LET(rt_re, t_re)
  RULE_LET(rt_im, t_im)
  RULE_END_LOOP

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
  RULE_LET(t_im, ph_re*rt_im + ph_im*rt_re)
  RULE_LET(modulus, RULE_SQRT(rt_re*rt_re + rt_im*rt_im))
  RULE_LET(q, (rt_im*rt_re - rt_re*rt_im)/modulus)
  RULE_LET(ph_re, (t_re + t_im*q)/modulus)
  RULE_LET(ph_im, (t_im - t_re*q)/modulus)

#else
#error "vertex_rules.inc: define the name of one section before the include"
#endif
