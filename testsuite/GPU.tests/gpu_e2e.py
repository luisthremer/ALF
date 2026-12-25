#!/usr/bin/env python3
"""End-to-end check of the GPU build (P2.4 steps 1b, 1c, 1d, 1e): Hubbard 4x4, same seeds, for each case

  active    ALF.out of the GPU build, GPU path active (device wraps, local updates and stabilisation; ALF_GPU_SELFTEST=1
            additionally runs the mirror self-test at start-up)
  disabled  the same binary with gpu_disable = .true. in the acceleration file (CPU path, mirror not built)
  none      optional (--ref-exe): ALF.out of a GPU=none build (must be byte-identical to 'disabled': CPU path unchanged)

Requirements per case: the info file of the active run says "ACTIVE (mirror, wraps and updates on the device path)" (cases that
must stay inactive: an INACTIVE line with the expected reason, and then every output file byte-identical to 'disabled');
confout_0 byte-identical to 'disabled' (the Markov chain is the CPU one for these short runs); every other output file equal to
'disabled' to tolerance_rule() (P2.4 step 3, one rule for every case, |x - y| / max(1, |y|)):
  tol = max(1e-11, 100 x Precision Green mean of the 'disabled' run, 30 x null)
null = largest scaled difference between two CPU-only runs of the same case (the 'disabled' run and one more with Nwrap halved: another
stabilisation grid, same seeds), i.e. the round-off floor of the case itself.  The 1e-11 is the round-off of the device kernels (e.g. FMA).
Since step 1d the device decomposition (ZGEQRF + ZUNMQR, column-norm pre-pivot) differs from the CPU one (ZGEQP3,
ZUNGQR) in the last bits of G at every stabilisation point, and the wrap instability amplifies that by the factor that also makes the
Precision Green line of the info file (mean deviation of the wrapped from the recomputed G) non-zero: 6e-11 for the Mz-Hubbard run
below (observable differences 1e-10 .. 1e-9), 1e-14 for the SU(2) runs (differences 1e-14).  The criterion ties the tolerance to that
noise floor of the run itself.  (The Precision Green means of 'active' and 'disabled' are printed: with Nwrap >= 25, where the
wrap is unstable, the device wraps and updates of step 1c give a mean 4 - 6x that of the CPU, already without the device stabilisation.)
Rule and the 396-case campaign behind it: docs/gpu-tolerance-rule.md.
Negative control (ALF_GPU_FAULT=upd, a deliberately wrong device
update): the observables must then differ by more than the tolerance rule's tol of the case (null run included), i.e. the rule rejects it.
Step 1e (device observables and tau pass): every "ok" case also needs the info lines "GPU observables (step 1e): DEVICE" and
"GPU tau pass (step 1e): ACTIVE" (Ltau = 1; "OFF, reason: Ltau /= 1" otherwise) and the counter "on-demand G copies ... D->H 0" (no host
reader of G is left); the tau files (Green_tau, ...) are compared like all other files.  NOOBS_CASES are run a third time with
ALF_GPU_NOOBS=1 (host observables, host TAU_M; same binary, same device chain): equal-time and scalar files must agree with 'active' to
TOL_OBS = 1e-13 (summation order only), tau files to the tolerance of the case, and the info of that run must say
"HOST, reason: ALF_GPU_NOOBS=1" and show a D->H count > 0.  Faults ALF_GPU_FAULT=obs and ALF_GPU_FAULT_TAU = prop, blocks must be seen.
Step 1f (CGR phase from the tracked det(U), speedup S1): PHASE_CASES are run three more times, with the source of the CGR phase named in the
acceleration file (cgr_phase = tracked or lu; both = cgr_phase_check of the debug namelist), so the checks do not depend on the default of the build:
tracked against LU: confout byte-identical and every other file equal to TOL_PH (the phases differ at rounding level); check mode (2):
every file byte-identical to the tracked run (the tracked phase is the one used), the info file reports the number of CGR calls compared
and max |phase(tracked) - phase(LU)|, which must be below 1e-8 (the run aborts above that); tracked against 'disabled' like 'active'.
Fault ALF_GPU_FAULT_STAB=det in check mode must stop the run.
Cases: Mz-Hubbard (N_FL = 2) standard / delayed / submatrix with N_delay = 4, Ltau = 0, SU(2) Hubbard (Mz = .F., N_FL = 1) standard /
delayed, small, odd and large Nwrap (2, 7, 25, 50 of Ltrot = 50), timed N_delay = -1 (refused; 2 sweeps, so the candidates cycle by slice
index and the timing never decides: the two runs take the same N_delay at every slice and stay byte-identical, KNOWN_ISSUES CT2).  The run of the build is Ltau = 1
(time-displaced Green function: udvst exported to the host TAU_M) unless the case sets Ltau = 0.  .h5 files are compared with h5diff
if it is on the PATH, otherwise skipped with a note."""
import argparse, filecmp, glob, os, re, shutil, subprocess, sys

TOL = 1.0e-11          # round-off of the device kernels: |x - y| / max(1, |y|) over all numbers of an output file
PG_FACTOR = 100.0      # tolerance rule: x Precision Green mean of the CPU run
NULL_FACTOR = 30.0     # tolerance rule: x null (CPU-only pair of the same case, Nwrap halved)
TOL_OBS = 1.0e-13      # device against host observables of the same chain: summation order only
PREC_RATIO = 2.0       # "prec" cases: Precision Green mean of the device path at most this multiple of the CPU path's (KNOWN_ISSUES G10)
TOL_PH = 1.0e-13       # tracked against LU phase of the CGR (same binary): the phases differ at rounding level (1e-15), observables by 1e-13
PH_ABORT = 1.0e-8      # check mode limit
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][-+]?\d+)?")
NUM_WS = re.compile(r"\s*" + NUM.pattern)      # a number with its leading blanks (a minus sign takes the place of a blank)
ACTIVE_TEXT = "ACTIVE (mirror; wraps, updates and stabilisation on the device path)"

# label, edits of the parameter file, env of the active run, expectation ("ok", "okh", "hostobs", "inactive:<text>", "fault" or "abort");
# "okh" = "ok" for models whose observables and tau pass stay on the host (no step-1e line checks);
# "hostobs" = "okh" plus the checks of a Calc_Fl run (update path ACTIVE, observables HOST, tau pass OFF for reconstruction);
# "prec" = "okh" lines, confout byte-identical and Precision Green mean active / disabled <= PREC_RATIO; the other files are compared
# and printed but do not decide (at this size the 100 x Precision Green rule is below the round-off of the run, KNOWN_ISSUES G7)
KONDO = {"ham_name": '"Kondo"', "Model": '"Kondo"', "Lattice_type": '"Bilayer_square"', "ham_Uf": "1.d0"}
TV = {"ham_name": '"tV"', "Model": '"tV"', "N_SUN": "1", "ham_V": "-1.d0", "ham_T2": "0.d0", "ham_Tperp": "0.d0", "Beta": "2.d0", "Ltau": "0"}
SP = {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"', "L1": "6", "L2": "6", "Beta": "2.d0", "ham_U": "1.5d0", "ham_Lambda": "0.1d0",
      "ham_omega0": "0.5d0", "N_SUN": "2", "N_FL": "1"}
PV = '"Hubbard_Plain_Vanilla"'
PROJ = {"Projector": ".T.", "Theta": "2.d0", "Beta": "2.d0"}
GT_RANGE = {"Global_tau_moves": ".T.", "N_Global_tau": "3", "Nt_sequential_start": "3", "Nt_sequential_end": "12"}
Z2 = {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"', "Beta": "2.d0", "Ltau": "0", "Global_tau_moves": ".T."}
CASES = [
    ("mz-standard", {}, {"ALF_GPU_SELFTEST": "1"}, "ok"),
    ("mz-delayed-N4", {"Sequential_scheme": '"delayed"', "N_delay": "4"}, {}, "ok"),
    ("mz-submatrix-N4", {"Sequential_scheme": '"submatrix"', "N_delay": "4"}, {}, "ok"),
    ("su2-standard", {"Mz": ".F."}, {}, "ok"),
    ("su2-delayed-N4", {"Mz": ".F.", "Sequential_scheme": '"delayed"', "N_delay": "4"}, {}, "ok"),
    ("mz-ltau0", {"Ltau": "0"}, {}, "ok"),
    # gpu_meas_symm_fact (#57): Symm of the device measurement by the group kernels (equal time, and the tau pass with Ltau = 1)
    ("mz-msf", {}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("mz-ltau0-msf", {"Ltau": "0"}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("su2-msf", {"Mz": ".F."}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("mz-checkerboard-F-msf", {"Checkerboard": ".F."}, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "ok"),
    ("su2-nwrap2", {"Mz": ".F.", "Nwrap": "2"}, {}, "ok"),
    ("su2-nwrap7", {"Mz": ".F.", "Nwrap": "7"}, {}, "ok"),
    ("su2-nwrap25", {"Mz": ".F.", "Nwrap": "25"}, {}, "ok"),
    ("su2-nwrap50", {"Mz": ".F.", "Nwrap": "50"}, {}, "ok"),
    # experimental decompose gpu_stab_bgs (BCGS2 + CholeskyQR2 panels, Householder retry): the default panel width (one panel at
    # N = 16) and narrow panels (several panels, a short last one); check mode compares the tracked det(U) with the LU phase at every CGR
    ("mz-bgs", {}, {"ALF_GPU_STAB_BGS": "1"}, "ok"),
    ("mz-bgs-nb4", {}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("mz-submatrix-N4-bgs-nb5", {"Sequential_scheme": '"submatrix"', "N_delay": "4"}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    ("su2-bgs-nb5", {"Mz": ".F."}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    ("su2-nwrap7-bgs-nb4", {"Mz": ".F.", "Nwrap": "7"}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("su2-nwrap25-bgs-nb4", {"Mz": ".F.", "Nwrap": "25"}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("mz-bgs-nb4-check", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_CGR_LU": "2", "ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("su2-bgs-nb5-check", {"Mz": ".F."}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_CGR_LU": "2", "ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    # gpu_stab_bgs_cgr (the same QR for the matrix T of the CGR, Q applied by ZGEMM), alone and with gpu_stab_bgs; check mode also
    # compares det(Q) by LU with the LU of T at every CGR
    ("mz-bgscgr", {}, {"ALF_GPU_STAB_BGS_CGR": "1"}, "ok"),
    ("mz-submatrix-N4-bgscgr-nb5", {"Sequential_scheme": '"submatrix"', "N_delay": "4"}, {"ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    ("su2-bgsboth-nb5", {"Mz": ".F."}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    ("su2-nwrap25-bgsboth-nb4", {"Mz": ".F.", "Nwrap": "25"}, {"ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("mz-bgsboth-nb4-check", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_CGR_LU": "2", "ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("su2-bgscgr-nb5-check", {"Mz": ".F."}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_CGR_LU": "2", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    # forced Householder retry (#55): the guard rejects every Q of both kinds (debug fault gpu_fault_stab = reject); RETRY_CASES below
    ("mz-bgsboth-nb4-retry", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_STAB": "reject", "ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "4"}, "ok"),
    ("su2-bgsboth-nb5-retry", {"Mz": ".F."}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_STAB": "reject", "ALF_GPU_STAB_BGS": "1", "ALF_GPU_STAB_BGS_CGR": "1", "ALF_GPU_STAB_BGS_NB": "5"}, "ok"),
    # step 1e: measurement at every slice (LOBS 1..Ltrot = 50), pinning field (local observable on the device), bilayer lattice with
    # U /= U2 (interaction energy weights, H7), Symm and Checkerboard off
    ("mz-lobs-all", {"LOBS_ST": "1", "LOBS_EN": "50"}, {}, "ok"),
    ("su2-lobs-all", {"Mz": ".F.", "LOBS_ST": "1", "LOBS_EN": "50"}, {}, "ok"),
    ("mz-h0", {"ham_h0": "1.d0"}, {}, "ok"),
    ("mz-bilayer-honeycomb", {"Lattice_type": '"Bilayer_honeycomb"', "L1": "2", "L2": "2", "ham_U2": "2.d0"}, {}, "ok"),
    ("su2-symm-F", {"Mz": ".F.", "Symm": ".F."}, {}, "ok"),
    ("mz-checkerboard-F", {"Checkerboard": ".F."}, {}, "ok"),
    # CT2 (#112): the timed choice (end of sweep 3) depends on wall time, so two runs of 12 sweeps could pick other N_delay and differ at
    # round-off (23 of 64 runs under 8 parallel instances); NSweep = 1 x NBin = 2 = 2 sweeps: no decision (checked), the run is deterministic
    ("timed-N-1", {"Sequential_scheme": '"delayed"', "N_delay": "-1", "NSweep": "1"}, {}, "inactive:N_delay = -1"),
    ("fault-upd", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}, "fault"),
    # G6: the same fault must also hit the delayed and submatrix updates (rank-1 and, for Kondo, rank-r accepts)
    ("fault-upd-delayed", {"Sequential_scheme": '"delayed"', "N_delay": "4"}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}, "fault"),
    ("fault-upd-submatrix", {"Sequential_scheme": '"submatrix"', "N_delay": "4"}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}, "fault"),
    ("fault-upd-kondo-standard", dict(KONDO), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}, "fault"),   # the rank-r accept of the standard scheme
    ("fault-upd-kondo-delayed", dict(KONDO, Sequential_scheme='"delayed"', N_delay="4"), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd"}, "fault"),
    # a wrong pivot permutation of the device decomposition (ALF_GPU_FAULT_STAB=perm) makes G wrong at the first stabilisation: the run
    # must stop with an error (expectation "abort": the active run exits with a non-zero return code)
    ("fault-obs", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "obs"}, "fault"),
    ("fault-tau-prop", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_TAU": "prop"}, "fault"),
    ("fault-tau-blocks", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_TAU": "blocks"}, "fault"),
    ("fault-stab-perm", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_STAB": "perm"}, "abort"),
    # a flipped sign of the tracked det(U) phase must be stopped by the check mode (compares with the LU phase)
    ("fault-stab-det", {}, {"ALF_GPU_DEBUG": "1", "ALF_GPU_CGR_LU": "2", "ALF_GPU_FAULT_STAB": "det"}, "abort"),
    # P2.6.1: non-diagonal (Kondo, tV), rank-2 and type-4 (Spin_Peierls) vertices on the device path, standard / delayed (rank-r
    # delayed path) / submatrix; the self-tests ALF_GPU_SELFTEST=2 (device wrap kernels against Operator_mod) on two of them
    ("kondo-standard", KONDO, {"ALF_GPU_SELFTEST": "2"}, "ok"),
    ("kondo-delayed-N4", dict(KONDO, Sequential_scheme='"delayed"', N_delay="4"), {}, "ok"),
    ("kondo-submatrix-N4", dict(KONDO, Sequential_scheme='"submatrix"', N_delay="4"), {}, "ok"),
    # P2.6.2: Sequential_scheme = "auto" on the device path: Hubbard (diagonal vertices) -> submatrix, Kondo (non-diagonal) -> standard;
    # same configuration as the explicit scheme (AUTO_REF below)
    ("mz-auto-N4", {"Sequential_scheme": '"auto"', "N_delay": "4"}, {}, "ok"),
    ("kondo-auto", dict(KONDO, Sequential_scheme='"auto"'), {}, "ok"),
    # P2.11: auto on the device = vertex blocks (whole vertex update on the device, delayed rank-k update per block); blocks of
    # 8 sites (ALF_GPU_VXB_M) so that one slice needs several blocks and flushes
    ("kondo-vxb-m8", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("kondo-auto-vxb0", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB": "0"}, "okh"),   # old device path
    ("tV-auto", dict(TV, Sequential_scheme='"auto"'), {}, "okh"),
    ("tV-vxb-m8", dict(TV, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("fault-obs-kondo", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "obs"}, "fault"),   # P2.11 device Kondo observables
    ("fault-upd-kondo-vxb", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd", "ALF_GPU_VXB_M": "8"}, "fault"),
    # P2.13: the native block kernel (every backend wraps it: host reference, CUDA, SYCL, HIP); ticket #23: the OpenMP copy is gone,
    # gpu_vxb_nat = 0 switches the vertex blocks off (the standard device path)
    ("kondo-vxb-nat", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("tV-vxb-nat", dict(TV, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    # gpu_vxb_host (#56): for the models it names, the vertex chain of every block on one host core, same kernel body; strict
    # coverage on: the chain is host-assisted (ADR 0011), so the run must not stop; same decisions as the device chain (rounding-level
    # change of G). tV-vxb-unlisted: the list names another model, so the chain stays on the device
    ("kondo-vxb-host", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_HOST": '"tV, Kondo"', "ALF_GPU_VXB_NAT": "1",
                                                                 "ALF_GPU_VXB_M": "8", "ALF_COVERAGE_STRICT": "1"}, "okh"),
    ("tV-vxb-host", dict(TV, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_HOST": '"tv"', "ALF_GPU_VXB_NAT": "1",
                                                           "ALF_GPU_VXB_M": "8", "ALF_COVERAGE_STRICT": "1"}, "okh"),
    ("tV-vxb-unlisted", dict(TV, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_HOST": '"Kondo"', "ALF_GPU_VXB_NAT": "1",
                                                               "ALF_GPU_VXB_M": "8", "ALF_COVERAGE_STRICT": "1"}, "okh"),
    ("kondo-vxb-off", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_NAT": "0", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("fault-upd-kondo-nat", dict(KONDO, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "fault"),
    # ADR 0010: Spin_Peierls declares its bare action slice-local and takes the vertex blocks; Z2_Matter does not (the dispatcher
    # says why and keeps the per-vertex device update)
    ("sp-vxb-nat", dict(SP, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("fault-upd-sp-nat", dict(SP, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "upd", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "fault"),
    ("z2-auto-nat", dict(Z2, Sequential_scheme='"auto"'), {"ALF_GPU_DEBUG": "1", "ALF_GPU_VXB_NAT": "1", "ALF_GPU_VXB_M": "8"}, "okh"),
    ("tV-standard", TV, {}, "okh"),
    ("tV-msf", TV, {"ALF_GPU_MEAS_SYMM_FACT": "1"}, "okh"),
    ("tV-delayed-N4", dict(TV, Sequential_scheme='"delayed"', N_delay="4"), {}, "okh"),
    ("tV-submatrix-N4", dict(TV, Sequential_scheme='"submatrix"', N_delay="4"), {}, "okh"),
    ("sp-standard", SP, {"ALF_GPU_SELFTEST": "2"}, "ok"),
    ("sp-delayed-N4", dict(SP, Sequential_scheme='"delayed"', N_delay="4"), {}, "ok"),
    ("sp-submatrix-N4", dict(SP, Sequential_scheme='"submatrix"', N_delay="4"), {}, "ok"),
    # #44: dimer and cotunneling with N_SUN 4 (Kondo) on the device. Spin_Peierls N_SUN 4 and N_FL 2 (sp-sun4, sp-fl2) were removed
    # with T44-3: the model refuses both sets
    ("kondo-sun4", dict(KONDO, N_SUN="4"), {}, "ok"),
    # G10: Spin_Peierls 12x12, standard: the rank-2 accept of the type-4 J vertices in Upgrade2's grouping (device / CPU ~1.1; the
    # Woodbury form G(:,P) W R gave ~30, the same chain)
    ("sp12-precision", dict(SP, L1="12", L2="12", NSweep="4"), {}, "prec"),
    # P2.6 Calc_Fl: Plain_Vanilla reconstructs flavour 1 from flavour 2 (weight, G, GT0/G0T); repulsive U at half filling and attractive
    # U off half filling (the two Calc_Fl triggers of the model). Device updates, stabilisation, reconstruction, Obser and tau pass
    # (#38: reconstruction through Predefined_Obs_reconstruct / _reconstruct_tau).
    ("pv-half-standard", {"ham_name": PV}, {}, "ok"),
    ("pv-half-delayed-N4", {"ham_name": PV, "Sequential_scheme": '"delayed"', "N_delay": "4"}, {}, "ok"),
    ("pv-half-submatrix-N4", {"ham_name": PV, "Sequential_scheme": '"submatrix"', "N_delay": "4"}, {}, "ok"),
    ("pv-negU-standard", {"ham_name": PV, "ham_U": "-4.d0", "ham_chem": "0.5d0"}, {}, "ok"),
    ("pv-negU-delayed-N4", {"ham_name": PV, "ham_U": "-4.d0", "ham_chem": "0.5d0", "Sequential_scheme": '"delayed"',
                            "N_delay": "4"}, {}, "ok"),
    ("pv-negU-submatrix-N4", {"ham_name": PV, "ham_U": "-4.d0", "ham_chem": "0.5d0", "Sequential_scheme": '"submatrix"',
                              "N_delay": "4"}, {}, "ok"),
    # Calc_Fl with the projector (p26-projector): device CGRP + weight reconstruction of the phase, reconstruction and Obser on
    # the device (#38); the time-displaced pass is Tau_p on the host (tau pass OFF, reason: Projector)
    ("pv-projector", {"ham_name": PV, "Projector": ".T."}, {}, "ok"),
    # projector (P2.6): Hubbard with trial wave functions, Theta = 2 (Thtrot = 20, Ltrot = 60); Ltau = 1 runs the host Tau_p
    # (udvr and G exported at the stabilisation point around Thtrot); Nwrap 25 > Thtrot + 1: Tau_p after the sweep (NST_IN = 0)
    ("proj-mz", PROJ, {"ALF_GPU_SELFTEST": "1"}, "ok"),
    ("proj-su2", dict(PROJ, Mz=".F."), {}, "ok"),
    ("proj-mz-ltau0", dict(PROJ, Ltau="0"), {}, "ok"),
    ("proj-mz-delayed-N4", dict(PROJ, Sequential_scheme='"delayed"', N_delay="4"), {}, "ok"),
    ("proj-su2-submatrix-N4", dict(PROJ, Mz=".F.", Sequential_scheme='"submatrix"', N_delay="4"), {}, "ok"),
    ("proj-su2-nwrap25", dict(PROJ, Mz=".F.", Nwrap="25"), {}, "ok"),
    # longer projection (Thtrot = 50); SU(2): with Mz the tau correlations of a long chain move by ~1e-8 relative under the device
    # pre-pivoted QR (KNOWN_ISSUES G7, measured 4.7e-9 on CUDA against the 3.8e-9 of the rule), not a projector effect
    ("proj-su2-theta5", dict(PROJ, Mz=".F.", Theta="5.d0"), {}, "ok"),
    ("proj-fault-perm", PROJ, {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT_STAB": "perm"}, "abort"),   # wrong CGRP row permutation
    # (a flipped CGRP phase cancels in the weight of these models, N_FL = 2 or N_SUN = 2: the negative controls of the projector
    # decompose / CGRP are in the stab self-test, ctest gpu-stab-fault-proj-*)
    # P2.6 global: global tau moves on the device path. Hubbard: one random vertex per move (FINAL mode), full sequential range and a
    # partial one (H5 placement of G around it), standard / delayed / submatrix; Z2_Matter: moves of 4 or 5 vertices (INTERMEDIATE
    # mode, device copy of G for a rejected move), the fault ALF_GPU_FAULT=gtau (no G restore after a rejected move) must be seen.
    # Propose_S0 acts on type-1 vertices only: Hubbard (S0 = 1: half of the proposals skip the update, also inside delayed /
    # submatrix blocks) and Z2_Matter (S0 of the matter field).
    ("mz-gtau-N3", {"Global_tau_moves": ".T.", "N_Global_tau": "3", "Nt_sequential_start": "1", "Nt_sequential_end": "16"}, {}, "ok"),
    ("mz-gtau-range", dict(GT_RANGE), {}, "ok"),
    ("mz-gtau-range-delayed-N4", dict(GT_RANGE, Sequential_scheme='"delayed"', N_delay="4"), {}, "ok"),
    ("mz-gtau-range-submatrix-N4", dict(GT_RANGE, Sequential_scheme='"submatrix"', N_delay="4"), {}, "ok"),
    ("z2-gtau", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4"), {}, "okh"),
    ("z2-gtau-delayed-N4", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4", Sequential_scheme='"delayed"', N_delay="4"), {}, "okh"),
    ("fault-gtau", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4"), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "gtau"}, "fault"),
    ("mz-propose-s0", {"Propose_S0": ".T."}, {}, "ok"),
    ("mz-propose-s0-delayed-N4", {"Propose_S0": ".T.", "Sequential_scheme": '"delayed"', "N_delay": "4"}, {}, "ok"),
    ("mz-propose-s0-submatrix-N4", {"Propose_S0": ".T.", "Sequential_scheme": '"submatrix"', "N_delay": "4"}, {}, "ok"),
    ("z2-propose-s0", dict(Z2, Propose_S0=".T."), {}, "ok"),
    # ALF_GPU_FAULT=nsig (stale device copy of the field) cannot be seen on the host backend: host and "device" array are the
    # same memory there, so it is not a case here (to be added for the vendor backends, step 2).
]


NOOBS_CASES = ("mz-standard", "su2-standard", "mz-h0", "mz-bilayer-honeycomb", "mz-lobs-all", "su2-symm-F")
# Fourier transform of the tau files (gpu_ft_latt, hook of Print_bin_Latt): HOSTFT_CASES run once more with gpu_hostft = .true. (host loop,
# same binary and chain); every file must agree with 'active' to TOL_OBS (summation order of the transform only), and the info lines must
# name the two paths.  Norb = 2 (bilayer), N_FL = 1 and 2, projector (host Tau_p) included.
HOSTFT_CASES = ("mz-standard", "su2-standard", "mz-bilayer-honeycomb", "proj-mz")
HOSTFT_ON = "GPU Fourier transform of tau-resolved observables: phase-table GEMM"
HOSTFT_OFF = "GPU Fourier transform of tau-resolved observables: HOST (gpu_hostft)"
# step 1f: Mz-Hubbard (N_FL = 2, real), SU(2) Hubbard (N_FL = 1, complex phases of det U), both with Ltau = 1; large Nwrap; delayed
# P2.6.2: label -> (explicit-scheme case with the same edits, line of the info file of the active run)
AUTO_REF = {"mz-auto-N4": ("mz-submatrix-N4", "Sequential scheme: AUTO -> SUBMATRIX (GPU rule)"),
            "kondo-auto-vxb0": ("kondo-standard", "Sequential scheme: AUTO -> STANDARD (GPU rule")}
# P2.11: auto cases that leave the explicit schemes for the device vertex blocks: label -> line of the info file of the active run
VXB_LINE = "GPU vertex blocks (P2.11): ACTIVE"
VXB_CASES = ("kondo-auto", "kondo-vxb-m8", "tV-auto", "tV-vxb-m8", "fault-upd-kondo-vxb", "kondo-vxb-nat", "tV-vxb-nat",
             "fault-upd-kondo-nat", "sp-vxb-nat", "fault-upd-sp-nat", "kondo-vxb-host", "tV-vxb-host", "tV-vxb-unlisted")
VXB_OFF_CASES = ("kondo-vxb-off", "z2-auto-nat")   # vertex blocks switched off: the line below says so, the standard device path runs
NAT_LINE = {"nat": "GPU vertex blocks (P2.13): native block kernel", "host": "GPU vertex blocks: vertex chain on a host core (gpu_vxb_host)"}
# gpu_vxb_host (#56, ADR 0011): the coverage box lists the chain as host-assisted with the setting's name, and no host variant
VXB_HOST_COVERAGE = re.compile(r"(?s)DEVICE COVERAGE.*host-assisted\s+vertex chain of the vertex blocks\s+optional host switch: "
                               r"gpu_vxb_host = \"[^\"]*\" names \w+.*Host variants: 0")
VXB_HOST_UNLISTED = 'gpu_vxb_host = "Kondo" does not name tV: the vertex chain stays on the device'
# forced Householder retry of the QR settings (#55): a third run "house" with the same device path but the QR settings and the fault
# removed; every output file of "active" must be byte-identical to it (the retry is the Householder path itself), and the info file of
# "active" must report as many Householder retries as calls, for the decompose and the CGR.  Independent of the tolerance rule.
RETRY_CASES = ("mz-bgsboth-nb4-retry", "su2-bgsboth-nb5-retry")
RETRY_DROP = ("ALF_GPU_FAULT_STAB", "ALF_GPU_STAB_BGS", "ALF_GPU_STAB_BGS_CGR", "ALF_GPU_STAB_BGS_NB")
PHASE_CASES = ("mz-standard", "su2-standard", "su2-nwrap25", "su2-delayed-N4")
PHASE_MODES = (("cgr0", "0", "CGR phase: tracked reflector determinants (no LU)"), ("cgr1", "1", "CGR phase: LU (ZGETRF)"),
               ("cgr2", "2", "CGR phase: tracked and LU, compared at every CGR (cgr_phase_check)"))


ACCEL_KEYS = ("Sequential_scheme", "N_delay")   # keys of the acceleration file (ADR 0004), written to <d>/accel_base

# Acceleration-file switches (ticket #18): the cases name them as the old environment variables (value as it was); run() turns them
# into lines of <d>/accel (next to the case's own keys, which prepare() keeps in <d>/accel_base). Experimental ones add
# allow_experimental.
ACCEL_ENV = {"ALF_GPU_DISABLE": ("gpu_disable", {"1": ".true."}, False), "ALF_GPU_HOSTFT": ("gpu_hostft", {"1": ".true."}, False),
             "ALF_GPU_TL": ("gpu_tl", None, True), "ALF_GPU_TR": ("gpu_tr", None, True), "ALF_GPU_VB": ("gpu_vb", None, True),
             "ALF_GPU_HOPD": ("gpu_hopd", {"1": ".true."}, True),
             "ALF_GPU_MEAS_SYMM_FACT": ("gpu_meas_symm_fact", {"1": ".true."}, False), "ALF_GPU_VXB": ("gpu_vxb", {"0": ".false.", "1": ".true."}, True),
             "ALF_GPU_VXB_M": ("gpu_vxb_m", None, True), "ALF_GPU_VXB_NT": ("gpu_vxb_nt", None, True),
             "ALF_GPU_VXB_NAT": ("gpu_vxb_nat", None, True), "ALF_GPU_VXB_HOST": ("gpu_vxb_host", None, False),
             "ALF_COVERAGE_STRICT": ("coverage_strict", {"1": ".true."}, False), "ALF_GPU_CGR_LU": ("cgr_phase", {"0": '"tracked"', "1": '"lu"'}, True),
             "ALF_CGR_LU": ("cgr_phase", {"0": '"tracked"', "1": '"lu"'}, True),
             "ALF_GPU_STAB_BGS": ("gpu_stab_bgs", {"1": ".true."}, True), "ALF_GPU_STAB_BGS_NB": ("gpu_stab_bgs_nb", None, True),
             "ALF_GPU_STAB_BGS_CGR": ("gpu_stab_bgs_cgr", {"1": ".true."}, True)}

# Debug switches (ticket #17): the cases below still name them as the old environment variables; run() writes them to the debug
# namelist <d>/debug (named by Debug_file in parameters), which only a debug build (--debug-build) reads. Other builds skip those cases
# (exit code SKIP_CODE) or leave them out (--no-debug-cases).
DEBUG_BUILD = False
DEBUG_EXTRA = ""        # lines added to every debug namelist (gpu_replay.py --generic-kernels)
DEBUG_ENV = {"ALF_REPLAY": "replay", "ALF_CGR_FAULT": "cgr_fault", "ALF_GPU_SELFTEST": "gpu_selftest", "ALF_GPU_FAULT": "gpu_fault",
             "ALF_GPU_FAULT_STAB": "gpu_fault_stab", "ALF_GPU_FAULT_TAU": "gpu_fault_tau", "ALF_GPU_NOUPDATE": "gpu_noupdate",
             "ALF_GPU_NOOBS": "gpu_noobs", "ALF_GPU_VXB_DBG": "gpu_vxb_dbg", "ALF_GPU_UPROF": "gpu_uprof",
             "ALF_SYNC_SKIP": "sync_skip"}


SKIP_CODE = 77          # exit code of a run with a skipped case (CMakeLists.txt: SKIP_RETURN_CODE)


def is_debug_case(label, env):
    """True if the case needs a debug build: a debug switch, the host-observables run of NOOBS_CASES, or an AUTO_REF partner that
    needs one"""
    return (needs_debug(env) or label in NOOBS_CASES
            or (label in AUTO_REF and any(needs_debug(e) or l in NOOBS_CASES for l, _, e, _ in CASES if l == AUTO_REF[label][0])))


def needs_debug(env):
    """True if env (the old-style environment of a run) holds a debug switch: a debug build is needed"""
    return any(k in DEBUG_ENV or (k in ("ALF_GPU_CGR_LU", "ALF_CGR_LU") and v == "2") for k, v in env.items())


def debug_namelist(env):
    """(debug namelist text, lines of the acceleration file, env without the switches that moved)"""
    rest, lines, accel, experimental = {}, [], [], False
    for k, v in env.items():
        if k in DEBUG_ENV:
            lines.append('%s = "%s"\n' % (DEBUG_ENV[k], v))
        elif k in ("ALF_GPU_CGR_LU", "ALF_CGR_LU") and v == "2":
            lines.append("cgr_phase_check = .true.\n")
        elif k in ACCEL_ENV:
            key, table, exp = ACCEL_ENV[k]
            accel.append("%s = %s\n" % (key, table[v] if table else v))
            experimental = experimental or exp
        elif k != "ALF_GPU_DEBUG":
            rest[k] = v
    if experimental:
        accel.append("allow_experimental = .true.\n")
    return "&DEBUG\n" + "".join(lines) + DEBUG_EXTRA + "/\n", accel, rest


def prepare(d, start, edits):
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    accel = {k: v for k, v in edits.items() if k in ACCEL_KEYS}
    edits = {k: v for k, v in edits.items() if k not in ACCEL_KEYS}
    edits["Accel_file"] = '"accel"'           # written by run(): the case's own keys (here) and the switches of its environment
    with open(os.path.join(d, "accel_base"), "w") as f:
        f.write("".join("%s = %s\n" % kv for kv in accel.items()))
    if DEBUG_BUILD:
        edits["Debug_file"] = '"debug"'
        with open(os.path.join(d, "debug"), "w") as f:
            f.write("&DEBUG\n/\n")
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), os.path.join(d, f))
    p = os.path.join(d, "parameters")
    t = open(p).read()
    for key, val in (("L1", 4), ("L2", 4), ("NSweep", 6), ("NBin", 2)):
        t, n = re.subn(r"(?m)^(%s\s*=\s*)\d+" % key, r"\g<1>%d" % val, t, count=1)
        if n != 1:
            sys.exit("cannot set %s in parameters" % key)
    for key, val in edits.items():
        # existing key: replace the value in every namelist that has it (only the model's namelists are read); new key of &VAR_QMC:
        # inserted before Ltau
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(key), r"\g<1>%s" % val, t)   # namelist names: any case
        if n == 0:
            t, n = re.subn(r"(?m)^(Ltau\s*=)", "%s = %s\n\\g<1>" % (key, val), t, count=1)
        if n < 1:
            sys.exit("cannot set %s in parameters" % key)
    open(p, "w").write(t)


def run(exe, d, env_extra, mpiexec):
    env = dict(os.environ, OMP_NUM_THREADS="1")
    for k in [k for k in env if k.startswith(("ALF_GPU_", "ALF_LA_TEST_", "ALF_CGR_", "ALF_HIP_", "ALFSH_", "ALFSB_"))]:
        del env[k]
    text, accel, rest = debug_namelist(env_extra)
    base = open(os.path.join(d, "accel_base")).read()
    for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):             # next to every parameters file
        with open(os.path.join(t, "accel"), "w") as f:
            f.write("&ACCEL\n" + base + "".join(accel) + "/\n")
    if DEBUG_BUILD:
        for t in [d] + sorted(glob.glob(os.path.join(d, "Temp_*"))):       # next to every parameters file
            with open(os.path.join(t, "debug"), "w") as f:
                f.write(text)
    elif text != "&DEBUG\n" + DEBUG_EXTRA + "/\n":
        sys.exit("a debug switch %s needs a debug build" % sorted(env_extra))
    env.update(rest)
    cmd = (mpiexec.split() + [exe]) if mpiexec else [exe]
    with open(os.path.join(d, "stdout"), "w") as out:
        rc = subprocess.call(cmd, cwd=d, env=env, stdout=out, stderr=subprocess.STDOUT)
    return rc


def files(d):
    # Langevin_step_<n> holds digests of the checkpoints, which differ with their last bits; the steps themselves are
    # compared through Langevin_time_steps.
    return [f for f in sorted(os.listdir(d)) if f not in ("info", "info_git", "stdout", "accel", "accel_base", "debug")
            and not f.startswith("Langevin_step_") and not os.path.isdir(os.path.join(d, f))]


NONFINITE = re.compile(r"(?i)(?<![A-Za-z_])[-+]?(?:nan|inf|infinity)(?![A-Za-z_])|\*{5,}")


def nonfinite(f):
    """True if a text file holds a NaN, an Inf or a number that did not fit into its field."""
    return bool(NONFINITE.search(open(f, errors="replace").read()))


def unpaired(a, b):
    """Complaints about files that only one of the two run directories has."""
    fa, fb = set(files(a)), set(files(b))
    return [f + " (missing)" for f in sorted(fa - fb)] + [f + " (only in the reference)" for f in sorted(fb - fa)]


def h5diff(fa, fb, *options):
    """None if two HDF5 files agree, else the complaint. A missing h5diff is one: the files are not compared."""
    if not shutil.which("h5diff"):
        return "%s (not compared: h5diff not found)" % os.path.basename(fa)
    # h5diff alone takes two NaN as equal; the dump shows them
    for f in (fa, fb):
        r = subprocess.run(["h5dump", f], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, universal_newlines=True) \
            if shutil.which("h5dump") else None
        if r is None or r.returncode != 0:
            return "%s (not compared: h5dump failed)" % os.path.basename(fa)
        if re.search(r"(?i)(?<![A-Za-z_])-?(?:nan|inf)(?![A-Za-z_])", r.stdout):
            return "%s (NaN or Inf)" % os.path.basename(fa)
    if subprocess.call(["h5diff"] + list(options) + [fa, fb], stdout=subprocess.DEVNULL) != 0:
        return "%s (h5diff %s)" % (os.path.basename(fa), " ".join(options) or "exact")
    return None


def numdiff(fa, fb):
    """(max abs difference, max of |x-y|/max(1,|y|)) over the numbers of two text files; None if the layout differs."""
    ta, tb = open(fa, errors="replace").read(), open(fb, errors="replace").read()
    if NUM_WS.sub("#", ta) != NUM_WS.sub("#", tb):
        return None
    va = [float(x.replace("D", "E").replace("d", "e")) for x in NUM.findall(ta)]
    vb = [float(x.replace("D", "E").replace("d", "e")) for x in NUM.findall(tb)]
    return (max([abs(x - y) for x, y in zip(va, vb)] + [0.0]),
            max([abs(x - y) / max(1.0, abs(y)) for x, y in zip(va, vb)] + [0.0]))


def green_precision(d):
    """(mean, max) of the 'Precision Green' line of the info file of run directory d, or None"""
    m = re.search(r"Precision Green\s+Mean, Max\s*:\s*(\S+)\s+(\S+)", open(os.path.join(d, "info"), errors="replace").read())
    return (float(m.group(1).replace("D", "E")), float(m.group(2).replace("D", "E"))) if m else None


def block_counts(info, assisted):
    """These Kondo cases use the entire 32-vertex slice, six sweeps in both bins."""
    actual = re.findall(r"GPU work local_update calls=(\d+) width=(\d+) offload_width=\d+ assisted=(\w+)", info)
    counts = re.findall(r"GPU local totals proposals=(\d+) ratios=(\d+) passes=(\d+) blocks=(\d+)", info)
    passes = 2 * 50 * 6 * 2
    return (actual == [(str(passes), "1", "yes" if assisted else "no")] and len(counts) == 1
            and list(map(int, counts[0][:3])) == [passes * 32, 0, passes] and int(counts[0][3]) >= passes)


def device_backend(d):
    """True if the info file of run directory d names a device backend (CUDA, ONEMKL, HIP), False for HOST or a CPU run"""
    m = re.search(r"GPU build: backend (\w+)", open(os.path.join(d, "info"), errors="replace").read())
    return bool(m) and m.group(1) != "HOST"


def tolerance_rule(pg_mean, null):
    """the one GPU-vs-CPU tolerance of every case: max(1e-11, 100 x Precision Green mean of the CPU run, 30 x null); pg_mean / null
    may be None (then that term is dropped)"""
    return max(TOL, PG_FACTOR * (pg_mean or 0.0), NULL_FACTOR * (null or 0.0))


def null_edits(edits, default_nwrap=10):
    """parameter edits of the CPU-only null run: the case with Nwrap halved (1 -> 2), i.e. a different stabilisation grid"""
    nw = int(edits.get("Nwrap", default_nwrap))
    nn = nw // 2 if nw >= 2 else 2
    if edits.get("Projector") == ".T.":
        # Nwrap > Thtrot + 1 moves the host Tau_p to after the sweep (NST_IN = 0): a different measurement, not round-off, so the null
        # keeps the same side of Thtrot + 1 (dtau = 0.1 in the Start parameters)
        tht = int(round(float(edits.get("Theta", "10.d0").replace("d", "e").replace("D", "e")) / 0.1))
        if nw > tht + 1:
            nn = max(nn, tht + 2)
    return dict(edits, Nwrap=str(nn))


def null_level(d_cpu, d_null):
    """null of a case: largest scaled difference over the numeric non-confout files of the two CPU-only run directories (confout may
    differ in the last bits when the stabilisation grid changes: not an observable; the input files differ by Nwrap); None if a layout differs"""
    worst = 0.0
    for f in files(d_cpu):
        fa, fb = os.path.join(d_cpu, f), os.path.join(d_null, f)
        if f in ("parameters", "seeds", "accel") or f.startswith("confout") or f.endswith(".h5") or not os.path.exists(fb) or filecmp.cmp(fa, fb, shallow=False):
            continue
        dd = numdiff(fa, fb)
        if dd is None:
            return None
        worst = max(worst, dd[1])
    return worst


def compare(a, b, strict, tol=TOL):
    """(files that are not within the rules, {file: (max abs diff, max scaled diff)} of the numeric files).  strict: every file
    byte-identical; else confout_* byte-identical and every other file equal to tol (scaled). Both directories must hold the
    same files, with finite numbers (KNOWN_ISSUES CX16)."""
    bad, diffs = unpaired(a, b), {}
    if not files(a):
        bad.append("no output file")
    for f in sorted(set(files(a)) & set(files(b))):
        fa, fb = os.path.join(a, f), os.path.join(b, f)
        if f.endswith(".h5"):
            why = h5diff(fa, fb)
            if why:
                bad.append(why)
        elif nonfinite(fa) or nonfinite(fb):
            bad.append(f + " (NaN or Inf)")
        elif filecmp.cmp(fa, fb, shallow=False):
            diffs[f] = (0.0, 0.0)
        elif strict or f.startswith("confout"):
            bad.append(f)
        else:
            dd = numdiff(fa, fb)
            if dd is None or dd[1] > (tol(f) if callable(tol) else tol):
                bad.append("%s (%s)" % (f, "layout differs" if dd is None else "max abs diff %.3g, scaled %.3g" % dd))
            diffs[f] = dd
    return bad, diffs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--start", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--ref-exe", default=None)
    ap.add_argument("--mpiexec", default="")
    ap.add_argument("--only", default=None, help="run only the cases whose label matches this regular expression")
    ap.add_argument("--debug-build", action="store_true", help="the binary is a debug build (configure.sh DEBUG): runs the debug cases")
    ap.add_argument("--no-debug-cases", action="store_true", help="leave out the cases that need a debug build (the ctest of "
                    "a build without DEBUG); without it such a case is a skip and the exit code is SKIP_CODE")
    a = ap.parse_args()
    global DEBUG_BUILD
    DEBUG_BUILD = a.debug_build
    fail = ran = skipped = 0
    for label, edits, env, expect in CASES:
        if a.only and not re.search(a.only, label):
            continue
        if is_debug_case(label, env):
            if a.no_debug_cases:
                continue
            if not DEBUG_BUILD:
                print("%-16s SKIPPED: needs a debug build" % label)
                skipped += 1
                continue
        ran += 1
        dirs = {}
        runs = {"active": (a.exe, env), "disabled": (a.exe, {"ALF_GPU_DISABLE": "1"})}
        if label in NOOBS_CASES and DEBUG_BUILD:
            runs["noobs"] = (a.exe, dict(env, ALF_GPU_DEBUG="1", ALF_GPU_NOOBS="1"))
        if label in HOSTFT_CASES:
            runs["hostft"] = (a.exe, dict(env, ALF_GPU_HOSTFT="1"))
        if label in RETRY_CASES:
            runs["house"] = (a.exe, {k: v for k, v in env.items() if k not in RETRY_DROP})
        if a.ref_exe:
            runs["none"] = (a.ref_exe, {})
        if expect in ("ok", "okh", "hostobs", "fault"):
            runs["null"] = (a.exe, {"ALF_GPU_DISABLE": "1"})        # CPU-only, Nwrap halved: the round-off floor of the case
        for lab, (exe, e) in runs.items():
            dirs[lab] = os.path.join(a.work, label, lab)
            prepare(dirs[lab], a.start, null_edits(edits) if lab == "null" else edits)
            rc = run(exe, dirs[lab], e, a.mpiexec)
            if lab == "active":
                rc_active = rc
            if rc != 0 and not (expect == "abort" and lab == "active"):
                sys.exit("FAIL: %s: run '%s' exited with %d (see %s/stdout)" % (label, lab, rc, dirs[lab]))
        if expect == "abort":
            ok = rc_active != 0
            print("%-16s active run (fault) exit code %d: %s" % (label, rc_active, "OK (run stopped)" if ok else "FAILED (run NOT stopped)"))
            fail += not ok
            continue
        info = open(os.path.join(dirs["active"], "info"), errors="replace").read()
        out = open(os.path.join(dirs["active"], "stdout"), errors="replace").read()
        dinfo = open(os.path.join(dirs["disabled"], "info"), errors="replace").read()
        bad_case = []
        if "INACTIVE, reason: disabled by gpu_disable = .true." not in dinfo:
            bad_case.append("info of the disabled run has no INACTIVE line")
        if expect.startswith("inactive:"):
            m = re.search(r"INACTIVE, reason: (.*)", info)
            if not m or expect[9:] not in m.group(1):
                bad_case.append("expected INACTIVE with reason containing '%s'" % expect[9:])
            reason = m.group(1).strip() if m else "?"
            if edits.get("N_delay") == "-1":
                # the byte-identical comparison holds only while the timing decides nothing (CT2): timed mode on, no decision line
                for lab in ("active", "disabled"):
                    t = open(os.path.join(dirs[lab], "info"), errors="replace").read()
                    if "N_delay = auto+tune" not in t or "Auto N_delay:" in t:
                        bad_case.append("%s run: timed N_delay must be on and undecided (2 sweeps), info has %s" % (
                            lab, [l for l in t.splitlines() if "auto+tune" in l or "Auto N_delay:" in l]))
        else:
            reason = ""
            if ACTIVE_TEXT not in info:
                bad_case.append("info of the active run has no ACTIVE line")
            # G6 negative controls: the low-rank scheme must really have been active (else the standard-path fault would pass them)
            for key, text in (("delayed", "GPU delayed update: N_delay = "), ("submatrix", "GPU submatrix update: N_delay = ")):
                if label.startswith("fault-upd-") and key in label and text not in info:
                    bad_case.append("info of the active run has no '%s' line (low-rank scheme not active)" % text.strip())
            if "ALF_GPU_SELFTEST" in env and "GPU self-test PASSED" not in out:
                bad_case.append("stdout of the active run has no 'GPU self-test PASSED'")
            if expect in ("ok", "okh", "prec") and "GPU update path: ACTIVE" not in info:
                bad_case.append("info of the active run has no 'GPU update path: ACTIVE' line")
            if expect == "ok":
                tau_on = edits.get("Ltau", "1") != "0"
                proj_tau = tau_on and edits.get("Projector") == ".T."     # host Tau_p: reads G on the host once per sweep
                if "GPU observables (step 1e): DEVICE" not in info:
                    bad_case.append("info of the active run has no 'GPU observables (step 1e): DEVICE' line")
                want = "GPU tau pass (step 1e): ACTIVE" if tau_on else "GPU tau pass (step 1e): OFF, reason: Ltau /= 1"
                if proj_tau:
                    want = "GPU tau pass (step 1e): OFF, reason: Projector"
                if want not in info:
                    bad_case.append("info of the active run has no '%s' line" % want)
                if "local h0 T" in info and "ham_h0" not in edits:
                    bad_case.append("local observable on the device without ham_h0")
                if "ham_h0" in edits and "local h0 T" not in info:
                    bad_case.append("ham_h0 /= 0 but the info line does not say 'local h0 T'")
                m = re.search(r"on-demand G copies H->D (\d+) and D->H (\d+)", info)
                if not m or (m.group(2) != "0") != proj_tau:
                    bad_case.append("D->H count of on-demand G copies is not %s: %s" % (">0 (host Tau_p)" if proj_tau else "0", m.group(0) if m else "line missing"))
            if expect == "hostobs":
                for want in ("GPU update path: ACTIVE", "GPU observables (step 1e): HOST",
                             "GPU tau pass (step 1e): OFF, reason: Projector"):
                    if want not in info:
                        bad_case.append("info of the active run has no '%s' line" % want)
        if not os.path.exists(os.path.join(dirs["active"], "confout_0")) and not os.path.exists(os.path.join(dirs["active"], "data.h5")):
            bad_case.append("no confout_0 / data.h5 in the active run")
        gp_act, gp_dis = green_precision(dirs["active"]), green_precision(dirs["disabled"])
        # one rule (P2.4 step 3): max(1e-11, 100 x Precision Green mean of the CPU run, 30 x null); the GPU run's own Precision
        # Green is not used (it would hide a worse device path, G10)
        null = null_level(dirs["disabled"], dirs["null"]) if "null" in dirs else None
        if "null" in dirs and null is None:
            bad_case.append("null run (CPU, Nwrap halved): output layout differs from the 'disabled' run")
        tol = tolerance_rule(gp_dis[0] if gp_dis else None, null)
        bad, diffs = compare(dirs["active"], dirs["disabled"], strict=expect.startswith("inactive:"), tol=tol)
        scal = ", ".join("%s %.3g / %.3g" % (f[:-5], diffs[f][0], diffs[f][1]) for f in ("Ener_scal", "Kin_scal", "Pot_scal")
                         if diffs.get(f) is not None)
        if expect == "fault":
            # negative control: the rule itself must reject the injected error (some file beyond tol, with the null run of the case)
            seen = [f for f in files(dirs["active"]) if not f.startswith("confout") and (diffs.get(f) is None or diffs.get(f)[1] > tol)]
            seen += [f for f in bad if not f.startswith("confout")]
            status = "OK (fault seen)" if seen else "FAILED (fault NOT seen)"
            if not seen:
                bad_case.append("fault not rejected by the tolerance rule (tol %.3g)" % tol)
            print("%-16s active vs disabled: max abs / scaled diff (%s), tol %.2g %s" % (label, scal, tol, status))
        elif expect == "prec":
            ratio = gp_act[0] / gp_dis[0] if gp_act and gp_dis and gp_dis[0] > 0 else float("inf")
            if ratio > PREC_RATIO:
                bad_case.append("Precision Green mean active / disabled %.3g > %.1f" % (ratio, PREC_RATIO))
            if not ("confout_0" in diffs and diffs["confout_0"][0] == 0.0):
                bad_case.append("confout_0 not byte-identical")
            mx = max([v[1] for f, v in diffs.items() if v is not None and not f.startswith("confout")] + [0.0])
            print("%-16s active vs disabled: Precision Green mean active %.2g / disabled %.2g = %.3g (limit %.1f), max scaled diff of the "
                  "files %.3g (not decisive) %s" % (label, gp_act[0] if gp_act else -1, gp_dis[0] if gp_dis else -1, ratio, PREC_RATIO, mx,
                                                     "FAILED" if bad_case else "OK"))
        else:
            status = "OK" if not bad and not bad_case else "FAILED"
            conf = "confout byte-identical" if "confout_0" in diffs and diffs["confout_0"][0] == 0.0 else "confout differs"
            worst = max([v[1] for f, v in diffs.items() if v is not None and not f.startswith("confout")] + [0.0])
            gp = (", Precision Green mean active %.2g / disabled %.2g, null %.2g, max scaled diff of all files %.3g, tol %.2g"
                  % (gp_act[0], gp_dis[0], null or 0.0, worst, tol)) if gp_act and gp_dis else ""
            print("%-16s active vs disabled: %s; max abs / scaled diff (%s)%s %s%s" % (label, conf, scal, gp, status,
                                                                                       (" [reason: %s]" % reason) if reason else ""))
            for b in bad:
                print("    not within the rules: " + b)
            fail += bool(bad)
        for b in bad_case:
            print("    " + b)
        fail += bool(bad_case)
        if label in RETRY_CASES:
            bad_r = []
            for kind in ("decompose gpu_stab_bgs", "CGR gpu_stab_bgs_cgr"):
                m = re.search(r"GPU %s: calls (\d+), Householder retries (\d+)" % kind, info)
                if not m or m.group(1) == "0" or m.group(1) != m.group(2):
                    bad_r.append("%s: calls and Householder retries not equal and > 0 (%s)" % (kind, m.group(0) if m else "line missing"))
            for f in files(dirs["house"]):
                if not os.path.exists(os.path.join(dirs["active"], f)) or not filecmp.cmp(os.path.join(dirs["active"], f),
                                                                                         os.path.join(dirs["house"], f), shallow=False):
                    bad_r.append("%s differs from the run without the QR settings" % f)
            print("%-16s forced Householder retry vs settings off: %s" % (label, "OK (every file byte-identical)" if not bad_r else "FAILED"))
            for b in bad_r:
                print("    " + b)
            fail += bool(bad_r)
        if label in VXB_CASES:
            ok_v = VXB_LINE in info
            if label.startswith("kondo") or "kondo" in label:
                ok_v = ok_v and "GPU observables (step 1e): DEVICE" in info      # Kondo device observables active (slot measure, device variant)
            want_v = VXB_LINE
            for key, line in NAT_LINE.items():
                if label.endswith("-" + key):
                    if line not in info:
                        want_v = line
                    ok_v = ok_v and line in info
            if "native kernel not built" in info:       # CUDA build without nvcc: no native kernel, so no vertex blocks
                ok_v = "GPU vertex blocks (P2.13): OFF" in info
            print("%-16s vertex blocks: %s" % (label, "OK" if ok_v else "FAILED (info has no '%s')" % want_v))
            fail += not ok_v
            if label in ("kondo-vxb-nat", "kondo-vxb-host") and VXB_LINE in info:
                ok_counts = block_counts(info, label.endswith("-host"))
                print("%-16s completed vertex-block passes and assistance %s" % (label, "OK" if ok_counts else "FAILED"))
                fail += not ok_counts
            if label.endswith("-host"):
                ok_c = VXB_HOST_COVERAGE.search(info) is not None
                print("%-16s coverage: host chain host-assisted (gpu_vxb_host), no host variant: %s" % (label, "OK" if ok_c else "FAILED"))
                fail += not ok_c
            if label.endswith("-unlisted"):      # the list names another model: no host chain, no host-assisted chain row
                ok_c = (VXB_HOST_UNLISTED in info and NAT_LINE["host"] not in info and "vertex chain of the vertex blocks" not in info)
                print("%-16s gpu_vxb_host names another model: chain on the device: %s" % (label, "OK" if ok_c else "FAILED"))
                fail += not ok_c
        if label in VXB_OFF_CASES:
            ok_v = "GPU vertex blocks (P2.13): OFF" in info and VXB_LINE not in info
            print("%-16s vertex blocks off: %s" % (label, "OK" if ok_v else "FAILED (info has no 'GPU vertex blocks (P2.13): OFF')"))
            fail += not ok_v
        if label in AUTO_REF:
            ref, want = AUTO_REF[label]
            rdir = os.path.join(a.work, ref, "active")
            bad_a = [] if want in info else ["info of the active run has no '%s'" % want]
            if not os.path.isdir(rdir):
                bad_a.append("reference case %s has not run" % ref)
            else:
                # byte for byte: same binary, same seeds, same scheme on the device (only the parameters file differs)
                bad_a += ["auto vs %s: %s differs" % (ref, f) for f in files(dirs["active"]) if f != "parameters"
                          and not (os.path.exists(os.path.join(rdir, f)) and filecmp.cmp(os.path.join(dirs["active"], f), os.path.join(rdir, f), shallow=False))]
            print("%-16s auto vs explicit %s: %s" % (label, ref, "OK" if not bad_a else "FAILED"))
            for b in bad_a:
                print("    " + b)
            fail += bool(bad_a)
        if "noobs" in dirs:
            ninfo = open(os.path.join(dirs["noobs"], "info"), errors="replace").read()
            tol_active = tol
            badn, dn = compare(dirs["active"], dirs["noobs"], strict=False, tol=lambda f: tol_active if "_tau" in f else TOL_OBS)
            mx = lambda sel: max([v[1] for f, v in dn.items() if v is not None and sel(f) and not f.startswith("confout")] + [0.0])
            m = re.search(r"on-demand G copies H->D (\d+) and D->H (\d+)", ninfo)
            okn = (not badn and "HOST, reason: ALF_GPU_NOOBS=1" in ninfo and m is not None and int(m.group(2)) > 0)
            print("%-16s active vs NOOBS=1: max scaled diff equal-time/scalar files %.3g (tolerance %.0e), tau files %.3g, D->H count %s: %s" %
                  (label, mx(lambda f: "_tau" not in f), TOL_OBS, mx(lambda f: "_tau" in f), m.group(2) if m else "?", "OK" if okn else "FAILED"))
            for b in badn:
                print("    not within the rules: " + b)
            fail += not okn
        if "hostft" in dirs:
            finfo = open(os.path.join(dirs["hostft"], "info"), errors="replace").read()
            ainfo = open(os.path.join(dirs["active"], "info"), errors="replace").read()
            badf, df = compare(dirs["active"], dirs["hostft"], strict=False, tol=lambda f: TOL_OBS)
            ntau = [v[1] for f, v in df.items() if v is not None and "_tau" in f]   # tau files compared number by number
            mxf = max(ntau + [0.0])
            if not ntau:
                badf.append("no tau file compared numerically (HDF5 build or Ltau = 0: the A/B checks nothing)")
            okf = not badf and HOSTFT_OFF in finfo and HOSTFT_ON in ainfo
            print("%-16s device vs host Fourier transform (gpu_hostft): max scaled diff tau files %.3g (tolerance %.0e), info lines %s: %s" %
                  (label, mxf, TOL_OBS, "ok" if (HOSTFT_OFF in finfo and HOSTFT_ON in ainfo) else "MISSING", "OK" if okf else "FAILED"))
            for b in badf:
                print("    not within the rules: " + b)
            fail += not okf
        if label in PHASE_CASES and DEBUG_BUILD:
            pdirs = {}
            for lab, m, text in PHASE_MODES:
                pdirs[lab] = os.path.join(a.work, label, lab)
                prepare(pdirs[lab], a.start, edits)
                rc = run(a.exe, pdirs[lab], dict(env, ALF_GPU_DEBUG="1", ALF_GPU_CGR_LU=m), a.mpiexec)
                if rc != 0:
                    sys.exit("FAIL: %s: run '%s' exited with %d (see %s/stdout)" % (label, lab, rc, pdirs[lab]))
            bad_p = []
            for lab, m, text in PHASE_MODES:
                if text not in open(os.path.join(pdirs[lab], "info"), errors="replace").read():
                    bad_p.append("info of %s has no '%s'" % (lab, text))
            bt, dt = compare(pdirs["cgr0"], pdirs["cgr1"], strict=False, tol=TOL_PH)           # tracked vs LU
            bad_p += ["tracked vs LU: " + b for b in bt]
            # check mode == tracked: byte for byte on the host backend; on a device backend two runs of the same binary differ at
            # rounding level (device reductions, KNOWN_ISSUES G5 section), so there confout byte-identical and the rest to TOL_OBS
            dev = device_backend(pdirs["cgr0"])
            bc, _ = compare(pdirs["cgr2"], pdirs["cgr0"], strict=not dev, tol=TOL_OBS)
            bad_p += ["check vs tracked: " + b for b in bc]
            bd, _ = compare(pdirs["cgr0"], dirs["disabled"], strict=False, tol=tol)             # tracked vs CPU path
            bad_p += ["tracked vs disabled: " + b for b in bd]
            m = re.search(r"CGR calls compared (\d+), max \|phase\(tracked\) - phase\(LU\)\|\s+(\S+)",
                          open(os.path.join(pdirs["cgr2"], "info"), errors="replace").read())
            ncmp, pdiff = (int(m.group(1)), float(m.group(2).replace("D", "E"))) if m else (0, float("nan"))
            if not m or ncmp < 1 or not pdiff < PH_ABORT:
                bad_p.append("check mode report missing or out of range")
            obs = max([v[1] for f, v in dt.items() if v is not None and not f.startswith("confout")] + [0.0])
            conf = "confout byte-identical" if dt.get("confout_0", (1, 1))[0] == 0.0 else "confout differs"
            print("%-16s CGR phase tracked vs LU: %s, max scaled diff of the other files %.3g (tol %.0e); check mode: %d CGR calls, "
                  "max phase diff %.3g (limit %.0e); check run == tracked run %s: %s; %s" %
                  (label, conf, obs, TOL_PH, ncmp, pdiff, PH_ABORT, "to 1e-13 (device)" if dev else "byte for byte",
                   "yes" if not bc else "NO", "OK" if not bad_p else "FAILED"))
            for b in bad_p:
                print("    " + b)
            fail += bool(bad_p)
        if a.ref_exe:
            bad_n = compare(dirs["none"], dirs["disabled"], strict=True)[0]
            print("%-16s none   vs disabled: %s" % (label, "byte-identical" if not bad_n else "DIFFER: " + " ".join(bad_n)))
            fail += bool(bad_n)
    return verdict(ran, skipped, fail)


def verdict(ran, skipped, fail):
    """Exit code of a harness run: 1 if a case failed or none ran (a run that checked nothing is no pass), else SKIP_CODE if a
    selected case was skipped (ctest SKIP_RETURN_CODE: reported as a skip, not as a pass), else 0"""
    if fail or ran == 0:
        print("FAILED" if fail else "FAILED: no case ran")
        return 1
    if skipped:
        print("SKIPPED: %d case(s) ran and passed, %d skipped" % (ran, skipped))
        return SKIP_CODE
    print("PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
