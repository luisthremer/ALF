#!/usr/bin/env python3
"""The time-displaced walk of the projector (Ltau = 1) and the stabilisation slices, ring of 4 sites, Hubbard U = 4.

samples  HMC and a sequential sweep, Theta = 0.4, Dtau = 0.1: the walk also measures at equal time, from slice Thtrot+1 = 5 on.  Nwrap = 4, 5
         and 3 put the start of the walk before and on this slice.  With Philox the run counts its samples and stops if one is missing (#491).
frozen   No field moves (no sequential range, no global tau move): the output is a function of one random configuration and must not depend on
         Nwrap, 1e-10.  In a run that moves its fields the *_tau files do depend on Nwrap: the sweep down takes them at the last
         stabilisation slice not after Thtrot+1, so another Nwrap measures another state of the same Markov chain (#425).
usage: projector_tau.py <ALF.out> <Start dir> samples|frozen|moving      moving: control of frozen, the difference must be seen
"""
import os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exact_lib import run_alf

BASE = dict(Lattice_type='"N_leg_ladder"', L1="4", L2="1", ham_Tperp="0.d0", ham_T="1.d0", ham_U="4.d0", ham_chem="0.d0", Mz=".T.", Beta="1.d0",
            Projector=".T.", Dtau="0.1d0", NSweep="2", NBin="1", Ltau="1", Checkerboard=".F.", Symm=".F.")
HMC = dict(Theta="0.4d0", Continuous=".T.", HMC=".T.", Sequential=".T.", Leapfrog_steps="3", N_HMC_sweeps="1", Delta_t_Langevin_HMC="0.05d0",
           rng='"philox"')
FROZEN = dict(Global_tau_moves=".T.", N_Global_tau="0", Nt_sequential_start="1", Nt_sequential_end="0")

def output(exe, start, edits):
    d = run_alf(exe, start, dict(BASE, **edits), "projector_tau")
    try:
        return {f: [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:E[-+]\d+)?", open(os.path.join(d, f)).read())]
                for f in os.listdir(d) if f.endswith(("_scal", "_eq", "_tau"))}
    finally:
        shutil.rmtree(d, ignore_errors=True)

def main():
    exe, start, mode = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
    if mode == "samples":
        for nwrap in ("4", "5", "3"):
            output(exe, start, dict(HMC, Nwrap=nwrap))     # stops the test if the run stops
            print("Nwrap = %s: all samples taken" % nwrap)
        print("PASS"); return
    worst = 0.0
    for theta in ("0.5d0", "1.0d0"):
        edits = dict(FROZEN if mode == "frozen" else {}, Theta=theta)
        ref = output(exe, start, dict(edits, Nwrap="10"))
        for nwrap in ("1", "3", "5"):
            out = output(exe, start, dict(edits, Nwrap=nwrap))
            if out.keys() != ref.keys() or any(len(out[f]) != len(ref[f]) for f in ref) or not any(f.endswith("_tau") for f in ref):
                sys.exit("FAIL: different output files")
            dev = max(abs(a - b) / max(1.0, abs(b)) for f in ref for a, b in zip(out[f], ref[f]))
            print("Theta = %s, Nwrap = %s against 10: %.1e" % (theta, nwrap, dev)); worst = max(worst, dev)
    ok = worst < 1e-10 if mode == "frozen" else worst > 1e-3
    print("PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)

main()
