# rf-intel2: the cases of the eight features (Global_moves, MPI + Global_moves, HMC, MALA, LRC, discrete global moves, tempering) from
# cases_main.py, plus negative controls.  Serial build: this file; MPI-np2 build: --only mv-global,mod-kondo of cases_main.py;
# TEMPERING build: p26_runs/tempering/cases_tempering.py.  Runner ../p25_runs/p25_run.py.
import os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "p25_runs"))
import cases_main as base
KEEP = ("mv-global", "mv-global-discrete", "mv-global-discrete-su2", "mv-hmc", "mv-mala-seq", "mv-mala-global", "mv-mala-global-tau1",
        "mv-mala-global-seq", "mv-mala-global-tau", "mod-LRC", "hub-mz-4x4")
CASES = [c for c in base.CASES if c[0] in KEEP]
FAULT = {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "temper"}
def neg(label, src, env):
    for (l, e, ex, ev, n) in base.CASES:
        if l == src:
            d = dict(ev); d.update(env); return (label, e, "FAIL", d, "negative control (" + str(env) + ")")
def mk(label, src, expect, edits, env=None, note=""):
    for (l, e, ex, ev, n) in base.CASES:
        if l == src:
            d = dict(e); d.update(edits); return (label, d, expect, env or ev, note)
# HMC + Global_moves (HF1 fixed on the CPU path: must work) and the refused combinations (KNOWN_ISSUES PJ1; byte-identical to the CPU path): projector + HMC / global MALA with Ltau = 1 (Tau_p reads the host udvr)
CASES += [mk("mv-hmc-global", "mv-hmc", "works", {"Global_moves": ".T.", "N_Global": "2"}, note="HMC + Global_moves (stale L_Forces fixed, HF1)"),
          mk("proj-langevin-tau1", "mv-langevin", "refused:KNOWN_ISSUES PJ1", {"Projector": ".T.", "Theta": "2.d0", "Beta": "2.d0", "Ltau": "1"}, note="was accepted and wrong on the base line"),
          mk("proj-hmc-tau1", "mv-hmc", "refused:KNOWN_ISSUES PJ1", {"Projector": ".T.", "Theta": "2.d0", "Beta": "2.d0", "Ltau": "1", "Leapfrog_steps": "2"}, note="Tau_p reads host udvl/udvr"),
          mk("proj-mala-global-tau1", "mv-mala-global", "refused:KNOWN_ISSUES PJ1", {"Projector": ".T.", "Theta": "2.d0", "Beta": "2.d0", "Ltau": "1"}, note="Tau_p reads host udvl/udvr")]
CASES += [neg("mv-global-neg", "mv-global-discrete", FAULT), neg("mv-hmc-neg", "mv-hmc", {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "lang"}),
          neg("mv-mala-global-neg", "mv-mala-global", {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "lang"})]
