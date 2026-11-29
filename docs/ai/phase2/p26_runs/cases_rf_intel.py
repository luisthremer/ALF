# rf-intel: features refused on GPU=intel until the Max 1550 check: global tau moves, Propose_S0, projector (the Langevin and
# field-type-3 cases are cases_langevin.py / cases_type3.py).  Same cases as the gpu_e2e.py list, runner ../p25_runs/p25_run.py.
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cases_p26 import c
PROJ = {"Projector": ".T.", "Theta": "2.d0", "Beta": "2.d0"}
GT = {"Global_tau_moves": ".T.", "N_Global_tau": "3", "Nt_sequential_start": "3", "Nt_sequential_end": "12"}
Z2 = {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"', "Beta": "2.d0", "Ltau": "0"}
DL = {"Sequential_scheme": '"delayed"', "N_delay": "4"}
SB = {"Sequential_scheme": '"submatrix"', "N_delay": "4"}
CASES = [
    c("mz-gtau-N3", "works", {"Global_tau_moves": ".T.", "N_Global_tau": "3", "Nt_sequential_start": "1", "Nt_sequential_end": "16"}),
    c("mz-gtau-range", "works", GT),
    c("mz-gtau-range-delayed-N4", "works", dict(GT, **DL)),
    c("mz-gtau-range-submatrix-N4", "works", dict(GT, **SB)),
    c("z2-gtau", "works", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4")),
    c("z2-gtau-delayed-N4", "works", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4", **DL)),
    c("mz-propose-s0", "works", {"Propose_S0": ".T."}),
    c("mz-propose-s0-delayed-N4", "works", dict({"Propose_S0": ".T."}, **DL)),
    c("mz-propose-s0-submatrix-N4", "works", dict({"Propose_S0": ".T."}, **SB)),
    c("z2-propose-s0", "works", dict(Z2, Propose_S0=".T.")),
    c("proj-mz", "works", PROJ),
    c("proj-su2", "works", dict(PROJ, Mz=".F.")),
    c("proj-mz-ltau0", "works", dict(PROJ, Ltau="0")),
    c("proj-mz-delayed-N4", "works", dict(PROJ, **DL)),
    c("proj-su2-submatrix-N4", "works", dict(PROJ, Mz=".F.", **SB)),
    c("proj-su2-nwrap25", "works", dict(PROJ, Mz=".F.", Nwrap="25")),
    c("proj-su2-theta5", "works", dict(PROJ, Mz=".F.", Theta="5.d0")),
    c("mod-plain-vanilla-proj", "works", {"ham_name": '"Hubbard_Plain_Vanilla"', "Model": '"Hubbard_Plain_Vanilla"', "Beta": "1.d0", "Dtau": "0.05d0", "Projector": ".T.", "Ltau": "0"}),
    c("hub-mz-4x4", "works"),
    # negative control: no G restore after a rejected multi-flip move, must be seen (FAIL = the check can fail)
    c("fault-gtau", "FAIL", dict(Z2, Global_tau_moves=".T.", N_Global_tau="4"), {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "gtau"}, "negative control"),
]
