# Tempering on the GPU path (TEMPERING without PARALLEL_PARAMS).  Runner gpu_cases.py --groups N --mpi N
# (Temp_k: ham_U = 4 - 0.5 k, one rank per replica): GPU path vs ALF_GPU_DISABLE=1, same seeds, every Temp_k compared
# (confout byte-identical, other files incl. the tempering acceptance within the e2e rule).  Exchange every sweep.
SP = {"ham_name": '"Spin_Peierls"', "Model": '"Spin_Peierls"', "L1": "6", "L2": "6", "Beta": "2.d0", "ham_U": "1.5d0",
      "ham_Lambda": "0.1d0", "ham_omega0": "0.5d0", "N_SUN": "2", "N_FL": "1"}
S = {"L1": "4", "L2": "4", "NSweep": "4", "NBin": "2", "N_Tempering_frequency": "1", "N_exchange_steps": "1",
     "mpi_per_parameter_set": "1"}
DLY = {"Sequential_scheme": '"delayed"', "N_delay": "4"}
SUB = {"Sequential_scheme": '"submatrix"', "N_delay": "4"}
FAULT = {"ALF_GPU_DEBUG": "1", "ALF_GPU_FAULT": "temper"}
Z2T = {"ham_name": '"Z2_Matter"', "Model": '"Z2_Matter"', "Beta": "2.d0", "Ltau": "0", "Global_tau_moves": ".T.", "_temp_key": "ham_K"}
def c(label, edits=None, expect="works", env=None, note=""):
    e = dict(S); e.update(edits or {})
    return (label, e, expect, env or {}, note)
CASES = [
    c("tp-mz-std"), c("tp-mz-dly4", DLY), c("tp-mz-sub4", SUB),
    c("tp-su2-sub4", dict(SUB, Mz=".F.")),
    c("tp-mz-ltau0", {"Ltau": "0"}),
    c("tp-mz-nex3", {"N_exchange_steps": "3"}),
    c("tp-mz-nodet", {"Tempering_calc_det": ".F."}, "stops",
      note="S0-only weight is wrong for Hubbard U replicas: the CPU path stops too (unstable); both paths must stop alike"),
    c("tp-sp-sub4", dict(SP, **SUB), note="Spin_Peierls 6x6"),
    c("tp-mz-8x8-sub16", {"L1": "8", "L2": "8", "Sequential_scheme": '"submatrix"', "N_delay": "16"}, note="bigger (device runs)"),
    # Tempering_calc_det = .F.: the weight is the action ratio only, valid when the replicas differ in S0 only.  Z2_Matter with
    # ham_K = 1 + 0.5 k (plaquette term of the gauge field; the fermion determinant does not depend on it).  Same replicas with the
    # determinant as the reference case.
    c("tp-z2-det", dict(Z2T, Tempering_calc_det=".T."), note="Z2_Matter, replicas differ in ham_K, with determinant"),
    c("tp-z2-nodet", dict(Z2T, Tempering_calc_det=".F."), note="Z2_Matter, replicas differ in ham_K, action-only weight"),
    c("tp-z2-nodet-neg", dict(Z2T, Tempering_calc_det=".F."), "FAIL", FAULT, note="negative control for the action-only exchange"),
    # HMC with the tempering exchange (the stale-L_Forces bug HF1 is fixed on the CPU path): GPU path vs CPU path
    c("tp-hmc", {"Continuous": ".T.", "HMC": ".T.", "Sequential": ".F.", "Mz": ".F.", "Leapfrog_steps": "2", "Ltau": "0"}, "works", {"P25_CONFOUT_NUMERIC": "1"}, note="HMC + tempering exchange"),
    c("tp-neg-temper", {}, "FAIL", FAULT, note="negative control: stale nsigma_d after the exchange"),
]
