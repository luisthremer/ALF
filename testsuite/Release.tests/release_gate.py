#!/usr/bin/env python3
"""Release gate of ALF Warp (ticket luisthremer/ALF#59, spec #49 "Testing Decisions"): one report that decides the tag.

The gate has parts; each part runs on the machine that has the build and writes one result file (JSON) into a results
folder. `report` reads all result files and decides: green only if every required result is there, passed, comes from one
commit, and every planted defect of REQUIRED_PLANTS was seen to fail with this version of the gate. See README.md here.

  pack      --out TAR                 git archive of HEAD with the file GATE_COMMIT (ship this to the machines)
  build     --src DIR --label L --config "GNU noMPI" [--setup CMD] [--ctest] [--plant P]
            copies DIR to WORK/build-L, sources configure.sh, make lib program; with --ctest also the full ctest with
            the exact tests (ALF_EXACT_TESTS=ON). Results "build" and "ctest".
  machine   --src DIR --work W --results R --compiler C --mode M [--gpu host] [--stab S] [--jobs 4]
            machine gate (spec #82): the build part with --ctest for configure.sh "C M [S] NO-INTERACTIVE GPU=..."
            (ctest -j JOBS), then RESULTS/tests/<test>.json per ctest test (status passed, failed, skipped or not run;
            machine, compiler, mode, GPU, commit, seed files of the test's directory) and RESULTS/verdict.json.
            Exit 0 only if the build passed and every test passed (a skip is not a pass). Results "build", "ctest".
            On a GPU machine (ticket #90): --gpu-lock FILE is taken without waiting; a held lock or a compute process
            on the GPU stops the run before the build with exit 3 (REFUSED). A device build (--gpu nvidia/intel/amd)
            gets REPLAY and, after the ctest, the device checks device-coverage, device-stats-<model> (--stats-models,
            device path against a separate CPU build of the same source, ticket #96) and device-hostpath-<model> (against
            the host path of the same binary) as test files of their own.
            Tests outside the ctest (ticket #97): --debug (DEBUG build; GPU=host also gate-planted-44), --stab S (noMPI:
            gate-compare-stab against a default-stabilisation build), --ed (gate-ed: test_vs_ed), --lowrank-full (test
            models and the ctest lowrank-compare-schemes-full).
  remote    --tar T --hosts H.json --try h1,h2 --results R -- <machine options>
            the machine gate on h1 over ssh (copy, run detached, poll, fetch, remove the run folder); h2 if h1 refuses.
  coverage  --exe E --src DIR --label L      each supported model, Ltau 1 and 0, coverage_strict on: a device backend,
            no host variant in the DEVICE COVERAGE box, "Host variants: 0", the run does not stop.
  measure   --exe E --src DIR --label L --model M     one run with fresh seeds; writes means and jackknife covariance
            of energy, density, spin correlation and one time-displaced observable (no result of its own).
  compare   --gpu FILE --cpu FILE        GPU measurement against CPU measurement: means with errors, never bins;
            Hotelling T2 (the chi-square of the difference with the estimated covariance), passed if p >= the two-sided
            3-sigma probability 0.0027. Result "stats".
  ed        --exe E --src DIR --label L      test_vs_ed (testsuite/test_vs_ed/test_specs.yaml) for the tests in device
            scope (finite T, discrete fields, sequential): energy extrapolated in dtau^2 against exact diagonalisation,
            the criteria of analysis.py (max_delta, max_sigma); a test left out by --only is a skip (no pass). Result "ed".
  clean     --tree DIR                no development-process file (path patterns and content markers below). Result "clean".
  investigate --results DIR --attempt ID --note TEXT   the logged investigation of one attempt that failed, was refused
            or did not run (see report).
  report    RESULTS... [--out FILE]   the report and the decision; exit status 0 only if green.

Common: --work DIR (scratch), --results DIR (where the result file goes), --mpiexec "mpiexec -n 2", --plant ID (a planted
defect of PLANTS: the result is marked planted and counts only as evidence that the check fails). Every result has
"ran": a check that did not come to its decision is a skip, never a pass, and no planted evidence (ticket #87).
Every result is a new file (an attempt, with an "id"); nothing is overwritten. A failed, refused or skipped attempt keeps
its label red until its investigation is logged (investigate), also when a later attempt passes.
Pure Python 3 (no numpy, no yaml): runs on the login and compute nodes of the GPU machines as they are.
"""
import argparse
import fnmatch
import hashlib
import json
import math
import os
import re
import secrets
import shlex
import shutil
import socket
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "Accel.tests"))
from coverage_matrix import SUPPORTED, MODEL_EDITS, parse_box  # noqa: E402  (the supported models of spec #37)

# ---------------------------------------------------------------------------------------------------------------- what is required
BUILDS = ("gnu-cpu", "intel-cpu", "max1550", "a30")       # spec #49: GNU and Intel for the CPU, the Max 1550, the A30
GPUS = ("max1550", "a30")
GPU_VARIANTS = ("mpi", "stab3", "log")                    # one MPI run per GPU machine; STABLOG and STAB3 on the GPU
P3SIGMA = math.erfc(3.0 / math.sqrt(2.0))                 # 0.0027: two-sided probability outside 3 sigma
EXACT_TESTS = ("exact-u0-free-fermions", "exact-u0-control-mu", "exact-u0-control-beta", "exact-enum-vs-qmc",
               "exact-enum-control-U", "exact-fixed-config", "exact-fixed-config-control-field",
               "exact-fixed-config-control-ratio", "exact-global-move", "exact-global-move-control",
               "exact-mala-sequential", "exact-mala-global-tau", "exact-mala-global", "exact-mala-control-bias",
               "exact-fock-vs-enum", "exact-hmc-vs-exact", "exact-hmc-control-U", "exact-z2-matter-s0-gauge",
               "exact-z2-matter-s0-matter", "exact-z2-matter-s0-control", "exact-bond-phonon-config",
               "exact-bond-phonon-config-control-field", "exact-bond-phonon-config-control-product",
               "exact-bond-phonon-sampling", "exact-bond-phonon-control-lambda")
# exact tests that device builds (GPU=nvidia, intel, amd) do not register: global MALA is too slow on the device for its statistics (CI-2),
# the test model Bond_Phonon has not been run there (Model.tests)
HOST_ONLY_EXACT = ("exact-mala-global",) + tuple(n for n in EXACT_TESTS if n.startswith("exact-bond-phonon-"))
# what the machine of a release label implies (CX20): the MACHINE words of configure.sh, its GPU= and the backend that the
# binary writes into info
IDENTITY = {"gnu-cpu": (("GNU",), "none", None), "intel-cpu": (("INTEL", "INTELLLVM", "INTELX"), "none", None),
            "max1550": (("INTELLLVM", "INTELX", "SUPERMUCNG2", "PVC"), "intel", "ONEMKL"),
            "a30": (("PGI", "HELMAGPU"), "nvidia", "CUDA")}
# pipeline configurations (.github/workflows/tests.yml, tests-broad.yml) the machine gate cannot reproduce on our machines
# (ticket #91; checked 2026-12-08): only GitHub builds them. The gate names them in every verdict.
NOT_LOCAL = ("classic ifort (MACHINE Intel; CI images bookworm-intel-2024.2, bullseye-intel): oneAPI 2025.3 (melmac) and "
             "2026.2 (intel) have ifx only",
             "PGI 24.9 (MACHINE PGI; CI image bookworm-pgi-24-09) and PGI 21.3 (bullseye-pgi-21-03): local NVHPC is 25.5 "
             "(maksim) and 26.11 (nividia)",
             "HDF5 builds (CI config HDF5): the machine gate has no HDF5 option, the exact tests read the text bin files")


def required():
    """(check, label) of every result the green report needs"""
    r = [("build", b) for b in BUILDS] + [("ctest", b) for b in BUILDS] + [("coverage", g) for g in GPUS]
    r += [("stats", "%s/%s" % (g, m)) for g in GPUS for m in SUPPORTED]
    r += [("stats", "%s-%s/Hubbard" % (g, v)) for g in GPUS for v in GPU_VARIANTS]
    r += [("ed", g) for g in GPUS] + [("clean", "branch")]
    return r


# planted defects: id -> (check it must make fail, what it does). Source patches: (file, old, new, count of old).
PLANTS = {
    "syntax": ("build", "a line that is not Fortran at the end of Prog/main.F90"),
    "no-exact": ("ctest", "the testsuite configured without ALF_EXACT_TESTS: the exact tests are not run"),
    "cpu-weight": ("ctest", "host update: Metropolis weight x 1.1 (upgrade_mod.F90), wrong Markov chain"),
    "skip-test": ("ctest", "release-gate-selftest gets SKIP_RETURN_CODE 0: it runs, passes and is reported skipped "
                  "(a skip is not a pass)"),
    "global-moves": ("coverage", "Global_moves = .T. in the runs: a host variant (global moves on the host)"),
    "host-backend": ("coverage", "a GPU=host build reported as a device build"),
    "shift-coupling": ("stats", "the GPU run uses the model's coupling (COUPLING) x 1.1 while it records the nominal "
                       "parameters"),
    "stale-seeds": ("stats", "the GPU run takes the seeds of Scripts_and_Parameters_files/Start instead of fresh ones"),
    "device-update": ("stats", "device local update: acceptance ratio x 1.1 in Gpu_local_ratio (gpu_update_mod.F90), "
                      "wrong Markov chain on the device only"),
    "gpu-build": ("stats", "Hubbard interaction x 1.1 under -DALF_GPU (Ham_V): wrong in both paths of a device build "
                  "(device path and host path agree), right in a CPU build; seen only against the separate CPU build "
                  "(machine gate device-stats-Hubbard, ticket #96)"),
    "nompi-binary": ("stats", "a noMPI binary (build of the mpi label with a noMPI configure line) run with mpiexec "
                     "under the mpi label"),
    "ed-shift-U": ("ed", "the runs use ham_U x 1.1 while they record the nominal parameters"),
    "process-file": ("clean", "a ledger file docs/ai/readability/GPU_LEDGER.md added to the tree"),  # removed-path data
}
REQUIRED_PLANTS = tuple((check, pid) for pid, (check, _) in PLANTS.items())
SOURCE_PLANTS = {
    "syntax": [("Prog/main.F90", None, "\nthis line is not Fortran (planted defect)\n", 0)],
    "cpu-weight": [("Prog/montecarlo/update/local/upgrade_mod.F90", "Weight = S0_ratio * T0_proposal_ratio * abs(",
                    "Weight = 1.1d0 * S0_ratio * T0_proposal_ratio * abs(", 1)],
    "skip-test": [("testsuite/Release.tests/CMakeLists.txt", None,
                   "\nset_tests_properties(release-gate-selftest PROPERTIES SKIP_RETURN_CODE 0)   # planted defect\n", 0)],
    "device-update": [("Prog/montecarlo/update/local/gpu_update_mod.F90", "ratio(1) = Ratiotot * prev(1)",
                       "ratio(1) = 1.1d0 * Ratiotot * prev(1)", 1)],
    "gpu-build": [("Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90", "Ham_U_vec = Ham_U_vec/real(N_SUN,kind(0.d0))",
                   "Ham_U_vec = Ham_U_vec/real(N_SUN,kind(0.d0))\n#ifdef ALF_GPU\n             Ham_U_vec = 1.1d0 * Ham_U_vec"
                   "   ! planted defect\n#endif", 1)],
}
# the coupling a hidden shift changes, per model (namelist the model reads, key)
COUPLING = {"Hubbard": ("VAR_Hubbard:ham_U",), "Hubbard_Plain_Vanilla": ("VAR_Hubbard_Plain_Vanilla:ham_U",),
            "Kondo": ("VAR_Kondo:ham_JK",), "tV": ("VAR_tV:ham_V",),
            "Spin_Peierls": ("VAR_Spin_Peierls:ham_Jx", "VAR_Spin_Peierls:Ham_Jy"),   # J = (Jx, Jy): both components
            "Z2_Matter": ("VAR_Z2_Matter:Ham_K",), "LRC": ("VAR_LRC:ham_U",)}
SHIFT = 1.1

# development-process files (spec #49 cleanup: agent notes, ledgers, state files, tickets, manager tools, harness
# wrappers for our machines, the GPU ledger, agent definitions); written here from the spec, independent of the cleanup script
PROCESS_PATHS = (".readability-notes/*", "docs/ai/readability/*", "docs/ai/phase2/*", "docs/agents/*",  # removed-path data
                 "manager_tools/*", "*GPU_LEDGER*", "*LEDGER*.md", "*STATE.md", "*STATE_LOG*", "*HANDOFF*", "*_BRIEF.md",  # removed-path data
                 "*TICKET*", "*.sbatch", "docs/ai/EXPERIMENT_PROTOCOL.md", "docs/archive/BRANCHING.md")  # removed-path data
PROCESS_MARKERS = ("SendMessage", "steering session", "WARP_WORKER_BRIEF", "TICKET_SESSION", "GPU_LEDGER", "rd-night",
                   "manager_tools", "ListAgents")  # removed-path data
CLEAN_EXEMPT = ("testsuite/Release.tests/*",)   # the gate names the patterns it looks for

# runs
STATS_PARAMS = {"L1": "4", "L2": "4", "Beta": "2.d0", "Dtau": "0.1d0", "Nwrap": "10", "NSweep": "40", "NBin": "44",
                "Ltau": "1"}
COVERAGE_PARAMS = {"L1": "4", "L2": "4", "Beta": "1.d0", "NSweep": "1", "NBin": "1", "Accel_file": '"accel"'}
ACCEL = '&ACCEL\nSequential_scheme = "auto"\ncoverage_strict = .true.\n/\n'
ACCEL_HOST = '&ACCEL\ngpu_disable = .true.\n/\n'   # the host path of a GPU build (machine gate: the CPU side of the statistics)
DEVICE_GPUS = ("nvidia", "intel", "amd")              # GPU= of configure.sh that builds a device backend
# sign-free set-ups for the statistics (the Start values of tV and LRC have a sign problem: mean sign 0.02 and 0.34)
# LRC: long autocorrelation, rare large bins: more sweeps per bin. Spin_Peierls: the Start phonon frequency 0.25 gives
# drifts over thousands of sweeps (null pairs p < 1e-3), Ham_omega0 = 1 mixes (null calibration, PR of #59).
# Spin_Peierls and Z2_Matter: at 40 x 44 sweeps the coupling x 1.1 was not seen (p 0.59 on the Max 1550; 0.001-0.034 on
# the CPU), so more statistics: with these the CPU plant pairs give p <= 4e-6 (Spin_Peierls) and <= 3.5e-7 (Z2_Matter)
STATS_EDITS = {"tV": {"N_SUN": "2", "ham_V": "1.d0"}, "LRC": {"ham_chem": "0.d0", "NSweep": "200", "NBin": "84"},
               "Spin_Peierls": {"VAR_Spin_Peierls:Ham_omega0": "1.0", "NSweep": "100", "NBin": "484"},
               "Z2_Matter": {"NSweep": "100", "NBin": "164"}}
ENERGY_FILE = {"Spin_Peierls": "Pot_scal", "Z2_Matter": "Flux_scal"}   # models without Ener_scal: their energy term
DENSITY_FILE = {"Spin_Peierls": "Dimer_eq"}   # a spin model: no density, its bond (dimer) correlation instead
# pre-registered options (review of PR 78, item 4): the report refuses a required result made with any other value
# (statistics cut, tests skipped, a host scope). Fixed before the round; a change here changes the gate sha and needs
# all plants again. build/ctest: the user's --cmake-args / --ctest-args (not the machine gate's own -j and junit file)
REGISTERED = {"build": {"cmake_args": "", "ctest_args": ""}, "ctest": {"cmake_args": "", "ctest_args": ""},
              "stats": {"skip": 4, "rebin": 4, "nbin": 0, "cpu_skip": 4, "cpu_rebin": 4, "cpu_nbin": 0},
              "ed": {"nbin_scale": 1.0, "only": "", "allow_host": False, "scope": "device"}}
# smallest ctest total per build (round 6 of #59: 173 tests on the CPU, 267 with the GPU tests); fewer is refused.
# 2026-12-11: GNU noMPI on macOS lists 232, the A30 (DEBUG) 373-376
CTEST_MIN = {"gnu-cpu": 173, "intel-cpu": 173, "max1550": 267, "a30": 267}
# label suffix of a GPU variant -> configure word and the define its binary writes into info (item 5)
VARIANT = {"mpi": "MPI", "stab3": "STAB3", "log": "LOG"}
CPU_BUILDS = tuple(b for b in BUILDS if b not in GPUS)
ED_OUT_OF_SCOPE = ("Projector", "Continuous", "Langevin", "HMC", "Global_moves", "Global_MALA_moves", "Global_tau_moves")


def gate_sha():
    return hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:12]


# ---------------------------------------------------------------------------------------------------------------- statistics
def jackknife(values, signs):
    """values[b][q] = O*s of bin b, signs[b] = s (or signs[b][q], one sign per quantity): estimate sum(O s)/sum(s) per q
    and its jackknife covariance"""
    n, nq = len(values), len(values[0])
    sg = [list(s) if isinstance(s, (list, tuple)) else [s] * nq for s in signs]
    so = [sum(v[q] for v in values) for q in range(nq)]
    ss = [sum(s[q] for s in sg) for q in range(nq)]
    mean = [so[q] / ss[q] for q in range(nq)]
    jk = [[(so[q] - values[b][q]) / (ss[q] - sg[b][q]) for q in range(nq)] for b in range(n)]
    jm = [sum(j[q] for j in jk) / n for q in range(nq)]
    cov = [[(n - 1.0) / n * sum((j[p] - jm[p]) * (j[q] - jm[q]) for j in jk) for q in range(nq)] for p in range(nq)]
    return mean, cov


def rebin(values, signs, k):
    n, nq = len(values) // k, len(values[0])
    v = [[sum(values[b * k + i][q] for i in range(k)) / k for q in range(nq)] for b in range(n)]
    return v, [[sum(signs[b * k + i][q] for i in range(k)) / k for q in range(nq)] for b in range(n)]


def binned(values, signs, k):
    """mean and covariance from blocks of k bins; the error of each quantity is the largest over the block sizes 1, 2, 4,
    ... that leave at least 10 blocks (binning analysis: autocorrelation not resolved by k is not hidden), the
    correlations those of block size k"""
    vb, sb = rebin(values, signs, k)
    mean, cov = jackknife(vb, sb)
    big = [c[i][i] for i, c in enumerate([cov] * len(cov))]
    j = 1
    while len(values) // j >= 10:
        _, cj = jackknife(*rebin(values, signs, j))
        big = [max(b, cj[i][i]) for i, b in enumerate(big)]
        j *= 2
    f = [math.sqrt(b / cov[i][i]) if cov[i][i] > 0 else 1.0 for i, b in enumerate(big)]
    # blocks of k bins can cancel exactly (bins 1, -1, 1, ...): the error then comes from the other block sizes alone
    return mean, [[big[i] if i == j and cov[i][i] <= 0 else cov[i][j] * f[i] * f[j] for j in range(len(f))]
                  for i in range(len(f))], len(vb)


def _betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        for aa in (m * (b - m) * x / ((qam + m2) * (a + m2)), -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))):
            d = 1.0 + aa * d
            d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
            c = 1.0 + aa / c
            c = c if abs(c) > 1e-300 else 1e-300
            h *= d * c
        if abs(d * c - 1.0) < 1e-15:
            break
    return h


def betainc(a, b, x):
    """regularized incomplete beta I_x(a, b)"""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lbt) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lbt) * _betacf(b, a, 1.0 - x) / b


def f_cdf(x, d1, d2):
    return betainc(d1 / 2.0, d2 / 2.0, d1 * x / (d1 * x + d2)) if x > 0 else 0.0


def chi2_sf(x, k):
    if k != 1:
        raise ValueError("chi2_sf: only one degree of freedom")
    return math.erfc(math.sqrt(x / 2.0))


def _solve(a, b):
    """a x = b by Gauss-Jordan with partial pivoting (small symmetric positive matrices)"""
    n = len(b)
    m = [list(a[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        m[c], m[p] = m[p], m[c]
        if m[c][c] == 0.0:
            raise ZeroDivisionError("singular covariance")
        for r in range(n):
            if r != c:
                f = m[r][c] / m[c][c]
                m[r] = [m[r][k] - f * m[c][k] for k in range(n + 1)]
    return [m[i][n] / m[i][i] for i in range(n)]


def independent(c, idx, tol=1e-6):
    """the quantities of idx whose variance is not explained by the ones before them (pivoted Cholesky of the
    correlation matrix, residual fraction > tol): (kept, dropped)"""
    keep, dropped, L = [], [], {}
    for i in idx:
        r = {j: c[i][j] / math.sqrt(c[i][i] * c[j][j]) for j in idx}
        v = r[i] - sum(L[k][i] ** 2 for k in keep)
        if v <= tol:
            dropped.append(i)
            continue
        L[i] = {j: (r[j] - sum(L[k][i] * L[k][j] for k in keep)) / math.sqrt(v) for j in idx}
        keep.append(i)
    return keep, dropped


def finite(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def compare_means(a, b):
    """two measurements {names, mean, cov, nbins}: per quantity z, Hotelling T2 over the quantities with variance, its
    p-value (F-corrected for the estimated covariance), and the decision p >= P3SIGMA; a quantity with no variance in
    either run must agree to 1e-10 relative. T2 leaves out a quantity that depends linearly on the others. Its own z**2 is
    never above the T2 of the others if its mean obeys the same relation, so it is held to the same limit (CX19)"""
    if a["names"] != b["names"]:
        return {"passed": False, "why": "different quantities %s / %s" % (a["names"], b["names"]), "p": 0.0, "z": []}
    if not all(finite(x) for m in (a, b) for x in list(m["mean"]) + [y for row in m["cov"] for y in row]):
        return {"passed": False, "why": "a mean or covariance is not a finite number", "p": 0.0, "z": []}
    names, out, keep, bad = a["names"], [], [], []
    d = [x - y for x, y in zip(a["mean"], b["mean"])]
    c = [[a["cov"][i][j] + b["cov"][i][j] for j in range(len(d))] for i in range(len(d))]
    for i, n in enumerate(names):
        scale = max(1.0, abs(a["mean"][i]))
        if c[i][i] <= (1e-12 * scale) ** 2:
            ok = abs(d[i]) <= 1e-10 * scale
            out.append((n, None))
            if not ok:
                bad.append("%s exact in both runs but differs by %.3g" % (n, d[i]))
        else:
            keep.append(i)
            out.append((n, d[i] / math.sqrt(c[i][i])))
    keep, dropped = independent(c, keep)
    out = [(n, z) if i not in dropped else (n + " (linearly dependent on the others, not in T2)", z)
           for i, (n, z) in enumerate(out)]
    p_dim = len(keep)
    nu = a["nbins"] + b["nbins"] - 2
    t2, p = 0.0, 1.0
    if p_dim:
        if nu - p_dim + 1 <= 0:
            return {"passed": False, "why": "too few bins", "p": 0.0, "z": out}
        cs = [[c[i][j] for j in keep] for i in keep]
        ds = [d[i] for i in keep]
        t2 = sum(x * y for x, y in zip(ds, _solve(cs, ds)))
        if t2 < 0:
            return {"passed": False, "why": "covariance not positive (T2 %.3g)" % t2, "p": 0.0, "z": out}
        for i in dropped:
            t2 = max(t2, d[i] ** 2 / c[i][i])
        f = (nu - p_dim + 1.0) / (nu * p_dim) * t2
        p = 1.0 - f_cdf(f, p_dim, nu - p_dim + 1)
    if not (finite(t2) and finite(p)):
        return {"passed": False, "why": "T2 %r or p %r not a finite number" % (t2, p), "p": 0.0, "z": out}
    passed = not bad and p >= P3SIGMA
    return {"passed": passed, "why": "; ".join(bad), "t2": t2, "dof": p_dim, "nu": nu, "p": p, "z": out}


# ---------------------------------------------------------------------------------------------------------------- yaml subset
def _scalar(s):
    s = s.strip()
    if s.startswith("{") and s.endswith("}"):
        return {k.strip(): _scalar(v) for k, v in (x.split(":", 1) for x in s[1:-1].split(",") if x.strip())}
    if len(s) >= 2 and s[0] == s[-1] and s[0] in "\"'":
        return s[1:-1]
    if s in ("true", "True"):
        return True
    if s in ("false", "False"):
        return False
    for t in (int, float):
        try:
            return t(s)
        except ValueError:
            pass
    return s


def read_yaml(text):
    """the subset of YAML that test_specs.yaml uses: block mappings and lists, flow mappings, anchors, aliases, merge keys"""
    lines = []
    for raw in text.splitlines():
        s = raw.split(" #")[0].rstrip() if not raw.lstrip().startswith("#") else ""
        if s.strip():
            lines.append((len(s) - len(s.lstrip()), s.strip()))
    anchors = {}

    def value(tok, i, ind):
        """a value after 'key:' or '- ': inline token tok, block content from line i deeper than ind"""
        anchor = None
        if tok.startswith("&"):
            anchor, _, tok = tok.partition(" ")
            anchor = anchor[1:]
        if tok.startswith("*"):
            v = anchors[tok[1:]]
        elif tok:
            v = _scalar(tok)
        elif i < len(lines) and lines[i][0] > ind:
            v, i = block(i, lines[i][0])
        else:
            v = None
        if anchor:
            anchors[anchor] = v
        return v, i

    def block(i, ind):
        if lines[i][1].startswith("- "):
            out = []
            while i < len(lines) and lines[i][0] == ind and lines[i][1].startswith("- "):
                rest = lines[i][1][2:].strip()
                if re.match(r"^(&\S+\s+)?[\w<]+:", rest) or re.match(r"^&\S+$", rest):
                    # a mapping that starts on the dash line: re-indent it as a block
                    anchor = rest[1:] if rest.startswith("&") and " " not in rest else None
                    sub = ind + 2
                    if anchor:
                        v, i = block(i + 1, lines[i + 1][0])
                        anchors[anchor] = v
                    else:
                        lines[i] = (sub, rest)
                        v, i = block(i, sub)
                    out.append(v)
                else:
                    v, i = value(rest, i + 1, ind)
                    out.append(v)
            return out, i
        out = {}
        while i < len(lines) and lines[i][0] == ind and not lines[i][1].startswith("- "):
            k, _, tok = lines[i][1].partition(":")
            v, i = value(tok.strip(), i + 1, ind)
            if k == "<<":
                out.update({kk: vv for kk, vv in v.items() if kk not in out})
            else:
                out[k.strip()] = v
        return out, i

    v, _ = block(0, lines[0][0])
    return v


# ---------------------------------------------------------------------------------------------------------------- ALF runs
def fmt(v):
    if isinstance(v, bool):
        return ".T." if v else ".F."
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return repr(v) + ("d0" if "e" not in repr(v) else "").replace("e", "d")
    if isinstance(v, str) and not v.startswith('"') and not re.match(r"^[-+0-9.]", v) and not v.startswith("."):
        return '"%s"' % v
    return str(v)


def set_params(text, edits):
    """edits {key: value} set the key in every namelist that has it; {"VAR_X:key": value} only in the namelist &VAR_X"""
    for k, v in edits.items():
        nml, _, key = k.rpartition(":")
        pat = re.compile(r"(?mi)^(\s*%s\s*=\s*)[^\s!]+" % re.escape(key))
        if nml:
            m = re.search(r"(?mis)^&%s\b.*?^/" % re.escape(nml), text)
            block, n = pat.subn(lambda x: x.group(1) + v, m.group(0)) if m else ("", 0)
            text = text[:m.start()] + block + text[m.end():] if n else text
        else:
            text, n = pat.subn(lambda x: x.group(1) + v, text)
        if n == 0:
            raise SystemExit("cannot set %s in the parameters" % k)
    return text


def get_param(text, k):
    nml, _, key = k.rpartition(":")
    if nml:
        text = re.search(r"(?mis)^&%s\b.*?^/" % re.escape(nml), text).group(0)
    return float(re.search(r"(?mi)^\s*%s\s*=\s*([^\s!]+)" % re.escape(key), text).group(1).lower().replace("d", "e"))


def fresh_seeds(n):
    return [secrets.randbelow(2 ** 30 - 1) + 1 for _ in range(n)]


def prepare(src, d, edits, accel, seeds_mode):
    """run folder d: parameters of Start with edits, the acceleration file, seeds fresh or from Start"""
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    start = os.path.join(src, "Scripts_and_Parameters_files", "Start")
    open(os.path.join(d, "parameters"), "w").write(set_params(open(os.path.join(start, "parameters")).read(), edits))
    if accel:
        open(os.path.join(d, "accel"), "w").write(accel)
    start_seeds = open(os.path.join(start, "seeds")).read()
    seeds = start_seeds if seeds_mode == "start" else "\n".join(str(s) for s in fresh_seeds(len(start_seeds.split()))) + "\n"
    open(os.path.join(d, "seeds"), "w").write(seeds)
    return {"seeds_sha": hashlib.sha256(seeds.encode()).hexdigest()[:16],
            "start_seeds_sha": hashlib.sha256(start_seeds.encode()).hexdigest()[:16]}


def run_env():
    env = {k: v for k, v in os.environ.items() if not k.startswith(("ALF_GPU_", "ALF_CGR_", "ALF_REPLAY", "ALF_HIP_", "ALFSH_",
                                                                     "ALFSB_", "ALF_UNSTABLE_", "ALF_SHM_"))}
    env.setdefault("OMP_NUM_THREADS", "1")
    return env


class GpuLock:
    """with GpuLock(path): flock(2) on the shared lock file of a GPU machine (the same lock as `flock FILE` in shell
    scripts), then wait while nvidia-smi shows a compute process of someone else; no-op without a path"""

    def __init__(self, path):
        self.path, self.f = path, None

    def __enter__(self):
        if not self.path or HELD_LOCK:   # the machine gate holds the lock for its whole run
            return self
        import fcntl
        self.f = open(os.path.expanduser(self.path), "a")
        while True:
            fcntl.flock(self.f, fcntl.LOCK_EX)
            p = subprocess.run(["nvidia-smi", "--query-compute-apps=pid", "--format=csv,noheader"], capture_output=True,
                               text=True) if shutil.which("nvidia-smi") else None
            if p is None or not p.stdout.strip():
                return self
            fcntl.flock(self.f, fcntl.LOCK_UN)
            print("foreign GPU process (%s), waiting" % p.stdout.split(), file=sys.stderr)
            time.sleep(30)

    def __exit__(self, *exc):
        if self.f:
            import fcntl
            fcntl.flock(self.f, fcntl.LOCK_UN)
            self.f.close()
        return False


GPU_LOCK = None   # set from --gpu-lock
HELD_LOCK = None  # the open lock file while the machine gate holds the lock
REFUSED = 3       # exit status of a machine run that did not start (GPU lock held, foreign GPU process): try another machine


def gpu_processes():
    """['pid P (program, memory)'] of every compute process on the GPU: nvidia-smi on an NVIDIA machine; elsewhere the
    processes that have a render node /dev/dri/renderD* open (without root only the processes of this user are visible)"""
    if shutil.which("nvidia-smi"):
        p = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,process_name,used_memory", "--format=csv,noheader"],
                           capture_output=True, text=True)
        if p.returncode != 0:
            return ["nvidia-smi failed (rc %d): %s" % (p.returncode, (p.stdout + p.stderr).strip()[:200])]
        return ["pid %s (%s)" % (l.split(",")[0].strip(), ", ".join(x.strip() for x in l.split(",")[1:]))
                for l in p.stdout.splitlines() if l.strip()]
    out = []
    for pid in os.listdir("/proc") if os.path.isdir("/proc") else []:
        if not pid.isdigit() or int(pid) == os.getpid():
            continue
        try:
            fds = [os.readlink(os.path.join("/proc", pid, "fd", f)) for f in os.listdir(os.path.join("/proc", pid, "fd"))]
            if any(f.startswith("/dev/dri/renderD") for f in fds):
                out.append("pid %s (%s)" % (pid, open(os.path.join("/proc", pid, "cmdline")).read().replace("\0", " ")[:80]))
        except OSError:
            continue
    return out


def take_gpu_lock(path, label):
    """machine gate (ticket #90): the GPU lock without waiting, then no compute process on the GPU; otherwise stop at once
    with exit status REFUSED and a message naming the cause. The lock stays held until the process ends."""
    global HELD_LOCK
    import fcntl
    f = open(os.path.expanduser(path), "a")
    why = None
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        why = "GPU lock %s is held by another run" % path
    if not why:
        procs = gpu_processes()
        if procs:
            why = "foreign GPU process on the GPU: %s" % "; ".join(procs)
    if why:
        f.close()
        print("REFUSED %s (%s): %s; nothing was built or run" % (label, socket.gethostname(), why), file=sys.stderr)
        sys.exit(REFUSED)
    HELD_LOCK = f


RC_TIMEOUT = 124   # rc of a run stopped at --timeout (as timeout(1))


def run_alf(exe, d, mpiexec, timeout):
    """(rc, info, seconds); a run that hits the timeout is stopped and has rc RC_TIMEOUT (KNOWN_ISSUES RG5)"""
    with GpuLock(GPU_LOCK):
        t0 = time.time()
        try:
            p = subprocess.run(shlex.split(mpiexec) + [exe], cwd=d, capture_output=True, text=True, timeout=timeout,
                               env=run_env())
            rc, log = p.returncode, p.stdout + p.stderr
        except subprocess.TimeoutExpired as e:
            out = [x.decode(errors="replace") if isinstance(x, bytes) else x or "" for x in (e.stdout, e.stderr)]
            rc, log = RC_TIMEOUT, "".join(out) + "\ntimeout: stopped after %g s\n" % timeout
    open(os.path.join(d, "run.log"), "w").write(log)
    info = open(os.path.join(d, "info"), errors="replace").read() if os.path.exists(os.path.join(d, "info")) else ""
    return rc, info, time.time() - t0


def backend(info):
    """('device', line), ('host', line) or (None, '') from the DEVICE COVERAGE box"""
    m = re.search(r"-+ DEVICE COVERAGE -+\n(.*?)\n -{20,}", info, re.S)
    if not m:
        return None, ""
    line = next((l.strip() for l in m.group(1).splitlines() if l.startswith(" Backend")), "")
    return ("host" if line.startswith("Backend HOST") else "device") if line else None, line


def device_run(info):
    """the run used the device: a device backend in the DEVICE COVERAGE box and the GPU path not INACTIVE (the host
    path of a GPU build, gpu_disable, keeps its device backend line)"""
    return backend(info)[0] == "device" and "GPU path (gpu_state): INACTIVE" not in info


class BadData(Exception):
    """an ALF data file the gate cannot read completely: a token that is not a finite number, a short or long file"""


# a data token: a complex pair (re, im) or one number; anything between tokens other than blanks is an error
TOKEN = re.compile(r"\(\s*([^\s,()]+)\s*,\s*([^\s,()]+)\s*\)|([^\s(),]+)")


def number(s):
    x = float(s.replace("D", "E").replace("d", "e"))   # ValueError for '*****', '1.0-100', words
    if not math.isfinite(x):
        raise ValueError(s)
    return x


def tokens(text, where=""):
    """every token of text as float or complex; BadData for NaN, Infinity, overflow stars or any other text"""
    pos, out = 0, []
    for m in TOKEN.finditer(text):
        if text[pos:m.start()].strip():
            raise BadData("%s: not a number: %r" % (where, text[pos:m.start()].strip()[:40]))
        pos = m.end()
        try:
            out.append(number(m.group(3)) if m.group(3) is not None else complex(number(m.group(1)), number(m.group(2))))
        except ValueError:
            raise BadData("%s: not a finite number: %r" % (where, m.group(0)[:40]))
    if text[pos:].strip():
        raise BadData("%s: not a number: %r" % (where, text[pos:].strip()[:40]))
    return out


def read_scal(path, nbin):
    """[(value of the first observable * sign, sign)] per bin; exactly nbin bins"""
    out = []
    for n, line in enumerate(open(path), 1):
        t = tokens(line, "%s line %d" % (path, n))
        if not t:
            continue
        if len(t) < 3:
            raise BadData("%s line %d: %d numbers, a bin has at least 3" % (path, n, len(t)))
        out.append((t[1].real, float(t[-1].real)))
    if len(out) != nbin:
        raise BadData("%s: %d bins, NBin is %d" % (path, len(out), nbin))
    return out


def read_latt(path, tau, nbin):
    """[(trace over orbitals at k* (largest |kx|+|ky|) [and tau index Ntau//2] * sign, sign)] per bin; exactly nbin
    bins, every number used, the file ends at the end of the last bin"""
    t = tokens(open(path).read(), path)
    out, i = [], 0
    try:
        while i < len(t):
            sign, norb, nunit = float(t[i].real), int(t[i + 1].real), int(t[i + 2].real)
            i += 3
            ntau = 1
            if tau:
                ntau = int(t[i].real)
                i += 2
            i += norb
            best, val = None, None
            for _ in range(nunit):
                kx, ky = t[i].real, t[i + 1].real
                i += 2
                blk = t[i:i + ntau * norb * norb]
                i += ntau * norb * norb
                nt = ntau // 2 if tau else 0
                v = sum(blk[(nt * norb + o) * norb + o].real for o in range(norb))
                key = round(abs(kx) + abs(ky), 8)
                if best is None or key > best:
                    best, val = key, v
            out.append((val, sign))
    except (IndexError, TypeError):
        raise BadData("%s: bin %d cut short" % (path, len(out) + 1))
    if i != len(t):
        raise BadData("%s: bin %d cut short" % (path, len(out)))
    if len(out) != nbin:
        raise BadData("%s: %d bins, NBin is %d" % (path, len(out), nbin))
    return out


def nominal_params(model):
    """the parameters of the statistics runs of a model (the report refuses a stats result with others)"""
    p = dict(STATS_PARAMS, **MODEL_EDITS[model])
    p.update(STATS_EDITS.get(model, {}))
    return p


def ed_point(d):
    """energy and error of one test_vs_ed run folder (review of PR 78, item 6): n_skip and N_rebin of the run's
    parameters (&VAR_errors, as testsuite/test_vs_ed/analysis.py through py_alf), then the binning analysis of binned()
    (the largest error over block sizes 1, 2, 4, ... with at least 10 blocks; py_alf takes a plain jackknife of the
    rebinned bins here). Exactly NBin bins and readable &VAR_errors, else BadData"""
    par = open(os.path.join(d, "parameters")).read()
    try:
        skip, nreb = int(get_param(par, "VAR_errors:n_skip")), int(get_param(par, "VAR_errors:N_rebin"))
    except (AttributeError, ValueError):   # no &VAR_errors block or key, or not a number
        raise BadData("%s/parameters: no n_skip / N_rebin in &VAR_errors" % d)
    b = read_scal(os.path.join(d, "Ener_scal"), int(get_param(par, "NBin")))
    if len(b) - skip < 2 * max(1, nreb):
        raise BadData("%s: %d bins, n_skip %d and N_rebin %d leave fewer than 2 blocks" % (d, len(b), skip, nreb))
    mean, cov, _ = binned([[v] for v, _ in b][skip:], [[s] for _, s in b][skip:], max(1, nreb))
    return mean[0], math.sqrt(cov[0][0])


def quantities(d, model, nbin):
    """names and per-bin vectors of the four compared quantities"""
    files = [(ENERGY_FILE.get(model, "Ener_scal"), "scal"), (DENSITY_FILE.get(model, "Den_eq"), "eq"), ("SpinZ_eq", "eq"),
             ("SpinZ_tau", "tau")]
    cols, sgns = [], []
    for f, kind in files:
        b = read_scal(os.path.join(d, f), nbin) if kind == "scal" else read_latt(os.path.join(d, f), kind == "tau", nbin)
        cols.append([v for v, _ in b])
        sgns.append([x for _, x in b])
    if len({len(c) for c in cols}) != 1:
        raise SystemExit("%s: the files have different numbers of bins" % d)
    names = [f + ("" if k == "scal" else " k*" if k == "eq" else " k*, tau=beta/2") for f, k in files]
    return names, [list(x) for x in zip(*cols)], [list(x) for x in zip(*sgns)]


# ---------------------------------------------------------------------------------------------------------------- results
# ---------------------------------------------------------------------------------------------------------------- binary and label
def release_variant(label):
    """what a label of the release gate stands for: "" (a plain GPU build, a CPU build or a CPU measurement such as
    gnu-cpu-a30), "MPI", "STAB3" or "LOG" (<gpu>-mpi, -stab3, -log); None for a label the report does not require
    (machine gate labels such as gnu-mpi-stab3-gpunvidia, -cpuref, -hostpath): those runs are not checked against it"""
    lab = label.split("/")[0]
    if lab in BUILDS or any(lab.startswith(b + "-") for b in CPU_BUILDS):
        return ""
    gpu, _, v = lab.partition("-")
    return VARIANT[v] if gpu in GPUS and v in VARIANT else None


def ranks_of(mpiexec):
    """processes the launcher starts: 1 without a launcher, the number after -n / -np, None if it cannot be read"""
    if not mpiexec.strip():
        return 1
    m = re.search(r"(?:^|\s)-(?:n|np)\s+(\d+)(?:\s|$)", mpiexec)
    return int(m.group(1)) if m else None


def run_facts(info):
    """what the binary itself writes into info: MPI processes (1 if the line is missing: a noMPI binary) and the
    stabilisation defines"""
    m = re.search(r"Number of mpi-processes\s*:\s*(\d+)", info)
    return {"info_ranks": int(m.group(1)) if m else 1,
            "defines": sorted(set(re.findall(r"(?m)^\s*(STAB3|LOG|STAB2|STAB1) is defined", info)))}


def variant_problems(label, ranks, facts):
    """why a run does not fit its release label: the processes in info differ from those the launcher started, an -mpi
    label with fewer than 2, -stab3 / -log without their define in info, other labels with one; [] for a label the
    report does not require (release_variant None)"""
    want = release_variant(label)
    if want is None:
        return []
    why = []
    if ranks is None:
        why.append("number of processes not readable from --mpiexec")
    elif facts.get("info_ranks") != ranks:
        why.append("info reports %s MPI processes, the launcher started %s" % (facts.get("info_ranks"), ranks))
    if want == "MPI" and (ranks or 0) < 2:
        why.append("label %s needs at least 2 MPI processes" % label.split("/")[0])
    defines = [x for x in facts.get("defines") or [] if x in ("STAB3", "LOG")]
    if defines != ([want] if want in ("STAB3", "LOG") else []):
        why.append("label %s, info defines %s" % (label.split("/")[0], defines or "none"))
    return why


def config_misfit(label, config):
    """the variant words (MPI, STAB3, LOG) of a configure line that do not fit a release label: a variant label needs
    its word, the other labels none of them; the compiler and GPU= that are not those of its machine (IDENTITY); [] for
    a label the report does not require"""
    want, words = release_variant(label), (config or "").split()
    if want is None:
        return []
    why = [w for w in VARIANT.values() if (w in words) != (want == w)]
    known = identity(label)
    if known:
        upper = [w.upper() for w in words]
        gpu = ([w[4:].lower() for w in upper if w.startswith("GPU=")] or ["none"])[-1]
        if not any(w in known[0] for w in upper):
            why.append("MACHINE not " + " or ".join(known[0]))
        if gpu != known[1]:
            why.append("GPU=%s, not GPU=%s" % (gpu, known[1]))
    return why


def identity(label):
    """the IDENTITY of a release label (its variant and model do not matter), None for another label"""
    label = label.split("/")[0]
    return next((v for k, v in IDENTITY.items() if label == k or label.startswith(k + "-")), None)


def backend_misfit(label, line):
    """[] or why the backend line of the DEVICE COVERAGE box is not that of the label's machine"""
    known = identity(label)
    if not known or not known[2] or re.match(r"Backend\s+%s\b" % known[2], line or ""):
        return []
    return ["backend '%s', not %s" % (line or "not recorded", known[2])]


def build_of(exe):
    """GATE_BUILD.json of the build-part tree a binary comes from, None for a binary the build part did not make. The
    program is WORK/build-LABEL/build/bin/ALF.out and WORK/build-LABEL/Prog/ALF.out is a link to it (a tree without
    build/bin/ has the program itself in Prog/): the tree is three folders above the program in build/bin/, two above
    one in Prog/"""
    real = os.path.realpath(exe)
    up = os.path.dirname(os.path.dirname(real))
    if (os.path.basename(up), os.path.basename(os.path.dirname(real))) == ("build", "bin"):
        up = os.path.dirname(up)
    f = os.path.join(up, "GATE_BUILD.json")
    return json.load(open(f)) if os.path.exists(f) else None


def build_problems(build, labels, commit):
    """why the binary of a required result is not the claimed build: not made by the build part, another commit,
    another label (one of labels), a planted build, a configure line that does not fit its label"""
    if not build:
        return ["binary not made by the build part (no GATE_BUILD.json)"]
    why = []
    if build.get("commit") != commit:
        why.append("binary of commit %s" % build.get("commit"))
    if build.get("label") not in labels:
        why.append("binary of the build %s, expected %s" % (build.get("label"), " or ".join(labels)))
    if build.get("plant"):
        why.append("planted build (%s)" % build["plant"])
    misfit = config_misfit(build.get("label", ""), build.get("config"))
    if misfit:
        why.append("configure line %r does not fit the label %s (%s)" % (build.get("config"), build.get("label"),
                                                                        ", ".join(misfit)))
    return why


def commit_of(src):
    f = os.path.join(src, "GATE_COMMIT")
    if os.path.exists(f):
        return open(f).read().strip()
    p = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else "unknown"


def new_file(folder, stem, ext, record):
    """write record to a new file, never over an existing one (open mode x; review of PR 78, item 3): record["id"] is
    stem-<YYYYmmddTHHMMSS>-<6 hex>; the file is stem+ext if that name is free (the first attempt), else id+ext. Returns
    the path"""
    os.makedirs(folder, exist_ok=True)
    record["id"] = "%s-%s-%s" % (stem, time.strftime("%Y%m%dT%H%M%S"), secrets.token_hex(3))
    for name in (stem + ext, record["id"] + ext):
        try:
            with open(os.path.join(folder, name), "x") as f:
                json.dump(record, f, indent=1)
            return os.path.join(folder, name)
        except FileExistsError:
            continue
    raise SystemExit("%s: %s exists" % (folder, record["id"] + ext))


def write_result(a, check, label, commit, passed, summary, details, seconds, ran=True, **extra):
    """ran: the check came to its decision (False: it did not run, e.g. no build for the ctest; a skip, never a pass,
    and for a planted defect no evidence)"""
    r = {"check": check, "label": label, "commit": commit, "gate_sha": gate_sha(), "planted": a.plant, "passed": passed,
         "ran": bool(ran),
         "summary": summary, "details": details, "seconds": round(seconds, 1), "machine": socket.gethostname(),
         "job": os.environ.get("SLURM_JOB_ID", ""), "date": time.strftime("%Y-%m-%d %H:%M:%S"), **extra}
    new_file(a.results, "%s-%s%s" % (check, label.replace("/", "_"), "-planted-" + a.plant if a.plant else ""), ".json", r)
    print("%s %s: %s%s - %s" % (check, label, "PASSED" if passed else "FAILED", " (planted %s)" % a.plant if a.plant else "",
                                summary))
    return r


def load_results(paths):
    out = []
    for p in paths:
        files = [os.path.join(p, f) for f in sorted(os.listdir(p)) if f.endswith(".json")] if os.path.isdir(p) else [p]
        for f in files:
            r = json.load(open(f))
            if isinstance(r, dict) and "check" in r and ("passed" in r or r.get("kind") == "investigation"):
                out.append(r)
    return out


def refused(r):
    """why a required result does not count although it may say passed: options that are not the pre-registered ones
    (REGISTERED; not recorded counts as different), a ctest that ran fewer tests than it listed (ctest -N) or than its
    build has (CTEST_MIN), statistics with other parameters than the gate's for the model (review of PR 78, item 4); a
    binary that is not the claimed build, runs that do not fit the label, a host run (item 5)"""
    why = []
    opts = r.get("options")
    for k, v in REGISTERED.get(r["check"], {}).items():
        if not isinstance(opts, dict) or k not in opts:
            why.append("option %s not recorded" % k)
        elif opts[k] != v:
            why.append("option %s = %r (pre-registered %r)" % (k, opts[k], v))
    if r["check"] == "ctest":
        total, listed = r.get("total"), r.get("listed")
        if total is None or listed is None or total != listed:
            why.append("ctest ran %s of %s listed tests" % (total, listed))
        if (total or 0) < CTEST_MIN.get(r["label"], 0):
            why.append("ctest total %s below %d" % (total, CTEST_MIN[r["label"]]))
    if r["check"] == "stats":
        model = r["label"].split("/", 1)[-1]
        if model in MODEL_EDITS and r.get("params") != nominal_params(model):
            why.append("parameters are not the gate's for %s" % model)
    # item 5: the binary is the claimed build (GATE_BUILD.json of a build-part tree: label, commit, no plant, a configure
    # line that fits the label) and the runs fit the label (processes started = processes in info, STAB3/LOG defines)
    commit = r.get("commit")
    if r["check"] in ("build", "ctest"):
        misfit = config_misfit(r["label"], r.get("config"))
        if misfit:
            why.append("configure line %r does not fit the label (%s)" % (r.get("config"), ", ".join(misfit)))
    if r["check"] == "coverage":
        why += build_problems(r.get("build"), (r["label"],), commit) + backend_misfit(r["label"], r.get("backend"))
    if r["check"] == "stats":
        gl, gr, cr = r["label"].split("/")[0], r.get("gpu_run") or {}, r.get("cpu_run") or {}
        cl = cr.get("label") or ""
        cpu_builds = tuple(b for b in CPU_BUILDS if cl == b or cl.startswith(b + "-")) or CPU_BUILDS
        why += ["GPU side: " + w for w in build_problems(gr.get("build"), (gl,), commit) +
                variant_problems(gl, gr.get("ranks"), gr) + backend_misfit(gl, gr.get("backend"))]
        why += ["CPU side: " + w for w in build_problems(cr.get("build"), cpu_builds, commit) +
                variant_problems(cl, cr.get("ranks"), cr)]
    if r["check"] == "ed":   # the ED runs of a GPU may use its -mpi build
        labels = (r["label"], r["label"] + "-mpi")
        bl = (r.get("build") or {}).get("label")
        why += build_problems(r.get("build"), labels, commit)
        why += variant_problems(bl if bl in labels else r["label"], r.get("ranks"), r)
        why += backend_misfit(r["label"], r.get("backend"))
    if r["check"] in ("coverage", "stats") and not r.get("device"):
        why.append("not a device run")
    return why


def decide(results):
    """(green, report lines). Every result file is an attempt (review of PR 78, item 3): a required label is green only
    with a passing attempt and a logged investigation (part investigate) of every attempt that failed, was refused or
    did not run; a rerun alone never turns red into green. Every attempt is listed."""
    lines, green, sha = [], True, gate_sha()
    inv = {}
    for r in results:
        if r.get("kind") == "investigation":
            inv.setdefault(r.get("attempt"), r)
    results = [r for r in results if r.get("kind") != "investigation"]
    real = [r for r in results if not r.get("planted")]
    commits = sorted({r["commit"] for r in real})
    lines.append("Commit: %s" % (", ".join(commits) or "none"))
    if len(commits) != 1 or commits[0] == "unknown":
        green = False
        lines.append("FAIL: the results must come from exactly one known commit")
    lines.append("Gate version (sha256 of release_gate.py): %s" % sha)
    lines.append("")
    # KNOWN_ISSUES RG7 (ticket #96): one CPU reference per GPU. The GPU of a stats label is its part before "/" and "-"
    # (a30-mpi/Hubbard: a30; the variants of a GPU may share its reference); a CPU measurement (its seeds) used by two GPUs
    # or a result that does not name its CPU measurement fails
    gpus_of = {}
    for r in real:
        if r["check"] == "stats" and r.get("cpu_seeds"):
            gpus_of.setdefault((r["label"].split("/")[-1], r["cpu_seeds"]), set()).add(r["label"].split("/")[0].split("-")[0])
    lines.append("| check | label | verdict | summary | machine | job | seconds |")
    lines.append("|---|---|---|---|---|---|---|")
    attempts = []

    def judge(r):
        """(counts, verdict) of one attempt of a required result"""
        check, label = r["check"], r["label"]
        host_ed = check == "ed" and not r.get("device")   # ed --allow-host: for trying the part, never for the gate
        shared = ""
        if check == "stats":
            gpu = label.split("/")[0].split("-")[0]
            others = sorted(gpus_of.get((label.split("/")[-1], r.get("cpu_seeds")), set()) - {gpu})
            shared = ("FAIL (no CPU reference named)" if not r.get("cpu_seeds") else
                      "FAIL (CPU reference shared with %s, RG7)" % ", ".join(others) if others else "")
        why = refused(r)
        ok = r["passed"] is True and r.get("gate_sha") == sha and not host_ed and not shared and not why
        return ok, ("pass" if ok else shared if shared and r["passed"] else "SKIPPED (the check did not run)" if not r.get("ran", True) else
                    "FAIL (no device backend, --allow-host)" if host_ed and r["passed"] else
                    "FAIL" if r["passed"] is False else "FAIL (other gate version)" if r.get("gate_sha") != sha else
                    "FAIL (refused: %s)" % "; ".join(why))

    for check, label in required():
        rs = sorted((r for r in real if r["check"] == check and r["label"] == label),
                    key=lambda r: (r.get("date", ""), r.get("id", "")))
        if not rs:
            green = False
            lines.append("| %s | %s | MISSING | | | | |" % (check, label))
            continue
        good, open_ = [], []
        for r in rs:
            ok, verdict = judge(r)
            (good if ok else open_ if not r.get("id") or r["id"] not in inv else []).append(r)
            attempts.append((check, label, r, verdict))
        ok = bool(good) and not open_
        green &= ok
        r = good[-1] if ok else (open_ or rs)[-1]   # the passing attempt, else the latest one not investigated
        verdict = judge(r)[1]
        if ok and len(rs) > 1:
            verdict = "pass (%d attempts, the others investigated)" % len(rs)
        elif not ok and good:
            verdict += " (a later attempt passed; this one is not investigated)"
        elif not ok and not open_:
            verdict += " (investigated; no attempt passed)"
        lines.append("| %s | %s | %s | %s | %s | %s | %s |" % (check, label, verdict, r["summary"],
                                                               r.get("machine", ""), r.get("job", ""), r.get("seconds", "")))
    lines.append("")
    lines.append("Attempts of the required results (every result file; an attempt that failed, was refused or did not run "
                 "needs an investigation, a rerun alone does not make it green):")
    lines.append("")
    lines.append("| check | label | attempt | date | verdict | investigation |")
    lines.append("|---|---|---|---|---|---|")
    for check, label, r, verdict in attempts:
        note = inv.get(r.get("id"), {}).get("note", "") if r.get("id") else ""
        lines.append("| %s | %s | %s | %s | %s | %s |" % (check, label, r.get("id", "(no id)"), r.get("date", ""), verdict,
                                                          note.replace("|", "/").replace("\n", " ")))
    extra = [r for r in real if (r["check"], r["label"]) not in required()]
    if extra:
        lines.append("")
        lines.append("Further results (not required): " + "; ".join("%s %s %s" % (r["check"], r["label"],
                                                                                   "pass" if r["passed"] else "FAIL")
                                                                       for r in extra))
    lines.append("")
    lines.append("Planted defects (each must make its check fail, with this gate version):")
    lines.append("")
    lines.append("| check | planted defect | seen failing | summary |")
    lines.append("|---|---|---|---|")
    for check, pid in REQUIRED_PLANTS:
        rs = [r for r in results if r.get("planted") == pid and r["check"] == check and r.get("gate_sha") == sha]
        # evidence: the check ran (a skip is no evidence) and failed, in every planted run
        seen = bool(rs) and all(not r["passed"] and r.get("ran") for r in rs)
        green &= seen
        lines.append("| %s | %s: %s | %s | %s |" % (check, pid, PLANTS[pid][1], "yes" if seen else "MISSING" if not rs else
                                                    "NO (passed)" if any(r["passed"] for r in rs) else
                                                    "NO (check did not run)", rs[-1]["summary"] if rs else ""))
    gpu = {}
    for r in real:
        if r.get("device"):
            gpu[r.get("machine", "")] = gpu.get(r.get("machine", ""), 0.0) + r.get("seconds", 0.0) / 3600.0
    lines.append("")
    lines.append("GPU hours (wall time of the device runs of the required results, one GPU each): " +
                 (", ".join("%s %.2f" % kv for kv in sorted(gpu.items())) or "none"))
    lines.insert(0, "Verdict: %s" % ("GREEN" if green else "RED"))
    return green, lines


# ---------------------------------------------------------------------------------------------------------------- parts
def part_pack(a):
    p = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, check=True)
    sha = p.stdout.strip()
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True).stdout
    if dirty.strip():
        raise SystemExit("pack: the working tree has changes; commit first (the gate tests a commit)")
    tmp = a.out + ".commit"
    os.makedirs(tmp, exist_ok=True)
    open(os.path.join(tmp, "GATE_COMMIT"), "w").write(sha + "\n")
    tar = a.out[:-3] if a.out.endswith(".gz") else a.out
    subprocess.run(["git", "archive", "-o", tar, "HEAD"], check=True)
    subprocess.run(["tar", "-rf", tar, "-C", tmp, "GATE_COMMIT"], check=True, env=dict(os.environ, COPYFILE_DISABLE="1"))
    if tar != a.out:
        subprocess.run(["gzip", "-f", tar], check=True)
    shutil.rmtree(tmp)
    print("%s: commit %s" % (a.out, sha))


def apply_source_plant(d, pid):
    for f, old, new, count in SOURCE_PLANTS.get(pid, []):
        path = os.path.join(d, f)
        text = open(path).read()
        if old is None:
            text += new
        else:
            if text.count(old) != count:
                raise SystemExit("plant %s: '%s' found %d times in %s, expected %d" % (pid, old, text.count(old), f, count))
            text = text.replace(old, new)
        open(path, "w").write(text)


CTEST_KIND = {"Passed": "passed", "Skipped": "skipped", "Disabled": "skipped", "Not Run": "not run"}   # else failed


def parse_ctest(log):
    """{test name: status} from the ctest lines 'Test #k: name ....   Passed' / '***Failed ...' / 'Not Run' (the status
    may be followed by a reason that wraps onto the next line), tests in the list 'The following tests FAILED' marked
    failed, and the summary (text, failed, total)"""
    st = {}
    for m in re.finditer(r"Test\s+#\d+:\s+(\S+)\s+\.*\s*(\*{3}Not Run|\*{3}\w+|Passed|Not Run|\w+)", log):
        st[m.group(1)] = m.group(2).strip("* ")
    tail = log.split("The following tests FAILED:", 1)
    if len(tail) == 2:
        for m in re.finditer(r"^\s*\d+ - (\S+) \(", tail[1], re.M):
            if st.get(m.group(1)) == "Passed" or m.group(1) not in st:
                st[m.group(1)] = "Failed"
    m = re.search(r"(\d+)% tests passed(?:, (\d+) tests? failed)? out of (\d+)", log)
    return st, (m.group(0), int(m.group(2) or 0), int(m.group(3))) if m else None


def part_build(a):
    commit = commit_of(a.src)
    d = os.path.abspath(os.path.join(a.work, "build-" + a.label + ("-planted-" + a.plant if a.plant else "")))
    shutil.rmtree(d, ignore_errors=True)
    shutil.copytree(a.src, d, symlinks=True)
    if a.plant and PLANTS[a.plant][0] == "stats" and a.plant not in SOURCE_PLANTS and a.plant != "nompi-binary":
        raise SystemExit("plant %s is not a source patch" % a.plant)
    if a.plant == "nompi-binary":   # the build of an -mpi label made with the noMPI configure line
        if release_variant(a.label) != "MPI" or "MPI" not in a.config.split():
            raise SystemExit("plant nompi-binary: an -mpi label of a GPU with an MPI configure line")
        a.config = " ".join("noMPI" if w == "MPI" else w for w in a.config.split())
    apply_source_plant(d, a.plant)
    if getattr(a, "lowrank_full", False):   # the test-only Hamiltonians of Lowrank.tests/models (#97)
        subprocess.run(["bash", os.path.join(d, "testsuite", "Lowrank.tests", "add_test_models.sh"), d], check=True)
    setup = a.setup + " && " if a.setup else ""
    t0 = time.time()
    cmd = "%scd %s && source ./configure.sh %s && make -j%d lib ana program" % (setup, shlex.quote(d), a.config, a.jobs)
    p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    open(os.path.join(d, "gate_build.log"), "w").write(p.stdout + p.stderr)
    exe = os.path.join(d, "Prog", "ALF.out")
    ok = p.returncode == 0 and os.path.exists(exe)
    # what this tree is: the runs record it (build_of) and the report checks it against their label (item 5)
    json.dump({"label": a.label, "config": a.config, "commit": commit, "plant": a.plant, "gate_sha": gate_sha()},
              open(os.path.join(d, "GATE_BUILD.json"), "w"))
    tail = (p.stdout + p.stderr).strip().splitlines()[-5:]
    # the user's options (the machine gate adds its own -j and junit file to the ctest args: not recorded)
    opts = getattr(a, "gate_options", None) or {"cmake_args": a.cmake_args, "ctest_args": a.ctest_args}
    rb = write_result(a, "build", a.label, commit, ok, "configure.sh %s: %s" % (a.config, "ALF.out built" if ok else
                                                                           "rc %d, no ALF.out" % p.returncode),
                 tail if not ok else [], time.time() - t0, config=a.config, exe=exe, options=opts)
    if not a.ctest:
        return rb, None
    t0 = time.time()
    exact = "OFF" if a.plant == "no-exact" else "ON"
    cmd = ("%scd %s && source ./configure.sh %s >/dev/null && cmake -S testsuite -B testsuite/tests -DALF_EXACT_TESTS=%s "
           "%s && cmake --build testsuite/tests -j%d && { ctest --test-dir testsuite/tests -N | grep 'Total Tests' || true; } "
           "&& ctest --test-dir testsuite/tests --output-on-failure %s"
           % (setup, shlex.quote(d), a.config, exact, a.cmake_args, a.jobs, a.ctest_args))
    if ok:
        with GpuLock(GPU_LOCK):   # a shared GPU: the tests start one ALF run at a time (compare_schemes.py)
            env = dict(os.environ, ALF_TEST_JOBS="1") if GPU_LOCK else None
            p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, env=env)
    else:
        p = None
    log = (p.stdout + p.stderr) if p else "no build"
    open(os.path.join(d, "gate_ctest.log"), "w").write(log)
    st, summ = parse_ctest(log)
    bad = sorted(n for n, s in st.items() if s != "Passed")
    kind = {n: CTEST_KIND.get(s, "failed") for n, s in st.items()}
    device = re.search(r"GPU=(nvidia|intel|amd)\b", a.config) is not None
    missing = [n for n in EXACT_TESTS if st.get(n) != "Passed" and not (device and n in HOST_ONLY_EXACT)]
    # the summary, the statuses and the exit code must agree (a status the parser cannot read is a failure)
    passed = bool(p) and p.returncode == 0 and summ is not None and summ[1] == 0 and not bad and not missing \
        and summ[2] == len(st)
    lists = {k: sorted(n for n in bad if kind[n] == k) for k in ("failed", "skipped", "not run")}
    m = re.search(r"Total Tests:\s*(\d+)", log)        # ctest -N: every registered test, before any -R / -E
    listed, total = int(m.group(1)) if m else None, summ[2] if summ else None
    summary = "%s; %d tests (%s listed), %s; exact tests missing or not passed: %s" % (
        summ[0] if summ else "no ctest summary", len(st), listed, "; ".join("%s: %s" % (k, ", ".join(v[:8]) or "none")
                                                                    for k, v in lists.items()), ", ".join(missing) or "none")
    return rb, write_result(a, "ctest", a.label, commit, passed, summary, bad + missing, time.time() - t0,
                            ran=summ is not None, config=a.config, failed=lists["failed"], skipped=lists["skipped"],
                            not_run=lists["not run"], options=opts, total=total, listed=listed)


def ctest_cases(junit, testdir):
    """[(test name, status, seconds, working directory)] of a ctest run: status passed, failed, skipped or not run, from
    the JUnit file of the run (ctest --output-junit); every test that ctest lists but the file does not name is not run"""
    import xml.etree.ElementTree as ET
    p = subprocess.run(["ctest", "--test-dir", testdir, "--show-only=json-v1"], capture_output=True, text=True)
    listed = []
    try:
        for t in json.loads(p.stdout).get("tests", []):
            wd = [x["value"] for x in t.get("properties", []) if x.get("name") == "WORKING_DIRECTORY"]
            listed.append((t["name"], wd[0] if wd else ""))
    except ValueError:
        pass
    run = {}
    if os.path.exists(junit):
        for c in ET.parse(junit).getroot().iter("testcase"):
            st = c.get("status", "")
            status = ("failed" if st == "fail" or c.find("failure") is not None else
                      "skipped" if c.find("skipped") is not None or st == "disabled" else
                      "passed" if st == "run" else "not run")
            run[c.get("name")] = (status, float(c.get("time") or 0))
    return [(n, *run.get(n, ("not run", 0.0)), wd) for n, wd in listed]


def seeds_in(wd):
    """{file: seeds} of the seed files (name 'seeds*') in a test's working directory after the run; {} without. A file
    of up to 8 numbers as the list, a longer one (a seed table for many ranks) as its count, first 8 numbers, sha256"""
    out = {}
    for f in sorted(os.listdir(wd)) if wd and os.path.isdir(wd) else []:
        if f.startswith("seeds") and os.path.isfile(os.path.join(wd, f)):
            raw = open(os.path.join(wd, f), "rb").read()
            words = raw.decode(errors="replace").split()
            nums = [int(w) for w in words] if all(re.fullmatch(r"[-+]?\d+", w) for w in words) else words
            out[f] = nums if len(nums) <= 8 else {"count": len(nums), "first": nums[:8],
                                                   "sha256": hashlib.sha256(raw).hexdigest()}
    return out


def part_machine(a):
    """machine gate (spec #82, ticket #86): build + full ctest with the exact tests, one result file per test, a verdict"""
    gpu = "" if a.gpu == "none" else " GPU=" + a.gpu
    device = a.gpu in DEVICE_GPUS
    # a device build reads the replay switch (configure.sh REPLAY), so the ctest gpu-replay runs instead of skipping
    a.config = "%s %s%s%s%s NO-INTERACTIVE%s" % (a.compiler, a.mode, (" " + a.stab) if a.stab else "",
                                                " DEBUG" if a.debug else "", " REPLAY" if device and not a.debug else "", gpu)
    a.label = a.label or "-".join(x for x in (a.compiler, a.mode, a.stab, "debug" if a.debug else "", "gpu" + a.gpu)
                                  if x).lower()
    a.gate_options = {"cmake_args": a.cmake_args, "ctest_args": a.ctest_args}   # recorded in the results (REGISTERED)
    if a.lowrank_full:
        a.cmake_args += " -DALF_LOWRANK_FULL_TESTS=ON"
    if a.gpu_lock:
        take_gpu_lock(a.gpu_lock, a.label)
    junit = os.path.join(a.work, "ctest-%s.xml" % a.label)
    if os.path.exists(junit):
        os.remove(junit)
    a.ctest = True
    a.ctest_args = "-j%d --output-junit %s %s" % (a.jobs, shlex.quote(junit), a.ctest_args)
    t0 = time.time()
    rb, rc = part_build(a)
    d = os.path.join(a.work, "build-" + a.label + ("-planted-" + a.plant if a.plant else ""))
    same = {"label": a.label, "machine": socket.gethostname(), "compiler": a.compiler, "mode": a.mode, "stab": a.stab,
            "gpu": a.gpu, "gpu_lock": a.gpu_lock, "config": a.config, "commit": rb["commit"], "gate_sha": rb["gate_sha"], "planted": a.plant,
            "date": time.strftime("%Y-%m-%d %H:%M")}
    tdir = os.path.join(a.results, "tests")
    shutil.rmtree(tdir, ignore_errors=True)
    os.makedirs(tdir)
    cases = ctest_cases(junit, os.path.join(d, "testsuite", "tests")) if rb["passed"] else []
    for name, status, sec, wd in cases:
        json.dump(dict(test=name, status=status, passed=status == "passed", seconds=sec, seeds=seeds_in(wd), **same),
                  open(os.path.join(tdir, re.sub(r"[^\w.+-]", "_", name) + ".json"), "w"), indent=1)
    for f in ("gate_build.log", "gate_ctest.log"):   # kept with the results (a remote run removes the work folder)
        if os.path.exists(os.path.join(d, f)):
            shutil.copy(os.path.join(d, f), os.path.join(a.results, f))
    if device and rb["passed"]:
        if a.setup:   # the device runs need the environment of the build (libraries of ALF.out), as the ctest had it
            p = subprocess.run(["bash", "-c", a.setup + " >/dev/null 2>&1 && env -0"], capture_output=True, text=True)
            os.environ.update(kv.split("=", 1) for kv in p.stdout.split("\0") if "=" in kv)
        # ticket #96: the CPU reference of the statistics is a separate CPU build of the same source (no GPU=, no
        # REPLAY: no device code), with the same compiler, mode and STAB (and the same planted source patch, if any)
        ref = argparse.Namespace(**dict(vars(a), label=a.label + "-cpuref", ctest=False, config="%s %s%s NO-INTERACTIVE" % (
            a.compiler, a.mode, (" " + a.stab) if a.stab else "")))
        rr, _ = part_build(ref)
        for name, ok, sec, summary in device_checks(a, rb["exe"], rr["exe"] if rr["passed"] else None):
            cases.append((name, "passed" if ok else "failed", sec, ""))
            json.dump(dict(test=name, status=cases[-1][1], passed=ok, seconds=sec, seeds={}, summary=summary, **same),
                      open(os.path.join(tdir, name + ".json"), "w"), indent=1)
    if rb["passed"]:
        for name, ok, sec, summary in gate_checks(a, d, rb["exe"]):
            cases.append((name, "passed" if ok else "failed", sec, ""))
            json.dump(dict(test=name, status=cases[-1][1], passed=ok, seconds=sec, seeds={}, summary=summary, **same),
                      open(os.path.join(tdir, name + ".json"), "w"), indent=1)
    by = {}
    for name, status, _, _ in cases:
        by.setdefault(status, []).append(name)
    passed = bool(rb["passed"] and rc and rc["passed"] and cases and len(by.get("passed", [])) == len(cases))
    v = dict(check="machine", passed=passed, summary="build %s; ctest: %s" % (
        "ok" if rb["passed"] else "FAILED", ", ".join("%d %s" % (len(by[k]), k) for k in sorted(by)) or "no tests"),
        tests=len(cases), failed=by.get("failed", []), skipped=by.get("skipped", []), not_run=by.get("not run", []),
        build=rb["summary"], ctest=rc["summary"] if rc else "", seconds=round(time.time() - t0, 1), not_local=list(NOT_LOCAL),
        **same)
    json.dump(v, open(os.path.join(a.results, "verdict.json"), "w"), indent=1)
    print("VERDICT %s: %s (%s, commit %s) - %s" % (a.label, "PASS" if passed else "FAIL", same["machine"], same["commit"],
                                                  v["summary"]))
    print("Configurations not reproduced locally (only GitHub builds them):\n" + "".join("  - %s\n" % x for x in NOT_LOCAL),
          end="")
    sys.exit(0 if passed else 1)


def device_checks(a, exe, ref_exe):
    """machine gate on a GPU machine (tickets #90, #96): the device checks on the built ALF.out after the ctest, under the
    GPU lock of the run: coverage (7 models, Ltau 1 and 0) and, per model of --stats-models, the GPU against CPU
    statistics, fresh seeds on both sides: device-stats-<model> against the separate CPU build ref_exe (None: that build
    failed), device-hostpath-<model> against the host path (gpu_disable) of the same binary. [(name, passed, seconds,
    summary)]; a check that stops with an error is failed with the error as its summary. A planted source patch (a.plant,
    check stats) marks the device-stats results as planted evidence."""
    out = []
    jobs = [("device-coverage", part_coverage, {})]
    for m in [x for x in a.stats_models.split(",") if x and x != "none"]:
        jobs += [("device-stats-" + m, "cpuref", {"model": m}), ("device-hostpath-" + m, "hostpath", {"model": m})]
    fg = {}
    for name, fn, kw in jobs:
        t0 = time.time()
        b = argparse.Namespace(**dict(vars(a), exe=exe, plant=None, rebin=4, skip=4, nbin=0, cpu=False, host_path=False,
                                      **kw))
        try:
            if callable(fn):
                r = fn(b)
            else:
                if b.model not in fg:   # one device measurement per model, compared with both CPU sides
                    fg[b.model] = part_measure(b)
                if fn == "cpuref":
                    if not ref_exe:
                        raise RuntimeError("the CPU reference build failed (build-%s-cpuref.json)" % a.label)
                    fc = part_measure(argparse.Namespace(**dict(vars(b), exe=ref_exe, label=a.label + "-cpuref", cpu=True)))
                    plant = a.plant if a.plant and PLANTS[a.plant][0] == "stats" else None
                    r = part_compare(argparse.Namespace(gpu=fg[b.model], cpu=fc, results=a.results, plant=plant))
                else:
                    fh = part_measure(argparse.Namespace(**dict(vars(b), label=a.label + "-hostpath", host_path=True)))
                    r = part_compare(argparse.Namespace(gpu=fg[b.model], cpu=fh, results=a.results, plant=None,
                                                        check="stats-hostpath"))
            out.append((name, bool(r["passed"]), round(time.time() - t0, 1), r["summary"]))
        except (Exception, SystemExit) as e:   # noqa: BLE001  (a run that stops, times out, leaves no output: failed)
            out.append((name, False, round(time.time() - t0, 1), "%s: %s" % (type(e).__name__, e)))
            print("%s: FAILED - %s: %s" % (name, type(e).__name__, e))
    return out


# scenarios of compare_stab.py whose result is not reproducible across stabilisations: an HMC trajectory amplifies the
# round-off of the force, one accept / reject flips and the chain differs (GNU GPU=host, 2026-12-09: HMC_1 0.34 with LOG,
# 0.61 with STAB3, 1e-7 with STAB1 / STAB2; every other scenario <= 4e-9). Their physics is checked by exact-hmc-vs-exact.
STAB_CHAOTIC = ("HMC_1",)


def gate_checks(a, d, exe):
    """the tests that run in no ctest (ticket #97), after the ctest of a machine gate, where the build fits them:
    gate-planted-44 (--debug GPU=host: planted edits of gpu_measure_mod must fail 53-gpu-obs), gate-compare-stab (--stab,
    noMPI: the build against a default-stabilisation build of the same tree, same seeds), gate-ed (--ed: test_vs_ed,
    every test on a CPU build, the device scope on a device build). [(name, passed, seconds, summary)]"""
    out = []

    def script(name, cmd, cwd):
        t0 = time.time()
        try:
            p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=a.timeout)
            log, ok = p.stdout + p.stderr, p.returncode == 0
        except subprocess.TimeoutExpired:
            log, ok = "timeout after %g s" % a.timeout, False
        open(os.path.join(a.results, name + ".log"), "w").write(log)
        tail = [x for x in log.strip().splitlines() if x.strip()]
        out.append((name, ok, round(time.time() - t0, 1), (tail[-1] if tail else "no output")[:300]))
        print("%s: %s - %s" % (name, "PASSED" if ok else "FAILED", out[-1][3]), flush=True)

    if a.debug and a.gpu == "host":
        # the script rebuilds (make): in the environment of the build, as the ctest has it
        script("gate-planted-44", ["bash", "-c", "%ssource ./configure.sh %s >/dev/null && %s %s --jobs %d" % (
            a.setup + " && " if a.setup else "", a.config, shlex.quote(sys.executable),
            shlex.quote(os.path.join(d, "testsuite", "GPU.tests", "planted_44.py")), a.jobs)], d)
    if a.stab and a.mode == "noMPI":
        ref = argparse.Namespace(**dict(vars(a), label=a.label + "-stabref", ctest=False, plant=None,
                                        config=a.config.replace(" " + a.stab + " ", " ", 1)))
        rr, _ = part_build(ref)
        if not rr["passed"]:
            out.append(("gate-compare-stab", False, rr["seconds"], "default-stabilisation build failed: " + rr["summary"]))
        else:
            w = os.path.abspath(os.path.join(a.work, "compare-stab-" + a.label))
            script("gate-compare-stab", [sys.executable, os.path.join(d, "testsuite", "Lowrank.tests", "compare_stab.py"),
                                         "--exe-a", os.path.abspath(rr["exe"]), "--exe-b", os.path.abspath(exe),
                                         "--start", os.path.join(os.path.abspath(d), "Scripts_and_Parameters_files", "Start"),
                                         "--work", w, "--skip", ",".join(STAB_CHAOTIC)], d)
    if a.ed:
        t0 = time.time()
        b = argparse.Namespace(**dict(vars(a), exe=exe, plant=None, nbin_scale=1.0, only="", allow_host=False,
                                      scope="device" if a.gpu in DEVICE_GPUS else "cpu",
                                      jobs=1 if a.gpu in DEVICE_GPUS else a.jobs))
        try:
            r = part_ed(b)
            out.append(("gate-ed", bool(r["passed"]), round(time.time() - t0, 1), r["summary"]))
        except (Exception, SystemExit) as e:   # noqa: BLE001
            out.append(("gate-ed", False, round(time.time() - t0, 1), "%s: %s" % (type(e).__name__, e)))
    return out


def rpath(path):
    """a path for the remote shell: ~/x as "$HOME"/x, everything else quoted"""
    return '"$HOME"/' + shlex.quote(path[2:]) if path.startswith("~/") else shlex.quote(path)


def part_remote(a):
    """machine gate on another machine over ssh (ticket #90): for each host of --try in turn: copy the packed tree (from
    `pack`) into a new run folder under the host's base, start the machine gate there detached (nohup) with the host's
    GPU lock, setup and arguments plus the common ones after --, poll for its exit status, fetch results/ and gate.log
    into RESULTS/<host>/, remove the run folder. A host that refuses (exit REFUSED: lock held, foreign GPU process) hands
    over to the next host; the first host that runs decides the exit status. RESULTS/remote.json lists every try.
    An entry may name its machine with "ssh" (several entries per machine, e.g. its CPU compilers; ticket #91) and may have
    no "lock" (a CPU build: no GPU lock)."""
    hosts = json.load(open(a.hosts))
    ssh = shlex.split(a.ssh)
    rid = "gate-%s-%d" % (time.strftime("%Y%m%d-%H%M%S"), os.getpid())
    os.makedirs(a.results, exist_ok=True)
    tried, rc = [], REFUSED

    def sh(host, cmd, **kw):
        return subprocess.run(ssh + [host, cmd], capture_output=True, **kw)

    for name in a.try_hosts.split(","):
        h = hosts[name]
        host = h.get("ssh", name)
        rdir = rpath(h["base"].rstrip("/") + "/" + rid)
        args = (["--gpu-lock", h["lock"]] if h.get("lock") else []) + (["--setup", h["setup"]] if h.get("setup") else []) \
            + h.get("args", []) \
            + [x for x in a.machine_args if x != "--"]
        gate = ("python3 src/testsuite/Release.tests/release_gate.py machine --src src --work work --results results "
                + " ".join(shlex.quote(x) for x in args))
        t0, entry = time.time(), {"host": name, "folder": h["base"].rstrip("/") + "/" + rid}
        try:
            p = sh(host, "mkdir -p %s && cat > %s/alf.tar.gz" % (rdir, rdir), stdin=open(a.tar, "rb"))
            if p.returncode:
                raise RuntimeError("copy failed: %s" % p.stderr.decode(errors="replace").strip()[-300:])
            start = ("cd %s && mkdir src && tar xzf alf.tar.gz -C src && rm alf.tar.gz && (nohup sh -c %s >/dev/null 2>&1 "
                     "</dev/null &)" % (rdir, shlex.quote(gate + " > gate.log 2>&1; echo $? > rc")))
            p = sh(host, start)
            if p.returncode:
                raise RuntimeError("start failed: %s" % p.stderr.decode(errors="replace").strip()[-300:])
            print("%s: machine gate started in %s" % (host, entry["folder"]), flush=True)
            code = ""
            while not code:
                if time.time() - t0 > a.max_hours * 3600:
                    raise RuntimeError("no exit status after %g h; run folder left in place" % a.max_hours)
                time.sleep(a.poll)
                code = sh(host, "cat %s/rc 2>/dev/null" % rdir, text=True).stdout.strip()
            rc = int(code)
            out = os.path.join(a.results, name)
            shutil.rmtree(out, ignore_errors=True)
            os.makedirs(out)
            f = sh(host, "cd %s && tar czf - results gate.log 2>/dev/null" % rdir)
            subprocess.run(["tar", "xzf", "-", "-C", out], input=f.stdout, check=False)
            log = open(os.path.join(out, "gate.log"), errors="replace").read() if os.path.exists(
                os.path.join(out, "gate.log")) else ""
            line = [x for x in log.splitlines() if x.startswith(("VERDICT", "REFUSED"))]
            entry.update(rc=rc, message=line[-1] if line else log.strip()[-300:])
        except (RuntimeError, OSError, ValueError, subprocess.SubprocessError) as e:
            rc = 1
            entry.update(rc=rc, message="%s: %s" % (type(e).__name__, e))
            if "left in place" in str(e):
                entry["cleaned"] = False
        if entry.get("cleaned") is None:
            entry["cleaned"] = sh(host, "rm -rf %s" % rdir).returncode == 0
        entry["seconds"] = round(time.time() - t0, 1)
        tried.append(entry)
        print("%s: rc %s - %s (run folder %s)" % (name, entry["rc"], entry["message"],
                                                  "removed" if entry["cleaned"] else "NOT removed"), flush=True)
        if entry["rc"] != REFUSED:
            break
    json.dump({"tried": tried, "rc": rc, "tar": a.tar}, open(os.path.join(a.results, "remote.json"), "w"), indent=1)
    if rc == REFUSED:
        print("REFUSED on every machine of --try (%s)" % a.try_hosts)
    sys.exit(rc)


def part_coverage(a):
    commit = commit_of(a.src)
    t0, bad, n, dev, lines = time.time(), [], 0, True, set()
    for model in SUPPORTED:
        for ltau in (1, 0):
            d = os.path.join(a.work, "coverage-%s-%s-ltau%d" % (a.label, model, ltau))
            edits = dict(COVERAGE_PARAMS, Ltau=str(ltau), **MODEL_EDITS[model])
            if a.plant == "global-moves":
                edits["Global_moves"] = ".T."
            prepare(a.src, d, edits, ACCEL, "fresh")
            rc, info, _ = run_alf(a.exe, d, a.mpiexec, a.timeout)
            n += 1
            kind, line = backend(info)
            lines.add(line)
            box = parse_box(info)
            hosts = [i for b in (box or {}).values() for s, i, _ in b if s == "HOST VARIANT"]
            m = re.search(r"Host variants: (\d+)", info)
            why = []
            if rc != 0:
                log = open(os.path.join(d, "run.log")).read().strip().splitlines()
                why.append("rc %d (%s)" % (rc, next((l.strip() for l in log if "Error" in l), log[-1] if log else "")))
            if box is None:
                why.append("no DEVICE COVERAGE box")
            if kind != "device":
                why.append("backend not a device: '%s'" % line)
                dev = False
            if hosts:
                why.append("host variants: " + ", ".join(hosts))
            if not m or m.group(1) != "0":
                why.append("line 'Host variants: 0' missing (%s)" % (m.group(0) if m else "none"))
            if why:
                bad.append("%s Ltau %d: %s" % (model, ltau, "; ".join(why)))
    return write_result(a, "coverage", a.label, commit, not bad, "%d runs (7 models x Ltau 1, 0, coverage_strict), %d with a "
                 "problem%s" % (n, len(bad), ": " + bad[0] if bad else ""), bad, time.time() - t0, device=dev,
                 backend="; ".join(sorted(lines)), build=build_of(a.exe), mpiexec=a.mpiexec, ranks=ranks_of(a.mpiexec))


def part_measure(a):
    commit = commit_of(a.src)
    d = os.path.join(a.work, "measure-%s-%s%s" % (a.label, a.model, "-planted-" + a.plant if a.plant else ""))
    nominal = nominal_params(a.model)
    if a.nbin:
        nominal["NBin"] = str(a.nbin)
    host_path = getattr(a, "host_path", False)
    if host_path:
        a.cpu = True
    edits = dict(nominal) if a.cpu and not host_path else dict(nominal, Accel_file='"accel"')   # a CPU build has no device settings
    if a.plant == "shift-coupling":
        text = set_params(open(os.path.join(a.src, "Scripts_and_Parameters_files", "Start", "parameters")).read(), nominal)
        for k in COUPLING[a.model]:
            edits[k] = "%rd0" % (get_param(text, k) * SHIFT)
    seeds = prepare(a.src, d, edits, ACCEL_HOST if host_path else None if a.cpu else ACCEL,
                    "start" if a.plant == "stale-seeds" else "fresh")
    rc, info, sec = run_alf(a.exe, d, a.mpiexec, a.timeout)
    kind, line = backend(info)
    out = {"label": a.label, "model": a.model, "commit": commit, "gate_sha": gate_sha(), "planted": a.plant, "rc": rc,
           "backend": line, "device": device_run(info), "cpu": a.cpu, "host_path": host_path, "params": nominal, "seconds": round(sec, 1),
           "fresh": seeds["seeds_sha"] != seeds["start_seeds_sha"], **seeds, "machine": socket.gethostname(),
           "job": os.environ.get("SLURM_JOB_ID", ""), "options": {"skip": a.skip, "rebin": a.rebin, "nbin": a.nbin},
           "build": build_of(a.exe), "mpiexec": a.mpiexec, "ranks": ranks_of(a.mpiexec), **run_facts(info)}
    if rc == 0:
        try:
            names, vals, signs = quantities(d, a.model, int(nominal["NBin"]))
            mean, cov, nb = binned(vals[a.skip:], signs[a.skip:], a.rebin)   # warm-up bins dropped
            out.update(names=names, mean=mean, cov=cov, nbins=nb)
        except BadData as e:   # a data file the gate cannot read completely: the run has no statistics
            out["error"] = [str(e)]
    else:
        out["error"] = open(os.path.join(d, "run.log")).read().strip().splitlines()[-5:]
    f = new_file(a.results, "measure-%s-%s%s" % (a.label, a.model, "-planted-" + a.plant if a.plant else ""), ".json.m",
                 out)
    print("%s: rc %d, %s, %s" % (f, rc, line or "no device coverage box", "%.1f s" % sec))
    return f


def part_compare(a):
    g, c = json.load(open(a.gpu)), json.load(open(a.cpu))
    a.plant = a.plant or g.get("planted") or c.get("planted")
    why = []
    if g["model"] != c["model"]:
        why.append("different models")
    if g["params"] != c["params"]:
        why.append("different parameters")
    if not g.get("device"):
        why.append("the GPU run has no device backend ('%s')" % g.get("backend", ""))
    if c.get("device") or not c.get("cpu"):
        why.append("the CPU run is not a CPU build run with --cpu")
    if not (g.get("fresh") and c.get("fresh")) or g["seeds_sha"] == c["seeds_sha"]:
        why.append("seeds not fresh (GPU %s, CPU %s, Start %s)" % (g["seeds_sha"], c["seeds_sha"], g["start_seeds_sha"]))
    if g["commit"] != c["commit"]:
        why.append("different commits")
    for x, n in ((g, "GPU"), (c, "CPU")):
        if x["rc"] != 0:
            why.append("%s run failed rc %d" % (n, x["rc"]))
        elif "mean" not in x:
            why.append("%s run failed: data not readable: %s" % (n, "; ".join(x.get("error", ["no statistics"]))))
        # a run that does not fit its release label (a noMPI binary under an -mpi label, a missing STAB3/LOG define)
        why += ["%s run: %s" % (n, w) for w in variant_problems(x["label"], x.get("ranks"), x)]
    res = compare_means(g, c) if not any("failed" in w for w in why) else {"passed": False, "p": 0.0, "z": [], "why": ""}
    if res.get("why"):
        why.append(res["why"])
    passed = res["passed"] and not why
    ran = g["rc"] == 0 and c["rc"] == 0   # both runs finished, so the comparison came to its decision
    zs = ", ".join("%s %s" % (n, "exact" if z is None else "%+.2f" % z) for n, z in res["z"])
    rows = []
    for i, n in enumerate(g.get("names", []) if "mean" in c else []):   # no rows when a side has no statistics
        rows.append("%s: GPU %.10g +- %.3g, CPU %.10g +- %.3g" % (n, g["mean"][i], math.sqrt(g["cov"][i][i]), c["mean"][i],
                                                                 math.sqrt(c["cov"][i][i])))
    summary = "T2 %.2f (dof %s, nu %s), p %.3g; z: %s%s" % (res.get("t2", float("nan")), res.get("dof"), res.get("nu"),
                                                            res["p"], zs, "; " + "; ".join(why) if why else "")
    if c.get("host_path"):
        summary += "; CPU side: host path (gpu_disable) of the same binary"
    go, co = g.get("options") or {}, c.get("options") or {}   # a measurement without options: recorded as None
    run = lambda x: {k: x.get(k) for k in ("label", "machine", "job", "mpiexec", "ranks", "info_ranks", "defines",
                                           "build", "backend", "seeds_sha")}   # noqa: E731
    opts = {"skip": go.get("skip"), "rebin": go.get("rebin"), "nbin": go.get("nbin"), "cpu_skip": co.get("skip"),
            "cpu_rebin": co.get("rebin"), "cpu_nbin": co.get("nbin")}
    return write_result(a, getattr(a, "check", "stats"), "%s/%s" % (g["label"], g["model"]), g["commit"], passed, summary,
                 rows, g.get("seconds", 0.0), ran=ran, device=bool(g.get("device")), cpu_label=c["label"],
                 cpu_machine=c.get("machine"), cpu_seeds=c.get("seeds_sha"),
                 job=g.get("job", ""), machine=g.get("machine", ""), params=g["params"], options=opts, gpu_run=run(g),
                 cpu_run=run(c))


def ed_scope(spec):
    return not any(sd.get(k) for sd in spec["sim_dicts"] for k in ED_OUT_OF_SCOPE)


def fit_extrapolate(x, y, dy):
    """weighted least squares y = y0 + a x^2, absolute sigma: (y0, err y0)"""
    w = [1.0 / e ** 2 for e in dy]
    s0, s1, s2 = sum(w), sum(wi * xi ** 2 for wi, xi in zip(w, x)), sum(wi * xi ** 4 for wi, xi in zip(w, x))
    t0, t1 = sum(wi * yi for wi, yi in zip(w, y)), sum(wi * yi * xi ** 2 for wi, yi, xi in zip(w, y, x))
    det = s0 * s2 - s1 * s1
    return (s2 * t0 - s1 * t1) / det, math.sqrt(s2 / det)


def part_ed(a):
    """test_vs_ed: --scope device (default) runs the tests in device scope and needs a device backend (or --allow-host);
    --scope cpu (a CPU build, ticket #97) runs every test of test_specs.yaml. The runs of all points go --jobs at a time"""
    commit = commit_of(a.src)
    build, ranks = build_of(a.exe), ranks_of(a.mpiexec)
    specs = read_yaml(open(os.path.join(a.src, "testsuite", "test_vs_ed", "test_specs.yaml")).read())
    cpu = getattr(a, "scope", "device") == "cpu"
    t0, lines, ok_all, ran, skipped, broken = time.time(), [], True, 0, [], 0
    runs = {}   # test -> [(sim dict, run folder)]
    for name, spec in specs.items():
        if not cpu and not ed_scope(spec):
            lines.append("%s: not in device scope (projector, continuous fields or global moves), not run" % name)
            continue
        if a.only and name not in a.only.split(","):
            skipped.append(name)   # in scope but not run: a skip, never a pass
            continue
        runs[name] = []
        for i, sd in enumerate(spec["sim_dicts"]):
            nominal = {"ham_name": fmt(spec["ham_name"])}
            nominal.update({("Beta" if k == "beta" else "Dtau" if k == "dtau" else k): fmt(v) for k, v in sd.items()})
            if a.nbin_scale != 1.0:
                nominal["NBin"] = str(max(4, int(int(nominal["NBin"]) * a.nbin_scale)))
            edits = dict(nominal)
            if a.plant == "ed-shift-U":
                edits["ham_U"] = "%rd0" % (float(nominal["ham_U"].replace("d0", "")) * SHIFT)
            d = os.path.join(a.work, "ed-%s-%s-%d%s" % (a.label, name, i + 1, "-planted-" + a.plant if a.plant else ""))
            prepare(a.src, d, edits, None, "fresh")
            runs[name].append((sd, d))
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max(1, getattr(a, "jobs", 1) or 1)) as pool:
        done = {d: pool.submit(run_alf, a.exe, d, a.mpiexec, a.timeout) for r in runs.values() for _, d in r}
        done = {d: f.result() for d, f in done.items()}
    dev = all(device_run(info) for _, info, _ in done.values()) if done else False
    line = "; ".join(sorted({backend(info)[1] for _, info, _ in done.values()}))
    # what the binary wrote into info, over the runs that finished (item 5); runs that disagree are recorded as such
    fs = [run_facts(info) for rc, info, _ in done.values() if rc == 0]
    facts = fs[0] if fs and all(f == fs[0] for f in fs) else {"info_ranks": "differ" if fs else None,
                                                              "defines": ["differ"] if fs else []}
    if release_variant(a.label) is not None:   # the ED runs of a GPU may use its -mpi build
        vp = variant_problems((build or {}).get("label") or a.label, ranks, facts)
        if vp:
            ok_all = False
            lines.append("runs do not fit the label: " + "; ".join(vp))
    for name, rs in runs.items():
        spec = specs[name]
        xs, ys, es = [], [], []
        for i, (sd, d) in enumerate(rs):
            rc = done[d][0]
            if rc != 0:
                ok_all = False
                lines.append("%s %d: rc %d%s" % (name, i + 1, rc, " (timeout after %g s)" % a.timeout
                                                    if rc == RC_TIMEOUT else ""))
                break
            try:
                y, e = ed_point(d)
            except BadData as e:
                ok_all = False
                lines.append("%s %d: rc 0 but %s" % (name, i + 1, e))
                break
            xs.append(float(sd["dtau"]))
            ys.append(y)
            es.append(e)
        if len(xs) != len(spec["sim_dicts"]):
            broken += 1
            continue
        ran += 1
        y0, e0 = fit_extrapolate(xs, ys, es)
        delta = y0 - spec["ed_energy"]
        sig = abs(delta / e0)
        ok = abs(delta) <= spec["max_delta"] and sig <= spec["max_sigma"]
        ok_all &= ok
        lines.append("%s: extrapolated %.6f +- %.6f, ED %.8f, delta %.2e (max %g), %.2f sigma (max %g): %s; points %s"
                     % (name, y0, e0, spec["ed_energy"], delta, spec["max_delta"], sig, spec["max_sigma"],
                        "ok" if ok else "FAILED", ", ".join("dtau %.4f %.5f+-%.5f" % t for t in zip(xs, ys, es))))
    complete = ran > 0 and not skipped and not broken
    passed = ok_all and complete and (dev or a.allow_host or cpu)
    if not dev and not cpu:
        lines.append("a run without device backend")
    if skipped:
        lines.append("skipped (left out by --only), not run: " + ", ".join(skipped))
    return write_result(a, "ed", a.label, commit, passed, "%d tests in %s scope run, %d skipped (NBin x %g); %s" % (
        ran, "cpu" if cpu else "device", len(skipped), a.nbin_scale, " | ".join(
            l for l in lines if "sigma" in l or "rc" in l or "device" in l or "skipped" in l or "fit the label" in l)),
        lines,
        time.time() - t0, ran=complete, device=dev and not cpu, backend=line, skipped=skipped, scope="cpu" if cpu else "device",
        options={"nbin_scale": a.nbin_scale, "only": a.only, "allow_host": a.allow_host,
                 "scope": "cpu" if cpu else "device"}, build=build, mpiexec=a.mpiexec, ranks=ranks, **facts)


def part_clean(a):
    commit = commit_of(a.tree)
    t0 = time.time()
    if os.path.exists(os.path.join(a.tree, ".git")):
        files = [f for f in subprocess.run(["git", "-C", a.tree, "ls-files", "-z"], capture_output=True, text=True,
                                           check=True).stdout.split("\0") if f]
    else:
        files = [os.path.relpath(os.path.join(r, f), a.tree) for r, _, fs in os.walk(a.tree) for f in fs]
    if a.plant == "process-file":
        files.append("docs/ai/readability/GPU_LEDGER.md")  # removed-path data
    by_path = sorted(f for f in files if any(fnmatch.fnmatch(f, p) for p in PROCESS_PATHS))
    by_text = []
    for f in files:
        if f in by_path or any(fnmatch.fnmatch(f, p) for p in CLEAN_EXEMPT) or not os.path.isfile(os.path.join(a.tree, f)):
            continue
        try:
            text = open(os.path.join(a.tree, f), encoding="utf-8").read()
        except (UnicodeDecodeError, OSError):
            continue
        hit = [m for m in PROCESS_MARKERS if m in text]
        if hit:
            by_text.append("%s (%s)" % (f, ", ".join(hit)))
    found = by_path + by_text
    write_result(a, "clean", a.label, commit, not found, "%d files, %d development-process files by path, %d by content%s"
                 % (len(files), len(by_path), len(by_text), ": " + ", ".join(found[:6]) if found else ""), found,
                 time.time() - t0)


def part_investigate(a):
    """log the investigation of one attempt that failed, was refused or did not run (its id: the "id" of the result,
    listed in the report). The report lists the note; the label is green again only with a passing attempt besides it"""
    rs = [r for r in load_results([a.results]) if r.get("id") == a.attempt and r.get("kind") != "investigation"]
    if not rs:
        raise SystemExit("investigate: no attempt %s in %s" % (a.attempt, a.results))
    if not a.note.strip():
        raise SystemExit("investigate: the note says what was found, with the evidence")
    rec = {"kind": "investigation", "check": rs[0]["check"], "label": rs[0]["label"], "attempt": a.attempt,
           "note": a.note, "gate_sha": gate_sha(), "machine": socket.gethostname(),
           "date": time.strftime("%Y-%m-%d %H:%M:%S")}
    f = new_file(a.results, "investigation-" + a.attempt, ".json", rec)
    print("%s: investigation of %s logged" % (f, a.attempt))
    return rec


def part_report(a):
    green, lines = decide(load_results(a.results_in))
    text = "# Release gate report, ALF Warp\n\n" + "\n".join(lines) + "\n"
    if a.out:
        open(a.out, "w").write(text)
    print(text)
    sys.exit(0 if green else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="part", required=True)

    def common(p, run=True, label=True):
        p.add_argument("--results", required=True)
        p.add_argument("--plant", default=None, choices=sorted(PLANTS))
        p.add_argument("--label", required=label, default="", help=None if label else
                       "default: compiler-mode[-stab]-gpu<GPU>, lower case")
        if run:
            p.add_argument("--src", required=True)
            p.add_argument("--work", required=True)
            p.add_argument("--mpiexec", default="")
            p.add_argument("--timeout", type=float, default=7200)
            p.add_argument("--gpu-lock", default="", help="lock file shared by everyone using the GPU, taken around every "
                           "GPU run and the ctest; also waits while nvidia-smi shows a foreign compute process")
        return p

    p = sub.add_parser("pack")
    p.add_argument("--out", required=True)
    p = common(sub.add_parser("build"))
    p.add_argument("--config", required=True)
    p.add_argument("--setup", default="")
    p.add_argument("--ctest", action="store_true")
    p.add_argument("--cmake-args", default="")
    p.add_argument("--ctest-args", default="")
    p.add_argument("--jobs", type=int, default=8)
    p = common(sub.add_parser("machine", help="machine gate: build, full ctest, one result file per test, verdict"), label=False)
    p.add_argument("--compiler", required=True, help="MACHINE of configure.sh: GNU, Intel, IntelLLVM, PGI, ...")
    p.add_argument("--mode", required=True, help="MODE of configure.sh: noMPI, MPI, Tempering")
    p.add_argument("--stab", default="", help="STAB of configure.sh (STAB1, STAB2, STAB3, LOG); default: none")
    p.add_argument("--gpu", default="host", help="GPU=... of configure.sh (none, host, intel, nvidia, amd); default host")
    p.add_argument("--setup", default="")
    p.add_argument("--cmake-args", default="")
    p.add_argument("--ctest-args", default="")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--debug", action="store_true", help="DEBUG build: the debug-only tests; GPU=host also planted_44.py")
    p.add_argument("--ed", action="store_true", help="test_vs_ed after the ctest (every test on a CPU build, device scope "
                   "on a device build; hours)")
    p.add_argument("--lowrank-full", action="store_true", help="test-only Hamiltonians (add_test_models.sh) and the "
                   "ctest lowrank-compare-schemes-full")
    p.add_argument("--stats-models", default="Hubbard", help="device build: models of the GPU against CPU statistics "
                   "after the ctest, comma separated, 'none' for none (default Hubbard; the 7 of the release gate take hours)")
    p = common(sub.add_parser("coverage"))
    p.add_argument("--exe", required=True)
    p = common(sub.add_parser("measure"))
    p.add_argument("--exe", required=True)
    p.add_argument("--model", required=True, choices=SUPPORTED)
    p.add_argument("--cpu", action="store_true", help="the CPU reference build: no acceleration file")
    p.add_argument("--host-path", action="store_true", help="CPU side from a GPU build: gpu_disable = .true. (machine gate)")
    p.add_argument("--rebin", type=int, default=4)
    p.add_argument("--skip", type=int, default=4, help="warm-up bins dropped")
    p.add_argument("--nbin", type=int, default=0)
    p = sub.add_parser("compare")
    p.add_argument("--gpu", required=True)
    p.add_argument("--cpu", required=True)
    p.add_argument("--results", required=True)
    p.add_argument("--plant", default=None, choices=sorted(PLANTS))
    p = common(sub.add_parser("ed"))
    p.add_argument("--exe", required=True)
    p.add_argument("--nbin-scale", type=float, default=1.0)
    p.add_argument("--only", default="")
    p.add_argument("--allow-host", action="store_true", help="a host build (for trying the part, never for the gate)")
    p.add_argument("--scope", default="device", choices=("device", "cpu"),
                   help="device: the tests in device scope on a device build; cpu: every test, on a CPU build (#97)")
    p.add_argument("--jobs", type=int, default=1, help="ALF runs at the same time")
    p = common(sub.add_parser("clean"), run=False)
    p.add_argument("--tree", required=True)
    p = sub.add_parser("remote", help="machine gate on GPU machines over ssh, next machine when one refuses")
    p.add_argument("--tar", required=True, help="the packed tree (pack --out)")
    p.add_argument("--hosts", required=True, help="JSON: host -> {base, lock, setup, args} (machine options of the host)")
    p.add_argument("--try", dest="try_hosts", required=True, help="hosts in order, comma separated (nividia,maksim)")
    p.add_argument("--results", required=True)
    p.add_argument("--ssh", default="timeout 900 ssh -o BatchMode=yes -o ConnectTimeout=30",
                   help="ssh command (every call under timeout)")
    p.add_argument("--poll", type=float, default=120, help="seconds between polls of the remote exit status")
    p.add_argument("--max-hours", type=float, default=12)
    p.add_argument("machine_args", nargs=argparse.REMAINDER, help="-- then machine options common to all hosts")
    p = sub.add_parser("investigate", help="log the investigation of a failed, refused or skipped attempt")
    p.add_argument("--results", required=True)
    p.add_argument("--attempt", required=True, help="id of the attempt (its result's \"id\", listed in the report)")
    p.add_argument("--note", required=True, help="what the investigation found, with the evidence")
    p = sub.add_parser("report")
    p.add_argument("results_in", nargs="+")
    p.add_argument("--out", default="")
    a = ap.parse_args()
    global GPU_LOCK
    GPU_LOCK = getattr(a, "gpu_lock", "") or None
    if a.part in ("build", "machine", "coverage", "measure", "ed"):
        a.src, a.work = os.path.abspath(a.src), os.path.abspath(a.work)
        if getattr(a, "exe", None):
            a.exe = os.path.abspath(a.exe)
        os.makedirs(a.work, exist_ok=True)
    if getattr(a, "plant", None) and PLANTS[a.plant][0] not in {"build": ("build", "ctest", "stats"), "machine": ("build", "ctest", "stats"), "measure": ("stats",), "compare": ("stats",)}.get(
            a.part, (a.part,)):
        raise SystemExit("plant %s belongs to the check %s" % (a.plant, PLANTS[a.plant][0]))
    {"pack": part_pack, "build": part_build, "coverage": part_coverage, "measure": part_measure, "compare": part_compare,
     "ed": part_ed, "clean": part_clean, "investigate": part_investigate, "report": part_report, "machine": part_machine,
     "remote": part_remote}[a.part](a)


if __name__ == "__main__":
    main()
