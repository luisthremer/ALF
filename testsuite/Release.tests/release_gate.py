#!/usr/bin/env python3
"""Release gate of ALF Warp (ticket luisthremer/ALF#59, spec #49 "Testing Decisions"): one report that decides the tag.

The gate has parts; each part runs on the machine that has the build and writes one result file (JSON) into a results
folder. `report` reads all result files and decides: green only if every required result is there, passed, comes from one
commit, and every planted defect of REQUIRED_PLANTS was seen to fail with this version of the gate. See README.md here.

  pack      --out TAR                 git archive of HEAD with the file GATE_COMMIT (ship this to the machines)
  build     --src DIR --label L --config "GNU noMPI" [--setup CMD] [--ctest] [--plant P]
            copies DIR to WORK/build-L, sources configure.sh, make lib program; with --ctest also the full ctest with
            the exact tests (ALF_EXACT_TESTS=ON). Results "build" and "ctest".
  coverage  --exe E --src DIR --label L      each supported model, Ltau 1 and 0, coverage_strict on: a device backend,
            no host variant in the DEVICE COVERAGE box, "Host variants: 0", the run does not stop.
  measure   --exe E --src DIR --label L --model M     one run with fresh seeds; writes means and jackknife covariance
            of energy, density, spin correlation and one time-displaced observable (no result of its own).
  compare   --gpu FILE --cpu FILE        GPU measurement against CPU measurement: means with errors, never bins;
            Hotelling T2 (the chi-square of the difference with the estimated covariance), passed if p >= the two-sided
            3-sigma probability 0.0027. Result "stats".
  ed        --exe E --src DIR --label L      test_vs_ed (testsuite/test_vs_ed/test_specs.yaml) for the tests in device
            scope (finite T, discrete fields, sequential): energy extrapolated in dtau^2 against exact diagonalisation,
            the criteria of analysis.py (max_delta, max_sigma). Result "ed".
  clean     --tree DIR                no development-process file (path patterns and content markers below). Result "clean".
  investigate --results DIR --attempt ID --note TEXT   the logged investigation of one failed attempt (see report).
  report    RESULTS... [--out FILE]   the report and the decision; exit status 0 only if green.

Common: --work DIR (scratch), --results DIR (where the result file goes), --mpiexec "mpiexec -n 2", --plant ID (a planted
defect of PLANTS: the result is marked planted and counts only as evidence that the check fails).
Every result is a new file with a unique name (an attempt); nothing is overwritten. --exe must be Prog/ALF.out of a tree
the build part made (WORK/build-LABEL with GATE_BUILD.json: label, configure line, commit, plant).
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
               "exact-fixed-config-control-ratio", "exact-global-move", "exact-global-move-control")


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
    "global-moves": ("coverage", "Global_moves = .T. in the runs: a host variant (global moves on the host)"),
    "host-backend": ("coverage", "a GPU=host build reported as a device build"),
    "shift-coupling": ("stats", "the GPU run uses the model's coupling (COUPLING) x 1.1 while it records the nominal "
                       "parameters"),
    "stale-seeds": ("stats", "the GPU run takes the seeds of Scripts_and_Parameters_files/Start instead of fresh ones"),
    "device-update": ("stats", "device local update: acceptance ratio x 1.1 in Gpu_local_ratio (gpu_update_mod.F90), "
                      "wrong Markov chain on the device only"),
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
    "device-update": [("Prog/montecarlo/update/local/gpu_update_mod.F90", "ratio(1) = Ratiotot * prev(1)",
                       "ratio(1) = 1.1d0 * Ratiotot * prev(1)", 1)],
}
# the coupling a hidden shift changes, per model (namelist the model reads, key)
COUPLING = {"Hubbard": ("VAR_Hubbard:ham_U",), "Hubbard_Plain_Vanilla": ("VAR_Hubbard_Plain_Vanilla:ham_U",),
            "Kondo": ("VAR_Kondo:ham_JK",), "tV": ("VAR_tV:ham_V",),
            "Spin_Peierls": ("VAR_Spin_Peierls:ham_Jx", "VAR_Spin_Peierls:Ham_Jy"),   # J = (Jx, Jy): both components
            "Z2_Matter": ("VAR_Z2_Matter:Ham_K",), "LRC": ("VAR_LRC:ham_U",)}
SHIFT = 1.1

# development-process files (spec #49 cleanup: agent notes, ledgers, state files, tickets, manager tools, harness
# wrappers for our machines, the GPU ledger, agent definitions); written here from the spec, independent of the cleanup script
PROCESS_PATHS = (".readability-notes/*", ".claude/*", "docs/ai/readability/*", "docs/ai/phase2/*", "docs/agents/*",  # removed-path data
                 "manager_tools/*", "*GPU_LEDGER*", "*LEDGER*.md", "*STATE.md", "*STATE_LOG*", "*HANDOFF*", "*_BRIEF.md",  # removed-path data
                 "*TICKET*", "*.sbatch", "docs/ai/EXPERIMENT_PROTOCOL.md", "docs/ai/BRANCHING.md")  # removed-path data
PROCESS_MARKERS = ("SendMessage", "steering session", "WARP_WORKER_BRIEF", "TICKET_SESSION", "GPU_LEDGER", "rd-night",
                   "manager_tools", "ListAgents")  # removed-path data
CLEAN_EXEMPT = ("testsuite/Release.tests/*",)   # the gate names the patterns it looks for

# runs
STATS_PARAMS = {"L1": "4", "L2": "4", "Beta": "2.d0", "Dtau": "0.1d0", "Nwrap": "10", "NSweep": "40", "NBin": "44",
                "Ltau": "1"}
COVERAGE_PARAMS = {"L1": "4", "L2": "4", "Beta": "1.d0", "NSweep": "1", "NBin": "1", "Accel_file": '"accel"'}
ACCEL = '&ACCEL\nSequential_scheme = "auto"\ncoverage_strict = .true.\n/\n'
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
# pre-registered options: a required result made with any other value is refused by the report (statistics cut, tests
# skipped, host runs). Fixed before the round; a change here changes the gate sha and needs all plants again.
REGISTERED = {"build": {"cmake_args": "", "ctest_args": ""}, "ctest": {"cmake_args": "", "ctest_args": ""},
              "stats": {"skip": 4, "rebin": 4, "nbin": 0, "cpu_skip": 4, "cpu_rebin": 4, "cpu_nbin": 0},
              "ed": {"nbin_scale": 1.0, "only": "", "allow_host": False}}
# smallest ctest total per build (round 6 of #59: 173 tests on the CPU, 267 with the GPU tests); fewer is refused
CTEST_MIN = {"gnu-cpu": 173, "intel-cpu": 173, "max1550": 267, "a30": 267}
# label suffix of a variant -> configure word and the line its binary writes into info
VARIANT = {"mpi": "MPI", "stab3": "STAB3", "log": "LOG"}
ED_OUT_OF_SCOPE = ("Projector","Continuous", "Langevin", "HMC", "Global_moves", "Global_MALA_moves", "Global_tau_moves")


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
    return mean, [[cov[i][j] * f[i] * f[j] for j in range(len(f))] for i in range(len(f))], len(vb)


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
    either run must agree to 1e-10 relative"""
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
        if not self.path:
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


def run_alf(exe, d, mpiexec, timeout):
    with GpuLock(GPU_LOCK):
        t0 = time.time()
        p = subprocess.run(shlex.split(mpiexec) + [exe], cwd=d, capture_output=True, text=True, timeout=timeout,
                           env=run_env())
    open(os.path.join(d, "run.log"), "w").write(p.stdout + p.stderr)
    info = open(os.path.join(d, "info"), errors="replace").read() if os.path.exists(os.path.join(d, "info")) else ""
    return p.returncode, info, time.time() - t0


def backend(info):
    """('device', line), ('host', line) or (None, '') from the DEVICE COVERAGE box"""
    m = re.search(r"-+ DEVICE COVERAGE -+\n(.*?)\n -{20,}", info, re.S)
    if not m:
        return None, ""
    line = next((l.strip() for l in m.group(1).splitlines() if l.startswith(" Backend")), "")
    return ("host" if line.startswith("Backend HOST") else "device") if line else None, line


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


def quantities(d, model, nbin):
    """names and per-bin vectors of the four compared quantities"""
    files = [(ENERGY_FILE.get(model, "Ener_scal"), "scal"), (DENSITY_FILE.get(model, "Den_eq"), "eq"), ("SpinZ_eq", "eq"),
             ("SpinZ_tau", "tau")]
    cols, sgns = [], []
    for f, kind in files:
        b = read_scal(os.path.join(d, f), nbin) if kind == "scal" else read_latt(os.path.join(d, f), kind == "tau", nbin)
        cols.append([v for v, _ in b])
        sgns.append([x for _, x in b])
    names = [f + ("" if k == "scal" else " k*" if k == "eq" else " k*, tau=beta/2") for f, k in files]
    return names, [list(x) for x in zip(*cols)], [list(x) for x in zip(*sgns)]


def ranks_of(mpiexec):
    """processes the launcher starts: 1 without a launcher, the number after -n / -np, None if it cannot be read"""
    if not mpiexec.strip():
        return 1
    m = re.search(r"(?:^|\s)-(?:n|np)\s+(\d+)(?:\s|$)", mpiexec)
    return int(m.group(1)) if m else None


def run_facts(info):
    """what the binary itself writes into info: MPI processes (1 if the line is missing: a noMPI binary) and the
    variant defines (STAB3, LOG)"""
    m = re.search(r"Number of mpi-processes\s*:\s*(\d+)", info)
    return {"info_ranks": int(m.group(1)) if m else 1,
            "defines": sorted(set(re.findall(r"(?m)^\s*(STAB3|LOG|STAB2|STAB1) is defined", info)))}


def variant_problems(label, mpiexec_ranks, facts):
    """why a run does not fit its label: an -mpi label needs >= 2 processes, the same number in info as in the
    launcher; -stab3 / -log need their define in info, other labels none of them"""
    why, suffix = [], label.rsplit("-", 1)[-1] if "-" in label else ""
    want = VARIANT.get(suffix)
    if mpiexec_ranks is None:
        why.append("number of processes not readable from --mpiexec")
    elif facts.get("info_ranks") != mpiexec_ranks:
        why.append("info reports %s MPI processes, the launcher started %s" % (facts.get("info_ranks"), mpiexec_ranks))
    if want == "MPI" and (mpiexec_ranks or 0) < 2:
        why.append("label %s needs at least 2 MPI processes" % label)
    defines = [x for x in facts.get("defines", []) if x in ("STAB3", "LOG")]
    if defines != ([want] if want in ("STAB3", "LOG") else []):
        why.append("label %s, info defines %s" % (label, defines or "none"))
    return why


def config_misfit(label, config):
    """the variant words (MPI, STAB3, LOG) of the configure line that do not fit the label: a variant label needs its
    word, the other labels none of them"""
    words, suffix = config.split(), label.rsplit("-", 1)[-1] if "-" in label else ""
    return [w for w in VARIANT.values() if (w in words) != (VARIANT.get(suffix) == w)]


def ed_point(d):
    """energy and error of one test_vs_ed run folder as analysis.py (py_alf) computes them: n_skip and N_rebin of the
    run's parameters (&VAR_errors), then the binning analysis of binned(); exactly NBin bins (BadData otherwise)"""
    par = open(os.path.join(d, "parameters")).read()
    skip, nreb = int(get_param(par, "VAR_errors:n_skip")), int(get_param(par, "VAR_errors:N_rebin"))
    b = read_scal(os.path.join(d, "Ener_scal"), int(get_param(par, "NBin")))
    mean, cov, _ = binned([[v] for v, _ in b][skip:], [[s] for _, s in b][skip:], max(1, nreb))
    return mean[0], math.sqrt(cov[0][0])


def nominal_params(model):
    p = dict(STATS_PARAMS, **MODEL_EDITS[model])
    p.update(STATS_EDITS.get(model, {}))
    return p


def exe_build(a, labels=None):
    """GATE_BUILD.json of the tree the binary comes from; refuses a binary the build part did not make, of another
    commit, of another label, or a planted build in a run that is not that plant"""
    tree = os.path.dirname(os.path.dirname(os.path.realpath(a.exe)))
    f = os.path.join(tree, "GATE_BUILD.json")
    if not os.path.exists(f):
        raise SystemExit("--exe %s: not a binary of the build part (no GATE_BUILD.json in %s)" % (a.exe, tree))
    b = json.load(open(f))
    if b.get("commit") != commit_of(a.src):
        raise SystemExit("--exe: binary of commit %s, source of %s" % (b.get("commit"), commit_of(a.src)))
    if b.get("label") not in (labels or (a.label,)):
        raise SystemExit("--exe: binary of the build %s, run labelled %s" % (b.get("label"), a.label))
    if b.get("plant") and b.get("plant") != a.plant:
        raise SystemExit("--exe: planted build (%s) in a run that is not that plant" % b["plant"])
    return b


# ---------------------------------------------------------------------------------------------------------------- results
def commit_of(src):
    f = os.path.join(src, "GATE_COMMIT")
    if os.path.exists(f):
        return open(f).read().strip()
    p = subprocess.run(["git", "-C", src, "rev-parse", "HEAD"], capture_output=True, text=True)
    return p.stdout.strip() if p.returncode == 0 else "unknown"


def new_file(folder, stem, ext, record):
    """write record to a new file stem-<time>-<random>.ext; never overwrites (open mode x). Returns the id (file stem)"""
    os.makedirs(folder, exist_ok=True)
    rid = "%s-%s-%s" % (stem, time.strftime("%Y%m%dT%H%M%S"), secrets.token_hex(3))
    record["id"] = rid
    with open(os.path.join(folder, rid + ext), "x") as f:
        json.dump(record, f, indent=1)
    return rid


def write_result(a, check, label, commit, passed, summary, details, seconds, **extra):
    r = {"check": check, "label": label, "commit": commit, "gate_sha": gate_sha(), "planted": a.plant, "passed": passed,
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
    """why a required result does not count although it may say passed: another gate version, options that are not the
    pre-registered ones, a ctest with fewer tests than listed or expected, statistics with other parameters, a run that
    does not fit its label (MPI processes, variant defines), a host run"""
    why = []
    if r.get("gate_sha") != gate_sha():
        why.append("other gate version %s" % r.get("gate_sha"))
    opts = r.get("options")
    for k, v in REGISTERED.get(r["check"], {}).items():
        if opts is None or k not in opts:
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
        model = r["label"].split("/", 1)[1]
        if model in MODEL_EDITS and r.get("params") != nominal_params(model):
            why.append("parameters are not the gate's for %s" % model)
        for side in ("gpu_run", "cpu_run"):
            run = r.get(side) or {}
            lab = r["label"].split("/")[0] if side == "gpu_run" else run.get("label", "")
            why += ["%s: %s" % (side, w) for w in variant_problems(lab, run.get("ranks"), run)]
    if r["check"] == "ed":
        why += variant_problems(r["label"] + "-mpi" if (r.get("ranks") or 1) > 1 else r["label"], r.get("ranks"), r)
    if r["check"] in ("coverage", "stats", "ed") and not r.get("device"):
        why.append("not a device run")
    return why


def decide(results):
    """(green, report lines). Every result file is an attempt; a required label is green when it has a passing attempt
    and every failed or refused attempt has a logged investigation (part investigate). All attempts are listed."""
    lines, green, sha = [], True, gate_sha()
    inv = {r.get("attempt"): r for r in results if r.get("kind") == "investigation"}
    results = [r for r in results if r.get("kind") != "investigation"]
    real = [r for r in results if not r.get("planted")]
    commits = sorted({r["commit"] for r in real})
    lines.append("Commit: %s" % (", ".join(commits) or "none"))
    if len(commits) != 1 or commits[0] == "unknown":
        green = False
        lines.append("FAIL: the results must come from exactly one known commit")
    lines.append("Gate version (sha256 of release_gate.py): %s" % sha)
    lines.append("")
    lines.append("| check | label | verdict | summary | machine | job | seconds |")
    lines.append("|---|---|---|---|---|---|---|")
    attempts = []
    for check, label in required():
        rs = sorted((r for r in real if r["check"] == check and r["label"] == label),
                    key=lambda r: (r.get("date", ""), r.get("id", "")))
        if not rs:
            green = False
            lines.append("| %s | %s | MISSING | | | | |" % (check, label))
            continue
        good, open_ = [], []
        for r in rs:
            why = refused(r)
            ok = r["passed"] is True and not why
            if ok:
                good.append(r)
            elif r.get("id") not in inv:
                open_.append(r)
            attempts.append((check, label, r, ok, why))
        ok = bool(good) and not open_
        green &= ok
        r = good[-1] if ok else (open_ or rs)[-1]
        verdict = ("pass" if len(rs) == 1 else "pass (%d attempts, failed ones investigated)" % len(rs)) if ok else \
            "FAIL" if good or r["passed"] is not True else "FAIL (refused)"
        lines.append("| %s | %s | %s | %s | %s | %s | %s |" % (check, label, verdict, r["summary"], r.get("machine", ""),
                                                               r.get("job", ""), r.get("seconds", "")))
    lines.append("")
    lines.append("Attempts of the required results (every result file; a failed or refused attempt needs an "
                 "investigation, a rerun alone does not make it green):")
    lines.append("")
    lines.append("| check | label | attempt | date | verdict | refused because | investigation |")
    lines.append("|---|---|---|---|---|---|---|")
    for check, label, r, ok, why in attempts:
        note = inv.get(r.get("id"), {}).get("note", "") if r.get("id") else ""
        lines.append("| %s | %s | %s | %s | %s | %s | %s |" % (check, label, r.get("id", "(no id)"), r.get("date", ""),
                                                               "pass" if ok else "FAIL", "; ".join(why), note))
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
        seen = bool(rs) and all(not r["passed"] for r in rs)
        green &= seen
        lines.append("| %s | %s: %s | %s | %s |" % (check, pid, PLANTS[pid][1], "yes" if seen else
                                                    "NO (passed)" if rs else "MISSING", rs[-1]["summary"] if rs else ""))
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


def parse_ctest(log):
    """{test name: status} from the ctest lines 'Test #k: name ....   Passed' / '***Failed ...' / 'Not Run' (the status
    may be followed by a reason that wraps onto the next line), tests in the list 'The following tests FAILED' marked
    failed, and the summary (text, failed, total)"""
    st = {}
    for m in re.finditer(r"Test\s+#\d+:\s+(\S+)\s+\.*\s*(\*{3}\w+|Passed|Not Run|\w+)", log):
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
    if a.plant and a.plant not in set(SOURCE_PLANTS) | {"no-exact", "host-backend", "nompi-binary"}:
        raise SystemExit("plant %s is not a plant of the build" % a.plant)
    config = a.config
    if a.plant == "nompi-binary":   # the build of an -mpi label made with the noMPI configure line
        if not a.label.endswith("-mpi") or "MPI" not in config.split():
            raise SystemExit("plant nompi-binary: an -mpi label with an MPI configure line")
        config = " ".join("noMPI" if w == "MPI" else w for w in config.split())
    if a.plant == "host-backend" and "GPU=host" not in config.split():
        raise SystemExit("plant host-backend: a GPU=host configure line")
    apply_source_plant(d, a.plant)
    setup = a.setup + " && " if a.setup else ""
    t0 = time.time()
    cmd = "%scd %s && source ./configure.sh %s && make -j%d lib ana program" % (setup, shlex.quote(d), config, a.jobs)
    p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
    open(os.path.join(d, "gate_build.log"), "w").write(p.stdout + p.stderr)
    exe = os.path.join(d, "Prog", "ALF.out")
    json.dump({"label": a.label, "config": config, "commit": commit, "plant": a.plant, "gate_sha": gate_sha()},
              open(os.path.join(d, "GATE_BUILD.json"), "w"))
    built = p.returncode == 0 and os.path.exists(exe)
    misfit = config_misfit(a.label, config)
    ok = built and not misfit
    tail = (p.stdout + p.stderr).strip().splitlines()[-5:]
    opts = {"cmake_args": a.cmake_args, "ctest_args": a.ctest_args}
    write_result(a, "build", a.label, commit, ok, "configure.sh %s: %s%s" % (
        config, "ALF.out built" if built else "rc %d, no ALF.out" % p.returncode,
        "; configure line does not fit the label (%s)" % ", ".join(misfit) if misfit else ""),
        tail if not built else [], time.time() - t0, config=config, exe=exe, options=opts)
    if not a.ctest:
        return
    t0 = time.time()
    exact = "OFF" if a.plant == "no-exact" else "ON"
    cmd = ("%scd %s && source ./configure.sh %s >/dev/null && cmake -S testsuite -B testsuite/tests -DALF_EXACT_TESTS=%s "
           "%s && cmake --build testsuite/tests -j%d && { ctest --test-dir testsuite/tests -N | grep 'Total Tests' || true; } && "
           "ctest --test-dir testsuite/tests --output-on-failure %s"
           % (setup, shlex.quote(d), config, exact, a.cmake_args, a.jobs, a.ctest_args))
    if built:
        with GpuLock(GPU_LOCK):   # a shared GPU: the tests start one ALF run at a time (compare_schemes.py)
            env = dict(os.environ, ALF_TEST_JOBS="1") if GPU_LOCK else None
            p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True, env=env)
    else:
        p = None
    log = (p.stdout + p.stderr) if p else "no build"
    open(os.path.join(d, "gate_ctest.log"), "w").write(log)
    st, summ = parse_ctest(log)
    bad = sorted(n for n, s in st.items() if s != "Passed")
    missing = [n for n in EXACT_TESTS if st.get(n) != "Passed"]
    # the summary, the statuses and the exit code must agree (a status the parser cannot read is a failure)
    m = re.search(r"Total Tests:\s*(\d+)", log)        # ctest -N: every registered test, before any -R / -E
    listed = int(m.group(1)) if m else None
    total = summ[2] if summ else None
    passed = bool(p) and p.returncode == 0 and summ is not None and summ[1] == 0 and not bad and not missing \
        and summ[2] == len(st) and total == listed
    summary = "%s; %d tests (%s listed), not passed: %s; exact tests missing or not passed: %s" % (
        summ[0] if summ else "no ctest summary", len(st), listed, ", ".join(bad[:8]) or "none", ", ".join(missing) or "none")
    write_result(a, "ctest", a.label, commit, passed, summary, bad + missing, time.time() - t0, config=config,
                 options=opts, total=total, listed=listed)


def part_coverage(a):
    commit = commit_of(a.src)
    build = exe_build(a)
    t0, bad, n, dev = time.time(), [], 0, True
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
    write_result(a, "coverage", a.label, commit, not bad, "%d runs (7 models x Ltau 1, 0, coverage_strict), %d with a "
                 "problem%s" % (n, len(bad), ": " + bad[0] if bad else ""), bad, time.time() - t0, device=dev,
                 build=build, mpiexec=a.mpiexec)


def part_measure(a):
    commit = commit_of(a.src)
    build = exe_build(a)
    stem = "measure-%s-%s%s" % (a.label, a.model, "-planted-" + a.plant if a.plant else "")
    d = os.path.join(a.work, stem)
    nominal = nominal_params(a.model)
    if a.nbin:
        nominal["NBin"] = str(a.nbin)
    edits = dict(nominal) if a.cpu else dict(nominal, Accel_file='"accel"')   # the CPU build has no device settings
    if a.plant == "shift-coupling":
        text = set_params(open(os.path.join(a.src, "Scripts_and_Parameters_files", "Start", "parameters")).read(), nominal)
        for k in COUPLING[a.model]:
            edits[k] = "%rd0" % (get_param(text, k) * SHIFT)
    seeds = prepare(a.src, d, edits, None if a.cpu else ACCEL, "start" if a.plant == "stale-seeds" else "fresh")
    rc, info, sec = run_alf(a.exe, d, a.mpiexec, a.timeout)
    kind, line = backend(info)
    out = {"label": a.label, "model": a.model, "commit": commit, "gate_sha": gate_sha(), "planted": a.plant, "rc": rc,
           "backend": line, "device": kind == "device", "cpu": a.cpu, "params": nominal, "seconds": round(sec, 1),
           "fresh": seeds["seeds_sha"] != seeds["start_seeds_sha"], **seeds, "machine": socket.gethostname(),
           "job": os.environ.get("SLURM_JOB_ID", ""), "build": build, "mpiexec": a.mpiexec, "ranks": ranks_of(a.mpiexec),
           "options": {"skip": a.skip, "rebin": a.rebin, "nbin": a.nbin}, **run_facts(info)}
    if rc == 0:
        try:
            names, vals, signs = quantities(d, a.model, int(nominal["NBin"]))
            mean, cov, nb = binned(vals[a.skip:], signs[a.skip:], a.rebin)   # warm-up bins dropped
            out.update(names=names, mean=mean, cov=cov, nbins=nb)
        except BadData as e:
            out["error"] = [str(e)]
    else:
        out["error"] = open(os.path.join(d, "run.log")).read().strip().splitlines()[-5:]
    rid = new_file(a.results, stem, ".json.m", out)
    print("%s/%s.json.m: rc %d, %s, %s%s" % (a.results, rid, rc, line or "no device coverage box", "%.1f s" % sec,
                                             "; " + out["error"][0] if rc == 0 and "error" in out else ""))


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
        elif x.get("error"):
            why.append("%s run data failed: %s" % (n, x["error"][0]))
        why += ["%s run: %s" % (n, w) for w in variant_problems(x["label"], x.get("ranks"), x)]
    res = compare_means(g, c) if not any("failed" in w for w in why) else {"passed": False, "p": 0.0, "z": [], "why": ""}
    if res.get("why"):
        why.append(res["why"])
    passed = res["passed"] and not why
    zs = ", ".join("%s %s" % (n, "exact" if z is None else "%+.2f" % z) for n, z in res["z"])
    rows = []
    for i, n in enumerate(g.get("names", []) if "mean" in c else []):
        rows.append("%s: GPU %.10g +- %.3g, CPU %.10g +- %.3g" % (n, g["mean"][i], math.sqrt(g["cov"][i][i]), c["mean"][i],
                                                                 math.sqrt(c["cov"][i][i])))
    summary = "T2 %.2f (dof %s, nu %s), p %.3g; z: %s%s" % (res.get("t2", float("nan")), res.get("dof"), res.get("nu"),
                                                            res["p"], zs, "; " + "; ".join(why) if why else "")
    run = lambda x: {k: x.get(k) for k in ("id", "label", "machine", "job", "mpiexec", "ranks", "info_ranks", "defines",
                                           "build", "options", "seeds_sha")}
    go, co = g.get("options") or {}, c.get("options") or {}
    opts = {"skip": go.get("skip"), "rebin": go.get("rebin"), "nbin": go.get("nbin"), "cpu_skip": co.get("skip"),
            "cpu_rebin": co.get("rebin"), "cpu_nbin": co.get("nbin")}
    write_result(a, "stats", "%s/%s" % (g["label"], g["model"]), g["commit"], passed, summary, rows,
                 g.get("seconds", 0.0), device=bool(g.get("device")), cpu_label=c["label"], cpu_machine=c.get("machine"),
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
    commit = commit_of(a.src)
    build = exe_build(a, (a.label, a.label + "-mpi"))   # the ED runs may use the MPI build of the GPU
    ranks, facts = ranks_of(a.mpiexec), {}
    specs = read_yaml(open(os.path.join(a.src, "testsuite", "test_vs_ed", "test_specs.yaml")).read())
    t0, lines, ok_all, ran = time.time(), [], True, 0
    dev = True
    for name, spec in specs.items():
        if not ed_scope(spec):
            lines.append("%s: not in device scope (projector, continuous fields or global moves), not run" % name)
            continue
        if a.only and name not in a.only.split(","):
            continue
        xs, ys, es = [], [], []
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
            rc, info, _ = run_alf(a.exe, d, a.mpiexec, a.timeout)
            kind, _ = backend(info)
            dev &= kind == "device"
            facts = run_facts(info)
            vp = variant_problems(build["label"], ranks, facts)
            if rc != 0 or vp:
                ok_all = False
                lines.append("%s %d: rc %d%s" % (name, i + 1, rc, "; " + "; ".join(vp) if vp else ""))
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
    passed = ok_all and ran > 0 and (dev or a.allow_host)
    if not dev:
        lines.append("a run without device backend")
    write_result(a, "ed", a.label, commit, passed, "%d tests in device scope run (NBin x %g%s%s); %s" % (
        ran, a.nbin_scale, ", only " + a.only if a.only else "", ", allow-host" if a.allow_host else "",
        " | ".join(l for l in lines if "sigma" in l or "rc" in l or "device" in l)), lines,
        time.time() - t0, device=dev, build=build, mpiexec=a.mpiexec, ranks=ranks, **facts,
        options={"nbin_scale": a.nbin_scale, "only": a.only, "allow_host": a.allow_host})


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
    """log the investigation of one failed or refused attempt (its id: the result file name without .json). The
    report lists the note; the label is green again only with a passing attempt besides it."""
    f = os.path.join(a.results, a.attempt + ".json")
    if not os.path.exists(f):
        raise SystemExit("investigate: no attempt %s in %s" % (a.attempt, a.results))
    r = json.load(open(f))
    if not a.note.strip():
        raise SystemExit("investigate: the note says what was found")
    rec = {"kind": "investigation", "check": r["check"], "label": r["label"], "attempt": a.attempt, "note": a.note,
           "gate_sha": gate_sha(), "machine": socket.gethostname(), "date": time.strftime("%Y-%m-%d %H:%M:%S")}
    rid = new_file(a.results, "investigation-" + a.attempt, ".json", rec)
    print("%s: investigation of %s logged" % (rid, a.attempt))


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

    def common(p, run=True):
        p.add_argument("--results", required=True)
        p.add_argument("--plant", default=None, choices=sorted(PLANTS))
        p.add_argument("--label", required=True)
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
    p = common(sub.add_parser("coverage"))
    p.add_argument("--exe", required=True)
    p = common(sub.add_parser("measure"))
    p.add_argument("--exe", required=True)
    p.add_argument("--model", required=True, choices=SUPPORTED)
    p.add_argument("--cpu", action="store_true", help="the CPU reference build: no acceleration file")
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
    p = common(sub.add_parser("clean"), run=False)
    p.add_argument("--tree", required=True)
    p = sub.add_parser("investigate")
    p.add_argument("--results", required=True)
    p.add_argument("--attempt", required=True, help="id of the failed attempt (result file name without .json)")
    p.add_argument("--note", required=True, help="what the investigation found, with the evidence")
    p = sub.add_parser("report")
    p.add_argument("results_in", nargs="+")
    p.add_argument("--out", default="")
    a = ap.parse_args()
    global GPU_LOCK
    GPU_LOCK = getattr(a, "gpu_lock", "") or None
    if a.part in ("build", "coverage", "measure", "ed"):
        a.src, a.work = os.path.abspath(a.src), os.path.abspath(a.work)
        if getattr(a, "exe", None):
            a.exe = os.path.abspath(a.exe)
        os.makedirs(a.work, exist_ok=True)
    if getattr(a, "plant", None) and PLANTS[a.plant][0] not in {"build": ("build", "ctest", "stats", "coverage"),
                                                                 "measure": ("stats",), "compare": ("stats",)}.get(
            a.part, (a.part,)):
        raise SystemExit("plant %s belongs to the check %s" % (a.plant, PLANTS[a.plant][0]))
    {"pack": part_pack, "build": part_build, "coverage": part_coverage, "measure": part_measure, "compare": part_compare,
     "ed": part_ed, "clean": part_clean, "investigate": part_investigate, "report": part_report}[a.part](a)


if __name__ == "__main__":
    main()
