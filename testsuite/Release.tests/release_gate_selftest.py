#!/usr/bin/env python3
"""Self-test of release_gate.py (ticket luisthremer/ALF#59): the statistics, the data reader, the spec reader and the
report decision (attempts, investigations, refused options, binaries and labels).

Expected values come from independent sources: tabulated F distribution quantiles, the textbook standard error of a mean,
the yaml text written by hand. No ALF run; the checks of the gate on whole runs are shown with planted defects (README.md).
Exit status 1 on a failure."""
import json
import math
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import release_gate as g  # noqa: E402

FAILED = []


def check(name, ok, what=""):
    print("%-58s %s %s" % (name, "ok" if ok else "FAIL", what))
    if not ok:
        FAILED.append(name)


# F distribution: 95 % quantile of F(4, 35) is 2.641, 99 % quantile of F(2, 10) is 7.559 (standard tables)
check("F cdf at the 95 % quantile of F(4,35)", abs(g.f_cdf(2.641, 4, 35) - 0.95) < 1e-3, "%.5f" % g.f_cdf(2.641, 4, 35))
check("F cdf at the 99 % quantile of F(2,10)", abs(g.f_cdf(7.559, 2, 10) - 0.99) < 1e-3, "%.5f" % g.f_cdf(7.559, 2, 10))
# chi-square with 1 dof at 9 (3 sigma): two-sided normal tail 0.0026998
check("chi2 sf(9, 1) = 3-sigma tail", abs(g.chi2_sf(9.0, 1) - 0.0026998) < 1e-6, "%.7f" % g.chi2_sf(9.0, 1))

# jackknife of a ratio with sign 1: mean and the standard error of the mean, sqrt(var / n) with the n-1 variance
xs = [1.0, 2.0, 4.0, 7.0, 11.0]
mean, cov = g.jackknife([[x] for x in xs], [1.0] * 5)
var = 66.0 / 4   # sum of (x - 5)^2 = 16 + 9 + 1 + 4 + 36
check("jackknife mean", abs(mean[0] - 5.0) < 1e-12, "%g" % mean[0])
check("jackknife error = standard error of the mean", abs(math.sqrt(cov[0][0]) - math.sqrt(var / 5)) < 1e-12)
# sign-weighted: bins of O*s and s; the estimate is sum(O*s) / sum(s)
mean, _ = g.jackknife([[2.0], [-1.0], [3.0]], [1.0, -0.5, 1.0])
check("jackknife ratio with sign", abs(mean[0] - 4.0 / 1.5) < 1e-12)

# comparison of two measurements: same means -> T2 = 0, p = 1; a shift of 5 sigma in one quantity fails
a = {"names": ["E", "n"], "mean": [1.0, 0.5], "cov": [[0.01, 0.0], [0.0, 0.0004]], "nbins": 40}
c = g.compare_means(a, dict(a))
check("compare: equal means pass", c["passed"] and abs(c["p"] - 1.0) < 1e-12, "p=%g" % c["p"])
b = dict(a, mean=[1.0 + 5 * math.sqrt(0.02), 0.5])
c = g.compare_means(a, b)
check("compare: 5 sigma shift fails", not c["passed"], "p=%g z=%s" % (c["p"], c["z"]))
b = dict(a, mean=[1.0 + 1 * math.sqrt(0.02), 0.5])
check("compare: 1 sigma shift passes", g.compare_means(a, b)["passed"])
# a quantity without variance in both runs (exact) must agree to round-off, else it fails
a0 = {"names": ["E", "n"], "mean": [1.0, 0.5], "cov": [[0.01, 0.0], [0.0, 0.0]], "nbins": 40}
check("compare: exact quantity equal passes", g.compare_means(a0, dict(a0))["passed"])
check("compare: exact quantity off fails", not g.compare_means(a0, dict(a0, mean=[1.0, 0.5 + 1e-6]))["passed"])

# two quantities that are the same number up to a factor (density and spin correlation of an SU(2) model): the second
# is dropped from T2, the comparison still sees a shift of the first; a singular covariance never passes by default
a2 = {"names": ["E", "n", "s"], "mean": [1.0, 0.5, 1.0], "cov": [[0.01, 0, 0], [0, 0.0004, 0.0008], [0, 0.0008, 0.0016]],
      "nbins": 20}
c = g.compare_means(a2, dict(a2))
check("compare: dependent quantity dropped", c["passed"] and c["dof"] == 2, str(c["z"]))
c = g.compare_means(a2, dict(a2, mean=[1.0, 0.5 + 5 * 0.0283, 1.0 + 10 * 0.0283]))
check("compare: shift in a dependent pair fails", not c["passed"], "p=%g" % c["p"])

# ctest output: both summary forms of ctest (all passed / some failed)
log_ok = """  1/2 Test   #1: exact-enum-vs-qmc ................   Passed    0.31 sec
  2/2 Test   #2: gpu-obs-eq ..........................***Failed    1.20 sec

100% tests passed out of 2
"""
st, summ = g.parse_ctest(log_ok)
check("ctest: statuses", st == {"exact-enum-vs-qmc": "Passed", "gpu-obs-eq": "Failed"}, str(st))
check("ctest: summary 'out of'", summ is not None and summ[1:] == (0, 2), str(summ))
st, summ = g.parse_ctest("50% tests passed, 1 tests failed out of 2\n")
check("ctest: summary with failures", summ is not None and summ[1:] == (1, 2), str(summ))

# a failure whose reason wraps onto the next line (ctest output of ifx, 54-fuzz-baseline), and the FAILED list
log_wrap = """133/173 Test #133: cgr-phase-e2e .................................   Passed    3.20 sec
134/173 Test #134: 54-fuzz-baseline ..............................***Failed  Required regular expression not found. Regex=[FAILED: 0
] 10.61 sec
135/173 Test #135: 55-fuzz .......................................   Passed    1.00 sec

99% tests passed, 1 tests failed out of 173

The following tests FAILED:
\t134 - 54-fuzz-baseline (Failed)
"""
st, summ = g.parse_ctest(log_wrap)
check("ctest: wrapped failure line", st.get("54-fuzz-baseline") == "Failed" and st.get("55-fuzz") == "Passed", str(st))
st, _ = g.parse_ctest("  1/1 Test   #1: gpu-a .......   Passed    0.31 sec\nThe following tests FAILED:\n\t  1 - gpu-a (Timeout)\n")
check("ctest: FAILED list wins over a Passed status", st.get("gpu-a") == "Failed", str(st))

# yaml subset of test_specs.yaml: anchors, aliases, merge keys, lists of mappings
text = """t1:
  envs: &e
    A: {x: 1}
  ham_name: "Hubbard"
  ed_energy: -1.5
  sim_dicts:
    - &p1
      L1: 4
      Checkerboard: false
      dtau: 0.05
    - <<: *p1
      dtau: 0.1
t2:
  envs: *e
  sim_dicts:
    - <<: *p1
      Projector: true
"""
y = g.read_yaml(text)
check("yaml: scalars", y["t1"]["ham_name"] == "Hubbard" and y["t1"]["ed_energy"] == -1.5)
check("yaml: merge key", y["t1"]["sim_dicts"][1] == {"L1": 4, "Checkerboard": False, "dtau": 0.1}, str(y["t1"]["sim_dicts"][1]))
check("yaml: alias across tests", y["t2"]["sim_dicts"][0]["Projector"] is True and y["t2"]["sim_dicts"][0]["L1"] == 4)
check("yaml: flow mapping", y["t1"]["envs"] == {"A": {"x": 1}}, str(y["t1"]["envs"]))

# report: the decision. A complete set of passing results with every planted defect seen failing is green; one missing,
# one failed, a second commit or a planted defect that passed makes it red.
def good(kind, label, n):
    r = {"check": kind, "label": label, "commit": "abc", "gate_sha": g.gate_sha(), "planted": None, "passed": True,
         "summary": "", "seconds": 1.0, "machine": "m", "id": "%s-%03d" % (kind, n), "date": "2026-12-08 10:00:%02d" % (n % 60)}
    if kind in ("build", "ctest"):
        r["options"] = {"cmake_args": "", "ctest_args": ""}
    if kind == "ctest":
        r["total"] = r["listed"] = g.CTEST_MIN[label]
    if kind in ("coverage", "stats", "ed"):
        r["device"] = True
    if kind == "stats":
        lab, model = label.split("/")
        v = lab.rsplit("-", 1)[-1]
        r.update(params=g.nominal_params(model), options=dict(g.REGISTERED["stats"]),
                 gpu_run={"label": lab, "ranks": 2 if v == "mpi" else 1, "info_ranks": 2 if v == "mpi" else 1,
                          "defines": {"stab3": ["STAB3"], "log": ["LOG"]}.get(v, [])},
                 cpu_run={"label": "gnu-cpu", "ranks": 1, "info_ranks": 1, "defines": []})
    if kind == "ed":
        r.update(options=dict(g.REGISTERED["ed"]), ranks=1, info_ranks=1, defines=[])
    return r


def results():
    out = [good(kind, label, n) for n, (kind, label) in enumerate(g.required())]
    for kind, plant in g.REQUIRED_PLANTS:
        out.append({"check": kind, "label": "x", "commit": "abc", "gate_sha": g.gate_sha(), "planted": plant,
                    "passed": False, "summary": "", "seconds": 1.0, "machine": "m"})
    return out


def find(rs, kind, label):
    return next(r for r in rs if r["check"] == kind and r["label"] == label and not r.get("planted"))


ok, lines = g.decide(results())
check("report: complete set is green", ok, "\n".join(l for l in lines if "MISSING" in l or "FAIL" in l)[:300])
r = results()[1:]
check("report: a missing required result is red", not g.decide(r)[0])
r = results()
r[0]["passed"] = False
check("report: a failed check is red", not g.decide(r)[0])
r = results()
r[2]["commit"] = "def"
check("report: two commits are red", not g.decide(r)[0])
r = results()
r[-1]["passed"] = True
check("report: a planted defect that passed is red", not g.decide(r)[0])
r = results()
r[-1]["gate_sha"] = "other"
check("report: planted evidence of another gate version is red", not g.decide(r)[0])

# review of PR 78, item 3: a rerun does not turn red into green; a logged investigation of the failed attempt does,
# and every attempt is listed
r = results()
failed = dict(find(r, "stats", "a30/LRC"), passed=False, id="stats-a30_LRC-first", date="2026-12-08 09:00:00")
r.append(failed)
ok, lines = g.decide(r)
check("report: failed attempt + passing rerun is red", not ok)
check("report: every attempt listed", "stats-a30_LRC-first" in "\n".join(lines) and
      find(r, "stats", "a30/LRC")["id"] in "\n".join(lines))
r.append({"kind": "investigation", "check": "stats", "label": "a30/LRC", "attempt": "stats-a30_LRC-first",
          "note": "3 replicas p 0.6 0.4 0.5"})
ok, lines = g.decide(r)
check("report: investigated failed attempt + passing rerun is green", ok)
check("report: investigation note listed", "3 replicas p 0.6 0.4 0.5" in "\n".join(lines))
r = results()
r.remove(find(r, "stats", "a30/LRC"))
r += [failed, {"kind": "investigation", "check": "stats", "label": "a30/LRC", "attempt": "stats-a30_LRC-first",
               "note": "x"}]
check("report: investigated failure without a passing attempt is red", not g.decide(r)[0])


class Args:
    def __init__(self, **kw):
        self.__dict__.update(kw)


with tempfile.TemporaryDirectory() as d:
    a = Args(results=d, plant=None)
    g.write_result(a, "clean", "branch", "abc", False, "first", [], 1.0)
    g.write_result(a, "clean", "branch", "abc", True, "second", [], 1.0)
    rs = g.load_results([d])
    check("results: a second attempt is a new file, nothing overwritten", len(rs) == 2 and len({x["id"] for x in rs}) == 2)
    g.part_investigate(Args(results=d, attempt=[x for x in rs if not x["passed"]][0]["id"], note="found it"))
    check("results: investigation written and read", any(x.get("kind") == "investigation" for x in g.load_results([d])))

# item 4: options that cut statistics or skip tests are refused
for kind, label, change, what in (
        ("ctest", "intel-cpu", {"options": {"cmake_args": "", "ctest_args": "-E 54-fuzz"}}, "ctest -E"),
        ("build", "a30", {"options": {"cmake_args": "-DX=1", "ctest_args": ""}}, "cmake args"),
        ("ctest", "a30", {"total": 266}, "ctest ran fewer than listed"),
        ("ctest", "a30", {"total": 200, "listed": 200}, "ctest below the expected count"),
        ("stats", "a30/LRC", {"options": dict(g.REGISTERED["stats"], nbin=10)}, "measure --nbin"),
        ("stats", "a30/LRC", {"options": dict(g.REGISTERED["stats"], skip=0)}, "measure --skip"),
        ("stats", "a30/LRC", {"options": dict(g.REGISTERED["stats"], cpu_rebin=1)}, "CPU --rebin"),
        ("stats", "a30/LRC", {"params": dict(g.nominal_params("LRC"), NBin="20")}, "other parameters"),
        ("ed", "a30", {"options": dict(g.REGISTERED["ed"], nbin_scale=0.125)}, "ed --nbin-scale"),
        ("ed", "a30", {"options": dict(g.REGISTERED["ed"], only="t1")}, "ed --only"),
        ("ed", "a30", {"options": dict(g.REGISTERED["ed"], allow_host=True), "device": False}, "ed --allow-host"),
        ("ed", "a30", {"options": None}, "options not recorded")):
    r = results()
    find(r, kind, label).update(change)
    check("report: refused: %s" % what, not g.decide(r)[0])

# item 5: the binary and the label. A run that does not fit its label is refused (non-MPI binary under an mpi label)
check("ranks: launcher", (g.ranks_of(""), g.ranks_of("mpirun -n 2"), g.ranks_of("mpiexec -np 8 wrap.sh"),
                          g.ranks_of("srun")) == (1, 2, 8, None))
info_mpi = " Number of mpi-processes :             2\n"
check("info: MPI processes and defines", g.run_facts(info_mpi + " STAB3 is defined \n") ==
      {"info_ranks": 2, "defines": ["STAB3"]} and g.run_facts("")["info_ranks"] == 1)
check("variant: MPI binary under an mpi label fits", not g.variant_problems("a30-mpi", 2, g.run_facts(info_mpi)))
check("variant: noMPI binary under an mpi label does not", g.variant_problems("a30-mpi", 2, g.run_facts("")))
check("variant: mpi label with one process does not", g.variant_problems("a30-mpi", 1, g.run_facts("")))
check("variant: stab3 label needs STAB3", g.variant_problems("a30-stab3", 1, g.run_facts(""))
      and not g.variant_problems("a30-stab3", 1, g.run_facts(" STAB3 is defined\n")))
check("variant: plain label with LOG does not fit", g.variant_problems("a30", 1, g.run_facts(" LOG is defined\n")))
r = results()
find(r, "stats", "a30-mpi/Hubbard")["gpu_run"]["info_ranks"] = 1
check("report: refused: stats of a noMPI binary under the mpi label", not g.decide(r)[0])
r = results()
find(r, "ed", "max1550").update(ranks=8, info_ranks=1)
check("report: refused: ed with 8 launched, 1 in info", not g.decide(r)[0])
check("configure: fits label", not g.config_misfit("a30-mpi", "PGI MPI GPU=nvidia") and
      not g.config_misfit("a30", "PGI noMPI GPU=nvidia"))
check("configure: noMPI line under the mpi label", g.config_misfit("a30-mpi", "PGI noMPI GPU=nvidia") == ["MPI"])
check("configure: STAB3 line under the plain label", g.config_misfit("a30", "PGI noMPI STAB3") == ["STAB3"])
with tempfile.TemporaryDirectory() as d:
    for sub, label, commit, plant in (("build-a30", "a30", "abc", None), ("build-old", "a30", "old", None),
                                      ("build-a30-planted-device-update", "a30", "abc", "device-update"),
                                      ("loose", None, None, None)):
        os.makedirs(os.path.join(d, sub, "Prog"))
        if label:
            json.dump({"label": label, "commit": commit, "plant": plant}, open(os.path.join(d, sub, "GATE_BUILD.json"), "w"))
    os.makedirs(os.path.join(d, "src"))
    open(os.path.join(d, "src", "GATE_COMMIT"), "w").write("abc\n")

    def exe_ok(sub, label, plant=None):
        try:
            g.exe_build(Args(exe=os.path.join(d, sub, "Prog", "ALF.out"), src=os.path.join(d, "src"), label=label,
                             plant=plant))
            return True
        except SystemExit:
            return False
    check("binary: build of the label and commit accepted", exe_ok("build-a30", "a30"))
    check("binary: other label refused", not exe_ok("build-a30", "a30-mpi"))
    check("binary: other commit refused", not exe_ok("build-old", "a30"))
    check("binary: not made by the build part refused", not exe_ok("loose", "a30"))
    check("binary: planted build in a nominal run refused", not exe_ok("build-a30-planted-device-update", "a30"))
    check("binary: planted build in its plant accepted", exe_ok("build-a30-planted-device-update", "a30", "device-update"))

# items 1 and 2: NaN / Inf never pass; a token that is not a number fails, and so does a wrong number of bins
nan, inf = float("nan"), float("inf")
a = {"names": ["E", "n"], "mean": [1.0, 0.5], "cov": [[0.01, 0.0], [0.0, 0.0004]], "nbins": 40}
check("compare: NaN mean fails", not g.compare_means(a, dict(a, mean=[nan, 0.5]))["passed"])
check("compare: NaN covariance fails", not g.compare_means(a, dict(a, cov=[[nan, 0.0], [0.0, 0.0004]]))["passed"])
check("compare: Inf covariance fails", not g.compare_means(a, dict(a, cov=[[inf, 0.0], [0.0, 0.0004]]))["passed"])
check("compare: finite equal means still pass", g.compare_means(a, dict(a))["passed"])
SCAL = "         2 (-0.11284068486088575E+002, 0.00000000000000000E+000)  0.10000000000000000E+001\n"


def bad_data(f, *args):
    try:
        f(*args)
        return False
    except g.BadData:
        return True


with tempfile.TemporaryDirectory() as d:
    def scal(lines):
        p = os.path.join(d, "Ener_scal")
        open(p, "w").write("".join(lines))
        return p
    check("data: scal file read", len(g.read_scal(scal([SCAL] * 3), 3)) == 3 and
          abs(g.read_scal(scal([SCAL]), 1)[0][0] + 11.284068486088575) < 1e-12)
    for tok, what in (("NaN", "NaN"), ("Infinity", "Infinity"), ("-Infinity", "-Infinity"), ("******************", "stars"),
                      ("0.1-100", "exponent without E")):
        check("data: %s in a bin fails" % what, bad_data(g.read_scal, scal([SCAL, SCAL.replace("-0.11284068486088575E+002", tok)]), 2))
    check("data: NaN sign fails", bad_data(g.read_scal, scal([SCAL.replace("0.10000000000000000E+001", "NaN")]), 1))
    check("data: fewer bins than NBin fails", bad_data(g.read_scal, scal([SCAL] * 3), 4))
    check("data: more bins than NBin fails", bad_data(g.read_scal, scal([SCAL] * 5), 4))
    # lattice files: norb 1, 2 unit cells; eq: sign norb nunit, background, (kx ky value) per cell; tau adds ntau dtau
    def latt_bin(v, tau):
        head = " 1.0 1 2" + (" 2 0.1" if tau else "") + "\n(0.5, 0.0)\n"
        cells = ""
        for kx, ky, x in ((0.0, 0.0, 9.0), (3.14159, 3.14159, v)):
            cells += " %r %r\n" % (kx, ky) + "".join("(%r, 0.0)\n" % y for y in ([x, x + 1] if tau else [x]))
        return head + cells
    def latt(bins, tau=False):
        p = os.path.join(d, "L")
        open(p, "w").write("".join(bins))
        return p
    check("data: eq lattice read at k*", [v for v, _ in g.read_latt(latt([latt_bin(2.0, 0), latt_bin(3.0, 0)]), False, 2)]
          == [2.0, 3.0])
    check("data: tau lattice read at k*, tau = beta/2", [v for v, _ in g.read_latt(latt([latt_bin(2.0, 1)]), True, 1)] == [3.0])
    check("data: NaN in a lattice bin fails", bad_data(g.read_latt, latt([latt_bin(2.0, 0), latt_bin(2.0, 0).replace("(2.0,", "(NaN,")]), False, 2))
    check("data: cut lattice file fails", bad_data(g.read_latt, latt([latt_bin(2.0, 0), latt_bin(2.0, 0)[:-12]]), False, 2))
    check("data: lattice bins != NBin fails", bad_data(g.read_latt, latt([latt_bin(2.0, 0)] * 2), False, 3))

    # item 6: the ED error of a run is the binning-analysis error with n_skip / N_rebin of the parameters, not a plain
    # jackknife of raw bins. Bins in runs of 8 equal values (autocorrelation 8): the plain jackknife is too small.
    vals = [((k // 8) % 2) * 2.0 - 1.0 + 0.01 * k for k in range(64)]
    open(os.path.join(d, "parameters"), "w").write("&VAR_QMC\nNBin = 64\n/\n&VAR_errors\nn_skip = 0\nN_rebin = 1\n/\n")
    open(os.path.join(d, "Ener_scal"), "w").write("".join("  2 (%r, 0.0) 1.0\n" % v for v in vals))
    y, e = g.ed_point(d)
    _, cplain = g.jackknife([[v] for v in vals], [1.0] * 64)
    _, cbin, _ = g.binned([[v] for v in vals], [[1.0]] * 64, 1)
    check("ed: error = binned() with the run's n_skip / N_rebin", abs(e - math.sqrt(cbin[0][0])) < 1e-15, "%g" % e)
    check("ed: binned error > plain jackknife of autocorrelated bins", e > 2 * math.sqrt(cplain[0][0]),
          "%g vs %g" % (e, math.sqrt(cplain[0][0])))
    open(os.path.join(d, "parameters"), "w").write("&VAR_QMC\nNBin = 64\n/\n&VAR_errors\nn_skip = 8\nN_rebin = 1\n/\n")
    y8, _ = g.ed_point(d)
    check("ed: n_skip drops the first bins", abs(y8 - sum(vals[8:]) / 56) < 1e-12)
    open(os.path.join(d, "parameters"), "w").write("&VAR_QMC\nNBin = 65\n/\n&VAR_errors\nn_skip = 0\nN_rebin = 1\n/\n")
    check("ed: bins != NBin fails", bad_data(g.ed_point, d))

# results round-trip through the files the parts write
with tempfile.TemporaryDirectory() as d:
    for i, x in enumerate(results()):
        json.dump(x, open(os.path.join(d, "%03d.json" % i), "w"))
    check("report: from result files", g.decide(g.load_results([d]))[0])

print("FAILED: %d" % len(FAILED))
sys.exit(1 if FAILED else 0)
