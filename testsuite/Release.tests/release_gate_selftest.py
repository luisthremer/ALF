#!/usr/bin/env python3
"""Self-test of release_gate.py (ticket luisthremer/ALF#59): the statistics, the spec reader and the report decision.

Expected values come from independent sources: tabulated F distribution quantiles, the textbook standard error of a mean,
the yaml text written by hand. No ALF run; the checks of the gate on whole runs are shown with planted defects (README.md).
Exit status 1 on a failure."""
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import release_gate as g  # noqa: E402

FAILED = []


def check(name, ok, what=""):
    print("%-58s %s %s" % (name, "ok" if ok else "FAIL", what))
    if not ok:
        FAILED.append(name)


def safe(f):
    """f() or False if it raises (a function the gate under test does not have)"""
    try:
        return f()
    except Exception:   # noqa: BLE001
        return False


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
# CX19: only the dropped quantity is wrong; bins that cancel in blocks of rebin have an error all the same
one = {"names": ["n", "s"], "mean": [1.0, 2.0], "cov": [[1.0, 2.0], [2.0, 4.0]], "nbins": 40}
c = g.compare_means(one, dict(one, mean=[1.0, 100.0]))
check("compare: shift of the dropped quantity alone fails", not c["passed"] and c["dof"] == 1, str(c))
check("compare: 1 sigma shift of the dropped quantity passes", g.compare_means(one, dict(one, mean=[1.0, 4.0]))["passed"])
alternating = [[float((-1) ** i), 1.0 + i % 3] for i in range(40)]
_, cov, _ = g.binned(alternating, [[1.0, 1.0]] * 40, 2)
check("binned: alternating bins keep the error of the single bins", abs(cov[0][0] - 1.0 / 39) < 1e-12 and cov[0][1] == 0.0, str(cov))

# NaN / Inf never pass the statistics check; a token that is not a number, or a wrong number of bins, makes a data file
# unreadable (BadData): the gate must not read a NaN bin as 0.0 or drop it (review of PR 78, items 1 and 2)
nan, inf = float("nan"), float("inf")
fa = {"names": ["E", "n"], "mean": [1.0, 0.5], "cov": [[0.01, 0.0], [0.0, 0.0004]], "nbins": 40}
check("compare: NaN mean in one run fails", not g.compare_means(fa, dict(fa, mean=[nan, 0.5]))["passed"])
check("compare: NaN mean in both runs fails", not g.compare_means(dict(fa, mean=[nan, 0.5]), dict(fa, mean=[nan, 0.5]))["passed"])
check("compare: NaN covariance fails", not g.compare_means(fa, dict(fa, cov=[[nan, 0.0], [0.0, 0.0004]]))["passed"])
check("compare: Inf covariance fails", not g.compare_means(fa, dict(fa, cov=[[inf, 0.0], [0.0, 0.0004]]))["passed"])
check("compare: finite equal means still pass", g.compare_means(fa, dict(fa))["passed"])
SCAL = "         2 (-0.11284068486088575E+002, 0.00000000000000000E+000)  0.10000000000000000E+001\n"


def bad_data(f, *args):
    try:
        f(*args)
        return False
    except g.BadData:
        return True


with tempfile.TemporaryDirectory() as td:
    def scal(lines):
        p = os.path.join(td, "Ener_scal")
        open(p, "w").write("".join(lines))
        return p
    check("data: scal file read", len(g.read_scal(scal([SCAL] * 3), 3)) == 3 and
          abs(g.read_scal(scal([SCAL]), 1)[0][0] + 11.284068486088575) < 1e-12)
    for tok, what in (("NaN", "NaN"), ("Infinity", "Infinity"), ("-Infinity", "-Infinity"), ("******************", "stars"),
                      ("0.1-100", "exponent without E")):
        check("data: %s in a bin fails" % what,
              bad_data(g.read_scal, scal([SCAL, SCAL.replace("-0.11284068486088575E+002", tok)]), 2))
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

    def latt(bins):
        p = os.path.join(td, "L")
        open(p, "w").write("".join(bins))
        return p
    check("data: eq lattice read at k*", [v for v, _ in g.read_latt(latt([latt_bin(2.0, 0), latt_bin(3.0, 0)]), False, 2)]
          == [2.0, 3.0])
    check("data: tau lattice read at k*, tau = beta/2", [v for v, _ in g.read_latt(latt([latt_bin(2.0, 1)]), True, 1)] == [3.0])
    check("data: NaN in a lattice bin fails",
          bad_data(g.read_latt, latt([latt_bin(2.0, 0), latt_bin(2.0, 0).replace("(2.0,", "(NaN,")]), False, 2))
    check("data: cut lattice file fails", bad_data(g.read_latt, latt([latt_bin(2.0, 0), latt_bin(2.0, 0)[:-12]]), False, 2))
    check("data: lattice bins != NBin fails", bad_data(g.read_latt, latt([latt_bin(2.0, 0)] * 2), False, 3))

    # compare with a readable GPU run and an unreadable CPU run (BadData recorded by measure): a failed stats result
    # with the reason, not a KeyError without a result file (review of PR 193)
    run = {"label": "a30", "model": "Hubbard", "commit": "abc", "planted": None, "rc": 0, "backend": "Backend CUDA",
           "params": {"NBin": "44"}, "fresh": True, "start_seeds_sha": "s0", "seconds": 1.0, "machine": "m"}
    json.dump(dict(run, device=True, cpu=False, seeds_sha="s1", names=["E"], mean=[1.0], cov=[[0.01]], nbins=40),
              open(os.path.join(td, "g.json.m"), "w"))
    json.dump(dict(run, label="gnu-cpu-a30", device=False, cpu=True, seeds_sha="s2", error=["Ener_scal: not a finite "
                                                                                            "number: 'NaN'"]),
              open(os.path.join(td, "c.json.m"), "w"))
    try:
        r = g.part_compare(g.argparse.Namespace(gpu=os.path.join(td, "g.json.m"), cpu=os.path.join(td, "c.json.m"),
                                                plant=None, results=os.path.join(td, "res")))
        why = "" if r["passed"] is False and "not readable" in r["summary"] else str(r)[:200]
    except Exception as e:   # noqa: BLE001
        why = "%s: %s" % (type(e).__name__, e)
    check("compare: unreadable CPU data gives a failed result", not why, why)


# review of PR 78, item 6: the ED error of a run is the binning-analysis error with n_skip / N_rebin of the run's
# &VAR_errors, not a plain jackknife of the raw bins. Bins in runs of 8 equal values (autocorrelation 8): the plain
# jackknife is too small
with tempfile.TemporaryDirectory() as td:
    vals = [((k // 8) % 2) * 2.0 - 1.0 + 0.01 * k for k in range(64)]

    def ed_run(nbin, skip, nreb, errors=True, bins=vals):
        open(os.path.join(td, "parameters"), "w").write("&VAR_QMC\nNBin = %d\n/\n" % nbin + (
            "&VAR_errors\nn_skip = %d\nN_rebin = %d\n/\n" % (skip, nreb) if errors else ""))
        open(os.path.join(td, "Ener_scal"), "w").write("".join("  2 (%r, 0.0) 1.0\n" % v for v in bins))
        return safe(lambda: g.ed_point(td))

    y, e = ed_run(64, 0, 1) or (None, 0.0)
    _, cplain = g.jackknife([[v] for v in vals], [1.0] * 64)
    _, cbin, _ = g.binned([[v] for v in vals], [[1.0]] * 64, 1)
    check("ed: error = binned() with the run's n_skip / N_rebin", abs(e - math.sqrt(cbin[0][0])) < 1e-15, "%g" % e)
    check("ed: binned error > 2 x plain jackknife of autocorrelated bins", e > 2 * math.sqrt(cplain[0][0]),
          "%g vs %g" % (e, math.sqrt(cplain[0][0])))
    y8 = (ed_run(64, 8, 1) or (None,))[0]
    check("ed: n_skip drops the first bins", y8 is not None and abs(y8 - sum(vals[8:]) / 56) < 1e-12, str(y8))
    # runs of 16 equal values: blocks of 16 (4 blocks, beyond the block sizes binned() tries itself) see more of it
    v16 = [((k // 16) % 2) * 2.0 - 1.0 for k in range(64)]
    e1, e16 = [(ed_run(64, 0, k, bins=v16) or (0, 0.0))[1] for k in (1, 16)]
    _, c16, _ = g.binned([[v] for v in v16], [[1.0]] * 64, 16)
    check("ed: N_rebin is the block size", abs(e16 - math.sqrt(c16[0][0])) < 1e-15 and e16 > e1 * 1.2,
          "%g (N_rebin 1: %g)" % (e16, e1))

    def ed_bad(*args, **kw):
        ed_run(*args, **kw)
        return bad_data(g.ed_point, td) if hasattr(g, "ed_point") else False
    check("ed: bins != NBin fails", ed_bad(65, 0, 1))
    check("ed: parameters without &VAR_errors fail", ed_bad(64, 0, 1, errors=False))
    check("ed: n_skip leaving fewer than 2 blocks fails", ed_bad(64, 63, 1))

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
# the three ways ctest prints a test that did not run (ctest 3.x/4.x output)
st, _ = g.parse_ctest("1/3 Test #1: a ....***Skipped   0.01 sec\n2/3 Test #2: b ....***Not Run (Disabled)   0.00 sec\n"
                      "3/3 Test #3: c ....***Not Run   0.00 sec\n")
check("ctest: skipped, disabled and not run statuses", st == {"a": "Skipped", "b": "Not Run", "c": "Not Run"}, str(st))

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
# the pre-registered options and parameters as the README states them (literal here, so that this file also runs on a
# gate without them and each case below shows its own failure there)
REG = {"build": {"cmake_args": "", "ctest_args": ""}, "ctest": {"cmake_args": "", "ctest_args": ""},
       "stats": {"skip": 4, "rebin": 4, "nbin": 0, "cpu_skip": 4, "cpu_rebin": 4, "cpu_nbin": 0},
       "ed": {"nbin_scale": 1.0, "only": "", "allow_host": False, "scope": "device"}}


def nominal(model):
    p = dict(g.STATS_PARAMS, **g.MODEL_EDITS[model])
    p.update(g.STATS_EDITS.get(model, {}))
    return p


def built(label):
    """GATE_BUILD.json of the build part for a label (configure line with the variant's word)"""
    v = label.rsplit("-", 1)[-1] if "-" in label and not label.startswith(("gnu-cpu", "intel-cpu")) else ""
    machine, gpu = ("PGI", " GPU=nvidia") if label.startswith("a30") else ("IntelLLVM", " GPU=intel")
    return {"label": label, "commit": "abc", "plant": None, "config": "%s %s%s%s" % (
        machine, "MPI" if v == "mpi" else "noMPI", {"stab3": " STAB3", "log": " LOG"}.get(v, ""), gpu)
        if not label.startswith(("gnu-cpu", "intel-cpu")) else "GNU noMPI" if label.startswith("gnu") else "Intel noMPI"}


def launched(label):
    """the run facts of a run that fits its label: processes started and in info, STAB3/LOG defines"""
    v = label.rsplit("-", 1)[-1]
    n = 2 if v == "mpi" else 1
    return {"label": label, "build": built(label), "ranks": n, "info_ranks": n,
            "backend": {"a30": "Backend CUDA", "max": "Backend ONEMKL"}.get(label[:3], ""),
            "defines": {"stab3": ["STAB3"], "log": ["LOG"]}.get(v, [])}


def results():
    out = []
    for kind, label in g.required():
        out.append({"check": kind, "label": label, "commit": "abc", "gate_sha": g.gate_sha(), "planted": None,
                    "passed": True, "ran": True, "summary": "", "seconds": 1.0, "machine": "m", "device": kind == "ed"})
        if kind == "stats":   # one CPU reference per GPU (its seeds), shared by the variants of that GPU
            out[-1]["cpu_seeds"] = "cpu-of-" + label.split("/")[0].split("-")[0]
            out[-1].update(device=True, params=nominal(label.split("/")[1]), gpu_run=launched(label.split("/")[0]),
                           cpu_run=dict(launched("gnu-cpu"), label="gnu-cpu-" + label.split("-")[0].split("/")[0]))
        if kind in ("coverage", "ed"):
            out[-1].update({k: v for k, v in launched(label).items() if k != "label"}, device=True)
        if kind in REG:
            out[-1]["options"] = dict(REG[kind])
        if kind in ("build", "ctest"):
            out[-1]["config"] = built(label)["config"]
        if kind == "ctest":
            out[-1].update(total=400, listed=400)
    for kind, plant in g.REQUIRED_PLANTS:
        out.append({"check": kind, "label": "x", "commit": "abc", "gate_sha": g.gate_sha(), "planted": plant,
                    "passed": False, "ran": True, "summary": "", "seconds": 1.0, "machine": "m"})
    return out


ok, lines = g.decide(results())
check("report: complete set is green", ok, "\n".join(l for l in lines if "MISSING" in l or "FAIL" in l)[:300])
r = results()[1:]
check("report: a missing required result is red", not g.decide(r)[0])
r = [dict(x, device=False) if x["check"] == "ed" else x for x in results()]   # ed --allow-host on a host build (#90)
check("report: an ed result without device backend is red", not g.decide(r)[0])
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
r = results()
r[-1]["ran"] = False   # e.g. the planted ctest defect whose build failed: the check never ran, so it was not seen failing
ok, lines = g.decide(r)
check("report: a planted defect whose check did not run is no evidence", not ok
      and any(g.REQUIRED_PLANTS[-1][1] in l and "NO (check did not run)" in l for l in lines), str(lines[-3:])[:300])
r = results()
r[0].update(passed=False, ran=False)
ok, lines = g.decide(r)
check("report: a required check that did not run is shown as SKIPPED, red", not ok
      and any(l.startswith("| %s | %s | SKIPPED" % (r[0]["check"], r[0]["label"])) for l in lines), str(lines[:8])[:300])

# KNOWN_ISSUES RG7 (ticket #96): one CPU reference per GPU. Two GPUs compared with the same CPU measurement (the same
# seeds) are not independent checks: red, and the report names the shared reference.
r = results()
for x in r:
    if x["check"] == "stats" and x["label"] == "a30/LRC":
        x["cpu_seeds"] = "cpu-of-max1550"
ok, lines = g.decide(r)
check("report: a CPU reference shared by two GPUs is red (RG7)", not ok and any(
    l.startswith("| stats | a30/LRC | FAIL") and "max1550" in l for l in lines), str([l for l in lines if "LRC" in l])[:300])
r = [dict(x, cpu_seeds=None) if x["label"] == "max1550/tV" else x for x in results()]
check("report: a stats result without its CPU reference is red", not g.decide(r)[0])



def find(rs, kind, label):
    return next(r for r in rs if r["check"] == kind and r["label"] == label and not r.get("planted"))



# review of PR 78, item 3: every result is an attempt. A failed attempt followed by a passing rerun is red; a logged
# investigation of the failed attempt makes it green; investigated failures without a passing attempt stay red; every
# attempt and every note is listed. A check that did not run (SKIPPED, ticket #87) is an attempt like a failed one.
def before(rs, first, kind, label):
    """rs with the attempt first put before the result of (kind, label): a rerun is the later file"""
    i = rs.index(find(rs, kind, label))
    return rs[:i] + [first] + rs[i:]


def decided(rs):
    """(green, lines) or (None, []) if the gate under test cannot read the results"""
    return safe(lambda: g.decide(rs)) or (None, [])


r = results()
failed = dict(find(r, "stats", "a30/LRC"), passed=False, id="stats-a30_LRC-first", date="2026-12-08 09:00:00")
find(r, "stats", "a30/LRC").update(id="stats-a30_LRC-second", date="2026-12-08 10:00:00")
r = before(r, failed, "stats", "a30/LRC")
ok, lines = decided(r)
check("report: failed attempt + passing rerun is red", ok is False, str([l for l in lines if "a30/LRC" in l][:1])[:200])
check("report: every attempt listed", "stats-a30_LRC-first" in "\n".join(lines) and
      "stats-a30_LRC-second" in "\n".join(lines))
note = {"kind": "investigation", "check": "stats", "label": "a30/LRC", "attempt": "stats-a30_LRC-first",
        "note": "3 replicas p 0.6 0.4 0.5"}
ok, lines = decided(r + [note])
check("report: investigated failed attempt + passing rerun is green", ok is True,
      str([l for l in lines if "FAIL" in l or "MISSING" in l][:2])[:300])
check("report: investigation note listed", "3 replicas p 0.6 0.4 0.5" in "\n".join(lines))
r = [x for x in results() if not (x["check"] == "stats" and x["label"] == "a30/LRC")] + [failed, note]
check("report: investigated failure without a passing attempt is red", decided(r)[0] is False)
r = results()
r = before(r, dict(find(r, "ctest", "a30"), passed=False, ran=False, id="ctest-a30-skipped", date="2026-12-08 09:00:00"),
           "ctest", "a30")
check("report: a skipped attempt + passing rerun is red", decided(r)[0] is False)
r.append({"kind": "investigation", "check": "ctest", "label": "a30", "attempt": "ctest-a30-skipped",
          "note": "no build: disk full on the node"})
check("report: an investigated skipped attempt + passing rerun is green", decided(r)[0] is True)

class Args:
    def __init__(self, **kw):
        self.__dict__.update(kw)


# clean check in a git tree (PR #116 nit): file names come from `git ls-files -z`; a name with a space was split in
# two and its content never read, a name git quotes (non-ASCII) was never found
with tempfile.TemporaryDirectory() as tree, tempfile.TemporaryDirectory() as d:
    for rel, text in (("notes/a b.md", "see SendMessage\n"), ("n\u00e4he.md", "ListAgents\n"), ("ok.md", "fine\n")):
        os.makedirs(os.path.dirname(os.path.join(tree, rel)) or tree, exist_ok=True)
        open(os.path.join(tree, rel), "w", encoding="utf-8").write(text)
    gi = ["git", "-C", tree, "-c", "user.name=t", "-c", "user.email=t@t", "-c", "commit.gpgsign=false"]
    subprocess.run(["git", "init", "-q", tree], check=True)
    subprocess.run(gi + ["add", "-A"], check=True)
    subprocess.run(gi + ["commit", "-q", "-m", "x"], check=True)
    safe(lambda: g.part_clean(Args(tree=tree, results=d, label="branch", plant=None)))
    rc = (g.load_results([d]) or [{}])[0]
    found = " ".join(rc.get("details") or [])   # details: the files found
    check("clean: a file name with a space is read (git ls-files -z)", rc.get("passed") is False and
          "notes/a b.md (SendMessage)" in found, found[-160:])
    check("clean: a non-ASCII file name is read", "n\u00e4he.md (ListAgents)" in found, found[-160:])

with tempfile.TemporaryDirectory() as d:
    a = Args(results=d, plant=None)
    g.write_result(a, "clean", "branch", "abc", False, "first", [], 1.0)
    first = open(os.path.join(d, "clean-branch.json")).read() if os.path.exists(os.path.join(d, "clean-branch.json")) else ""
    g.write_result(a, "clean", "branch", "abc", True, "second", [], 1.0)
    rs = g.load_results([d])
    check("results: a second attempt is a new file, nothing overwritten", len(rs) == 2 and
          len({x.get("id") for x in rs}) == 2 and None not in {x.get("id") for x in rs} and
          open(os.path.join(d, "clean-branch.json")).read() == first, str([(x.get("id"), x["summary"]) for x in rs]))
    # the whole report from files: the failed clean attempt keeps it red until its investigation is logged (command line)
    for i, x in enumerate(results()):
        if x["check"] != "clean" or x.get("planted"):
            json.dump(x, open(os.path.join(d, "%03d.json" % i), "w"))
    check("report from files: failed attempt + rerun is red", decided(g.load_results([d]))[0] is False)
    gate = os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py")
    fid = next((x.get("id") for x in rs if x["passed"] is False), None) or "none"   # none: the gate overwrote it
    p1 = subprocess.run([sys.executable, gate, "investigate", "--results", d, "--attempt", "no-such-attempt", "--note", "x"],
                        capture_output=True, text=True)
    p2 = subprocess.run([sys.executable, gate, "investigate", "--results", d, "--attempt", fid, "--note", " "],
                        capture_output=True, text=True)
    check("investigate: unknown attempt or empty note refused", p1.returncode != 0 and p2.returncode != 0 and
          "no attempt no-such-attempt" in p1.stderr and "the note says" in p2.stderr and
          not [x for x in g.load_results([d]) if x.get("kind") == "investigation"], (p1.stderr + p2.stderr)[-200:])
    p3 = subprocess.run([sys.executable, gate, "investigate", "--results", d, "--attempt", fid, "--note",
                         "the branch had a ledger file; removed in the commit under test"], capture_output=True, text=True)
    ok, lines = decided(g.load_results([d]))
    check("investigate: logged from the command line, report green", p3.returncode == 0 and ok,
          (p3.stderr[-200:] + str([l for l in lines if "clean" in l])[:200]))
# review of PR 78, item 4: options that cut statistics or skip tests, a ctest with fewer tests than it lists or than its
# build has, and other parameters are refused: the result may say passed, the report is red and names the reason
for kind, label, change, what in (
        ("ctest", "intel-cpu", {"options": {"cmake_args": "", "ctest_args": "-E 54-fuzz"}}, "ctest -E"),
        ("build", "a30", {"options": {"cmake_args": "-DX=1", "ctest_args": ""}}, "cmake args"),
        ("ctest", "a30", {"total": 399}, "ctest ran fewer than listed"),
        ("ctest", "a30", {"total": 200, "listed": 200}, "ctest below the count of its build"),
        ("ctest", "gnu-cpu", {"total": None, "listed": None}, "ctest counts not recorded"),
        ("stats", "a30/LRC", {"options": dict(REG["stats"], nbin=10)}, "measure --nbin"),
        ("stats", "a30/LRC", {"options": dict(REG["stats"], skip=0)}, "measure --skip"),
        ("stats", "a30/LRC", {"options": dict(REG["stats"], cpu_rebin=1)}, "CPU --rebin"),
        ("stats", "a30/LRC", {"params": dict(nominal("LRC"), NBin="20")}, "other parameters"),
        ("ed", "a30", {"options": dict(REG["ed"], nbin_scale=0.125)}, "ed --nbin-scale"),
        ("ed", "a30", {"options": dict(REG["ed"], only="t1")}, "ed --only"),
        ("ed", "a30", {"options": dict(REG["ed"], scope="cpu")}, "ed --scope cpu"),
        ("ed", "max1550", {"options": None}, "options not recorded")):
    r = results()
    find(r, kind, label).update(change)
    ok, lines = g.decide(r)
    check("report: refused: %s" % what, not ok and any(l.startswith("| %s | %s | FAIL (refused" % (kind, label))
                                                       for l in lines), str([l for l in lines if label in l][:2])[:300])


# review of PR 78, item 5: the binary is the claimed build and the run fits its label. The launcher's processes (-n /
# -np) against "Number of mpi-processes" in info; STAB3 / LOG defines against the label; the machine gate's own labels
# (compiler-mode-stab-gpu) are not release labels and are not checked against a label
info_mpi = " Number of mpi-processes :             2\n"
check("ranks: launcher", safe(lambda: (g.ranks_of(""), g.ranks_of("mpirun -n 2"), g.ranks_of("mpiexec -np 8 wrap.sh"),
                                       g.ranks_of("srun")) == (1, 2, 8, None)))
check("info: MPI processes and defines", safe(lambda: g.run_facts(info_mpi + " STAB3 is defined \n") ==
                                              {"info_ranks": 2, "defines": ["STAB3"]} and g.run_facts("")["info_ranks"] == 1))
check("variant: MPI binary under an mpi label fits", safe(lambda: g.variant_problems("a30-mpi", 2, g.run_facts(info_mpi))
                                                          == []))
check("variant: noMPI binary under an mpi label does not", safe(lambda: g.variant_problems("a30-mpi", 2, g.run_facts(""))))
check("variant: mpi label with one process does not", safe(lambda: g.variant_problems("a30-mpi", 1, g.run_facts(""))))
check("variant: stab3 label needs STAB3", safe(lambda: g.variant_problems("a30-stab3", 1, g.run_facts("")) and
                                           not g.variant_problems("a30-stab3", 1, g.run_facts(" STAB3 is defined\n"))))
check("variant: plain label with LOG does not fit", safe(lambda: g.variant_problems("a30/Hubbard", 1,
                                                                                    g.run_facts(" LOG is defined\n"))))
check("variant: machine gate label not checked against a label", safe(lambda: g.variant_problems(
    "gnu-mpi-stab3-gpunvidia", 1, g.run_facts(" STAB3 is defined\n")) == [] and g.config_misfit(
    "gnu-nompi-stab3-gpuhost-stabref", "GNU noMPI NO-INTERACTIVE GPU=host") == []))
check("configure: fits label", safe(lambda: g.config_misfit("a30-mpi", "PGI MPI GPU=nvidia") == [] and
                                    g.config_misfit("a30", "PGI noMPI GPU=nvidia") == []))
check("configure: noMPI line under the mpi label", safe(lambda: g.config_misfit("a30-mpi", "PGI noMPI GPU=nvidia") == ["MPI"]))
check("configure: STAB3 line under the plain label", safe(lambda: g.config_misfit("a30", "PGI noMPI STAB3 GPU=nvidia") == ["STAB3"]))
# the required exact tests are those that the CMake files register: a name that is not in the list would not be missed (CX20)
exact_dirs = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", x, "CMakeLists.txt") for x in ("Exact.tests", "Model.tests")]
registered = [n for f in exact_dirs for n in re.findall(r"add_test\(NAME\s+(exact-\S+)", open(f).read())]
patterns = [re.sub(r"\$\{\w+\}", "[a-z0-9-]+", n) for n in registered]
check("exact tests: every registered name is required", len(registered) > 15 and
      not [p for p in patterns if not any(re.fullmatch(p, n) for n in g.EXACT_TESTS)], str(registered))
check("exact tests: every required name is registered", not [
    n for n in g.EXACT_TESTS if not n.startswith("exact-bond-phonon-config") and not any(re.fullmatch(p, n) for p in patterns)])
check("plant nompi-binary is a stats plant", g.PLANTS.get("nompi-binary", ("",))[0] == "stats")

# the report refuses a required result whose binary is not the claimed build or whose runs do not fit the label
for kind, label, change, what in (
        ("stats", "a30-mpi/Hubbard", {"gpu_run": dict(launched("a30-mpi"), info_ranks=1)},
         "stats of a noMPI binary under the mpi label"),
        ("stats", "max1550-stab3/Hubbard", {"gpu_run": dict(launched("max1550-stab3"), defines=[])},
         "stats under the stab3 label without STAB3"),
        ("stats", "a30/Hubbard", {"gpu_run": dict(launched("a30"), build=None)}, "stats of a loose binary"),
        ("stats", "a30/Hubbard", {"gpu_run": dict(launched("a30"), build=dict(built("a30"), commit="old"))},
         "stats of a binary of another commit"),
        ("stats", "a30/Hubbard", {"gpu_run": dict(launched("a30"), build=dict(built("a30"), plant="device-update"))},
         "stats of a planted build"),
        ("stats", "a30/Hubbard", {"gpu_run": dict(launched("a30"), build=built("max1550"))},
         "stats of the binary of another label"),
        ("stats", "a30/Hubbard", {"cpu_run": dict(launched("a30"), label="a30-hostpath")},
         "stats with a GPU binary as CPU side"),
        ("ed", "max1550", {"ranks": 8, "info_ranks": 1}, "ed with 8 launched, 1 in info"),
        ("ed", "a30", {"build": built("a30-mpi"), "ranks": 1}, "ed with the mpi build on one process"),
        ("coverage", "a30", {"build": None}, "coverage of a loose binary"),
        ("build", "a30", {"config": "PGI MPI GPU=nvidia"}, "build: configure line does not fit"),
        # CX20: compiler, GPU= and backend of another machine
        ("build", "a30", {"config": "IntelLLVM noMPI GPU=intel"}, "build of the a30 with ifx and GPU=intel"),
        ("ctest", "max1550", {"config": "PGI noMPI GPU=nvidia"}, "ctest of the max1550 with nvfortran"),
        ("build", "gnu-cpu", {"config": "GNU noMPI GPU=host"}, "CPU build with GPU=host"),
        ("build", "intel-cpu", {"config": "GNU noMPI"}, "Intel build with gfortran"),
        ("coverage", "a30", {"build": dict(built("a30"), config="IntelLLVM noMPI GPU=intel"), "backend": "Backend ONEMKL"},
         "coverage of the a30 with ifx, GPU=intel, ONEMKL"),
        ("coverage", "a30", {"backend": "Backend ONEMKL"}, "coverage of the a30 with backend ONEMKL"),
        ("ed", "max1550", {"backend": "Backend CUDA"}, "ed of the max1550 with backend CUDA"),
        ("ed", "max1550", {"backend": None}, "ed without a recorded backend"),
        ("stats", "max1550/Hubbard", {"gpu_run": dict(launched("max1550"), backend="Backend CUDA")},
         "stats of the max1550 with backend CUDA")):
    r = results()
    find(r, kind, label).update(change)
    ok, lines = g.decide(r)
    check("report: refused: %s" % what, not ok and any(l.startswith("| %s | %s | FAIL (refused" % (kind, label))
                                                       for l in lines), str([l for l in lines if label in l][:2])[:300])
r = results()
find(r, "ed", "a30").update(build=built("a30-mpi"), ranks=2, info_ranks=2)
check("report: ed with the mpi build of its GPU on 2 processes counts", g.decide(r)[0])

# compare: the planted nompi-binary (a noMPI binary started with mpirun -n 2 under the mpi label) fails the stats
# check, and the check ran (evidence for the report)
with tempfile.TemporaryDirectory() as td:
    run = {"model": "Hubbard", "commit": "abc", "rc": 0, "backend": "Backend CUDA", "params": {"NBin": "44"}, "fresh": True,
           "start_seeds_sha": "s0", "seconds": 1.0, "machine": "m", "names": ["E"], "mean": [1.0], "cov": [[0.01]],
           "nbins": 40}
    json.dump(dict(run, label="a30-mpi", planted="nompi-binary", device=True, cpu=False, seeds_sha="s1", mpiexec="mpirun -n 2",
                   ranks=2, info_ranks=1, defines=[]), open(os.path.join(td, "g.json.m"), "w"))
    json.dump(dict(run, label="gnu-cpu-a30", planted=None, device=False, cpu=True, seeds_sha="s2", mpiexec="", ranks=1,
                   info_ranks=1, defines=[]), open(os.path.join(td, "c.json.m"), "w"))
    r = g.part_compare(g.argparse.Namespace(gpu=os.path.join(td, "g.json.m"), cpu=os.path.join(td, "c.json.m"),
                                            plant=None, results=os.path.join(td, "res")))
    check("compare: noMPI binary under the mpi label fails, the check ran", r["passed"] is False and r["ran"] is True
          and "launcher started 2" in r["summary"], r["summary"][-200:])
    json.dump(dict(run, label="a30-mpi", planted=None, device=True, cpu=False, seeds_sha="s1", mpiexec="mpirun -n 2",
                   ranks=2, info_ranks=2, defines=[]), open(os.path.join(td, "g.json.m"), "w"))
    r = g.part_compare(g.argparse.Namespace(gpu=os.path.join(td, "g.json.m"), cpu=os.path.join(td, "c.json.m"),
                                            plant=None, results=os.path.join(td, "res")))
    check("compare: MPI binary under the mpi label passes", r["passed"] is True, r["summary"][-200:])

# results round-trip through the files the parts write
with tempfile.TemporaryDirectory() as d:
    for i, x in enumerate(results()):
        json.dump(x, open(os.path.join(d, "%03d.json" % i), "w"))
    check("report: from result files", g.decide(g.load_results([d]))[0])

# machine gate (ticket #86): the `machine` command on a stand-in source tree (a configure.sh and Makefile that only make
# Prog/ALF.out, a testsuite of trivial ctest tests), driven through its command line as a machine would run it
from release_gate_selftest_tree import fake_tree  # noqa: E402


def machine(root, src, *opts, env=None):
    res = os.path.join(root, "results")
    cmd = [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"), "machine", "--src",
           src, "--work", os.path.join(root, "work"), "--results", res, "--jobs", "2", *opts]
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=120)
    except subprocess.TimeoutExpired as e:   # a gate that waits for the GPU instead of refusing
        p = subprocess.CompletedProcess(cmd, None, str(e.stdout or ""), "timeout after 120 s: " + str(e.stderr or ""))
    tests = {}
    tdir = os.path.join(res, "tests")
    for f in sorted(os.listdir(tdir)) if os.path.isdir(tdir) else []:
        r = json.load(open(os.path.join(tdir, f)))
        tests[r["test"]] = r
    verdict = os.path.join(res, "verdict.json")
    return p, tests, json.load(open(verdict)) if os.path.exists(verdict) else None


with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu", "host")
    check("machine: all pass -> exit 0", p.returncode == 0, (p.stdout + p.stderr)[-400:])
    check("machine: verdict file says pass", bool(v) and v["passed"] is True, str(v)[:200])
    check("machine: one result file per test", len(tests) == len(g.EXACT_TESTS) + 3, str(sorted(tests))[:200])
    t = tests.get("seeded-test", {})
    check("machine: test file has status passed", t.get("status") == "passed", str(t)[:200])
    check("machine: test file has machine, compiler, mode, commit",
          (t.get("machine"), t.get("compiler"), t.get("mode"), t.get("commit")) == (g.socket.gethostname(), "GNU", "noMPI",
                                                                                   "c0ffee1"), str(t)[:300])
    check("machine: test file has the seeds of the test's directory", t.get("seeds") == {"seeds": [790789, 452938]},
          str(t.get("seeds")))
    big = "".join("%d\n" % i for i in range(1, 101))
    check("machine: a long seed file: count, first 8 numbers, sha256", tests.get("big-seeded-test", {}).get("seeds") ==
          {"seeds": {"count": 100, "first": [1, 2, 3, 4, 5, 6, 7, 8],
                     "sha256": hashlib.sha256(big.encode()).hexdigest()}}, str(tests.get("big-seeded-test", {}).get("seeds")))
    check("machine: verdict has machine, compiler, mode, commit, GPU",
          bool(v) and (v["machine"], v["compiler"], v["mode"], v["commit"], v["gpu"]) ==
          (g.socket.gethostname(), "GNU", "noMPI", "c0ffee1", "host"), str(v)[:300])
    configured = open(os.path.join(d, "work", "build-" + v["label"] if v else "x", "configured_with")).read() \
        if v and os.path.exists(os.path.join(d, "work", "build-" + v["label"], "configured_with")) else ""
    check("machine: configure.sh called with compiler, mode and GPU", configured.split()[:2] == ["GNU", "noMPI"]
          and "GPU=host" in configured.split(), configured)
    # ticket #91: the gate names the pipeline configurations that only GitHub builds (classic ifort, PGI 24.9), in the verdict
    # file and in its output, so a green machine gate is not read as covering them
    nl = (v or {}).get("not_local", [])
    check("machine: verdict lists the configurations not reproduced locally",
          any("ifort" in x for x in nl) and any("PGI 24.9" in x for x in nl), str(nl)[:300])
    check("machine: output lists them", "not reproduced" in p.stdout and "PGI 24.9" in p.stdout, p.stdout[-400:])

for mode in ("MPI", "Tempering", "PP"):   # ticket #91: the MPI modes run the full ctest with the exact tests, as noMPI
    with tempfile.TemporaryDirectory() as d:
        p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", mode)
        check("machine %s: all pass -> exit 0" % mode, p.returncode == 0, (p.stdout + p.stderr)[-400:])
        check("machine %s: verdict mode" % mode, bool(v) and v["mode"] == mode and v["passed"] is True, str(v)[:200])

with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, fake_tree(d, extra="false"), "--compiler", "GNU", "--mode", "noMPI")
    check("machine: a failing test -> nonzero exit", p.returncode != 0)
    check("machine: a failing test -> verdict fail", bool(v) and v["passed"] is False, str(v)[:200])
    check("machine: the failing test's file says failed", tests.get("extra-test", {}).get("status") == "failed",
          str(tests.get("extra-test"))[:200])
    check("machine: a passing test's file says passed", tests.get("seeded-test", {}).get("status") == "passed")

with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, fake_tree(d, more="set_tests_properties(extra-test PROPERTIES SKIP_RETURN_CODE 0)"),
                          "--compiler", "GNU", "--mode", "noMPI")
    check("machine: a skipped test's file says skipped", tests.get("extra-test", {}).get("status") == "skipped",
          str(tests.get("extra-test"))[:200])
    check("machine: a skipped test is not a pass of the verdict", bool(v) and v["passed"] is False and p.returncode != 0)
    check("machine: the verdict lists the test as skipped", bool(v) and v["skipped"] == ["extra-test"]
          and v["failed"] == [], str(v)[:300])
    cf = os.path.join(d, "results", "ctest-%s.json" % (v["label"] if v else "x"))
    ct = json.load(open(cf)) if os.path.exists(cf) else {}
    check("machine: the ctest result lists the test as skipped, not as failed", ct.get("skipped") == ["extra-test"]
          and ct.get("failed") == [] and "skipped: extra-test" in ct.get("summary", ""), str(ct)[:400])
    check("machine: the ctest result says the check ran", ct.get("ran") is True, str(ct.get("ran")))

# item 4: the ctest result records the user's options (not the machine gate's own -j and junit file) and how many tests
# ctest lists (ctest -N) against how many ran
for extra, want in (((), ""), (("--ctest-args", "-E extra-test"), "-E extra-test")):
    with tempfile.TemporaryDirectory() as d:
        p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", "noMPI", *extra)
        cf = os.path.join(d, "results", "ctest-%s.json" % (v["label"] if v else "x"))
        ct = json.load(open(cf)) if os.path.exists(cf) else {}
        n = len(g.EXACT_TESTS) + 3
        check("machine: ctest result records options %r" % (want or "none"), ct.get("options") ==
              {"cmake_args": "", "ctest_args": want}, str(ct.get("options")))
        check("machine: ctest result records listed %d, ran %d" % (n, n - len(extra) // 2),
              (ct.get("listed"), ct.get("total")) == (n, n - len(extra) // 2), str((ct.get("listed"), ct.get("total"))))

with tempfile.TemporaryDirectory() as d:
    src = fake_tree(d)
    open(os.path.join(src, "Makefile"), "w").write("lib ana program:\n\tfalse\n")
    p, tests, v = machine(d, src, "--compiler", "GNU", "--mode", "noMPI")
    check("machine: a failed build -> verdict fail, nonzero exit", bool(v) and v["passed"] is False and p.returncode != 0)

# machine gate on a GPU machine (ticket #90): the GPU lock is taken without waiting; a lock held by another run or a
# compute process on the GPU stops the run before the build, with exit status 3 (REFUSED) and a message naming the cause
def fake_smi(root, pids):
    """a stand-in nvidia-smi on PATH that lists the given compute processes (pid, process name, used memory)"""
    b = os.path.join(root, "bin")
    os.makedirs(b, exist_ok=True)
    out = "".join("%d, /home/other/run.out, 812 MiB\\n" % pid for pid in pids)
    open(os.path.join(b, "nvidia-smi"), "w").write("#!/bin/sh\nprintf '%s'\n" % out)
    os.chmod(os.path.join(b, "nvidia-smi"), 0o755)
    return dict(os.environ, PATH=b + os.pathsep + os.environ["PATH"])


with tempfile.TemporaryDirectory() as d:
    import fcntl
    lock = os.path.join(d, "gpu.lock")
    holder = open(lock, "a")
    fcntl.flock(holder, fcntl.LOCK_EX)    # another run holds the lock
    p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu-lock", lock, env=fake_smi(d, []))
    holder.close()
    check("machine: a held GPU lock -> exit 3 (refused)", p.returncode == 3, (p.stdout + p.stderr)[-300:])
    check("machine: a held GPU lock -> message names the lock", "GPU lock" in p.stderr and lock in p.stderr
          and "held" in p.stderr, p.stderr[-300:])
    check("machine: a held GPU lock -> no build", not os.path.isdir(os.path.join(d, "work")) or
          not [x for x in os.listdir(os.path.join(d, "work")) if x.startswith("build-")])

with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu-lock",
                          os.path.join(d, "gpu.lock"), env=fake_smi(d, [4242]))
    check("machine: a foreign GPU process -> exit 3 (refused)", p.returncode == 3, (p.stdout + p.stderr)[-300:])
    check("machine: a foreign GPU process -> message names pid and program",
          "foreign" in p.stderr and "4242" in p.stderr and "/home/other/run.out" in p.stderr, p.stderr[-300:])
    check("machine: a foreign GPU process -> no build", v is None and not tests)

with tempfile.TemporaryDirectory() as d:
    lock = os.path.join(d, "gpu.lock")
    p, tests, v = machine(d, fake_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu-lock", lock, env=fake_smi(d, []))
    check("machine: free GPU and lock -> runs and passes", p.returncode == 0 and bool(v) and v["passed"],
          (p.stdout + p.stderr)[-300:])
    check("machine: verdict records the lock it held", bool(v) and v.get("gpu_lock") == lock, str(v)[:300])

# a device build (ticket #90): configure.sh gets REPLAY (production build that reads the replay switch, so the ctest
# gpu-replay runs instead of printing "skipped"), and after the ctest the device checks run on the built ALF.out: coverage
# of the 7 models and GPU against CPU statistics (device path against the host path of the same binary). The stand-in
# ALF.out writes nothing, so both device checks must fail and take the verdict with them.
with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, fake_tree(d), "--compiler", "PGI", "--mode", "noMPI", "--gpu", "nvidia", "--gpu-lock",
                          os.path.join(d, "gpu.lock"), "--timeout", "20", env=fake_smi(d, []))
    lab = v["label"] if v else "x"
    cf = os.path.join(d, "work", "build-" + lab, "configured_with")
    configured = open(cf).read() if os.path.exists(cf) else ""
    check("machine: device build is configured with REPLAY", "REPLAY" in configured.split() and "GPU=nvidia" in
          configured.split(), configured)
    check("machine: device checks have their result files", tests.get("device-coverage", {}).get("status") == "failed"
          and tests.get("device-stats-Hubbard", {}).get("status") == "failed", str(sorted(tests))[:300])
    check("machine: failed device checks fail the verdict", bool(v) and v["passed"] is False and p.returncode == 1,
          str(v)[:300])
    check("machine: verdict lists the failed device checks", bool(v) and {"device-coverage", "device-stats-Hubbard"}
          <= set(v["failed"]), str(v and v["failed"]))

# the device checks run in the environment of --setup, as the build and the ctest do (on intel the oneAPI libraries of
# ALF.out are found only after `. intel.sh`: without it every device run stopped with rc 127, first A30/B580 run of #90);
# the build and ctest logs are kept in the results folder (the work folder is removed after a remote run)
with tempfile.TemporaryDirectory() as d:
    src = fake_tree(d)
    open(os.path.join(src, "Makefile"), "w").write(
        "lib ana:\n\ttrue\nprogram:\n\tprintf '#!/bin/sh\\necho \"mark=$$GATE_MARK\" > seen\\n' > Prog/ALF.out\n"
        "\tchmod +x Prog/ALF.out\n")
    shutil.copytree(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Scripts_and_Parameters_files",
                                 "Start"), os.path.join(src, "Scripts_and_Parameters_files", "Start"))
    p, tests, v = machine(d, src, "--compiler", "PGI", "--mode", "noMPI", "--gpu", "nvidia", "--stats-models", "none",
                          "--setup", "export GATE_MARK=fromsetup", "--timeout", "20", env=fake_smi(d, []))
    lab = v["label"] if v else "x"
    seen = os.path.join(d, "work", "coverage-%s-Hubbard-ltau1" % lab, "seen")
    check("machine: device checks run in the --setup environment", os.path.exists(seen) and
          open(seen).read().strip() == "mark=fromsetup", open(seen).read() if os.path.exists(seen) else "no run")
    check("machine: build and ctest logs in the results folder", all(os.path.exists(os.path.join(d, "results", f))
                                                                    for f in ("gate_build.log", "gate_ctest.log")))

# ticket #96: the CPU side of device-stats is a separate CPU build of the same source (configure.sh without GPU= and
# without REPLAY, no device code), not the host path of the device binary; the host path is a check of its own
# (device-hostpath-<model>). The stand-in ALF.out writes the path it was started from and stops (rc 1).
with tempfile.TemporaryDirectory() as d:
    src = fake_tree(d)
    open(os.path.join(src, "Makefile"), "w").write(
        "lib ana:\n\ttrue\nprogram:\n\tprintf '#!/bin/sh\\necho \"$$0\" > ran_by\\nexit 1\\n' > Prog/ALF.out\n"
        "\tchmod +x Prog/ALF.out\n")
    shutil.copytree(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Scripts_and_Parameters_files",
                                 "Start"), os.path.join(src, "Scripts_and_Parameters_files", "Start"))
    p, tests, v = machine(d, src, "--compiler", "PGI", "--mode", "noMPI", "--gpu", "nvidia", "--label", "dev",
                          "--timeout", "20", env=fake_smi(d, []))
    cf = os.path.join(d, "work", "build-dev-cpuref", "configured_with")
    configured = open(cf).read().split() if os.path.exists(cf) else []
    check("machine: device build gets a CPU reference build", configured[:2] == ["PGI", "noMPI"] and not
          [x for x in configured if x.startswith("GPU=") or x == "REPLAY"], " ".join(configured) or "no build-dev-cpuref")
    rb = os.path.join(d, "work", "measure-dev-cpuref-Hubbard", "ran_by")
    check("machine: CPU side of device-stats runs the CPU reference binary", os.path.exists(rb) and
          open(rb).read().strip() == os.path.join(d, "work", "build-dev-cpuref", "Prog", "ALF.out"),
          open(rb).read() if os.path.exists(rb) else "no CPU reference run")
    check("machine: the host path is a device check of its own", tests.get("device-hostpath-Hubbard", {}).get("status")
          == "failed" and tests.get("device-stats-Hubbard", {}).get("status") == "failed", str(sorted(tests))[-300:])

# the host path of a GPU build (measure --host-path, gpu_disable) keeps "Backend CUDA" in the DEVICE COVERAGE box; the
# info line of gpu_state_mod "GPU path (gpu_state): INACTIVE" says the run did not use the device (first RTX 4060 run
# of #90: the host side was taken for a device run and the stats check failed with "the CPU run is not a CPU build run")
BOX = " ----- DEVICE COVERAGE -----\n Backend CUDA (cuBLAS/cuSOLVER)\n -------------------------------\n"
check("device run: backend CUDA, GPU path active -> device", g.device_run(BOX + " GPU path (gpu_state): ACTIVE (mirror)\n"))
check("device run: backend CUDA, GPU path INACTIVE -> not a device run", not g.device_run(
    BOX + " GPU path (gpu_state): INACTIVE, reason: disabled by gpu_disable = .true.\n"))
check("device run: Backend HOST -> not a device run", not g.device_run(BOX.replace("CUDA (cuBLAS/cuSOLVER)", "HOST")))

# remote (ticket #90): ship a packed tree to GPU machines over ssh, run the machine gate there under the machine's GPU
# lock, fetch the results, remove the remote run folder; the next machine of --try when one refuses (A30 busy -> RTX
# 4060). Driven with a stand-in ssh that runs the command locally with HOME = <root>/<host>, so every host has its own home.
with tempfile.TemporaryDirectory() as d:
    import fcntl
    import tarfile
    env = fake_smi(d, [])
    src = fake_tree(d)
    here = os.path.dirname(os.path.abspath(__file__))
    for sub, f in (("Release.tests", "release_gate.py"), ("Accel.tests", "coverage_matrix.py")):   # as in a packed tree
        os.makedirs(os.path.join(src, "testsuite", sub), exist_ok=True)
        shutil.copy(os.path.join(here, "..", sub, f), os.path.join(src, "testsuite", sub, f))
    tar = os.path.join(d, "alf.tar.gz")
    with tarfile.open(tar, "w:gz") as t:
        t.add(src, arcname=".")
    ssh = os.path.join(d, "bin", "ssh")
    open(ssh, "w").write('#!/bin/sh\nh=$1; shift\nmkdir -p "%s/$h"\nHOME="%s/$h" exec /bin/bash -c "$*"\n' % (d, d))
    os.chmod(ssh, 0o755)
    host = {"base": "~/gate", "lock": "~/gpu.lock", "setup": "", "args": ["--compiler", "GNU", "--mode", "noMPI"]}
    hosts = os.path.join(d, "hosts.json")
    json.dump({"busy": host, "free": host}, open(hosts, "w"))
    os.makedirs(os.path.join(d, "busy"))
    holder = open(os.path.join(d, "busy", "gpu.lock"), "a")
    fcntl.flock(holder, fcntl.LOCK_EX)    # the A30 is busy
    res = os.path.join(d, "remote-results")
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"),
                        "remote", "--tar", tar, "--hosts", hosts, "--try", "busy,free", "--results", res, "--ssh", ssh,
                        "--poll", "1", "--", "--jobs", "2"], capture_output=True, text=True, env=env, timeout=300)
    holder.close()
    rv = json.load(open(os.path.join(res, "remote.json"))) if os.path.exists(os.path.join(res, "remote.json")) else {}
    check("remote: busy machine refused, next one ran -> exit 0", p.returncode == 0, (p.stdout + p.stderr)[-400:])
    check("remote: the refusal is recorded with its message", [x.get("host") for x in rv.get("tried", [])] ==
          ["busy", "free"] and "held" in rv["tried"][0].get("message", ""), str(rv)[:300])
    vf = os.path.join(res, "free", "results", "verdict.json")
    check("remote: verdict of the machine that ran fetched", os.path.exists(vf) and json.load(open(vf))["passed"])
    check("remote: verdict holds the machine's lock", os.path.exists(vf) and json.load(open(vf))["gpu_lock"] ==
          "~/gpu.lock")
    left = [h for h in ("busy", "free") if os.path.isdir(os.path.join(d, h, "gate")) and
            os.listdir(os.path.join(d, h, "gate"))]
    check("remote: no run folder left on either machine", not left, str(left))
    # ticket #91: a CPU entry of a machine (several entries per machine: "ssh" names the machine) without a GPU lock, the
    # mode given after --
    json.dump({"free-cpu": {"ssh": "free", "base": "~/cpugate", "args": ["--compiler", "GNU", "--gpu", "none"]}},
              open(hosts, "w"))
    res = os.path.join(d, "remote-cpu")
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"),
                        "remote", "--tar", tar, "--hosts", hosts, "--try", "free-cpu", "--results", res, "--ssh", ssh,
                        "--poll", "1", "--", "--mode", "MPI", "--jobs", "2"], capture_output=True, text=True, env=env,
                       timeout=300)
    vf = os.path.join(res, "free-cpu", "results", "verdict.json")
    v = json.load(open(vf)) if os.path.exists(vf) else {}
    check("remote: CPU entry runs on its ssh machine, no lock", p.returncode == 0 and v.get("mode") == "MPI"
          and not v.get("gpu_lock") and os.path.isdir(os.path.join(d, "free", "cpugate")), (p.stdout + p.stderr)[-400:])

# ed part: a stand-in ALF (a script that writes Ener_scal at the ED energy, -1.5 +- 0.001 per bin) and two tests in
# test_specs.yaml. A test left out by --only did not run: it is listed as skipped and the result is no pass (and, as
# the check did not come to its decision for every test, no planted evidence either)
ED_SPECS = """t1:
  ham_name: "Hubbard"
  ed_energy: -1.5
  max_sigma: 3
  max_delta: 0.01
  sim_dicts:
    - &p
      ham_U: 4.0
      NBin: 10
      dtau: 0.1
    - <<: *p
      dtau: 0.05
t2:
  ham_name: "Hubbard"
  ed_energy: -1.5
  max_sigma: 3
  max_delta: 0.01
  sim_dicts:
    - *p
    - <<: *p
      dtau: 0.05
"""


def ed_tree(root):
    src = os.path.join(root, "src")
    os.makedirs(os.path.join(src, "testsuite", "test_vs_ed"))
    os.makedirs(os.path.join(src, "Scripts_and_Parameters_files", "Start"))
    open(os.path.join(src, "testsuite", "test_vs_ed", "test_specs.yaml"), "w").write(ED_SPECS)
    open(os.path.join(src, "Scripts_and_Parameters_files", "Start", "parameters"), "w").write(
        '&VAR_ham_name\nham_name = "x"\n/\n&VAR_QMC\nDtau = 0.1d0\nNBin = 5\n/\n&VAR_Hubbard\nham_U = 1.d0\n/\n'
        '&VAR_errors\nn_skip = 0\nN_rebin = 1\n/\n')   # the ED error reads n_skip / N_rebin (item 6)
    open(os.path.join(src, "Scripts_and_Parameters_files", "Start", "seeds"), "w").write("1\n2\n")
    open(os.path.join(src, "GATE_COMMIT"), "w").write("c0ffee1\n")
    exe = os.path.join(root, "fake_alf.sh")
    open(exe, "w").write("#!/bin/sh\nfor i in 1 2 3 4 5 6 7 8 9 10; do\n  if [ $((i % 2)) = 0 ]; then e=-1.501; "
                         "else e=-1.499; fi\n  echo \"  1  $e  1.0\" >> Ener_scal\ndone\n")
    os.chmod(exe, 0o755)
    return src, exe


def ed(root, *opts):
    src, exe = ed_tree(root)
    res = os.path.join(root, "results")
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"), "ed",
                        "--src", src, "--work", os.path.join(root, "work"), "--results", res, "--exe", exe, "--label", "x",
                        "--allow-host", *opts], capture_output=True, text=True)
    r = g.load_results([res]) if os.path.isdir(res) else []
    return p, r[0] if r else {}


with tempfile.TemporaryDirectory() as d:
    p, r = ed(d)
    check("ed: both tests at the ED energy pass", r.get("passed") is True and r.get("ran") is True,
          (str(r.get("summary")) + p.stderr)[-300:])
with tempfile.TemporaryDirectory() as d:
    p, r = ed(d, "--only", "t1")
    check("ed: a test left out by --only is listed as skipped", r.get("skipped") == ["t2"]
          and "skipped" in r.get("summary", ""), str(r)[:300])
    check("ed: a test left out by --only makes the result no pass", r.get("passed") is False and r.get("ran") is False,
          str(r)[:300])

# item 5: the build part writes GATE_BUILD.json (label, configure line, commit, plant) into its tree; the runs record it
# (build_of) or None for a binary the build part did not make. Plant nompi-binary: the mpi label built with noMPI
with tempfile.TemporaryDirectory() as d:
    src = fake_tree(d)
    gate = os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py")
    for label, config, plant in (("a30", "PGI noMPI GPU=nvidia", None), ("a30-mpi", "PGI MPI GPU=nvidia", "nompi-binary")):
        subprocess.run([sys.executable, gate, "build", "--src", src, "--work", os.path.join(d, "work"), "--results",
                        os.path.join(d, "results"), "--label", label, "--config", config, "--jobs", "1"]
                       + (["--plant", plant] if plant else []), capture_output=True, text=True)
    tree = os.path.join(d, "work", "build-a30")
    b = safe(lambda: g.build_of(os.path.join(tree, "Prog", "ALF.out")))
    check("build: GATE_BUILD.json names label, configure line, commit", bool(b) and (b["label"], b["config"], b["commit"],
                                                                                    b["plant"]) ==
          ("a30", "PGI noMPI GPU=nvidia", "c0ffee1", None), str(b))
    check("build: a loose binary has no build record", safe(lambda: g.build_of(os.path.join(d, "src", "Prog", "x"))
                                                           is None))
    # the layout of the real Makefile: the program is built into build/bin/ and Prog/ALF.out is a link to it
    os.makedirs(os.path.join(tree, "build", "bin"))
    os.rename(os.path.join(tree, "Prog", "ALF.out"), os.path.join(tree, "build", "bin", "ALF.out"))
    os.symlink(os.path.join("..", "build", "bin", "ALF.out"), os.path.join(tree, "Prog", "ALF.out"))
    for how, exe in (("the link Prog/ALF.out", os.path.join(tree, "Prog", "ALF.out")),
                     ("build/bin/ALF.out", os.path.join(tree, "build", "bin", "ALF.out"))):
        bl = safe(lambda: g.build_of(exe))
        check("build: the record is found through %s" % how, bool(bl) and not isinstance(bl, Exception)
              and bl.get("label") == "a30", str(bl))
    os.makedirs(os.path.join(d, "loose", "build", "bin"))
    check("build: a loose binary in some build/bin has no build record",
          safe(lambda: g.build_of(os.path.join(d, "loose", "build", "bin", "ALF.out")) is None))
    pf = os.path.join(d, "work", "build-a30-mpi-planted-nompi-binary", "configured_with")
    pb = safe(lambda: g.build_of(os.path.join(os.path.dirname(pf), "Prog", "ALF.out")))
    check("build: plant nompi-binary configures noMPI under the mpi label", os.path.exists(pf) and
          open(pf).read().split()[:2] == ["PGI", "noMPI"] and bool(pb) and pb["plant"] == "nompi-binary",
          open(pf).read() if os.path.exists(pf) else "no planted build")
with tempfile.TemporaryDirectory() as d:
    p, r = ed(d)
    check("ed: the result records the binary (none: loose), processes and info", "build" in r and r["build"] is None
          and (r.get("ranks"), r.get("info_ranks")) == (1, 1), str({k: r.get(k) for k in ("build", "ranks", "info_ranks")}))

# planted defect skip-test (ticket #87): it patches the CMakeLists.txt that defines its test, so the test runs, passes
# and ctest reports it skipped; the planted ctest run shows the ctest check fails on a skip
plant = g.SOURCE_PLANTS.get("skip-test", [(None, None, "", 0)])[0]
here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
target = open(os.path.join(here, plant[0])).read() if plant[0] else ""
name = (plant[2].split("set_tests_properties(")[1].split()[0]) if "set_tests_properties(" in plant[2] else "?"
check("plant skip-test: its test is defined in the file it patches", g.PLANTS.get("skip-test", ("",))[0] == "ctest"
      and "add_test(NAME %s " % name in target and "SKIP_RETURN_CODE 0" in plant[2], "%s %s" % (plant[0], name))

# KNOWN_ISSUES RG5: a run that hits --timeout is a failed run with its reason, not a traceback without a result file
with tempfile.TemporaryDirectory() as d:
    src, exe = ed_tree(d)
    open(exe, "w").write("#!/bin/sh\nsleep 20\n")
    res = os.path.join(d, "results")
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"), "ed",
                        "--src", src, "--work", os.path.join(d, "work"), "--results", res, "--exe", exe, "--label", "x",
                        "--allow-host", "--timeout", "1"], capture_output=True, text=True)
    r = (g.load_results([res]) or [{}])[0] if os.path.isdir(res) else {}
    check("run: a timeout gives a failed result, no traceback", "Traceback" not in p.stderr and r.get("passed") is False
          and r.get("ran") is False and "timeout" in r.get("summary", ""), (str(r)[:200] + p.stderr[-200:]))


# orphaned tests in the machine gate (ticket #97): stand-ins of the scripts in the fake tree record how they were called
def gate_tree(root, planted44_rc=0, stab_rc=0):
    src = fake_tree(root)
    # planted_44.py runs make: it needs the environment of configure.sh (ALF_FC; first Mac run of #97 stopped without it)
    open(os.path.join(src, "configure.sh"), "a").write("export ALF_FC=fakefc\n")
    for f, body in (("testsuite/GPU.tests/planted_44.py", "import os, sys\nopen('planted44_ran', 'w').write(' '.join(sys.argv[1:]))\n"
                     "sys.exit(%d if os.environ.get('ALF_FC') == 'fakefc' else 5)\n" % planted44_rc),
                    ("testsuite/Lowrank.tests/compare_stab.py", "import sys\nopen('stab_args', 'w').write(' '.join(sys.argv[1:]))\n"
                     "sys.exit(%d)\n" % stab_rc),
                    ("testsuite/Lowrank.tests/add_test_models.sh", "touch \"$1/test_models_added\"\n")):
        os.makedirs(os.path.dirname(os.path.join(src, f)), exist_ok=True)
        open(os.path.join(src, f), "w").write(body)
    with open(os.path.join(src, "testsuite", "CMakeLists.txt"), "a") as f:
        f.write("if(ALF_LOWRANK_FULL_TESTS)\n  add_test(NAME lowrank-compare-schemes-full COMMAND ${CMAKE_COMMAND} -E true)\n"
                "endif()\n")
    return src


with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu", "host", "--debug")
    lab = v["label"] if v else "x"
    b = os.path.join(d, "work", "build-" + lab)
    configured = open(os.path.join(b, "configured_with")).read().split() if os.path.exists(
        os.path.join(b, "configured_with")) else []
    check("machine --debug: configure.sh gets DEBUG, label says debug", "DEBUG" in configured and "debug" in lab,
          "%s %s" % (lab, configured))
    check("machine --debug GPU=host: planted_44.py runs in the build tree", os.path.exists(os.path.join(b, "planted44_ran")),
          str(sorted(os.listdir(b)) if os.path.isdir(b) else "")[:300])
    check("machine --debug GPU=host: gate-planted-44 passed, verdict pass", tests.get("gate-planted-44", {}).get("status") ==
          "passed" and bool(v) and v["passed"] and p.returncode == 0, (str(tests.get("gate-planted-44")) + p.stdout[-300:]))
with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d, planted44_rc=1), "--compiler", "GNU", "--mode", "noMPI", "--gpu", "host", "--debug")
    check("machine --debug: a planted defect not caught fails gate-planted-44 and the verdict",
          tests.get("gate-planted-44", {}).get("status") == "failed" and bool(v) and not v["passed"] and p.returncode == 1,
          str(tests.get("gate-planted-44"))[:300])
with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu", "host")
    check("machine without --debug: no planted_44 run", "gate-planted-44" not in tests, str(sorted(tests))[:300])

with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--gpu", "host", "--stab", "STAB3")
    lab = v["label"] if v else "x"
    ref = os.path.join(d, "work", "build-" + lab + "-stabref")
    configured = open(os.path.join(ref, "configured_with")).read().split() if os.path.exists(
        os.path.join(ref, "configured_with")) else []
    check("machine --stab: a default-stabilisation build of the same tree", configured[:2] == ["GNU", "noMPI"]
          and "STAB3" not in configured and "GPU=host" in configured, str(configured))
    arg = [open(os.path.join(r, f)).read() for r, _, fs in os.walk(os.path.join(d, "work")) for f in fs if f == "stab_args"]
    check("machine --stab: compare_stab.py default build against the STAB build", len(arg) == 1 and
          os.path.join(ref, "Prog", "ALF.out") in arg[0] and os.path.join(d, "work", "build-" + lab, "Prog", "ALF.out") in arg[0],
          str(arg)[:300])
    check("machine --stab: gate-compare-stab passed", tests.get("gate-compare-stab", {}).get("status") == "passed"
          and bool(v) and v["passed"], str(tests.get("gate-compare-stab"))[:300])
with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d, stab_rc=1), "--compiler", "GNU", "--mode", "noMPI", "--stab", "LOG")
    check("machine --stab: a difference fails gate-compare-stab and the verdict", tests.get("gate-compare-stab", {})
          .get("status") == "failed" and bool(v) and not v["passed"], str(tests.get("gate-compare-stab"))[:300])

with tempfile.TemporaryDirectory() as d:
    p, tests, v = machine(d, gate_tree(d), "--compiler", "GNU", "--mode", "noMPI", "--lowrank-full")
    lab = v["label"] if v else "x"
    check("machine --lowrank-full: test models added to the build tree", os.path.exists(
        os.path.join(d, "work", "build-" + lab, "test_models_added")))
    check("machine --lowrank-full: lowrank-compare-schemes-full is in the ctest", tests.get(
        "lowrank-compare-schemes-full", {}).get("status") == "passed", str(sorted(tests))[:300])

# ed on a CPU build (--scope cpu, #97): every test of test_specs.yaml, also the projector and continuous-field ones
with tempfile.TemporaryDirectory() as d:
    src, exe = ed_tree(d)
    with open(os.path.join(src, "testsuite", "test_vs_ed", "test_specs.yaml"), "a") as f:
        f.write("t3:\n  ham_name: \"Hubbard\"\n  ed_energy: -1.5\n  max_sigma: 3\n  max_delta: 0.01\n  sim_dicts:\n"
                "    - <<: *p\n      Projector: true\n    - <<: *p\n      Projector: true\n      dtau: 0.05\n")
    open(os.path.join(src, "Scripts_and_Parameters_files", "Start", "parameters"), "a").write("&VAR_X\nProjector = .F.\n/\n")
    res = os.path.join(d, "results")
    p = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "release_gate.py"), "ed",
                        "--src", src, "--work", os.path.join(d, "work"), "--results", res, "--exe", exe, "--label", "x",
                        "--scope", "cpu", "--jobs", "3"], capture_output=True, text=True)
    r = (g.load_results([res]) or [{}])[0] if os.path.isdir(res) else {}
    check("ed --scope cpu: the projector test runs too, passes", r.get("passed") is True and r.get("ran") is True
          and "t3: extrapolated" in " ".join(r.get("details", [])), (str(r)[:300] + p.stderr[-300:]))

print("FAILED: %d" % len(FAILED))
sys.exit(1 if FAILED else 0)
