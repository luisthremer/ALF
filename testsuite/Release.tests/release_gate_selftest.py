#!/usr/bin/env python3
"""Self-test of release_gate.py (ticket luisthremer/ALF#59): the statistics, the spec reader and the report decision.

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
def results():
    out = []
    for kind, label in g.required():
        out.append({"check": kind, "label": label, "commit": "abc", "gate_sha": g.gate_sha(), "planted": None,
                    "passed": True, "summary": "", "seconds": 1.0, "machine": "m"})
    for kind, plant in g.REQUIRED_PLANTS:
        out.append({"check": kind, "label": "x", "commit": "abc", "gate_sha": g.gate_sha(), "planted": plant,
                    "passed": False, "summary": "", "seconds": 1.0, "machine": "m"})
    return out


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

# results round-trip through the files the parts write
with tempfile.TemporaryDirectory() as d:
    for i, x in enumerate(results()):
        json.dump(x, open(os.path.join(d, "%03d.json" % i), "w"))
    check("report: from result files", g.decide(g.load_results([d]))[0])

print("FAILED: %d" % len(FAILED))
sys.exit(1 if FAILED else 0)
