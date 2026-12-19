#!/usr/bin/env python3
"""Compare the low-rank sequential schemes with the standard update on fixed seeds.


One ALF executable runs every scenario (the serial scenarios of
testsuite/test_branch_parameters.json and those of scenarios.py) three times, with Sequential_scheme =
"standard", "delayed" and "submatrix" (N_delay = 0, automatic, and N_delay = 3) and the same seeds. Two levels of
agreement are checked for the delayed and the submatrix run against the standard run:

 1. STRICT: every file confout* (the final field configuration and the random number generator state)
    is byte-identical. The proposals of the fields do not depend on the Green function and all schemes
    draw the same random numbers in the same order, so identical files mean that every accept/reject
    decision was the same, i.e. the Markov chain is the same. Sequential MALA and Global_tau MALA are
    the exception: their proposals contain the force, which is computed from the Green function, so a
    roundoff difference of G enters the field and only the relative tolerance below is required there
    (scenarios with the flag force_in_proposal).
 2. TOLERANCE: every number in every other output file (bins, info excluded) agrees within --tol
    relative (max |a - b| / max(|a|, |b|, 1)); the low-rank schemes sum in a different order.
A combination also fails if no number was compared or its info files report no low-rank proposal and accept (lowrank_counts:
the standard update would be compared with itself), and the run fails if no combination was compared (#93).

Scenarios may run serial, on 2 MPI ranks, as parallel tempering with 2 replicas, or with one parameter
file per replica (PARALLEL_PARAMS); which of these a given executable supports is given by --build.
A restart scenario runs two stages: the second starts from confout of the first (renamed to confin).

--n-delay -1 runs the low-rank schemes with the timed automatic N_delay (the candidates switch between
slices and the choice follows the machine timing; the chain must still agree up to roundoff). The
"Auto N_delay:" decision line of each run is printed when timing took place (>= 3 sweeps, at least two candidates).

Usage:
    compare_schemes.py --exe <ALF>/Prog/ALF.out
                       --start <ALF>/Scripts_and_Parameters_files/Start
                       [--build serial|mpi|tempering|parallel_params] [--mpiexec "mpirun ..."]
                       [--work DIR] [--only NAME ...] [--max-bins N] [--max-sweeps N] [--tol T] [--quick]
                       [--n-delay 0 3 -1 ...] [--test-models] [--report FILE]
"""
import argparse
import difflib
import filecmp
import glob
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
from scenarios import SCENARIOS  # noqa: E402

SCHEMES = ("standard", "delayed", "submatrix")
N_DELAYS = (0, 3)  # automatic N_delay and a small fixed one (many flushes)
IGNORED = {"info", "info_git", "parameters", "seeds", "stdout", "accel"}


def set_parameter(text, key, value):
    """Set every assignment of `key` in a namelist file; return (text, count)."""
    if isinstance(value, bool):
        val = ".T." if value else ".F."
    elif isinstance(value, str):
        val = '"%s"' % value
    else:
        val = repr(value)
    pattern = re.compile(r"^(\s*)%s(\s*)=\s*[^!\n]*" % re.escape(key),
                         re.IGNORECASE | re.MULTILINE)
    return pattern.subn(lambda m: "%s%s%s= %s " % (m.group(1), key, m.group(2), val), text)


ACCEL_MARK = re.compile(r"(?m)^! accel: (.*)$")


def with_scheme(text, scheme, nd):
    """Choose the scheme through the acceleration file (ADR 0004): Accel_file = "accel" in &VAR_QMC, and a comment line
    with the file's settings that prepare() writes to <dir>/accel (N_delay only for the low-rank schemes)."""
    line = 'Accel_file = "accel"'
    new, n = re.subn(r"(?im)^\s*Accel_file\s*=.*$", line, text)
    if n == 0:
        new, n = re.subn(r"(?im)^(\s*&VAR_QMC\b.*)$", lambda m: "%s\n%s" % (m.group(1), line), text)
    assert n == 1, "no &VAR_QMC in the parameter template"
    settings = 'Sequential_scheme = "%s"' % scheme + ("; N_delay = %d" % nd if scheme != "standard" else "")
    return "! accel: %s\n%s" % (settings, new)


def write_accel(directory, text):
    """<directory>/accel from the comment line of with_scheme, if the text has one."""
    m = ACCEL_MARK.search(text)
    if m:
        with open(os.path.join(directory, "accel"), "w") as f:
            f.write("&ACCEL\n%s\n/\n" % m.group(1).replace("; ", "\n"))


NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?")
MPI_BUILDS = ("mpi", "tempering", "parallel_params")
# scenarios of test_branch_parameters.json that belong to the quick set (one per model and some variants)
QUICK_JSON = ("Hubbard_N_Leg_Ladder", "Hubbard_PAM_2", "Hubbard_Plain_Vanilla", "Kondo", "tV", "LRC",
              "Z2_Matter", "Spin_Peierls")


def fortran_value(value):
    if isinstance(value, bool):
        return ".T." if value else ".F."
    if isinstance(value, str):
        return '"%s"' % value
    return repr(value)


def make_text(template, pars, max_bins=None, nbin=None, max_sweeps=None):
    """Template parameter file with the assignments of `pars`; the second result lists unknown keys.
    The entry "nml" of `pars` (namelist name -> assignments) is appended as further namelists: the
    parameters of a model that has no namelist in the template."""
    text = template
    missing = []
    pars = dict(pars)
    nml = pars.pop("nml", {})
    if "Model" in pars:  # the model name is read in two namelists
        pars["ham_name"] = pars["Model"]
    for key, value in pars.items():
        if key == "NBin":
            if max_bins is not None:
                value = min(value, max_bins)
            if nbin is not None:
                value = nbin
        if key.lower() == "nsweep" and max_sweeps is not None:
            value = min(value, max_sweeps)
        text, n = set_parameter(text, key, value)
        if n == 0:
            missing.append(key)
    for name, assignments in nml.items():
        text += "\n&%s\n%s/\n" % (name, "".join("%s = %s\n" % (k, fortran_value(v))
                                                 for k, v in assignments.items()))
    return text, missing


def execute(exe, directory, launcher, ranks):
    """Run ALF in `directory`, on `ranks` MPI ranks if the build needs a launcher; return the exit code."""
    cmd = (launcher.split() + ["-np", str(ranks)] if launcher else []) + [exe]
    with open(os.path.join(directory, "stdout"), "a") as out:
        res = subprocess.run(cmd, cwd=directory, stdout=out, stderr=subprocess.STDOUT,
                             env=dict(os.environ, OMP_NUM_THREADS="1"))
    return res.returncode


def print_run_output(directory):
    """Stream both stdout and stderr, including any restart. MPI cleanup can bury the original error."""
    try:
        with open(os.path.join(directory, "stdout"), encoding="utf-8", errors="replace") as out:
            for line in out:
                print("      | " + line.rstrip("\n"))
    except OSError as err:
        print("      | (no stdout: %s)" % err)


def prepare(directory, texts, seeds, mpi_per, build):
    """Create the run directory: `parameters` (+ Temp_i/parameters in the tempering builds), seeds."""
    if os.path.exists(directory):
        shutil.rmtree(directory)
    os.makedirs(directory)
    shutil.copy(seeds, os.path.join(directory, "seeds"))
    top = texts[0]
    if build in ("tempering", "parallel_params"):
        top = set_parameter(top, "mpi_per_parameter_set", mpi_per)[0]
        for i, t in enumerate(texts):
            os.makedirs(os.path.join(directory, "Temp_%d" % i))
            with open(os.path.join(directory, "Temp_%d" % i, "parameters"), "w") as f:
                f.write(set_parameter(t, "mpi_per_parameter_set", mpi_per)[0])
            write_accel(os.path.join(directory, "Temp_%d" % i), t)   # PARALLEL_PARAMS reads it there
    with open(os.path.join(directory, "parameters"), "w") as f:
        f.write(top)
    write_accel(directory, top)


def restart_files(directory):
    """confout_k -> confin_k (also in Temp_i/): the next run continues the chain."""
    for root, _, files in os.walk(directory):
        for name in files:
            if name.startswith("confout"):
                os.replace(os.path.join(root, name),
                           os.path.join(root, "confin" + name[len("confout"):]))


def find_h5dump():
    """h5dump from the PATH or from the HDF5 installation ALF was built with (ALF_HDF5_DIR, or Libraries/HDF5/ of the
    source tree, one subdirectory per compiler)."""
    found = shutil.which("h5dump")
    if found:
        return found
    roots = [os.environ.get("ALF_HDF5_DIR", ""), os.path.join(HERE, "..", "..", "Libraries", "HDF5")]
    for root in roots:
        for pattern in ("*/bin/h5dump", "bin/h5dump", "*/*/bin/h5dump"):
            hits = sorted(glob.glob(os.path.join(root, pattern))) if root else []
            if hits:
                return hits[0]
    return None


def h5_text(path):
    """Contents of an HDF5 file as text (h5dump), so that numbers() can read it; None if h5dump is missing."""
    exe = find_h5dump()
    if exe is None:
        return None
    try:
        # h5dump prints doubles with "%g" (6 significant digits) by default: two values that differ by 1e-10 then
        # often round to neighbouring 6-digit numbers and look 1e-7 apart (#259, Spin_Peierls). -m sets the format
        # of floating point numbers: 17 digits give the stored doubles back exactly.
        res = subprocess.run([exe, "-m", "%.17g", path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True)
    except (OSError, subprocess.CalledProcessError):
        return None
    return strip_h5_metadata(res.stdout.decode(errors="replace"))


def strip_h5_metadata(text):
    """Remove the attributes and the string datasets from an h5dump listing: they hold the run
    parameters and the info text (for example N_delay and the scheme line), which differ between the runs."""
    lines = text.splitlines()
    out = []
    i = 0
    while i < len(lines):
        head = lines[i].strip()
        if head.startswith("HDF5 "):  # the first line names the file, whose path differs between the runs
            i += 1
            out.append("HDF5 {")
            continue
        string_dataset = head.startswith("DATASET ") and any("H5T_STRING" in l for l in lines[i + 1:i + 6])
        if head.startswith("ATTRIBUTE ") or string_dataset:
            depth = 0
            while i < len(lines):
                depth += lines[i].count("{") - lines[i].count("}")
                i += 1
                if depth <= 0:
                    break
            continue
        out.append(lines[i])
        i += 1
    return "\n".join(out)


def numbers(path):
    if path.endswith(".h5"):
        text = h5_text(path)
        if text is None:
            raise RuntimeError("h5dump is needed to compare HDF5 output, but it was not found")
    else:
        with open(path) as f:
            text = f.read()
    return [float(t.replace("D", "E").replace("d", "e")) for t in NUMBER.findall(text)]


def compare(dir_a, dir_b):
    """Return (confout_identical, max_rel_diff, problem). The relative difference of the observables
    is max|x - y| / max(|x|, |y|, 1) over all numbers of all files except info and parameters. Where the
    configurations are not identical the numbers of confout* are included (MALA scenarios)."""
    worst = 0.0
    conf_same = True
    n_conf = n_num = 0
    for root, dirs, files in os.walk(dir_a):
        rel = os.path.relpath(root, dir_a)
        other = os.path.join(dir_b, rel)
        if not os.path.isdir(other):
            return conf_same, worst, "missing directory %s" % rel
        entries = sorted(os.listdir(other))
        if sorted(files + dirs) != entries:
            return conf_same, worst, "different files in %s" % rel
        for name in files:
            a, b = os.path.join(root, name), os.path.join(other, name)
            if name.startswith("confout"):
                n_conf += 1
                if name.endswith(".h5"):  # HDF5 files differ in metadata: compare the contents exactly
                    if numbers(a) != numbers(b):
                        conf_same = False
                elif not filecmp.cmp(a, b, shallow=False):
                    conf_same = False
                    x, y = numbers(a), numbers(b)
                    if len(x) != len(y):
                        return conf_same, worst, "%s has a different number of entries" % os.path.join(rel, name)
                    for u, v in zip(x, y):
                        worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1.0))
                continue
            if name in IGNORED or name.endswith("_info"):
                continue
            x, y = numbers(a), numbers(b)
            if len(x) != len(y):
                what = "%s has a different number of entries" % os.path.join(rel, name)
                if name.endswith(".h5"):  # show where the listings differ
                    diff = [l for l in difflib.unified_diff(h5_text(a).splitlines(), h5_text(b).splitlines(),
                                                            lineterm="", n=0) if l[:1] in "+-" and l[:3] not in ("+++", "---")]
                    what += "; first differing lines: " + " | ".join(l.strip() for l in diff[:8])
                return conf_same, worst, what
            n_num += len(x)
            for u, v in zip(x, y):
                worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1.0))
    if n_conf == 0:
        return conf_same, worst, "no confout file written"
    if n_num == 0:
        return conf_same, worst, "no observable compared (no number in any output file)"
    return conf_same, worst, None


LR_COUNTS = re.compile(r"^\s*(?:Low-rank update counts \(host path\)|GPU low-rank update counts): proposals (\d+), accepted (\d+)", re.M)


def lowrank_counts(directory):
    """(proposals, accepted) of the low-rank path summed over the info files under directory (restart stages, replicas): the
    lines 'Low-rank update counts (host path)' (lowrank_update_mod) and 'GPU low-rank update counts' (gpu_lowrank_mod).
    (0, 0) if no such line: the low-rank path was not used."""
    prop = acc = 0
    for root, _, files in os.walk(directory):
        if "info" in files:
            with open(os.path.join(root, "info"), errors="replace") as f:
                for m in LR_COUNTS.finditer(f.read()):
                    prop += int(m.group(1))
                    acc += int(m.group(2))
    return prop, acc


def lowrank_fraction(directory):
    """Fraction of the vertices handled by the low-rank kernel, from the info file (1.0 if all)."""
    for root, _, files in os.walk(directory):
        if "info" in files:
            with open(os.path.join(root, "info")) as f:
                for line in f:
                    m = re.search(r": (\d+) of (\d+) vertices have a support larger", line)
                    if m:
                        return 1.0 - int(m.group(1)) / int(m.group(2))
            return 1.0
    return None


def load_scenarios(path):
    """The scenarios of test_branch_parameters.json (lists: tempering replicas) and of scenarios.py."""
    scen = {}
    with open(path) as f:
        for name, (_, pars) in json.load(f).items():
            if isinstance(pars, list):
                scen[name] = dict(pars=pars[0], replicas=pars, mode="tempering")
            else:
                scen[name] = dict(pars=pars, quick=name in QUICK_JSON)
    scen.update(SCENARIOS)
    return scen


# With one replica these models stop in a TEMPERING build of ALF master itself (checked with upstream/master:
# Z2_Matter "Error in field setup", Hubbard_Plain_Vanilla a BLAS argument error). In a TEMPERING build no
# serial scenario is run at all (see runs_here): the exchange needs two replicas.
NO_SINGLE_REPLICA = ("Z2_Matter", "Hubbard_Plain_Vanilla")
def no_sequential_range(pars):
    """The LRC model with Global_tau_moves sets Nt_sequential_end = 0 (Overide_global_tau_sampling_parameters): no vertex
    gets a sequential update, every scheme runs the same chain and no low-rank operation happens (found by the low-rank
    count check, #93)"""
    return str(pars.get("Model", "")).upper() == "LRC" and bool(pars.get("Global_tau_moves"))


def runs_here(sc, build, test_models):
    if sc.get("testmodel") and not test_models:
        return False
    mode = sc.get("mode", "serial")
    if mode == "serial" and build == "tempering":
        return False  # a single replica has no partner to exchange with; stops in ALF master as well
    if mode == "serial" and build == "parallel_params" and sc["pars"].get("Model") in NO_SINGLE_REPLICA:
        return False
    if mode == "tempering":
        return build in ("tempering", "parallel_params")
    if mode == "params":
        return build == "parallel_params"
    if mode == "mpi":  # one parameter set: a TEMPERING build needs partners to exchange with
        return build in ("mpi", "parallel_params")
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True, help="ALF.out")
    ap.add_argument("--start", required=True, help="directory with template 'parameters' and 'seeds'")
    ap.add_argument("--scenarios", default=os.path.join(HERE, "..", "test_branch_parameters.json"))
    ap.add_argument("--work", default="lowrank_runs")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--max-bins", type=int, default=None)
    ap.add_argument("--max-sweeps", type=int, default=None,
                    help="cap Nsweep of every scenario (a sweep runs the same code as the next one; "
                         "the checks compare the chains, not statistics)")
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--build", default="serial", choices=("serial",) + MPI_BUILDS,
                    help="switches the executable was built with (default: serial)")
    ap.add_argument("--mpiexec", default=None,
                    help='MPI launcher without -np, e.g. "mpirun --oversubscribe"; needed for MPI builds')
    ap.add_argument("--n-delay", type=int, nargs="*", default=list(N_DELAYS),
                    help="values of N_delay for delayed and submatrix (0 = static automatic, -1 = timed automatic)")
    ap.add_argument("--test-models", action="store_true",
                    help="the executable contains the test models of testsuite/Lowrank.tests/models "
                         "(see add_test_models.sh); enables the scenarios that use them")
    ap.add_argument("--gpu-build", action="store_true",
                    help="the executable is a GPU build: every run with gpu_disable = .true., so that the low-rank schemes of "
                         "lowrank_update_mod are compared (the device path takes the standard update for some scheme settings, "
                         "KNOWN_ISSUES TA3; its low-rank update is compared with the host by gpu_e2e.py)")
    ap.add_argument("--quick", action="store_true",
                    help="only a representative subset: scenarios flagged quick and those needing MPI ranks")
    ap.add_argument("--report", default=None, help="write a markdown table of the results")
    ap.add_argument("--jobs", type=int, default=int(os.environ.get("ALF_TEST_JOBS", "0")),
                    help="runs at the same time (0 = automatic: cores, halved for MPI builds); default from ALF_TEST_JOBS "
                         "(a GPU shared with others: 1)")
    args = ap.parse_args()

    build = args.build
    if build in MPI_BUILDS and not args.mpiexec:
        ap.error("MPI builds need --mpiexec")
    launcher = args.mpiexec if build in MPI_BUILDS else None

    with open(os.path.join(args.start, "parameters")) as f:
        template = f.read()
    seeds = os.path.join(args.start, "seeds")
    exe = os.path.abspath(args.exe)

    # Phase 1: plan every scenario (which variants, which directories, which parameter texts).
    plans = []  # (name, sc, plan) in scenario order; plan None = not run here, str = SKIP line, dict = runs
    for name, sc in load_scenarios(args.scenarios).items():
        if args.only and name not in args.only:
            continue
        pars = sc["pars"]
        if pars.get("Langevin") or pars.get("HMC") or pars.get("Sequential") is False:
            continue  # no sequential updates: nothing to compare
        if no_sequential_range(pars):
            plans.append((name, sc, "SKIP  %-34s no sequential range (LRC with Global_tau_moves): nothing to compare" % name))
            continue
        mode = sc.get("mode", "serial")
        if not runs_here(sc, build, args.test_models):
            if not sc.get("testmodel"):
                plans.append((name, sc, "SKIP  %-34s needs another build than %s" % (name, build)))
            continue
        if args.quick and not (sc.get("quick") or mode != "serial"):
            continue
        replicas = sc.get("replicas", [pars])
        mpi_per = sc.get("mpi_per", 2 if mode == "mpi" else 1)
        ranks = mpi_per * (len(replicas) if mode in ("tempering", "params") else 1)
        n_stage = [None]
        if sc.get("restart"):
            n_stage = [sc["restart"], sc["restart"]]

        variants = {"standard": ("standard", 0)}
        for scheme in SCHEMES[1:]:
            for nd in args.n_delay:
                variants[scheme if nd == 0 else "%s-N%d" % (scheme, nd)] = (scheme, nd)
        texts, bad = {}, None
        for label, (scheme, nd) in variants.items():
            texts[label] = []
            for rep in replicas:
                text, missing = make_text(template, rep, args.max_bins, n_stage[0], args.max_sweeps)
                if missing:
                    bad = "keys not in the parameter template: %s" % ", ".join(missing)
                text = with_scheme(text, scheme, nd)
                if args.gpu_build:
                    text = ACCEL_MARK.sub(lambda m: "! accel: %s; gpu_disable = .true." % m.group(1), text, count=1)
                texts[label].append(text)
            if bad:
                break
        plans.append((name, sc, {"mode": mode, "variants": variants, "texts": texts, "bad": bad, "mpi_per": mpi_per,
                                 "ranks": ranks, "n_stage": n_stage,
                                 "dirs": {label: os.path.join(args.work, name, label) for label in variants}}))

    # Phase 2: every run (scenario x scheme variant) has its own directory, so they are independent: run --jobs of
    # them at the same time (CI: the Intel debug builds needed ~45 min serially for this test). Restart stages of
    # one run stay in order. Timed N_delay (-1) measures run time, so it stays serial.
    def run_variant(p, label):
        d = p["dirs"][label]
        prepare(d, p["texts"][label], seeds, p["mpi_per"], build)
        rc = execute(exe, d, launcher, p["ranks"])
        for _ in p["n_stage"][1:]:
            if rc != 0:
                break
            restart_files(d)
            rc = execute(exe, d, launcher, p["ranks"])
        return rc

    jobs = args.jobs or max(1, (os.cpu_count() or 1) // (2 if build in MPI_BUILDS else 1))
    if -1 in args.n_delay:
        jobs = 1
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {(name, label): pool.submit(run_variant, p, label)
                   for name, _, p in plans if isinstance(p, dict) and not p["bad"] for label in p["variants"]}
        rcs_all = {key: fut.result() for key, fut in futures.items()}

    # Phase 3: compare, in scenario order (same output as the serial loop).
    failed = 0
    rows = []
    for name, sc, p in plans:
        if isinstance(p, str):
            print(p)
            continue
        if p["bad"]:
            print("FAIL  %-34s scenario error: %s" % (name, p["bad"]))
            failed += 1
            continue
        mode, variants, dirs = p["mode"], p["variants"], p["dirs"]
        rcs = {label: rcs_all[(name, label)] for label in variants}
        if rcs["standard"] != 0:
            print("FAIL  %-34s standard run stops with exit code %d (see %s/stdout)"
                  % (name, rcs["standard"], dirs["standard"]))
            print_run_output(dirs["standard"])
            # All variants ran, even though a missing reference prevents every comparison.
            for scheme, rc in rcs.items():
                if scheme != "standard" and rc != 0:
                    print("      %s also stopped with exit code %d" % (scheme, rc))
                    print_run_output(dirs[scheme])
            failed += 1
            continue
        frac = lowrank_fraction(dirs[next(v for v in variants if v != "standard")])
        for scheme in variants:
            if scheme == "standard":
                continue
            if rcs[scheme] != 0:
                print("FAIL  %-34s %-14s exit code %d" % (name, scheme, rcs[scheme]))
                print_run_output(dirs[scheme])
                failed += 1
                continue
            same, d, problem = compare(dirs["standard"], dirs[scheme])
            if problem is None:
                prop, acc = lowrank_counts(dirs[scheme])
                if sc.get("no_lowrank"):   # no vertex of the low-rank update: the scheme setting must change nothing
                    if prop:
                        problem = "%d low-rank proposals in a run without low-rank update" % prop
                elif prop == 0 or acc == 0:   # the standard update compared with itself
                    problem = "low-rank path not used (%d low-rank proposals, %d accepted)" % (prop, acc)
            strict = not sc.get("force_in_proposal") or sc.get("no_lowrank")
            ok = problem is None and d <= args.tol and (same or not strict)
            failed += 0 if ok else 1
            rows.append((name, mode, scheme, same, d, frac, ok, problem))
            print("%s  %-34s %-14s confout %-9s max rel diff %.2e%s"
                  % ("PASS" if ok else "FAIL", name, scheme,
                     "identical" if same else "DIFFERS", d, "  " + problem if problem else ""))
            if variants[scheme][1] == -1:  # timed automatic N_delay: show what it decided
                with open(os.path.join(dirs[scheme], "info")) as f:
                    lines = [l.strip() for l in f if l.startswith("Auto N_delay")]
                print("      %s" % (lines[0] if lines else "no decision line (fewer than 3 sweeps, or a single candidate)"))
    if args.report:
        with open(args.report, "w") as f:
            f.write("| scenario | mode | scheme | confout identical | max rel diff | low-rank vertices | status |\n")
            f.write("|---|---|---|---|---|---|---|\n")
            for name, mode, scheme, same, d, frac, ok, problem in rows:
                f.write("| %s | %s | %s | %s | %.1e | %s | %s |\n"
                        % (name, mode, scheme, "yes" if same else "no", d,
                           "n/a" if frac is None else "%.0f%%" % (100 * frac), "ok" if ok else "FAIL"))
    print("%d scenario/scheme combinations compared, %d failed" % (len(rows), failed))
    if not rows:
        print("FAIL  nothing compared (no scenario ran here)")
        return 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
