"""Helpers of the exact-numerics tests (stdlib only): write a parameter file, run ALF.out in a scratch directory, read the bins of a
scalar observable, jackknife.  The Hubbard model of Prog/Hamiltonians/Hamiltonian_Hubbard_smod.F90 is meant throughout."""
import math, os, random, re, shutil, subprocess, sys, tempfile

def run_alf(exe, start, edits, label, keep=False):
    """Copy the Start parameters and seeds, apply the namelist edits, run exe; returns the run directory (the caller removes it).
    With $ALF_TEST_SEED set (the pipeline's rerun of a statistical failure, ticket #89) the seeds are fresh: as many as in Start,
    drawn from a generator seeded with ALF_TEST_SEED and the label (reproducible from the seed the pipeline reports)."""
    # B14 is opt-in. Preserve all original input, output and exits before the caller cleans up.
    selected = sys.argv[sys.argv.index("--rng")+1] if "--rng" in sys.argv else None
    if selected:
        from pathlib import Path
        if selected not in ("fortran", "philox") or "--keep" not in sys.argv or os.environ.get("ALF_TEST_SEED"):
            sys.exit("B14 needs --rng fortran|philox --keep DIRECTORY and the frozen seeds")
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "walkers"))
        import science_exact
        import restart_matrix as matrix
        root = Path(sys.argv[sys.argv.index("--keep")+1]).resolve()
        target = root / label
        target.mkdir(parents=True)
        edits = dict(edits, rng='"%s"' % selected)
        rehearsal = "--rehearse" in sys.argv
        if rehearsal and "ham_U" in edits and int(edits["NBin"]) > 3:
            edits.update(NSweep="1", NBin="200" if label.startswith("hmc_") else "4")
    d = tempfile.mkdtemp(prefix="exact_%s_" % label)
    for f in ("parameters", "seeds"):
        shutil.copy(os.path.join(start, f), d)
    if os.environ.get("ALF_TEST_SEED"):
        n = len(open(os.path.join(start, "seeds")).read().split())
        rng = random.Random("%s:%s" % (os.environ["ALF_TEST_SEED"], label))
        seeds = [rng.randrange(1, 2 ** 30) for _ in range(n)]
        open(os.path.join(d, "seeds"), "w").write("\n".join(map(str, seeds)) + "\n")
        print("%s: fresh seeds from ALF_TEST_SEED=%s: %s" % (label, os.environ["ALF_TEST_SEED"], " ".join(map(str, seeds[:8]))))
    p = os.path.join(d, "parameters")
    accel = {k: v for k, v in edits.items() if k in ("Sequential_scheme", "N_delay", "rng")}   # acceleration file (ADR 0004)
    edits = {k: v for k, v in edits.items() if k not in accel}
    if accel:
        edits["Accel_file"] = '"accel"'
        with open(os.path.join(d, "accel"), "w") as f:
            f.write("&ACCEL\n" + "".join("%s = %s\n" % kv for kv in accel.items()) + "/\n")
    set_parameters(p, edits)
    if selected:
        path = Path(d)
        seed = int((path / "seeds").read_text().split()[1260 if rehearsal else 160])
        (path / "seeds").write_text(str(seed) + "\n")
        try:
            matrix.checked([exe], path, timeout=1500, empty_range=edits.get("ham_U") == "0.d0" or label == "mala_global_tau",
                           hmc_alone=label.startswith("hmc_alone"))
            science_exact.verify(path, selected, seed, edits)
        finally:
            shutil.copytree(path, target / "run")
        return d
    return launch(exe, d)

def set_parameters(p, edits):
    """Apply namelist edits {name: value} to the parameter file p."""
    t = open(p).read()
    for k, v in edits.items():
        t, n = re.subn(r"(?mi)^(%s\s*=\s*)[^\s!]+" % re.escape(k), r"\g<1>%s" % v, t)
        if n == 0:   # key of &VAR_QMC that the Start file does not list
            t, n = re.subn(r"(?m)^(Ltau\s*=)", "%s = %s\n\\g<1>" % (k, v), t, count=1)
        if n == 0:
            sys.exit("cannot set %s" % k)
    open(p, "w").write(t)

def launch(exe, d, sets=None):
    """Run exe in d as the build needs it (ticket #91); the run's output ends up in d.  $ALF_TEST_BUILD (set by
    CMakeLists.txt from the build flags): serial (default) or MPI: one process in d; TEMPERING: two processes, one parameter set
    each (mpi_per_parameter_set = 1, the exchange steps of the parameters on: two chains at the same parameters, so the exchange
    is a valid move and the result is the serial one); PARALLEL_PARAMS: one process.  With tempering the model reads
    d/Temp_<g>/parameters (copied there with the acceleration file) and writes into d/Temp_<g>; the output of set 0 is moved to d.
    $ALF_TEST_MPIEXEC: the MPI launcher with its process-count flag.  sets (TEMPERING): one dictionary of edits per parameter
    set; the output then stays in Temp_<g>."""
    build = os.environ.get("ALF_TEST_BUILD", "serial")
    nproc = 1
    if build in ("TEMPERING", "PARALLEL_PARAMS"):
        p = os.path.join(d, "parameters")
        t, n = re.subn(r"(?mi)^(\s*mpi_per_parameter_set\s*=\s*)[^\s!]+", r"\g<1>1", open(p).read())
        if n != 1:
            sys.exit("cannot set mpi_per_parameter_set")
        open(p, "w").write(t)
        nproc = len(sets) if sets else 2 if build == "TEMPERING" else 1
        for g in range(nproc):
            os.mkdir(os.path.join(d, "Temp_%d" % g))
            for f in ("parameters", "accel"):
                if os.path.exists(os.path.join(d, f)):
                    shutil.copy(os.path.join(d, f), os.path.join(d, "Temp_%d" % g))
            if sets:
                set_parameters(os.path.join(d, "Temp_%d" % g, "parameters"), sets[g])
    cmd = [exe]
    if build != "serial":
        cmd = os.environ.get("ALF_TEST_MPIEXEC", "mpiexec -n").split() + [str(nproc), exe]
    r = subprocess.run(cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:]); sys.exit("ALF.out failed in %s (rc %d): %s" % (d, r.returncode, " ".join(cmd)))
    if build in ("TEMPERING", "PARALLEL_PARAMS") and not sets:
        for f in os.listdir(os.path.join(d, "Temp_0")):
            os.replace(os.path.join(d, "Temp_0", f), os.path.join(d, f))
    return d

NUMBER = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?)"
SCALAR_ROW = re.compile(r"\s*\d+\s+\(\s*%s\s*,\s*%s\s*\)\s+%s\s*$" % (NUMBER, NUMBER, NUMBER))

def bins(d, name, expect=None):
    """[(value, sign)] per bin of a scalar observable file (`N (re, im) sign` per line; the value is the bin mean of O*sign).
    Every line must hold finite numbers and there must be `expect` bins (default: NBin of d/parameters): a row that is left
    out would let a broken run pass (KNOWN_ISSUES CX18)."""
    path = os.path.join(d, name)
    if expect is None:
        expect = int(re.search(r"(?mi)^\s*NBin\s*=\s*(\d+)", open(os.path.join(d, "parameters")).read()).group(1))
    out = []
    for no, l in enumerate(open(path), 1):
        m = SCALAR_ROW.match(l)
        row = [float(x.replace("D", "E").replace("d", "e")) for x in m.groups()] if m else []
        if not row or not all(math.isfinite(x) for x in row):
            sys.exit("FAIL: %s, line %d is no bin of finite numbers: %s" % (path, no, l.strip()[:120]))
        out.append((row[0], row[2]))
    if len(out) != expect:
        sys.exit("FAIL: %s has %d bins, expected %d" % (path, len(out), expect))
    return out

def jackknife(b, skip=1):
    """Ratio estimator sum(value)/sum(sign) of the bins after the first `skip` ones, jackknife error (as ana.out)."""
    b = b[skip:]; n = len(b)
    sv = sum(x[0] for x in b); ss = sum(x[1] for x in b)
    mean = sv / ss
    j = [(sv - x[0]) / (ss - x[1]) for x in b]
    jm = sum(j) / n
    err = math.sqrt((n - 1) / n * sum((x - jm) ** 2 for x in j))
    return mean, err

def info_value(d, key):
    """Value after `key :` in the info file written by the run."""
    for l in open(os.path.join(d, "info")):
        if l.strip().startswith(key):
            return l.split(":", 1)[1].strip()
    sys.exit("info has no line %r" % key)
