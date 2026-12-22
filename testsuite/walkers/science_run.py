#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 acquisition, one immutable directory per attempt. See --help.
The ledger pins the integrated commit, both binaries, commands and every input.
"""
import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import science_analysis as analysis
import science_plan as plan
from science_plan import require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Prog.tests"))
import proc_run

REQUIRED = ("b363700de40537e462b007bcbec7f0fb1cc6b798", "ddd7fa9a187dd9daa2e1aa6260f4c8764d7d886a")
DRY = "NOT-DATA"
INPUTS = ("parameters", "accel", "seeds")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def input_hashes(folder):
    return {name + "_sha256": sha(folder / name) for name in INPUTS}


def make_inputs(repo, root, workload, ids, width, rng="fortran", seeds=None):
    """parameters, accel and seeds in the new folder root/run. ids by persistent ID; ALF reads them last line
    first. `root` must not exist, so that the shared test helper finds nothing to remove."""
    sys.path.insert(0, str(repo / "testsuite/walkers"))
    import resident_benchmark
    import resident_gate
    side, name = next((side, name) for label, side, name in plan.WORKLOADS if label == workload)
    case = resident_benchmark.workload(side, name)
    expected = dict(Mz=workload == "L4_mz0", Ltau=plan.LTAU[workload], L1=side, L2=side, Beta=2., Dtau=.1,
                    Nwrap=10, Phi_X=0., ham_T=1., ham_chem=0., ham_U=4., Checkerboard=True, Symm=True)
    require(expected == {k: v for k, v in case.edits.items() if k not in ("NBin", "NSweep")}
            and case.scheme == "standard", f"changed production workload {workload}")
    root.mkdir(parents=True, exist_ok=False)
    folder = resident_gate.setup(repo, root, "run", width, case, ids=ids,
                                 edits=dict(NBin=plan.BINS, NSweep=plan.NSWEEP), settings=['rng = "%s"' % rng],
                                 resident=False, disabled=False, strict=False)
    text = (folder / "parameters").read_text()
    if text.startswith("! accel: "):
        (folder / "parameters").write_text(text.partition("\n")[2])
    if seeds is not None:  # MPI: one walker per rank, rank c reads line N - c
        (folder / "seeds").write_text("".join("%d\n" % s for s in seeds))
    return folder


def new_attempt(base):
    """The next free attempt folder of `base`, created exclusively."""
    base.mkdir(parents=True, exist_ok=True)
    number = 1
    while (base / ("attempt%d" % number)).exists():
        number += 1
    folder = base / ("attempt%d" % number)
    folder.mkdir()
    return folder


def command(argv, folder, timeout, env=None):
    """Preserve both streams even for a nonzero exit. End outstanding ranks on failure."""
    env = dict(os.environ if env is None else env, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with open(folder / "stdout", "xb") as out, open(folder / "stderr", "xb") as err:
        try:
            process = proc_run.start(list(map(str, argv)), cwd=folder, env=env, stdout=out, stderr=err)
        except OSError as exc:
            return "not started: %s" % exc
        try:
            code = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            code = "timeout after %d s" % timeout
        finally:
            if process.returncode is None or (process.returncode and str(argv[0]) == "mpiexec"):
                proc_run.end(process)
    return code


def execute(exe, folder, key, ledger_sha, timeout=3600, prefix=()):
    """One process, once. The record is written after the run, over the files as the process left them."""
    require(not any((folder / n).exists() for n in ("record.json", "stdout", "info")), "already executed: %s" % folder)
    require(not list(folder.glob("conf*")), "restart files present before launch")
    argv = [*prefix, str(exe)]
    binary = sha(exe)
    started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    clock = time.perf_counter()
    code = command(argv, folder, timeout)
    record = dict(key=key, exit_code=code, binary_sha256=binary, ledger_sha256=ledger_sha, argv=argv,
                  host=platform.node(), started=started, seconds=time.perf_counter() - clock,
                  files={p.name: sha(p) for p in sorted(folder.iterdir()) if p.is_file()})
    with open(folder / "record.json", "x") as f:
        json.dump(record, f, indent=1)
    return record


def real_git(repo):
    def git(*args):
        # --work-tree: a worktree of a repository flagged core.bare otherwise refuses `status`
        done = subprocess.run(["git", "--no-optional-locks", "-C", str(repo), "--work-tree=" + str(repo), *args],
                              capture_output=True, text=True, timeout=60)
        require(done.returncode == 0, "git %s failed: %s" % (args[0], done.stderr.strip()))
        return done.stdout.strip()

    return git


def check_tree(git, commit):
    require(git("rev-parse", "HEAD") == commit, "HEAD is not the pinned commit %s" % commit)
    require(not git("status", "--porcelain", "--untracked-files=no"), "tracked files differ from HEAD")


def merged(git, commit, required):
    require(required and len(required) == 2 and len(set(required)) == 2, "--require-merged B11 B13")
    for sha_, base in zip(required, REQUIRED):
        require(re.fullmatch("[0-9a-f]{40}", sha_), "expected full ancestor SHA")
        git("merge-base", "--is-ancestor", base, sha_)
        git("merge-base", "--is-ancestor", sha_, commit)


def make_ledger(repo, exe, mpi_exe, runs, commit, compiler, git=None, required=REQUIRED, rehearsal=False):
    git = git or real_git(repo)
    if rehearsal:
        require(commit is None and runs.name == DRY, "unmarked rehearsal")
    else:
        require(re.fullmatch(r"[0-9a-f]{40}", commit), "--commit takes one full 40-digit sha")
        check_tree(git, commit)
        merged(git, commit, required)
    require(not (runs / "ledger.json").exists() and not (runs / "inputs").exists(), "ledger exists")
    cells, controls = {}, {}
    inputs = runs / "inputs"
    mapping = (plan.rehearsal_map if rehearsal else plan.seed_map)(plan.read_seeds(repo))
    for cell, (lines, ids) in mapping.items():
        workload, generator, _ = cell
        folder = make_inputs(repo, inputs / plan.key(cell), workload, ids, plan.OWNERS, generator)
        cells[plan.key(cell)] = dict(lines=lines, ids=list(ids), **input_hashes(folder))
        for i, name in enumerate(analysis.control_names(cell)):
            if generator == "fortran":
                folder = make_inputs(repo, inputs / "control" / name, workload, (ids[i],), 1)
            else:
                folder = make_inputs(repo, inputs / "control" / name, workload, ids[:1], 1, "philox",
                                     seeds=list(reversed(ids)))
            controls[name] = input_hashes(folder)
    with open(runs / "ledger.json", "x") as f:
        json.dump(dict(commit=commit, tree=None if rehearsal else git("rev-parse", "HEAD^{tree}"),
                       require_merged=[] if rehearsal else list(required), rehearsal=rehearsal,
                       compiler=compiler, host=platform.node(), device="none",
                       commands={"serial": [str(exe)], "mpi": ["mpiexec", "-n", "4", str(mpi_exe)]},
                       binary_sha256=sha(exe), control_binary_sha256=sha(mpi_exe),
                       seeds_sha256=plan.SEEDS_SHA256,
                       template_sha256=sha(repo / "Scripts_and_Parameters_files/Start/parameters"),
                       scripts=analysis.script_hashes(), cells=cells, controls=controls), f, indent=1)
    print("ledger: %d planned runs, %d controls, nothing run: %s" % (len(cells), len(controls), runs / "ledger.json"))


def load_ledger(repo, exe, runs, git=None):
    """Everything pinned is checked before anything is created."""
    raw = (runs / "ledger.json").read_bytes()
    books = json.loads(raw)
    require(books["scripts"] == analysis.script_hashes(), "the scripts are not the pinned ones")
    require(sha(exe) == books["binary_sha256"], "other binary than the ledger pins")
    require(platform.node() == books["host"], "other host than the ledger pins")
    git = git or real_git(repo)
    require(not books["rehearsal"], "rehearsal ledger cannot authorize acquisition")
    check_tree(git, books["commit"])
    merged(git, books["commit"], books["require_merged"])
    require(books["tree"] == git("rev-parse", "HEAD^{tree}"), "different tree")
    require(sha(books["commands"]["mpi"][-1]) == books["control_binary_sha256"], "other MPI binary")
    require(books["commands"]["serial"] == [str(exe)] and books["commands"]["mpi"][:-1] == ["mpiexec", "-n", "4"],
            "different command")
    require(books["template_sha256"] == sha(repo / "Scripts_and_Parameters_files/Start/parameters"), "template")
    mapping = plan.seed_map(plan.read_seeds(repo))
    require(set(books["cells"]) == set(map(plan.key, mapping)) and
            set(books["controls"]) == {n for c in mapping for n in analysis.control_names(c)}, "ledger rows")
    for c, (lines, ids) in mapping.items():
        row = books["cells"][plan.key(c)]
        require((row["lines"], row["ids"]) == (lines, list(ids)), "pinned seed order")
    for prefix, table in (("", books["cells"]), ("control/", books["controls"])):
        for name, entry in table.items():
            for key, value in input_hashes(runs / "inputs" / (prefix + name) / "run").items():
                require(value == entry[key], "%s%s: %s differ from the ledger" % (prefix, name, key[:-7]))
    return books, hashlib.sha256(raw).hexdigest()


def one(exe, runs, name, ledger_sha, again, prefix=()):
    """A new attempt of one planned process, unless it has one and `again` is not set."""
    base = runs / name
    if base.is_dir() and any(base.glob("attempt*")) and not again:
        print(name, "has an attempt, not run again")
        return None
    folder = new_attempt(base)
    for item in INPUTS:
        shutil.copyfile(runs / "inputs" / name / "run" / item, folder / item)
    record = execute(exe, folder, name, ledger_sha, prefix=prefix)
    print(name, folder.name, "exit", record["exit_code"], "%.1f s" % record["seconds"], flush=True)
    return folder


def planned(only):
    wanted = [c for c in plan.cells() if not only or plan.key(c) == only]
    require(wanted, "unknown cell %s" % only)
    return wanted


def run_cells(repo, exe, runs, only=None, again=False, git=None):
    wanted = planned(only)
    _, ledger_sha = load_ledger(repo, exe, runs, git)
    for cell in wanted:
        one(exe, runs, plan.key(cell), ledger_sha, again)


def controls(repo, exe, runs, only=None, again=False, git=None):
    wanted = planned(only)
    books, ledger_sha = load_ledger(repo, exe, runs, git)
    for cell in wanted:
        launch_controls(books, cell, runs, ledger_sha, again)


def launch_controls(books, cell, runs, ledger_sha, again):
    argv = books["commands"]["mpi" if cell[1] == "philox" else "serial"]
    for name in analysis.control_names(cell):
        one(Path(argv[-1]), runs, "control/" + name, ledger_sha, again, argv[:-1])


def rehearse(repo, exe, mpi, root):
    runs = root / DRY
    make_ledger(repo, exe, mpi, runs, None, DRY, rehearsal=True)
    books = json.loads((runs / "ledger.json").read_text())
    digest = sha(runs / "ledger.json")
    mapping = plan.rehearsal_map(plan.read_seeds(repo))
    for cell in mapping:
        one(exe, runs, plan.key(cell), digest, False)
        launch_controls(books, cell, runs, digest, False)
    return analysis.analyse(books, runs, mapping, digest)


def dry(repo, exe, runs, first_line):
    """A full-size replicate and its controls per workload, on seeds never to be used as data. No values printed."""
    seeds = plan.read_seeds(repo)
    last = first_line + 4 * len(plan.WORKLOADS) - 1
    used = ((1, plan.LAST_LINE),) + plan.USED_NOT_DATA
    require(first_line > plan.LAST_LINE and last <= len(seeds) and all(last < a or first_line > b for a, b in used),
            "dry seed lines must lie after line 581 and be unused so far: %s" % (used,))
    root = new_attempt(runs / DRY)
    books = dict(binary_sha256=sha(exe), host=platform.node(), commit=None, controls={})
    for index, (workload, _, _) in enumerate(plan.WORKLOADS):
        lines = range(first_line + 4 * index, first_line + 4 * index + 4)
        ids = plan.ids(seeds, lines)
        cell = (workload, "fortran", 0)
        processes = [(plan.key(cell), ids)] + [("control/" + n, (ids[i],))
                                               for i, n in enumerate(analysis.control_names(cell))]
        entries = {}
        for name, by_id in processes:
            make_inputs(repo, root / "inputs" / name, workload, by_id, len(by_id))
            folder = one(exe, root, name, "dry", False)
            entries[name] = input_hashes(folder)
        books["controls"].update({n[len("control/"):]: e for n, e in entries.items() if n.startswith("control/")})
        folder = root / plan.key(cell) / "attempt1"
        analysis.check_run(folder, cell, dict(ids=list(ids), **entries[plan.key(cell)]), books, "dry")
        analysis.check_control(root, cell, ids, books, "dry")
        print("%s %s seed lines %d-%d: run and one-owner control checks passed" % (
            DRY, workload, lines[0], lines[-1]), flush=True)


# A stand-in for ALF with the files the checks read. Owner values depend on the seed; the group writes their mean.
FAKE = r'''#!/usr/bin/env python3
import re, sys
p = open("parameters").read()
get = lambda k: int(re.findall(r"(?mi)^\s*%s\s*=\s*(\d+)" % k, p)[0])
n, sites = get("N_walkers"), get("L1") * get("L2")
seeds = [int(x) for x in open("seeds")][::-1][:n]
for i, s in enumerate(seeds):
    open("confout_%d" % i, "w").write("%d\n" % s)
def row(name, b):
    v = [1.0 if name == "Part" else (s % 997) / 997.0 + 0.001 * b for s in seeds]
    return "2 (%.17e,0.0) 1.0\n" % (sites * sum(v) / n)
for name in ("Ener", "Kin", "Pot", "Part"):
    open(name + "_scal", "w").write("".join(row(name, b) for b in range(10)))
info = [" RNG requested=fortran effective=fortran stream=1 state=1", " RNG mode=fresh input=none"]
info += [" No initial configuration, Seed_in %d" % s for s in seeds]
info += [" Sweeps : 10", " Bins : 10"]
if n > 1:
    info += [" Walkers (chains) per process : %d" % n, " walker_group_size    = %d   (file)" % n,
             " Walker groups, slices done in one slot call per group: 4000",
             " Walker groups, equal-time measurements in one slot call per group: 3900"]
open("info", "w").write("\n".join(info + [" This executable represents commit @COMMIT@ of branch x .",
                                          " FIN TIME: fake", ""]))
print("on-stdout")
print("on-stderr", file=sys.stderr)
'''


def selftest(repo):
    repo = Path(repo).resolve()
    commit = "0123456789abcdef0123456789abcdef01234567"
    state = {"HEAD": commit, "status": ""}

    def git(*args):
        return state["status"] if args[0] == "status" else (state["HEAD"] if args[1] == "HEAD" else "t" * 40)

    def rejected(label, check, reason):
        try:
            check()
        except ValueError as exc:
            require(re.search(reason, str(exc)), "%s: wrong reason %s" % (label, exc))
            print("Detected " + label)
            return
        raise ValueError("missed planted error: " + label)

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        fake, mpi = tmp / "ALF.out", tmp / "ALF-mpi.out"
        source = FAKE.replace("@COMMIT@", commit[:8])
        fake.write_text(source)
        fake.chmod(0o755)
        mpi.write_text("mpi")
        runs = tmp / "runs"
        make = lambda where, sha_, git_=git: make_ledger(repo, fake, mpi, where, sha_, "selftest", git_)
        rejected("short commit", lambda: make(tmp / "n1", commit[:8]), "40-digit")
        rejected("other commit than HEAD", lambda: make(tmp / "n2", "f" * 40), "HEAD")
        state["status"] = " M Prog/main.F90"
        rejected("dirty tree", lambda: make(tmp / "n3", commit), "differ")
        state["status"] = ""
        rejected("the real checkout at another commit", lambda: make(tmp / "n4", commit, None), "HEAD|git")
        make(runs, commit)
        books = json.loads((runs / "ledger.json").read_text())
        require(len(books["cells"]) == 96 and len(books["controls"]) == 2 * 24 * 4 + 2 * 24 and
                not list(runs.glob("L*")), "the ledger runs nothing")
        require(set(books["scripts"]) == set(analysis.SCRIPTS), "scripts hashed")
        seeds = (runs / "inputs/L4_mz0/fortran/r00/run/seeds").read_text().split()
        require(seeds == [str(s) for s in reversed(books["cells"]["L4_mz0/fortran/r00"]["ids"])], "seed order")
        parameters = (runs / "inputs/L4_mz0/fortran/r00/run/parameters").read_text()
        accel = (runs / "inputs/L4_mz0/fortran/r00/run/accel").read_text()
        for name, value in dict(L1=4, NBin=10, NSweep=10, Nwrap=10, N_walkers=4, Ltau=0).items():
            require(re.search(r"(?mi)^\s*%s\s*=\s*%s\b" % (name, value), parameters), "parameter " + name)
        require('rng = "fortran"' in accel and "walker_group_size = 4" in accel and "gpu_" not in accel, accel)
        rejected("second ledger", lambda: make(runs, commit), "exists")

        cell = "L4_mz0/fortran/r00"
        go = lambda again=False, only=cell: run_cells(repo, fake, runs, only, again, git)
        fake.write_text(source.replace('print("on-stdout")', 'print("FIRST-FAILURE", file=sys.stderr); sys.exit(3)'))
        rejected("altered binary", go, "binary")
        fake.write_text(source)
        go()
        controls(repo, fake, runs, cell, False, git)
        first = runs / cell / "attempt1"
        require((first / "stdout").read_text() == "on-stdout\n" and (first / "stderr").read_text() == "on-stderr\n",
                "merged streams")
        rejected("second execution of an attempt", lambda: execute(fake, first, cell, "x"), "already")
        kept = (first / "record.json").read_bytes()
        go()
        controls(repo, fake, runs, cell, False, git)
        require([p.name for p in (runs / cell).glob("attempt*")] == ["attempt1"], "no silent rerun")
        go(True)
        controls(repo, fake, runs, cell, True, git)
        require((runs / cell / "attempt2/record.json").exists() and (first / "record.json").read_bytes() == kept,
                "a second attempt leaves the first")
        require(len(list((runs / "control/L4_mz0/r00").glob("owner*/attempt2"))) == 4, "second control attempts")
        ids = books["cells"][cell]["ids"]
        ledger_sha = sha(runs / "ledger.json")
        analysis.check_run(first, ("L4_mz0", "fortran", 0), books["cells"][cell], books, ledger_sha)
        analysis.check_control(runs, ("L4_mz0", "fortran", 0), ids, books, ledger_sha)
        print("runner output passes the analysis checks and its one-owner control")

        require(planned("L4_mz0/philox/r00") == [("L4_mz0", "philox", 0)], "Philox arm")
        mpi.write_text("changed")
        rejected("altered MPI binary", go, "MPI binary")
        mpi.write_text("mpi")
        other = "L4_mz0/fortran/r01"
        state["HEAD"] = "f" * 40
        rejected("moved HEAD", lambda: go(only=other), "HEAD")
        state["HEAD"] = commit
        for label, change, reason in (("changed script", ("scripts", "science_plan.py"), "scripts"),
                                      ("other host", ("host",), "host")):
            altered = json.loads((runs / "ledger.json").read_text())
            table = altered
            for k in change[:-1]:
                table = table[k]
            table[change[-1]] = "0"
            where = tmp / label.replace(" ", "_")
            where.mkdir()
            (where / "ledger.json").write_text(json.dumps(altered))
            rejected(label, lambda: run_cells(repo, fake, where, other, False, git), reason)
        target = runs / "inputs" / other / "run/parameters"
        target.write_text(target.read_text() + "\n")
        rejected("altered input", lambda: go(only=other), "parameters")
        require(not (runs / other).exists(), "a refused call creates nothing")

        for label, line in (("dry run on cohort seeds", 578), ("dry run on used seeds", 600), ("review seeds", 1100)):
            rejected(label, lambda: dry(repo, fake, tmp / "dry", line), "unused")
        fake.write_text(source.replace('print("on-stdout")', 'print("FIRST-FAILURE", file=sys.stderr); sys.exit(3)'))
        for _ in range(2):
            rejected("failing dry run", lambda: dry(repo, fake, tmp / "dry", 2001), "exit code")
        require([p.name for p in sorted((tmp / "dry" / DRY).iterdir())] == ["attempt1", "attempt2"]
                and "FIRST-FAILURE" in (tmp / "dry" / DRY / "attempt1/L4_mz0/fortran/r00/attempt1/stderr").read_text(),
                "a second call keeps the first failure")
    print("science_run selftest passed")


def main():
    if sys.argv[1:2] == ["selftest"]:
        return selftest(sys.argv[2])
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=("ledger", "run", "control", "dry"))
    ap.add_argument("repo"); ap.add_argument("exe"); ap.add_argument("runs")
    ap.add_argument("--commit"); ap.add_argument("--compiler"); ap.add_argument("--mpi-exe")
    ap.add_argument("--require-merged", nargs=2, metavar=("B11", "B13"))
    ap.add_argument("--cell"); ap.add_argument("--new-attempt", action="store_true")
    ap.add_argument("--first-line", type=int)
    a = ap.parse_args()
    repo, exe, runs = Path(a.repo).resolve(), Path(a.exe).resolve(), Path(a.runs).resolve()
    if a.action == "ledger":
        require(a.commit and a.compiler and a.mpi_exe, "--commit, --compiler and --mpi-exe are required")
        make_ledger(repo, exe, Path(a.mpi_exe).resolve(), runs, a.commit, a.compiler, required=a.require_merged)
    elif a.action == "run":
        run_cells(repo, exe, runs, a.cell, a.new_attempt)
    elif a.action == "control":
        controls(repo, exe, runs, a.cell, a.new_attempt)
    else:
        require(a.first_line, "--first-line is required")
        dry(repo, exe, runs, a.first_line)


if __name__ == "__main__":
    main()
