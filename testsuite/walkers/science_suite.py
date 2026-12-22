#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 (#376) acquisition and B16 table. Each session occupies a new folder under --keep.
Run controls, cpu, initial, device and ensemble, then report. --rehearse omits real offload and cannot earn credit.
"""
import argparse
import contextlib
import json
import os
import platform
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path

import restart_matrix as matrix
import science_device as device
import science_exact as exact
import science_plan as plan
import science_run as runner
import walker_reference as ref
from science_plan import require

ITEMS = ("finite temperature", "projector", "mixed updates", "complex equal and displaced bins", "signs",
         "counts", "width changes", "MPI layouts", "text and HDF5", "incompatibilities", "next words",
         "physical quantities", "split and cross-backend", "natural and forced", "negative controls",
         "denominators and production screen", "independent review")
LIMITS = {1: 900, 2: 3600, 3: 1800, 4: 1800, 5: 900, 6: 600}
ROOT = Path(__file__).resolve().parents[2]


def catalog(phase):
    """Key -> generator, driver, positional arguments, acceptance items, device step."""
    rows = {}

    def add(key, driver, params, items, step=0):
        name = f"{rng}-{key}" if rng else key
        require(name not in rows, f"duplicate row {name}")
        rows[name] = dict(rng=rng, driver=driver, args=list(params), items=list(items), step=step)

    rng = None
    if phase == "ensemble":
        add("cohort", "cohort", (), (1, 4, 5, 6, 8, 12, 16))
        return rows
    if phase == "controls":
        for build in ("cpu", "mpi", "h5", "mh"):
            add(build, "ctest", (build,), (3, 5, 6, 9, 10, 11, 15))
        for build in ("dev", "dh"):
            add(build, "ctest", (build,), (3, 9, 10, 11, 15))
        add("fock", "fock", (), (1, 12))
        return rows
    for rng in plan.GENERATORS:
        if phase == "cpu":
            for case in ref.CASES:
                items = (2,) if case == "projector" else (3,) if case == "mixed" else (1,)
                refused = rng == "philox" and case == "fields"
                add("a1-" + case, "a1", (case,), (10, 15) if refused else (*items, 4, 6, 7, 15))
            for name in exact.PROGRAMS:
                refused = rng == "philox" and name in ("mala-sequential", "mala-tau")
                add("exact-" + name, "exact", (name,), (10, 15) if refused else (1, 5, 12, 15))
        if phase != "device":
            for fmt in matrix.FORMATS:
                for case in matrix.HOST:
                    extra = (2,) if case == "projector" else (3,) if case == "mixed" else (1,)
                    add(f"{fmt}-{case}", "split", (fmt, case), (*extra, 4, 5, 6, 7, 9, 11, 12, 13))
                if phase != "cpu":
                    continue
                for case in matrix.CROSS:
                    for n, m in matrix.LAYOUTS:
                        add(f"{fmt}-{case}-{n}to{m}", "mpi", (fmt, case, n, m), (4, 6, 8, 9, 11, 13))
                if rng == "fortran":
                    add(f"{fmt}-retain", "retain", (fmt, "mz1"), (9, 11, 13))
                if rng == "philox":
                    for mala in (False, True):
                        add(f"{fmt}-cache-mala-{mala}", "continuous", (fmt, "mz1", mala), (3, 4, 6, 9, 11, 13))
                for fault in (("import", "rng", "swap", "damage") if rng == "philox" else ("import", "rng")):
                    add(f"{fmt}-{fault}", "fault", (fmt, "mz1", fault), (9, 10, 15))
        if phase == "cpu":
            continue
        for mz in (True, False):
            for width in (1, 2, 4):
                add(f"free-{mz}-{width}", "free", (mz, width), (1, 4, 5, 12, 15), 1)
        for index in range(2):
            for width in (0, 1, 2, 4):
                add(f"ring-{index}-{width}", "ring", (index, width), (1, 5, 6, 12, 15), 2)
        for case in device.NATURAL:
            for mode in (1, 2, 4, "reverse", "perturb", "split"):
                add(f"natural-{case}-{mode}", "natural", (case, mode), (1, 4, 6, 7, 12, 14), 3)
            for width in (1, 2, 4):
                add(f"forced-{case}-{width}", "replay", (case, width), (4, 6, 12, 14, 15), 4)
        for fmt in matrix.FORMATS:
            for case in matrix.CROSS:
                for route in ("HH", "DD", "HD", "DH"):
                    add(f"{fmt}-{case}-{route}", "cross", (fmt, case, route), (4, 5, 6, 7, 9, 11, 12, 13), 5)
                for route in ("HD", "DH"):
                    add(f"forced-{fmt}-{case}-{route}", "forced_cross", (fmt, case, route), (9, 11, 13, 14), 5)
    return dict(sorted(rows.items(), key=lambda item: item[1]["step"]))


def dispatch(args, root, row, diag=False):
    driver, rng, params = row["driver"], row["rng"], row["args"]
    if driver == "cohort":
        binary, mpi = args.cpu / "Prog/ALF.out", args.mpi / "Prog/ALF.out"
        if args.rehearse:
            result = runner.rehearse(args.repo, binary, mpi, root)
        else:
            runner.make_ledger(args.repo, binary, mpi, root, args.commit, args.compiler, required=args.require_merged)
            runner.run_cells(args.repo, binary, root)
            runner.controls(args.repo, binary, root)
            ledger = root / "ledger.json"
            result = runner.analysis.analyse(json.loads(ledger.read_text()), root,
                                             plan.seed_map(plan.read_seeds(args.repo)), runner.sha(ledger))
        matrix.write_json(root / "screen.json", result)
        require(result["verdict"] == "PASS", result["verdict"])
        return
    if driver == "ctest":
        build = getattr(args, params[0])
        names = ["philox-owners"]
        if build in (args.dev, args.dh):
            names.append("restart-philox-device")
            if build == args.dev:
                names.append("walkers-mixed-restore")
        else:
            names.extend("restart-" + key for key in ("preflight", "steps", "import", "philox"))
            names.extend("walkers-observables-" + key for key in
                         ("controls", "ownership", "order", "empty-rank", "global-only", "no-updates"))
            names.extend(["walkers-rng-state", "walkers-saved-seed",
                          "philox-owners-mpi" if build in (args.mpi, args.mh) else "walkers-progress"])
        if build == args.cpu:
            names.extend(["mala-measurement-cache", "mala-measurements", "mala-restart", "mala-restart-exact",
                          "mala-cache-identity", "walkers-continuous", "walkers-controls", "walkers-probe-controls",
                          "science-controls", "science-plan", "science-runner", "science-analysis-selftest",
                          "science-v2-decode"])
        cmd = ["ctest", "--test-dir", build / "testsuite/check", "-V", "-R", "^(" + "|".join(names) + ")$"]
        rc = runner.command(cmd, root, 5400)
        log = (root / "stdout").read_text()
        passed = re.findall(r"Test +#\d+: (\S+) +[.]+ +Passed ", log)
        matrix.write_json(root / "checks.json", dict(command=list(map(str, cmd)), planned=names, passed=passed, exit=rc))
        require(rc == 0 and sorted(passed) == sorted(names), f"{params[0]} CTest missing or failed, rc={rc}")
        return
    if driver == "fock":
        require(runner.command([sys.executable, args.repo / "testsuite/Exact.tests/ref_hubbard_fock.py",
                                "--check"], root, 300) == 0, "Fock vs enumeration")
        return
    if driver == "exact":
        return exact.exact(args, root, rng, *params)
    if driver in ("split", "mpi", "retain", "fault", "cross", "forced_cross", "continuous"):
        fmt, label, *extra = params
        run = matrix.Run(args, root, rng, ref.CASES[label], fmt, diag=diag)
        if driver in ("cross", "forced_cross"):
            return getattr(device, driver)(run, *extra)
        if driver == "continuous":
            return matrix.continuous(run, *extra)
        if driver == "fault":
            return matrix.incompatible(run, *extra)
        return matrix.host_split(run, extra, driver == "retain")
    case = ref.CASES[params[0]] if driver in ("a1", "natural", "replay") else None
    run = matrix.Run(args, root, rng, case, first=1241 if args.rehearse else 151, diag=diag)
    if driver == "a1":
        return matrix.a1(run)
    if driver in ("free", "ring"):
        return getattr(device, driver)(run, *params)
    return getattr(device, driver)(run, params[1])


class Infrastructure(Exception):
    pass


def offload(info):
    if not (re.search(r"GPU execution observed .*target=device ", info) and
            re.search(r"GPU work stabilise calls=[1-9]\d* width=\d+ offload_width=[1-9]", info)):
        raise Infrastructure("no observed device kernel")


def rtx():
    def query(field):
        try:
            return subprocess.check_output(["nvidia-smi", "--query-" + field, "--format=csv,noheader,nounits"],
                                           timeout=15, text=True).strip()
        except (OSError, subprocess.SubprocessError) as exc:
            raise Infrastructure(str(exc)) from exc

    card = query("gpu=name,uuid,driver_version,utilization.gpu")
    if (not card.split(",")[0].endswith("RTX 4060") or "\n" in card or query("compute-apps=pid") or card.split(",")[-1].strip() != "0"):
        raise Infrastructure(f"wrong, unreadable or busy GPU {card}")
    return card


def configure(args):
    args.repo = ROOT
    for name in ("cpu", "mpi", "h5", "mh", "dev", "dh"):
        setattr(args, name, args.builds.resolve() / name)
    args.guard = None
    args.target = args.phase
    if args.phase in ("cpu", "initial", "device"):
        probe = (args.cpu if args.phase == "cpu" else args.dev) / "testsuite/check"
        paths = (probe / "Lowrank.tests/walkers-seed-layout", probe / "GPU.tests/resident-seed-layout")
        args.seed_probe = next(p for p in paths if p.is_file())
        args.layout = ref.seed_layout(args.seed_probe)
        if args.phase != "device":
            args.reader = matrix.review_reader(args.decoder)


def pins(args):
    files = []
    builds = ("dev", "dh") if args.phase in ("initial", "device") else ("cpu", "mpi", "h5", "mh")
    if args.phase == "controls":
        builds += ("dev", "dh")
    if args.phase == "ensemble":
        builds = ("cpu", "mpi")
    for name in builds:
        base = getattr(args, name)
        files.append(base / "Prog/ALF.out")
        if args.phase != "ensemble":
            files.append(base / "testsuite/check/Lowrank.tests/restart-seed")
        if name in ("h5", "mh", "dh"):
            files.append(base / "testsuite/check/Prog.tests/restart-h5tool")
        if name == "dev":
            files.append(base / "testsuite/check/GPU.tests/resident-reverse")
    if hasattr(args, "seed_probe"):
        files.append(args.seed_probe)
    if hasattr(args, "reader"):
        files.append(args.decoder)
    if args.phase in ("cpu", "initial", "device"):
        files.append(Path(matrix.v2.h5tool()).resolve())
    if not args.rehearse:
        for repo in [args.repo] + [getattr(args, b) for b in builds]:
            git = runner.real_git(repo)
            runner.check_tree(git, args.commit)
            runner.merged(git, args.commit, args.require_merged)
    return {str(p): runner.sha(p) for p in files}


def scripts():
    files = [p for d in ("walkers", "Exact.tests", "Prog.tests", "GPU.tests", "Lowrank.tests", "MALA.tests")
             for p in (ROOT / "testsuite" / d).glob("*.py")]
    files += [ROOT / "Scripts_and_Parameters_files/Start" / p for p in ("parameters", "seeds")]
    return {str(p.relative_to(ROOT)): runner.sha(p) for p in sorted(files)}


def run_row(args, directory, key, row, diag=False):
    root = directory / key
    root.mkdir()
    error = None
    with (root / "log").open("x") as log, contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
        try:
            dispatch(args, root, row, diag)
        except Infrastructure:
            raise
        except Exception as exc:
            traceback.print_exc()
            error = f"{type(exc).__name__}: {exc}"
    result = dict(key=key, passed=error is None, reason=error, diagnostic=diag,
                  files={str(f.relative_to(root)): runner.sha(f) for f in root.rglob("*") if f.is_file()})
    matrix.write_json(root / "result.json", result)
    print(key, error or "PASS", flush=True)
    return result["passed"]


def seed_book(rehearse):
    """1-based Start lines in logical ID order, shared only by paired paths."""
    seeds = plan.read_seeds(ROOT)
    a, b, c = (1241, 1251, 1261) if rehearse else (151, 101, 161)
    lines = {"a1_and_resident": [a+3, a+2, a+1, a], "perturb": [a+3, a+4, a+1, a],
             "matrix": [b+3, b+2, b+1, b], "import": [b+8, b+7, b+6, b+5], "hmc_cache": [b], "exact": [c]}
    return {key: dict(lines=ids, seeds=[seeds[i-1] for i in ids]) for key, ids in lines.items()}


def acquire(args):
    gpu = args.phase == "device"
    if gpu:
        import fcntl
        require(not args.rehearse and args.lock and os.environ.get("OMP_TARGET_OFFLOAD") == "MANDATORY",
                "device acquisition requires the manager's lock and mandatory offload")
        require("25.5" in args.compiler and "cc89" in args.compiler, "planned NVHPC 25.5 cc89 build")
        require(not any("NOTIFY" in k for k in os.environ), "disable NOTIFY")
        lock = args.lock.open("a")
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        card = rtx()
    configure(args)
    directory = args.keep / args.phase
    directory.mkdir(parents=True)
    rows = catalog(args.phase)
    metadata = dict(phase=args.phase, command=sys.argv, commit=args.commit, require_merged=args.require_merged,
                    compiler=args.compiler, host=platform.node(), rehearsal=args.rehearse, files=pins(args),
                    scripts=scripts(), rows=rows, seeds=seed_book(args.rehearse), start=time.time())
    if gpu:
        metadata.update(gpu=card, offload="MANDATORY", lock=str(args.lock.resolve()), limits=LIMITS)
    matrix.write_json(directory / "plan.json", metadata)
    problems = []
    failed = []
    step = -1
    observed = False

    def observe(info):
        nonlocal observed
        offload(info)
        observed = True

    args.offload = observe

    def guard():
        if time.monotonic() > deadline:
            raise Infrastructure(f"S{step} timeout")
        if rtx() != metadata["gpu"]:
            raise Infrastructure("GPU identity changed")
        seconds = deadline - time.monotonic()
        if seconds <= 0:
            raise Infrastructure(f"S{step} timeout")
        return seconds

    for key, row in rows.items():
        if gpu and row["step"] != step:
            if step != -1:
                guard()
            if step == 1 and not observed:
                raise Infrastructure("S1 did not demonstrate offload")
            step = row["step"]
            deadline = time.monotonic() + LIMITS[step]
            args.guard = guard
        if not run_row(args, directory, key, row):
            problems.append(key)
            if gpu and (row["driver"] != "ring" or row["args"][1]):
                failed.append(key)
    if gpu:
        guard()
        step = 6
        deadline = time.monotonic() + LIMITS[step]
        for key in failed:
            run_row(args, directory, "diag-" + key, rows[key], True)
        if failed:
            guard()
    require(pins(args) == metadata["files"] and scripts() == metadata["scripts"], "changed acquisition inputs")
    matrix.write_json(directory / "end.json", dict(failed=problems, diagnostics=failed, end=time.time(),
                      plan=runner.sha(directory / "plan.json"),
                      results={k: runner.sha(directory / k / "result.json") for k in
                               [*rows, *("diag-" + k for k in failed)]}))
    print(args.phase, len(rows), "failed", len(problems))
    return int(bool(problems))


def score(root, key, digest, diagnostic=False):
    result = root / key / "result.json"
    require(runner.sha(result) == digest, "changed result")
    value = json.loads(result.read_text())
    require(value["key"] == key and value["diagnostic"] is diagnostic, "diagnostic or other key")
    require("log" in value["files"], "no log")
    found = {str(f.relative_to(result.parent)) for f in result.parent.rglob("*") if f.is_file() and f != result}
    require(found == set(value["files"]), "evidence inventory changed")
    for name, expected in value["files"].items():
        require(runner.sha(result.parent / name) == expected, f"changed evidence {name}")
    return value


LIMITATIONS = {
    "Philox type 4 fields (refusal tested)": [1, 4],
    "Philox sequential MALA (refusal tested)": [3, 12],
    "Philox global-tau MALA (refusal tested)": [3, 12],
    "MPI resident execution": [8, 13],
    "Device projector": [2, 13],
    "Device mixed and continuous updates": [3, 13],
    "Legacy per-owner counters and cache identity": [6, 9],
    "Independent projector reference": [2, 12],
    "Independent non-unit sign reference": [5, 12],
    "Philox separate process preserving a nonzero ID (MPI 4x1 is SELF)": [8, 12],
}


def category(error):
    if not error:
        return None
    if any(t in error for t in ("stream corruption", "wrong stream", "stream cursor", "stream owner")):
        return "stream"
    if "trajectory divergence" in error:
        return "trajectory"
    if any(token in error.lower() for token in ("physical", "weight", "acceptance", "precision",
                                                "nonfinite", "outside predeclared", "mismatch", "exceeds")):
        return "numerical"
    return "other"


def paired(rows):
    """Align only runs using the same seeds, route, width and forcing schedule."""
    outcomes = {r["key"]: (category(r["failure"]) or "PASS") if r["attempted"] else "missing" for r in rows}
    pairs = []
    for key, forced in outcomes.items():
        if "-forced-" not in key:
            continue
        natural = key.replace("-forced-", "-" if key.endswith(("-HD", "-DH")) else "-natural-", 1)
        pairs.append(dict(natural_key=natural, forced_key=key,
                          natural=outcomes.get(natural, "missing"), forced=forced))
    return pairs


def table(root, rows, rehearsal, diagnostics):
    """B16 uses the complete inventory. Diagnostic successes never enter the default totals."""
    failures = {name: [] for name in ("missing", "stream", "trajectory", "numerical", "other")}
    for row in rows:
        error = row["failure"]
        if error:
            kind = category(error) if row["attempted"] else "missing"
            failures[kind].append(row)
    matrix.write_json(root / "failures.json", failures)
    matrix.write_json(root / "diagnostics.json", diagnostics)
    matrix.write_json(root / "paired.json", paired(rows))
    matrix.write_json(root / "limits.json", dict(unsupported=LIMITATIONS, hardware_untested=["RTX 4060"] if rehearsal else [],
                      prior=["G7/G9", "#357", "RG14", "MG11"], interpretation=runner.analysis.NOTE))
    label = "NOT-DATA" if rehearsal else "B16"
    bad = False
    with (root / (label + ".tsv")).open("x") as out:
        print("mode", "item", "name", "evidence", "planned", "attempted", "passed", "failed", "missing",
              "unsupported", "status", sep="\t", file=out)
        for i, name in enumerate(ITEMS, 1):
            part = [r for r in rows if i in r["items"]]
            attempted = sum(r["attempted"] for r in part)
            passed = sum(not r["failure"] and r["attempted"] for r in part)
            limits = [k for k, ids in LIMITATIONS.items() if i in ids]
            evidence = f"A{i}.json"
            matrix.write_json(root / evidence, dict(required=part, unsupported=limits))
            status = "PASS" if part and passed == len(part) else "FAIL"
            bad |= status == "FAIL"
            fields = (f"A{i}", name, evidence, len(part), attempted, passed, attempted-passed,
                      len(part)-attempted, len(limits), status)
            print(label, *fields, sep="\t", file=out)
            print(*fields)
    return int(bad)


def report(args):
    rows, diagnostics = [], []
    phases = ["controls", "cpu", "initial", "ensemble"]
    if not args.rehearse:
        phases.append("device")
    invalid = (ValueError, KeyError, TypeError, OSError)
    for phase in phases:
        root = args.keep / phase
        wanted = catalog(phase)
        issue = None
        try:
            book = json.loads((root / "plan.json").read_text())
            end = json.loads((root / "end.json").read_text())
            require(end["plan"] == runner.sha(root / "plan.json") and book["rows"] == wanted and
                    book["phase"] == phase and book["rehearsal"] == args.rehearse and book["commit"] == args.commit
                    and book["seeds"] == seed_book(args.rehearse) and book["scripts"] == scripts()
                    and book["require_merged"] == args.require_merged, "wrong ledger")
            extra = ["diag-" + k for k in end["diagnostics"]]
            require(set(end["results"]) == set(wanted) | set(extra), "result inventory")
            for key in extra:
                require(phase == "device" and key[5:] in wanted, "unexpected diagnostic")
                value = score(root, key, end["results"][key], diagnostic=True)
                diagnostics.append(dict(key=key, passed=value["passed"], reason=value["reason"],
                                        file=f"device/{key}/result.json"))
        except invalid as exc:
            issue = str(exc) or "invalid ledger"
        for key, row in wanted.items():
            error = issue
            path = root / key / "result.json"
            if not error:
                try:
                    value = score(root, key, end["results"][key])
                    require(value["passed"] is (key not in end["failed"]), "outcome disagrees with ledger")
                    if not value["passed"]:
                        error = value["reason"] or "failed"
                except invalid as exc:
                    error = str(exc) or "invalid evidence"
            rows.append(dict(key=phase + "/" + key, items=row["items"], attempted=path.exists(), failure=error,
                             file=str(path.relative_to(args.keep))))
    rows.append(dict(key="independent-review", items=[17], attempted=False, failure="owner review outstanding",
                     file="independent-review"))
    return table(args.keep, rows, args.rehearse, diagnostics)


def walker_check(args):
    """Stand-alone checks. They do not produce a session ledger or earn acquisition credit."""
    require(args.a1 != bool(args.resident_check) and not (args.baseline_exe or args.scenarios or args.refused_build
            or args.resident_debug or args.mixed_restore or args.resident_lattice), "choose A1 or a resident check")
    require(not args.a1 or not (args.gpu_build or args.resident), "B14 A1 uses the CPU text build")
    rng = args.rng or "fortran"
    require(not args.a1 or rng != "philox" or args.mpi_exe, "Philox A1 requires --mpi-exe for MPI 4x1")
    require(not args.resident_check or args.resident == "initial", "use science_suite device for locked offload")
    args.phase = "cpu" if args.a1 else "initial"
    args.repo = Path(args.repo).resolve()
    args.target = args.phase
    args.guard = None
    require(args.seed_probe, "--seed-probe is required")
    args.layout = ref.seed_layout(args.seed_probe)
    args.exe_override = Path(args.exe).resolve()
    args.cpu = args.dev = args.exe_override.parents[1]
    args.mpi_override = Path(args.mpi_exe).resolve() if args.mpi_exe else None
    args.mpi = args.mpi_override.parents[1] if args.mpi_override else None
    args.keep = Path(args.work).resolve()
    args.keep.mkdir(parents=True, exist_ok=True)
    choice = "a1" if args.a1 else {"exact": "free", "statistics": "ring"}.get(args.resident_check, args.resident_check)
    selected = {k: v for k, v in catalog(args.phase).items() if v["driver"] == choice and v["rng"] == rng}
    require(selected, "empty selection")
    require(choice != "natural" or args.resident_reverse, "missing --resident-reverse")
    results = [run_row(args, args.keep, key, row) for key, row in selected.items()]
    require(all(results), "failed B14 checks")


def controls():
    import tempfile
    with tempfile.TemporaryDirectory() as work:
        root = Path(work)
        try:
            score(root, "missing", "")
        except FileNotFoundError:
            print("Detected missing evidence")
        else:
            raise ValueError("missed missing evidence")
        folder = root / "default"
        folder.mkdir()
        result = folder / "result.json"
        matrix.write_json(result, dict(key="diag-default", diagnostic=True, passed=True))
        matrix.v2.rejected("diagnostic substitution", lambda: score(root, "default", runner.sha(result)), "diagnostic")
    for phase in ("cpu", "initial", "device", "ensemble"):
        require(catalog(phase), "empty inventory")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("controls", "cpu", "initial", "device", "ensemble", "report"))
    parser.add_argument("--keep", type=Path, required=True)
    parser.add_argument("--builds", type=Path, default=Path.cwd())
    parser.add_argument("--decoder", type=Path, default=Path("decode.py"))
    parser.add_argument("--compiler")
    parser.add_argument("--lock", type=Path)
    parser.add_argument("--commit")
    parser.add_argument("--require-merged", nargs=2, metavar=("B11", "B13"))
    parser.add_argument("--rehearse", action="store_true")
    args = parser.parse_args()
    args.keep = args.keep.resolve()
    require(args.rehearse or (args.commit and args.require_merged and args.compiler), "unsealed acquisition")
    require(not args.rehearse or not args.commit, "rehearsal cannot pin an evidence commit")
    if args.phase == "report":
        return report(args)
    return acquire(args)


if __name__ == "__main__":
    sys.exit(main())
