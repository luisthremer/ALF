#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Matched A16 experiment. Retain all times, inputs, checkpoints and ALF reports.

sweeps_s uses ALF's system clock from Control_init through Control_Print,
including bin I/O and walker teardown. process_s includes startup too.
"""
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

from resident_science import Hubbard, compare, e2e, run_case, tolerance
from walker_reference import CASES, SEEDS_BY_ID, require

# Each route follows each other route once and occupies each position once.
ORDERS = (("host", "1", "4", "2"), ("1", "2", "host", "4"),
          ("2", "4", "1", "host"), ("4", "host", "2", "1"))
BETA = {4: 2., 8: 2., 12: 8., 16: 16.}


def workload(side, name):
    return Hubbard(dict(CASES[name].edits, L1=side, L2=side, Beta=BETA[side], Dtau=0.1, Nwrap=10,
                        Phi_X=0., NSweep=1, NBin=2, ham_T=1., ham_chem=0., ham_U=4., Checkerboard=True, Symm=True))


def fixed_inputs(trial, warm):
    """Match the actual files supplied to ALF, including the RNG words."""
    if getattr(warm, "published", None):
        require(trial.initial == warm.published, f"{trial.path}: changed input checkpoint hashes")
        return tuple((trial.path / name).read_bytes() for name in ("parameters", "seeds"))
    for i, state in enumerate(warm.states):
        require((trial.path / f"confin_{i}").read_bytes() == state, f"{trial.path}: wrong initial ID {i}")
    return tuple((trial.path / name).read_bytes() for name in ("parameters", "seeds"))


def times(result):
    def number(key):
        tokens = re.findall(r"(?m)^[ \t]*" + key + r"\s*:\s*(\S+)", result.info)
        require(len(tokens) == 1, f"missing or duplicate {key}")
        value = float(tokens[0].replace("D", "E"))
        require(math.isfinite(value), f"nonfinite {key}")
        return value

    elapsed = number("CPU Time")
    require(min(result.seconds, elapsed) > 0., "invalid runtime")
    precision = e2e.green_precision(result.path)
    require(precision and all(math.isfinite(x) and x >= 0. for x in precision), "invalid Precision Green")
    return dict(sweeps_s=elapsed, process_s=result.seconds, start_ns=result.started_ns, end_ns=result.ended_ns,
                precision_green=precision, phase_max=number("Precision Phase, Max"),
                acceptance=result.rates)


def stamp(result, gen, exe):
    """Include the generator and transfer lines in the separate CTest workload check."""
    return dict(rng=GENERATORS[gen], exe_sha256=hashlib.sha256(Path(exe).read_bytes()).hexdigest(),
                gpu_info=re.findall(r"(?m)^[ \t]*(GPU .*)$", result.info))


GENERATORS = {"F": "fortran", "P": "philox"}
# A run that fails, cannot start or hangs marks its route; the others go on.
RUN_ERRORS = (ValueError, OSError, subprocess.TimeoutExpired)


def intrinsic(exe, area):
    """Expected vectors at 20 and 22 sweeps, independently of ALF and the saved files."""
    result = subprocess.run([str(exe), str(area)], text=True, capture_output=True, timeout=60, check=True)
    words = [list(map(int, row.split())) for row in result.stdout.splitlines()]
    require(len(words) == 8 and all(words), "incomplete demand probe")
    return {"20": words[::2], "22": words[1::2]}


def verify_native(result, expected):
    for i, words in enumerate(expected):
        require(list(map(int, result.states[i].split(None, len(words))[:len(words)])) == words,
                f"intrinsic demand mismatch for owner {i}")


def refused_null(path, rc):
    return (rc == 5 and (path / "exit").is_file() and (path / "exit").read_text().strip() == "5" and
            "restart inventory: cannot continue from ./confout_0.g2:" in (path / "stderr").read_text())


def measure(launch, score, tol_of, check, generators, save, stamped=lambda result, gen: {}):
    """One case: per generator a warm state and a host null, then four rounds with alternating generator order.

    A failed run or comparison marks its generator and route; the other routes go on."""
    failures = []
    warm, null, inputs = {}, {}, {}
    rows = {g: [dict() for _ in ORDERS] for g in generators}

    def fail(gen, route, rep, exc):
        failures.append((gen, route))
        save(dict(generator=gen, route=route, round=rep, error=str(exc)))

    for gen in generators:
        try:
            # 20 warm-up sweeps per logical owner. No observations from the
            # warm-up or the half-wrap null enter the timing sample.
            warm[gen] = launch(gen, "warm", "host", edits=dict(NSweep=10))
        except RUN_ERRORS as exc:
            fail(gen, "warm", None, exc)
            continue
        try:
            trial = launch(gen, "null", "host", previous=warm[gen], edits=dict(Nwrap=5))
            fixed_inputs(trial, warm[gen])
            null[gen] = trial
        except RUN_ERRORS as exc:
            fail(gen, "null", None, exc)
        save(dict(generator=gen, initial=[hashlib.sha256(state).hexdigest() for state in warm[gen].states]))
    for rep, order in enumerate(ORDERS):
        for gen in [g for g in ("FP" if rep % 2 == 0 else "PF") if g in warm]:
            runs = {}
            for mode in order:
                try:
                    result = launch(gen, f"{rep}-{mode}", mode, previous=warm[gen])
                    supplied = fixed_inputs(result, warm[gen])
                    require(inputs.setdefault(gen, supplied) == supplied, "changed parameters or seeds")
                    rows[gen][rep][mode] = score(result)
                except RUN_ERRORS as exc:
                    fail(gen, mode, rep, exc)
                    continue
                runs[mode] = result
                save(dict(generator=gen, round=rep, route=mode, **rows[gen][rep][mode], **stamped(result, gen)))
            if "host" not in runs or gen not in null:
                continue
            try:
                tol = tol_of(runs["host"], null[gen])
            except ValueError as exc:
                fail(gen, "host null", rep, exc)
                continue
            for mode in ("1", "2", "4"):
                if mode in runs:
                    try:
                        worst = check(runs[mode], runs["host"], tol)
                    except ValueError as exc:
                        fail(gen, mode, rep, exc)
                    else:
                        save(dict(generator=gen, round=rep, route=mode, scaled=worst, tol=tol))
    return rows, failures


def benchmark(args, root, layout):
    side = args.resident_lattice
    print(f"Matched benchmark in {root}", flush=True)
    identity = dict(binary=hashlib.sha256(Path(args.exe).read_bytes()).hexdigest(), target=args.resident,
                    L=side, seeds=SEEDS_BY_ID, orders=ORDERS)
    print(json.dumps(identity), flush=True)
    generators = list(GENERATORS)
    all_failures = []
    for name in ("mz0", "mz1", "su2_0", "su2_1"):
        case = workload(side, name)
        count = case.edits["NSweep"] * case.edits["NBin"] * len(SEEDS_BY_ID)

        def launch(gen, label, mode, **kwargs):
            width = 1 if mode == "host" else int(mode)
            return run_case(args, root, layout, case, f"{name}-{gen}-{label}", width, disabled=mode == "host",
                            generator=GENERATORS[gen], **kwargs)

        with (root / f"{name}.jsonl").open("x") as log:
            def save(row):
                encoded = json.dumps(dict(row, case=name), allow_nan=False)
                print(encoded, file=log, flush=True)
                print(encoded, flush=True)

            save(dict(identity, parameters=case.edits, sweeps=count, generators=generators))
            rows, failures = measure(launch, times, tolerance, compare, generators, save,
                                     lambda result, gen: stamp(result, gen, args.exe))
            if ("P", "null") in failures and refused_null(root / f"{name}-P-null", 5):
                save(dict(generator="P", unavailable="Q4: refused half-wrap null, unranked"))
            all_failures += [(name, *f) for f in failures
                             if f != ("P", "null") or not refused_null(root / f"{name}-P-null", 5)]
            for gen in generators:
                valid = not any(f[0] == gen for f in failures)
                save(dict(generator=gen, checked=valid, data=False))
    require(not all_failures, f"failed runs or comparisons: {all_failures}")
    print(f"L={side} benchmark complete")
    return 0


def selftest():
    """Order, warm-state reuse, failure isolation and separate streams, with a stand-in for ALF."""
    import os
    import sys
    import tempfile
    from types import SimpleNamespace

    import resident_science

    failed = []

    def test(name, ok):
        print(("PASS " if ok else "FAIL ") + name)
        if not ok:
            failed.append(name)

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)

        def run(broken=None, moved=None, error=ValueError("planted failure")):
            calls = []

            def launch(gen, label, mode, previous=None, edits=None):
                calls.append((gen, label, mode))
                if (gen, label) == broken:
                    raise error
                path = tmp / f"{len(os.listdir(tmp))}-{gen}-{label}"
                path.mkdir()
                for i in range(4):
                    (path / f"confin_{i}").write_bytes(b"other" if (gen, label) == moved else f"{gen}{i}".encode())
                (path / "parameters").write_text("p")
                (path / "seeds").write_text("s")
                return SimpleNamespace(path=path, states=[f"{gen}{i}".encode() for i in range(4)])

            saved = []
            rows, failures = measure(launch, lambda r: dict(sweeps_s=1., process_s=1.), lambda h, n: 1.,
                                     lambda g, h, t: 0., ["F", "P"], saved.append)
            return calls, rows, failures, saved

        calls, rows, failures, _ = run()
        timed = [c for c in calls if c[1] not in ("warm", "null")]
        test("generator order alternates by round", "".join(c[0] for c in timed[::4]) == "FPPFFPPF")
        test("routes follow ORDERS", [c[2] for c in timed] == [m for r, o in enumerate(ORDERS) for _ in "FP" for m in o])
        test("clean case has no failure", not failures and all(len(r) == 4 for g in rows.values() for r in g))
        calls, rows, failures, _ = run(moved=("P", "2-4"))
        test("changed warm state is refused", failures == [("P", "4")])
        calls, rows, failures, saved = run(broken=("P", "null"))
        test("a refused null never suppresses independent processes", len(calls) == 36 and failures == [("P", "null")])
        calls, rows, failures, saved = run(broken=("F", "0-1"))
        test("a failed run keeps the other routes", failures == [("F", "1")] and len(calls) == 36
             and set(rows["F"][0]) == {"host", "2", "4"} and any("error" in row for row in saved))
        for error in (OSError("cannot start"), subprocess.TimeoutExpired("ALF", 1)):
            calls, rows, failures, _ = run(broken=("F", "0-1"), error=error)
            test(f"{type(error).__name__} is isolated like a failed run", failures == [("F", "1")])
        (tmp / "exe").write_bytes(b"x")
        row = stamp(SimpleNamespace(info=" GPU sync: 3\n other\n"), "F", tmp / "exe")
        test("a timed row names generator, binary and transfer lines",
             row == dict(rng="fortran", exe_sha256=hashlib.sha256(b"x").hexdigest(), gpu_info=["GPU sync: 3"]))
        calls, rows, failures, _ = run(broken=("P", "warm"))
        test("a generator without warm state leaves the other one", failures == [("P", "warm")]
             and all(len(r) == 4 for r in rows["F"]) and not any(rows["P"]))

        fake = tmp / "fake-alf"
        fake.write_text(f"#!{sys.executable}\nimport sys\nprint('record 1')\nprint('note', file=sys.stderr)\n")
        fake.chmod(0o700)
        rc = resident_science.run_apart(fake, tmp)
        test("standard error stays out of the records", rc == 0 and (tmp / "stdout").read_text() == "record 1\n"
             and (tmp / "stderr").read_text() == "note\n")
        (tmp / "accel").write_text('&ACCEL\nSequential_scheme = "standard"\n/\n')
        resident_science.pin_generator(tmp, "fortran")
        test("generator is written into the acceleration file",
             (tmp / "accel").read_text() == '&ACCEL\nSequential_scheme = "standard"\nrng = "fortran"\n/\n')
    print(f"selftest: {len(failed)} failures")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(selftest())
