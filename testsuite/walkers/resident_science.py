#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A16. Compare resident bins with four separate host runs and a host null.

Never infer a tolerance from device results. Require complete outputs before any
numeric comparison. The forced check takes the decisions of each logical ID
from a separate process, including for the host null.
"""
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import resident_gate as gate
import walker_reference as ref
from walker_gate import close
from walker_reference import require

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "GPU.tests"))
import gpu_e2e as e2e  # noqa: E402
import gpu_replay  # noqa: E402


class Hubbard(ref.Case):
    """Single-orbital square and ring cases with a discrete field at each site."""
    @property
    def sites(self):
        return self.edits["L1"] * self.edits["L2"]

    @property
    def vertices(self):
        return 0 if self.edits.get("ham_U") == 0 else self.sites

    @property
    def slices(self):
        return round(self.edits["Beta"] / self.edits["Dtau"])


@dataclass
class Result:
    path: Path
    info: str
    states: list
    bins: dict
    rates: list
    seconds: float
    started_ns: int
    ended_ns: int
    initial: dict = None
    published: dict = None
    progress: tuple = (0, 0, 0, 0, 0)


def parameters(repo):
    start = repo / "Scripts_and_Parameters_files/Start"
    require(hashlib.sha256((start / "parameters").read_bytes()).hexdigest() == ref.TEMPLATE_SHA256,
            "Start template changed from the reference")
    seeds = tuple(map(int, (start / "seeds").read_text().split()[:5]))
    require(seeds == (*reversed(ref.SEEDS_BY_ID), ref.PERTURBED[1]), "unexpected Start seeds")


def differences(got, expected):
    require(got.bins.keys() == expected.bins.keys(), "different file inventories")
    worst = 0.
    for name in sorted(expected.bins):
        pair = e2e.numdiff(got.path / name, expected.path / name)
        require(pair is not None and math.isfinite(pair[1]), f"{name}: incompatible layout or nonfinite data")
        require((got.path / (name + "_info")).read_bytes() == (expected.path / (name + "_info")).read_bytes(),
                f"{name}: changed analysis metadata")
        worst = max(worst, pair[1])
    return worst


NWRAP_WARNING = "WARNING: restart Nwrap old=10 new=5"


def checkpoint_parts(raw, wrap):
    """Split the v2 identity at the exact Nwrap line, retaining every other byte."""
    header, sep, rest = raw.partition(b"\nmodel_id ")
    require(sep, "missing model identity")
    encoded, _, payload = rest.partition(b"\n")
    model = bytes.fromhex(encoded.decode())
    marker = f"\nq:nwrap=i:{wrap}\n".encode()
    require(model.count(b"\nq:nwrap=") == 1 and marker in model, "wrong checkpoint Nwrap")
    return header, model.split(marker), payload


def tolerance(host, null):
    # Fresh and continued Philox pairs carry the two different stabilisation intervals.
    left, right = host.states, null.states
    if left[0].startswith(b"#ALF_RESTART 2\n"):
        left = [checkpoint_parts(x, 10) for x in left]
        right = [checkpoint_parts(x, 5) for x in right]
    require(left == right, "the host null changed the field, RNG trajectory or model")
    pg = e2e.green_precision(host.path)
    require(pg and math.isfinite(pg[0]) and pg[0] >= 0, "missing or invalid host Precision Green mean")
    if NWRAP_WARNING in null.info:
        # null_level also compares stderr. Exclude only the echo of the checked info line.
        err = (null.path / "stderr").read_text().splitlines(keepends=True)
        require("".join(line for line in err if line.strip() != NWRAP_WARNING) ==
                (host.path / "stderr").read_text(), "unexpected half-wrap stderr")
        floor = differences(host, null)  # Same numdiff argument order as null_level.
    else:
        differences(null, host)  # Require the full output inventory before measuring the null.
        floor = e2e.null_level(host.path, null.path)
    require(floor is not None and math.isfinite(floor), "invalid host null")
    tol = e2e.tolerance_rule(pg[0], floor)
    print(f"{host.path.name} mean={pg[0]:.6g} null={floor:.6g} tolerance={tol:.6g}")
    return tol


def compare(got, host, tol):
    ref.match_states(got.states, host.states)
    require((not got.rates and not host.rates) or close(got.rates, host.rates), f"{got.path}: changed acceptance")
    worst = differences(got, host)
    require(worst <= tol, f"{got.path}: scaled difference {worst} exceeds {tol}")
    print(f"{got.path.name} checkpoints={len(got.states)} files={len(got.bins)} scaled={worst:.6g}")
    return worst


def references(singles, host):
    """Check that the pooled host reference came from these four independent trajectories."""
    ref.match_states(host.states, [r.states[0] for r in singles])
    require(close(host.rates, ref.pooled([r.rates for r in singles])), "host vs separate acceptance")
    count, worst = ref.compare_bins(host.bins, ref.pool_bins([r.bins for r in singles]))
    print(f"{host.path.name} vs separate runs values={count} worst={worst:.6g}")


def verify_settings(info, case, changes):
    """Check the input ALF consumed. Acceleration settings alone cannot prove the workload."""
    def value(key):
        rows = re.findall(r"(?m)^[ \t]*" + re.escape(key) + r"[ \t]*:[ \t]*(.+)$", info)
        require(len(rows) == 1, f"missing or duplicate {key}")
        return rows[0].strip().replace("D", "E")

    expected = {"# unit cells": case.sites, "N_FL": case.flavours, "N_SUN": 2, "Beta": changes["Beta"],
                "Stabilization,Wrap": changes["Nwrap"], "Ltau": changes["Ltau"], "Flux_1": changes["Phi_X"],
                "Ham_U": changes.get("ham_U", 4.), "Ham_chem": changes.get("ham_chem", 0.),
                "t": changes.get("ham_T", 1.), "Bins": changes["NBin"], "Sweeps": changes["NSweep"],
                "# of interacting Ops per time slice": case.vertices}
    for key, x in expected.items():
        require(math.isclose(float(value(key)), x, rel_tol=1.e-13), f"{key}: expected {x}, got {value(key)}")
    dtau, count = value("dtau,Ltrot_eff").split()
    require(float(dtau) == changes["Dtau"] and int(count) == case.slices, "incorrect time grid")
    for key, setting in (("Checkerboard", "Checkerboard"), ("Symm. decomp", "Symm")):
        require(value(key)[0] == ("T" if changes.get(setting, True) else "F"), f"unexpected {key}")


def run_apart(exe, path, timeout=3600):
    """Run ALF with standard output and standard error in two files."""
    with (path / "stdout").open("a") as out, (path / "stderr").open("a") as err:
        rc = subprocess.run([str(exe)], cwd=path, stdout=out, stderr=err,
                            env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=timeout).returncode
    (path / "exit").write_text(f"{rc}\n")
    return rc


def pin_generator(path, generator):
    """Name the generator in the acceleration file of one run."""
    accel = path / "accel"
    text = accel.read_text() if accel.exists() else "&ACCEL\n/\n"
    head, slash, tail = text.rpartition("/")
    require(slash == "/" and "rng" not in head, f"{accel}: unexpected acceleration file")
    accel.write_text(f'{head}rng = "{generator}"\n/{tail}')


def prepare_inputs(args, root, case, label, width, ids, edits, disabled, generator, settings=None,
                   record=False, force=None):
    changes = {**ref.COMMON, **case.edits, **(edits or {})}
    if record or force is not None:
        changes["Debug_file"] = "debug"
    path = gate.setup(Path(args.repo).resolve(), root, label, width, case, ids=ids, edits=changes, disabled=disabled,
                      settings=settings)
    # prepare() has already expanded the generated acceleration comment.
    # Keep the actual parameter files identical across benchmark routes.
    inputs = path / "parameters"
    text = inputs.read_text()
    if text.startswith("! accel: "):
        inputs.write_text(text.partition("\n")[2])
    if generator:
        pin_generator(path, generator)
    return path, changes


def run_case(args, root, layout, case, label, width, *, ids=ref.SEEDS_BY_ID, edits=None, previous=None,
             disabled=False, reverse=False, record=False, force=None, generator=None, settings=None, execute=None):
    path, changes = prepare_inputs(args, root, case, label, width, ids, edits, disabled, generator, settings,
                                   record, force)
    initial = ref.restart.copy_initial(previous.path, path, len(ids)) if previous else {}
    if previous and previous.published:
        require(initial == previous.published, f"{path}: changed restart input before launch")
    if record or force is not None:
        mode = "record" if record else "replay"
        (path / "debug").write_text(f"&DEBUG\nreplay = '{mode}'\n/\n")
    if force is not None:
        for f in force.glob("replay_decisions*.txt"):
            shutil.copyfile(f, path / f.name)
    exe = Path(args.resident_reverse if reverse else args.exe).resolve()
    if execute:
        rc, started_ns, ended_ns, elapsed = execute(exe, path, initial)
    else:
        started_ns = time.time_ns()
        start = time.perf_counter()
        rc = run_apart(exe, path) if generator else gate.execute(exe, path, None, 1)
        elapsed = time.perf_counter() - start
        ended_ns = time.time_ns()
    return inspect_run(args, path, layout, case, changes, width, ids, previous, disabled, generator,
                       initial, rc, started_ns, ended_ns, elapsed, reverse)


def inspect_run(args, path, layout, case, changes, width, ids, previous, disabled, generator,
                initial, rc, started_ns, ended_ns, elapsed, reverse=False):
    """Recheck the raw outputs independently of the acquisition log."""
    label = path.name
    bins, sweeps, wrap = (changes[k] for k in ("NBin", "NSweep", "Nwrap"))
    owners = len(ids)
    info, output = gate.outputs(path, rc, case, bins, owners, with_bins=True)
    if generator:
        require(re.findall(r"(?m)^\s*RNG requested=(\w+)\s+effective=(\w+)", info) == [(generator, generator)],
                f"{label}: generator not switched")
        source = "v2-text" if generator == "philox" else "legacy-text"
        mode = ("continue", source) if previous else ("fresh", "none")
        require(re.findall(r"(?m)^\s*RNG mode=(\w+)\s+input=([\w-]+)", info) == [mode],
                f"{label}: unexpected RNG start or import")
        expected = [NWRAP_WARNING] if previous and generator == "philox" and wrap == 5 else []
        for source, text in (("info", info), ("stderr", (path / "stderr").read_text())):
            # Builds with runtime checks print notices of the compiler's library; they are not warnings of ALF.
            warnings = [line.strip() for line in text.splitlines() if "warning" in line.lower()
                        and not line.strip().startswith(("Fortran runtime warning:", "forrtl: warning"))]
            if source == "info" or warnings:
                require(warnings == expected, f"{label}: missing or unexpected warning in {source}: {warnings}")
    verify_settings(info, case, changes)
    seeds = tuple(map(int, re.findall(r"No initial configuration, Seed_in\s+(\d+)", info)))
    require(seeds == (() if previous else ids), f"{label}: wrong restart or seed order {seeds}")
    steps = bins * sweeps
    increments = (bins, bins, steps, steps * (2 * case.slices - 1), steps * changes["Ltau"])
    base = previous.progress if previous else (0,) * 5
    progress = tuple(a + b for a, b in zip(base, increments))
    manifest = path / ref.restart.MANIFEST
    if generator:
        require(manifest.exists() == (generator == "philox"), f"{label}: wrong restart format")
    states = ref.read_states(path, owners, case, layout, progress=progress, seeds=ids)
    if previous and generator == "philox":
        for old, new in zip(previous.states, states):
            require(checkpoint_parts(old, 10)[1] == checkpoint_parts(new, wrap)[1],
                    f"{label}: changed model identity on continuation")
    if manifest.exists():
        published = ref.restart.hashes(path, [manifest.name] + [r[0] for r in ref.restart.inventory(path).values()])
    else:
        published = {f"confin_{i}": hashlib.sha256(raw).hexdigest() for i, raw in enumerate(states)}
    rates = [float(x.replace("D", "E")) for x in re.findall(
        r"(?m)^\s*(?:Effective )?Acceptance\s*:\s*(\S+)", info)]
    require(len(rates) == (2 if case.vertices else 0) and all(0 <= x <= 1 for x in rates), f"{label}: bad acceptance {rates}")
    gate.verify(info, args.resident, width, case, bins=bins, sweeps=sweeps, owners=owners, nwrap=wrap,
                window=(1, case.slices), disabled=disabled)
    if reverse:
        visits = re.findall(r"(?m)^\s*Resident order ([\d ]+)$", (path / "stdout").read_text())
        require([list(map(int, x.split())) for x in visits] == [[2, 3], [0, 1]] * (bins * sweeps),
                f"{label}: order was {visits}")
    return Result(path, info, states, output, rates, elapsed, started_ns, ended_ns, initial, published, progress)


def expect_failure(label, check):
    try:
        check()
    except ValueError:
        print(f"Detected {label}")
        return
    raise ValueError(f"missed planted error: {label}")


def natural(run):
    originals = [run(f"single-{i}", 1, ids=(seed,), disabled=True) for i, seed in enumerate(ref.SEEDS_BY_ID)]
    host = run("host", 1, disabled=True)
    references(originals, host)
    null = run("null", 1, disabled=True, edits=dict(Nwrap=3))
    tol = tolerance(host, null)
    for width in (1, 2, 4):
        compare(run(f"natural-{width}", width), host, tol)
    ordered = run("reversed", 2, reverse=True)
    compare(ordered, host, tol)
    swapped = ordered.states.copy()
    swapped[0], swapped[2] = swapped[2], swapped[0]
    expect_failure("swapped owners", lambda: ref.match_states(swapped, host.states))
    # Alter one imaginary component in the following bin without changing
    # either its layout or the matrix copy and acceptance records.
    obs = ordered.path / ("Green_tau" if "Green_tau" in ordered.bins else "Green_eq")
    lines = obs.read_text().splitlines()
    require(ref.PAIR.fullmatch(lines[-1].strip()), "expected final complex entry")
    lines[-1] = ref.PAIR.sub(lambda m: "(" + m[1] + ",1.23456789012345678E+002)", lines[-1])
    obs.write_text("\n".join(lines) + "\n")
    expect_failure("changed last-bin imaginary part", lambda: compare(ordered, host, tol))
    altered = run("perturb-single", 1, ids=(ref.PERTURBED[1],), disabled=True)
    require(altered.states != originals[1].states, "inactive seed perturbation")
    changed = run("perturb-host", 1, ids=ref.PERTURBED, disabled=True)
    references([originals[0], altered, *originals[2:]], changed)
    floor = run("perturb-null", 1, ids=ref.PERTURBED, disabled=True, edits=dict(Nwrap=3))
    compare(run("perturb", 4, ids=ref.PERTURBED), changed, tolerance(changed, floor))

    # Each leg starts from its own preceding checkpoint. Compare the second
    # bin separately so a stale accumulator cannot cancel in a whole-run mean.
    prior = reference = None
    separate = [None] * 4
    for width in (2, 4):
        opts = dict(NBin=1)
        separate = [run(f"split-{width}-{i}", 1, ids=(seed,), previous=separate[i], disabled=True, edits=opts)
                    for i, seed in enumerate(ref.SEEDS_BY_ID)]
        null = run(f"split-null-{width}", 1, previous=reference, disabled=True, edits=dict(opts, Nwrap=3))
        reference = run(f"split-host-{width}", 1, previous=reference, disabled=True, edits=opts)
        references(separate, reference)
        prior = run(f"split-{width}", width, previous=prior, edits=opts)
        compare(prior, reference, tolerance(reference, null))
    ref.match_states(prior.states, host.states)


def check_forcing(source, trial, per_owner, tol):
    weights, events = gpu_replay.check_events(source, trial.path)
    require(len(events) == 4 * per_owner, "missing or extra local events")
    for start in range(0, len(events), per_owner):
        block = events[start:start + per_owner]
        require({e[0] for e in block} == {"1"} and {e[1] for e in block} == {"0", "1"},
                "missing local decisions or no accepted/rejected proposals")
    flips = sum(e[1] != e[2] for e in events)
    worst = max(abs(e[3] - w) / max(1., abs(w)) for e, w in zip(events, weights))
    if tol is not None:
        require(worst <= tol, f"{trial.path}: unforced weight difference {worst} exceeds {tol}")
    print(f"{trial.path.name} forced={len(events)} natural_flips={flips} weight_scaled={worst:.6g}")
    return flips


def replay(run, case):
    per_owner = 2 * case.slices * case.vertices * ref.COMMON["NBin"] * ref.COMMON["NSweep"]
    singles = [run(f"record-{i}", 1, ids=(seed,), disabled=True, record=True)
               for i, seed in enumerate(ref.SEEDS_BY_ID)]
    host = run("record", 1, disabled=True, record=True)
    references(singles, host)
    source = host.path.parent / "decisions"
    source.mkdir()
    for i, single in enumerate(singles):
        record = single.path / "replay_decisions.txt"
        owner = source / f"replay_decisions_walker_{i}.txt"
        require(len(record.read_text().splitlines()) == per_owner, "incomplete single-walker record")
        require(record.read_bytes() == (host.path / owner.name).read_bytes(), f"host decisions differ at ID {i}")
        shutil.copyfile(record, owner)
    null = run("replay-null", 1, disabled=True, edits=dict(Nwrap=3), force=source)
    check_forcing(source, null, per_owner, None)
    tol = tolerance(host, null)
    for width in (1, 2, 4):
        trial = run(f"forced-{width}", width, force=source)
        check_forcing(source, trial, per_owner, tol)
        compare(trial, host, tol)

    # A bad ratio can leave the forced trajectory entirely unchanged.
    # Alter one well-formed comparison weight, keeping both decisions.
    check = trial.path / "replay_check_walker_1.txt"
    original = check.read_bytes()
    rows = original.decode().splitlines()
    fields = rows[0].split()
    wrong = 0.25 if gpu_replay.decision_weight(fields[-1]) >= 0.5 else 0.75
    rows[0] = " ".join([*fields[:3], f"{wrong:.16E}"])
    try:
        check.write_text("\n".join(rows) + "\n")
        expect_failure("changed unforced weight", lambda: check_forcing(source, trial, per_owner, tol))
    finally:
        check.write_bytes(original)

    # Prove decisions are actually taken and routed by ID. Changing just the
    # last comparison leaves the random stream and the three other owners alone.
    owner = source / "replay_decisions_walker_1.txt"
    rows = owner.read_text().splitlines()
    site, toggle, weight = rows[-1].split()
    last = rows[-1]
    rows[-1] = f"{site} {1 - int(toggle)} {weight}"
    owner.write_text("\n".join(rows) + "\n")
    flipped = run("flipped", 2, force=source)
    check_forcing(source, flipped, per_owner, tol)
    require([i for i in range(4) if flipped.states[i] != host.states[i]] == [1], "wrong forced owner")
    before, after = host.states[1].splitlines(), flipped.states[1].splitlines()
    require(sum(x != y for x, y in zip(before, after)) == 1 and before[:-case.slices * case.vertices]
            == after[:-case.slices * case.vertices], "unrelated RNG or field changed")
    expect_failure("wrong last decision", lambda: compare(flipped, host, tol))
    rows[-1] = last
    other = next(i for i, row in enumerate(rows) if row.split()[1] != toggle)
    rows[other], rows[-1] = rows[-1], rows[other]
    owner.write_text("\n".join(rows) + "\n")
    expect_failure("out-of-order event", lambda: gpu_replay.check_events(source, trial.path))


def run(args):
    parameters(Path(args.repo))
    layout = ref.seed_layout(args.seed_probe)
    work = Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    if args.resident_check == "benchmark":
        from resident_benchmark import benchmark
        output = Path(tempfile.mkdtemp(prefix=f"bench-L{args.resident_lattice}-", dir=work))
        return benchmark(args, output, layout)
    if args.resident_check == "statistics":
        from resident_exact import statistics
        # Preserve every bin for a failed or successful statistical test.
        output = Path(tempfile.mkdtemp(prefix="rings-", dir=work))
        print(f"Statistical evidence in {output}", flush=True)
        return statistics(args, output, layout)
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        if args.resident_check == "exact":
            from resident_exact import free_fermions
            return free_fermions(args, Path(tmp), layout)
        for name in ("mz0", "mz1", "su2_0", "su2_1"):
            case = ref.CASES[name]
            root = Path(tmp) / name
            root.mkdir()
            print(f"{name} {args.resident_check} seeds={ref.SEEDS_BY_ID} target={args.resident}", flush=True)

            def launch(label, width, **kwargs):
                return run_case(args, root, layout, case, label, width, **kwargs)

            if args.resident_check == "natural":
                natural(launch)
            else:
                replay(launch, case)
    print(f"Resident {args.resident_check} passed")
    return 0
