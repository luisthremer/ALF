#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A8. Witness concurrent host stabilisation inside a walker group and compare to isolated sweeps."""
import argparse
from itertools import combinations
import os
from pathlib import Path
import subprocess
import tempfile

from a1_probe import compare, read_probe
from walker_gate import make_text, prepare, with_group, with_scheme
from walker_reference import CASES, COMMON, PERTURBED, SEEDS_BY_ID, Case, require, seed_layout


# The production output comparison keeps the frozen 4 x 4 case. Give the
# overlap probe more numerical work per QR step, especially on busy hosts.
SIDE = 8


def intervals(directory, ids, bins):
    records = {wid: [] for wid in ids}
    for line in (directory / "overlap").read_text().splitlines():
        wid, direction, nst, thread, first, last, re, im = map(int, line.split())
        require(0 <= first < last and thread >= 0, f"invalid step {line}")
        records[wid].append((direction, nst, thread, first, last, re, im))
    steps = [(1, i) for i in range(1, 5)] + [(-1, i) for i in range(3, -1, -1)]
    for wid, rows in records.items():
        require([row[:2] for row in rows] == steps * bins, f"missing or misplaced step for ID {wid}")
        require(all(a[4] <= b[3] for a, b in zip(rows, rows[1:])), f"reentered ID {wid}")
    return records


class NoOverlap(ValueError):
    """No concurrent work across distinct IDs and execution contexts."""


def witness(records, order, width):
    total = 0
    for offset in range(0, len(order), width):
        ids = order[offset:offset + width]
        hits = {1: 0, -1: 0}
        for left, right in combinations(ids, 2):
            # Same bin, sweep direction and wrap boundary. Intersect only
            # the two production steps, excluding setup, barriers and I/O.
            for a, b in zip(records[left], records[right]):
                if a[2] != b[2] and max(a[3], b[3]) < min(a[4], b[4]):
                    hits[a[0]] += 1
        if not all(hits.values()):
            raise NoOverlap(f"missing concurrent steps for IDs {ids}: {hits}")
        total += sum(hits.values())
    return total


def execute(exe, directory, workers, schedule, limit=4):
    env = dict(os.environ, OMP_NUM_THREADS=str(workers), OMP_DYNAMIC="FALSE",
               OMP_SCHEDULE=schedule, OMP_THREAD_LIMIT=str(limit), OMP_MAX_ACTIVE_LEVELS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    return subprocess.run([exe.resolve()], cwd=directory, env=env, timeout=30,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def check_production(exe, start, replay, propose_s0=False):
    """Match the pooled files and checkpoints of the actual bin loop. Also replay when supported.
    With propose_s0 some proposals are dropped before the decision, so fewer decisions are recorded."""
    edits = dict(COMMON, Mz=True, Ltau=1, N_walkers=4, ham_h0=.25, Propose_S0=propose_s0)
    if replay:
        edits["Debug_file"] = "debug"
    text, missing = make_text((start / "parameters").read_text(), edits)
    require(not missing, f"missing settings {missing}")
    with tempfile.TemporaryDirectory() as tmp:
        serial, parallel = Path(tmp) / "record", Path(tmp) / "replay"
        for target in (serial, parallel):
            width = 4 if target == parallel else 1
            settings = with_group(with_scheme(text, "standard", 0), width, False)
            if target == parallel:
                settings = enable(settings)
            prepare(target, [settings], start / "seeds", 1, "serial")
            if replay:
                (target / "debug").write_text(f'&DEBUG\nreplay = "{target.name}"\n/\n')
                if target == parallel:
                    for src in serial.glob("replay_decisions*.txt"):
                        (target / src.name).write_bytes(src.read_bytes())
            p = execute(exe, target, width, "dynamic,1")
            require(p.returncode == 0 and "FIN TIME:" in (target / "info").read_text(), p.stdout[-800:])
        files = [*Case(edits).outputs, "SpinZ_local", *(f"confout_{wid}" for wid in range(4))]
        for name in files:
            expected = (serial / name).read_bytes()
            require(expected and expected == (parallel / name).read_bytes(), f"production mismatch in {name}")
        if replay:
            from replay_contract import gate
            weights, events = gate.check_events(serial, parallel)
            require(1000 < len(events) < 5120 if propose_s0 else len(events) == 5120, "wrong number of replay decisions")
            require(all(forced == natural and w == actual
                        for w, (_, forced, natural, actual) in zip(weights, events)), "replay divergence")
        print(f"Production: {len(files)} output files matched, replay={replay}, Propose_S0={propose_s0}")


def enable(text, experimental=True):
    permit = "allow_experimental = .true.; " if experimental else ""
    return text.replace("walker_group_size =", permit + "walker_parallel = .true.; walker_group_size =", 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--seed-probe", type=Path, required=True)
    parser.add_argument("--production", type=Path, required=True)
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    layout = seed_layout(args.seed_probe)
    start = Path(__file__).resolve().parents[2] / "Scripts_and_Parameters_files" / "Start"
    template = (start / "parameters").read_text()

    def run(width, seeds, workers=1, schedule="static,1", reverse=False, limit=4, restart=None, bins=2,
            scheme="standard", refusal=None, experimental=True, **extra):
        # A pinning field exercises the local channels as well as lattice and scalar data.
        edits = dict(COMMON, Mz=mz, Ltau=tau, Symm=symm, N_walkers=len(seeds), NBin=bins,
                     L1=SIDE, L2=SIDE,
                     ham_h0=.25 if mz and tau else 0.)
        edits.update(extra)
        text, missing = make_text(template, edits)
        require(not missing, f"missing settings {missing}")
        text = with_group(with_scheme(text, scheme, 3), width, False)
        if width > 1 or refusal:
            text = enable(text, experimental)
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "run"
            seedfile = Path(tmp) / "seeds"
            seedfile.write_text("".join(f"{seed}\n" for seed in reversed(seeds)))
            prepare(directory, [text], seedfile, 1, "serial")
            (directory / "observe_overlap").touch()
            order = tuple(range(len(seeds)))
            if reverse:
                order = order[::-1]
                (directory / "reverse").touch()
            if restart:
                for wid in order:
                    (directory / f"confin_{wid}").write_bytes(restart[wid])
            p = execute(args.exe, directory, workers, schedule, limit)
            if refusal:
                require(p.returncode != 0 and refusal in p.stdout, f"expected {refusal}: {p.stdout[-800:]}")
                require(not (directory / "probe").exists(), "entered sweep after refusal")
                return
            require(p.returncode == 0, f"probe exit {p.returncode}: {p.stdout[-800:]}")
            info = (directory / "info").read_text()
            require(("Walker parallel, worker limit" in info) == (width > 1), "wrong host execution policy")
            result = read_probe(directory, order, width, mz, tau, bins, False, layout, side=SIDE)
            raw = {wid: (directory / f"raw_{wid}").read_bytes() for wid in order}
            return result, raw, intervals(directory, order, bins)

    def verify(reference, width, *args, **kwargs):
        result, raw, steps = run(width, *args, **kwargs)
        label = f"width {width} {kwargs}"
        decisions = compare({i: run[0] for i, run in reference.items()}, result, label)
        for wid, (_, saved, measured) in reference.items():
            require(raw[wid] == saved[0], f"{label} ID {wid} raw channels, field or Green function")
            require([r[5:] for r in steps[wid]] == [r[5:] for r in measured[0]],
                    f"{label} ID {wid} stabilised Green function")
        if kwargs.get("workers", 1) == 1 or kwargs.get("limit") == 1:
            require(all(r[2] == 0 for rows in steps.values() for r in rows), "expected serial control")
            try:
                witness(steps, tuple(raw), width)
            except NoOverlap:
                return result[0], decisions, 0
            raise ValueError("serialized negative control passed overlap check")
        return result[0], decisions, witness(steps, tuple(raw), width)

    check_production(args.production, start, args.replay)
    check_production(args.production, start, args.replay, propose_s0=True)
    seeds = SEEDS_BY_ID
    mz, tau, symm = False, 0, True
    run(2, seeds, experimental=False, refusal="walker_parallel is experimental")
    run(1, seeds, refusal="walker_parallel requires walker_group_size > 1")
    run(3, seeds, refusal="must divide N_walkers = 4")
    run(2, seeds, scheme="delayed", refusal="walker_parallel requires the standard host")
    run(2, seeds, scheme="submatrix", refusal="walker_parallel requires the standard host")
    run(2, seeds, Projector=True, refusal="walker_parallel requires finite temperature")
    run(2, seeds, Global_moves=True, refusal="walker_parallel requires finite temperature")
    run(2, seeds, refusal="walker_parallel requires a model with concurrent host measurements",
        **CASES["fields"].edits)
    for mz in (False, True):
        for tau in (0, 1):
            symm = mz == bool(tau)
            refs = {i: run(1, [seed]) for i, seed in enumerate(seeds)}
            total = pairs = 0
            for width in (1, 2, 4):
                _, n, _ = verify(refs, width, seeds)
                total += n
            # Request four workers but deliberately serialize the actual work.
            _, n, _ = verify(refs, 4, seeds, workers=4, limit=1)
            total += n
            for width in (2, 4):
                for reverse, schedule in ((False, "static,1"), (True, "dynamic,1")):
                    _, n, hits = verify(refs, width, seeds, workers=width, schedule=schedule, reverse=reverse)
                    total += n
                    pairs += hits
            changed = dict(refs)
            changed[1] = run(1, [PERTURBED[1]])
            require(changed[1][0][0] != refs[1][0][0], "perturbation had no effect")
            _, n, hits = verify(changed, 4, PERTURBED, workers=2, schedule="dynamic,1")
            total += n
            pairs += hits
            # Keep two bins of actual work on both legs, including the short last wrap.
            checkpoints, n, hits = verify(refs, 2, seeds, workers=2, schedule="guided,1")
            total += n
            pairs += hits
            resumed = {i: run(1, [seed], restart=refs[i][0][0]) for i, seed in enumerate(seeds)}
            _, n, hits = verify(resumed, 4, seeds, workers=4, reverse=True, restart=checkpoints)
            total += n
            pairs += hits
            # Eleven two-bin comparisons x four walkers x 40 slices x 64 sites.
            require(total == 225280, "incomplete host comparison")
            print(f"N_FL_eff={1+mz} Ltau={tau} Symm={symm}: {total} decisions, {pairs} overlapping pairs")


if __name__ == "__main__":
    main()
