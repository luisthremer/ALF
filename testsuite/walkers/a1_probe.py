#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A1. Compare natural local decisions, phases and raw sums before any output transform.

Use the frozen square Hubbard workload. A single process writes only local ID 0,
mapped here to its logical ID via its seed line. The multi-walker process writes
the actual IDs in sweep order. One trace record per vertex and walker, including
rejections. Record/replay would disable the grouped wrap on this baseline.
"""
import argparse
import math
from pathlib import Path
import tempfile

import decision_trace
from walker_gate import close, make_text, prepare, with_group, with_scheme, execute
from walker_reference import COMMON, PERTURBED, SEEDS_BY_ID, Case, check_info, read_states, require, seed_layout


def pooled(rows):
    """Rank-local raw counts, signs and sums. A zero total stays raw."""
    return tuple(sum(column) for column in zip(*rows))


def check_raw(expected, actual, label):
    n, sign, value = actual
    count, weight, ref = expected
    require(math.isfinite(sign) and math.isfinite(weight), label + " nonfinite sign")
    require(n == count, label + " count")
    require(sign == weight, label + " sign")
    for a, b, part in [(ref.real, value.real, "real"), (ref.imag, value.imag, "imaginary")]:
        require(math.isfinite(a) and math.isfinite(b), label + " nonfinite")
        # Same component scaling as walker_gate.max_rel. Only addition order differs.
        require(abs(a - b) <= 1e-10 * max(1, abs(a), abs(b)), f"{label} {part}: {a} vs {b}")


def read_events(rows):
    """(nt, vertex, ratio, weight, draw, phase, decision) in file order. The caller checks the owner by position."""
    trace = decision_trace.parse(rows, ("local",))
    require(all(row.move == "local" for row in trace), "only sequential vertices here")
    return [(row.nt, row.vertex, row.re, row.im, row.weight, row.draw, row.phase_re, row.phase_im, row.decision)
            for row in trace]


def check_events(expected, actual, label):
    require(len(expected) == len(actual) > 0, label + " decision count")
    for i, (ref, event) in enumerate(zip(expected, actual)):
        require(event == ref, f"{label} decision {i}: {ref} vs {event}")


def raw(line):
    count, sign, re, im = line.split()
    return int(count), float(sign), complex(float(re), float(im))


def check_schedule(record, ib, ids):
    require(record and record[0] == ib, f"wrong bin, expected {ib}")
    actual = record[1:]
    require(len(actual) == len(ids), f"missing or extra ID in {actual}")
    require(len(set(actual)) == len(actual), f"duplicate ID in {actual}")
    require(actual == ids, f"swapped or unknown ID in {actual}, expected {ids}")


class GroupSums(dict):
    """Keep the original group records and also inspect each owner before pooling."""
    def __init__(self):
        super().__init__()
        self.owners = {}


def check_owners(singles, observed, label):
    expected = {(ib, wid, name): row for wid, records in singles.items()
                for (ib, _, name), row in records.items()}
    require(expected.keys() == observed.keys(), label + " owner inventory")
    for (ib, wid, name), row in expected.items():
        check_raw(row, observed[ib, wid, name], f"{label} bin {ib+1} ID {wid} {name}")


def read_probe(folder, order, width, mz, tau, bins, gpu, layout, side=4):
    # 20 slices, one vertex per site in each direction and 20 + 19
    # equal-time measurements. One time-displaced series starts at tau=0.
    lines = iter((folder / "probe").read_text().splitlines())
    header = list(map(int, next(lines).split()))
    require(header == [len(order), width, 1 + mz, tau, bins, 0, 6, 12, 18, 20],
            f"unexpected run or wrap layout {header}")
    case = Case(dict(Mz=mz, Ltau=tau, L1=side, L2=side))
    rates = check_info((folder / "info").read_text(), 0, case, len(order), width, bins, gpu)
    # Independent reference for Obser_Vec%measure, including its phase factor.
    for expected in [(3, 3, 9 + 6j), (1, -1, -1 + 2j), (0, 0, 0j), (1, 1, 2 - 1j)]:
        require(raw(next(lines)) == expected, "analytic raw accumulator")
    events = read_events((folder / "trace_updates.txt").read_text().splitlines())
    require(len(events) == bins * len(order) * 40 * case.vertices, "wrong decision count")
    accepted = sum(event[-1] for event in events)
    require(0 < accepted < len(events), "need both accepts and rejects")
    require(close(rates, [accepted / len(events)] * 2), "acceptance disagrees with trace")
    fields = read_states(folder, len(order), case, layout)
    phases = {}
    histories = {}
    sums = GroupSums()
    sites = [(t, n) for t in range(1, 21) for n in range(1, case.vertices + 1)]
    records = iter(events)
    for ib in range(bins):
        for offset in range(0, len(order), width):
            ids = order[offset:offset + width]
            actual = tuple(map(int, next(lines).split()))
            check_schedule(actual, ib + 1, ids)
            for direction in (1, -1):
                for wid in ids:
                    re, im = map(float, next(lines).split())
                    require(math.isfinite(re) and math.isfinite(im), "nonfinite phase")
                    phases[ib, wid, direction] = complex(re, im)
                for site in sites[::direction]:
                    for wid in ids:
                        event = next(records)
                        require(event[:2] == site, f"out of order {site} vs {event[:2]}")
                        histories.setdefault((ib, wid), []).append(event)
            channels = ("Kin", "Pot", "Part", "Ener", "Green_eq") + (("Green_tau",) if tau else ())
            if len(order) > 1:
                for wid in ids:
                    require(next(lines).split() == ["owner", str(wid)], f"wrong owner, expected ID {wid}")
                    for name in channels:
                        sums.owners[ib, wid, name] = raw(next(lines))
            for name in channels:
                row = raw(next(lines))
                require(row[0] == width * (1 if name == "Green_tau" else 39), name + " count")
                sums[ib, ids, name] = row
    require(next(lines, None) is None, "extra state records")
    return fields, phases, histories, sums


def compare(singles, result, label):
    fields, phases, histories, sums = result
    compared = 0
    for wid, (state, phase, trace, _) in singles.items():
        require(fields[wid] == state[0], f"{label} ID {wid} field/RNG")
        for (ib, _, direction), z in phase.items():
            require(phases[ib, wid, direction] == z, f"{label} ID {wid} bin {ib+1} phase {direction}")
        for (ib, _), events in trace.items():
            compared += len(events)
            check_events(events, histories[ib, wid], f"{label} ID {wid} bin {ib+1}")
    check_owners({wid: run[3] for wid, run in singles.items()}, sums.owners, label)
    for (ib, ids, name), row in sums.items():
        ref = pooled([singles[wid][3][ib, (0,), name] for wid in sorted(ids)])
        check_raw(ref, row, f"{label} bin {ib+1} IDs {ids} {name}")
    return compared


def lowrank_work(directory, order, bins):
    # Width one runs one walker through both sweeps. With 16 distinct
    # rank-one vertices per slice, N_delay=3 flushes after each triple
    # and once more for any remainder, independently of the direction.
    events = read_events((directory / "trace_updates.txt").read_text().splitlines())
    require(len(events) == bins * len(order) * 640, "missing low-rank decisions")
    expected = [[wid, 0, 0, 0] for wid in range(len(order))]
    index = 0
    for _ in range(bins):
        for wid in order:
            for _ in range(40):
                took = sum(event[-1] for event in events[index:index + 16])
                expected[wid][1] += 16
                expected[wid][2] += took
                expected[wid][3] += (took + 2) // 3
                index += 16
    rows = (directory / "work_counts").read_text().splitlines()
    actual = [list(map(int, row.split())) for row in rows]
    require(actual == expected, f"wrong low-rank owner counts {actual} vs {expected}")
    require(len({row[2] for row in expected}) > 1, "indistinguishable low-rank streams")
    total = [sum(column) for column in zip(*expected)]
    line = ("Low-rank update counts (host path): proposals %d, accepted %d, flushes %d"
            % tuple(total[1:]))
    info = (directory / "info").read_text().splitlines()
    require([row.strip() for row in info].count(line) == 1, "wrong low-rank report")
    return actual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("--gpu-build", action="store_true")
    parser.add_argument("--seed-probe", type=Path)
    args = parser.parse_args()
    layout = seed_layout(args.seed_probe)
    start = Path(__file__).resolve().parents[2] / "Scripts_and_Parameters_files" / "Start"
    template = (start / "parameters").read_text()
    seeds = list(reversed(SEEDS_BY_ID))

    def run(width, seed_lines, reverse=False, restart=None, bins=2, scheme="standard"):
        edits = dict(COMMON, NBin=bins, Mz=mz, Ltau=tau, N_walkers=len(seed_lines))
        text, missing = make_text(template, edits)
        require(not missing, f"missing settings {missing}")
        text = with_group(with_scheme(text, scheme, 0 if scheme == "standard" else 3), width, args.gpu_build)
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "run"
            seedfile = Path(tmp) / "seeds"
            seedfile.write_text("\n".join(map(str, seed_lines)) + "\n")
            prepare(directory, [text], seedfile, 1, "serial")
            order = tuple(range(len(seed_lines)))
            if reverse:
                order = order[::-1]
                (directory / "reverse").touch()
            if restart:
                for wid in order:
                    (directory / f"confin_{wid}").write_bytes(restart[wid])
            rc = execute(str(args.exe.resolve()), directory, None, 1)
            require(rc == 0, f"probe exit {rc}: {(directory / 'stdout').read_text()[-800:]}")
            require("FIN TIME:" in (directory / "info").read_text(), "incomplete probe")
            if scheme != "standard":
                return lowrank_work(directory, order, bins)
            try:
                return read_probe(directory, order, width, mz, tau, bins, args.gpu_build, layout)
            except StopIteration as exc:
                raise ValueError(f"incomplete probe for width {width}, IDs {order}") from exc

    mz, tau = False, 0
    for scheme in ("delayed", "submatrix"):
        forward = run(1, seeds, scheme=scheme)
        require(forward == run(1, seeds, True, scheme=scheme), "schedule changed low-rank counts")
        print(f"{scheme} owner proposals, accepts and flushes: {forward}")
    for mz in (False, True):
        for tau in (0, 1):
            singles = {i: run(1, [seed]) for i, seed in enumerate(reversed(seeds))}
            require(len({s[0][0] for s in singles.values()}) == 4, "identical states")
            total = 0
            for width in (1, 2, 4):
                for reverse in (False, True):
                    result = run(width, seeds, reverse)
                    total += compare(singles, result, f"width {width} reverse {reverse}")
            changed = dict(singles)
            changed[1] = run(1, [PERTURBED[1]])
            require(changed[1][0] != singles[1][0], "perturbation had no effect")
            total += compare(changed, run(4, list(reversed(PERTURBED))), "changed ID 1")
            first = run(2, seeds, bins=1)
            split = {i: run(1, [seed], bins=1) for i, seed in enumerate(reversed(seeds))}
            total += compare(split, first, "first leg")
            resumed = {i: run(1, [seeds[-1-i]], restart=s[0], bins=1) for i, s in split.items()}
            total += compare(resumed, run(4, seeds, restart=first[0], bins=1), "second leg")
            require(total == 40960, "incomplete probe comparison")
            print(f"N_FL_eff={1+mz} Ltau={tau}: {total} decisions compared")


if __name__ == "__main__":
    main()
