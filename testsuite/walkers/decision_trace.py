#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Read and compare the decision trace of a build with ALF_TRACE_UPDATES (Prog/debug/Trace_updates_mod.F90).

One row per Metropolis decision: walker group index move nt vertex Re(ratio) Im(ratio) weight draw decision Re(phase) Im(phase).
NaN marks a number the program does not have: ratio, weight and phase of a vertex block, the phase of tempering
without determinants. Every other number must be finite.

usage: decision_trace.py <expected> <actual>      report the first differing decision of two traces (exit 1)
       decision_trace.py --selftest               the reader and the comparison against planted defects
"""
from collections import Counter, namedtuple
import math
from pathlib import Path
import sys

FIELDS = "walker group index move nt vertex re im weight draw decision phase_re phase_im"
Decision = namedtuple("Decision", FIELDS)
MOVES = ("local", "vertex_block", "mala_seq", "global_tau", "mala_gtau", "global", "hmc", "mala_global", "tempering")
# The round-off allowance of the walker gates (walker_gate.max_rel, a1_probe.check_raw): |a-b| <= TOL max(1,|a|,|b|).
TOL = 1e-10


class TraceError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise TraceError(message)


def parse(lines, moves=()):
    """Rows in file order. An empty trace is an error, and so is a trace without a row of one of `moves`."""
    rows = []
    last = {}
    for number, line in enumerate(lines, 1):
        words = line.split()
        require(len(words) == len(Decision._fields), f"row {number}: {len(words)} fields")
        try:
            values = [int(w) for w in words[:3]] + [words[3]] + [int(w) for w in words[4:6]]
            values += [float(w) for w in words[6:10]] + [int(words[10])] + [float(w) for w in words[11:]]
        except ValueError as exc:
            raise TraceError(f"row {number}: {exc}") from exc
        row = Decision(*values)
        require(row.move in MOVES, f"row {number}: unknown move {row.move}")
        require(words[10] in ("0", "1"), f"row {number}: invalid decision {words[10]}")
        block = row.move == "vertex_block"
        numbers = [row.draw] if block else [row.re, row.im, row.weight, row.draw]
        if not block and row.move != "tempering":
            numbers += [row.phase_re, row.phase_im]
        require(all(map(math.isfinite, numbers)), f"row {number}: nonfinite number")
        owner = (row.group, row.walker)
        require(row.index == last.get(owner, 0) + 1, f"row {number}: decision {row.index} of walker {row.walker} "
                f"in group {row.group} follows {last.get(owner, 0)}")
        last[owner] = row.index
        rows.append(row)
    require(rows, "empty trace")
    found = Counter(row.move for row in rows)
    missing = [move for move in moves if not found[move]]
    require(not missing, f"no decision of {', '.join(missing)} (found {dict(found)})")
    return rows


def read(path, moves=()):
    return parse(Path(path).read_text().splitlines(), moves)


def owners(rows):
    result = {}
    for row in rows:
        result.setdefault((row.group, row.walker), []).append(row)
    return result


def close(a, b, block):
    """Equal within round-off. A number that only one side has is a difference, except against a vertex block."""
    if math.isnan(a) or math.isnan(b):
        return block or (math.isnan(a) and math.isnan(b))
    return abs(a - b) <= TOL * max(1.0, abs(a), abs(b))


def reasons(a, b):
    """The columns in which two decisions of one walker differ, the cause before its consequences."""
    block = "vertex_block" in (a.move, b.move)
    kind = [("local" if row.move == "vertex_block" else row.move) for row in (a, b)]
    checks = (("vertex", kind[0] == kind[1] and a[4:6] == b[4:6]),
              ("ratio", close(a.re, b.re, block) and close(a.im, b.im, block)),
              ("draw", a.draw == b.draw),
              ("weight", close(a.weight, b.weight, block)),
              ("decision", a.decision == b.decision),
              ("phase", close(a.phase_re, b.phase_re, block) and close(a.phase_im, b.phase_im, block)))
    return [name for name, same in checks if not same]


def first_difference(expected, actual):
    """None, or (reason, message) of the earliest differing decision. The interleaving of walkers is no difference.
    A vertex block is a sequence of local decisions, so it can be compared with the host's record."""
    left, right = owners(expected), owners(actual)
    if left.keys() != right.keys():
        return "walkers", f"walkers differ: (group, walker) {sorted(left)} and {sorted(right)}"
    found = []
    for owner in sorted(left):
        a, b = left[owner], right[owner]
        for i, (x, y) in enumerate(zip(a, b)):
            why = reasons(x, y)
            if why:
                found.append((i, owner, why, x, y))
                break
        else:
            if len(a) != len(b):
                found.append((min(len(a), len(b)), owner, ["count"], f"{len(a)} decisions", f"{len(b)} decisions"))
    if not found:
        return None
    i, (group, walker), why, x, y = min(found, key=lambda f: f[:2])
    return why[0], (f"group {group} walker {walker} decision {i + 1}: {why[0]} differs"
                    + (f" (also {', '.join(why[1:])})" if why[1:] else "") + f"\n  expected {x}\n  actual   {y}")


def selftest():
    good = ["0 0 1 local 1 1 5.0000000000000000E-001 0.0 5.0E-001 2.5E-001 1 1.0 0.0",
            "1 0 1 local 1 1 1.2500000000000000E+100 0.0 1.25E+100 9.0E-001 1 1.0 0.0",
            "0 0 2 local 1 2 1.0E-001 0.0 1.0E-001 7.5E-001 0 1.0 0.0",
            "1 0 2 hmc 0 0 3.0E-001 0.0 3.0E-001 2.0E-001 1 1.0 0.0"]
    rows = parse(good, ("local", "hmc"))
    require(rows[1].re == 1.25e100 and first_difference(rows, rows) is None, "good trace")
    require(first_difference(rows, parse([good[i] for i in (1, 0, 3, 2)])) is None, "interleaving is no difference")

    def refused(lines, text, moves=()):
        try:
            parse(lines, moves)
        except TraceError as exc:
            require(text in str(exc), f"wrong reason: {exc}")
            return
        raise TraceError(f"accepted a trace with: {text}")

    refused([], "empty trace")
    refused(good, "no decision of tempering", ("local", "tempering"))
    refused([good[0], good[2], good[2]], "follows")
    refused(good[2:3], "follows")
    refused([good[0].replace("5.0E-001 2.5", "NaN 2.5")], "nonfinite")
    refused([good[0].rsplit(" ", 1)[0]], "12 fields")
    refused([good[0].replace("local", "flip")], "unknown move")
    refused([good[0].replace(" 1 1.0 0.0", " 2 1.0 0.0")], "invalid decision")

    def planted(reason, **change):
        bad = list(rows)
        bad[2] = bad[2]._replace(**change)
        found = first_difference(rows, bad)
        require(found and found[0] == reason and "walker 0 decision 2" in found[1], f"{reason}: {found}")

    planted("vertex", vertex=3)
    planted("vertex", move="global_tau")
    planted("ratio", re=0.1 + 1e-8)
    planted("draw", draw=math.nextafter(0.75, 1))
    planted("weight", weight=0.125)
    planted("decision", decision=1)
    planted("phase", phase_re=-1.0)
    require(first_difference(rows, [r._replace(re=r.re * (1 + 1e-14)) for r in rows]) is None, "round-off")
    require(first_difference(rows, rows[:3])[0] == "count", "missing last decision")
    require(first_difference(rows, [r for r in rows if r.walker == 0])[0] == "walkers", "missing walker")
    nan = float("nan")
    block = [r._replace(move="vertex_block", re=nan, im=nan, weight=nan, phase_re=nan, phase_im=nan)
             if r.move == "local" else r for r in rows]
    require(first_difference(rows, block) is None, "vertex block against local decisions")
    block[2] = block[2]._replace(decision=1)
    require(first_difference(rows, block)[0] == "decision", "wrong decision in a vertex block")
    # Only a vertex block may lack a number the other side has.
    exchange = parse(["0 0 1 tempering 0 0 0.5 0.0 0.5 0.25 1 1.0 0.0", "0 0 2 tempering 0 0 2.0 0.0 2.0 0.75 1 -1.0 0.0"])
    lost = [r._replace(phase_re=nan, phase_im=nan) for r in exchange]
    for a, b in ((exchange, lost), (lost, exchange)):
        found = first_difference(a, b)
        require(found and found[0] == "phase" and "decision 1" in found[1], f"tempering phase lost on one side: {found}")
    require(first_difference(lost, lost) is None, "tempering without determinants has no phase on either side")
    lost = list(rows)
    lost[2] = lost[2]._replace(re=nan)
    require(first_difference(rows, lost)[0] == "ratio", "a ratio lost outside a vertex block")
    print("PASS decision trace: 8 damaged traces refused, 13 planted differences found")


def main():
    if sys.argv[1:] == ["--selftest"]:
        selftest()
        return 0
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    expected, actual = (parse([l for l in Path(p).read_text().splitlines() if not l.startswith("#")]) for p in sys.argv[1:])
    found = first_difference(expected, actual)
    print(found[1] if found else f"PASS {len(expected)} decisions agree")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
