#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Check standalone, grouped and redistributed streams by persistent owner."""
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Prog.tests"))
import philox_reference as ref


def inventories():
    original = [row[:3] for row in ref.MAPPINGS]
    shuffled = [original[i] for i in (4, 5, 2, 0, 3, 7, 6, 1)]
    changed = shuffled.copy()
    changed[-1] = (1, 0, 1)
    # The upper ID bit and lower group bit must not overlap.
    adjacent = [(0, g, i) for g in (0, 1) for i in (0, 1, 2**30, 2**30+1)]
    return [original, original[::-1], shuffled, changed, [(0, 0, i) for i in range(8)], adjacent]


def check(records, cases, ranks):
    seen = set()
    streams = {}
    local = 8 // ranks
    teams = set()
    order = {}
    for rank, (case, width, row, team, worker, *result) in records:
        if not (1 <= case <= len(cases) and 1 <= row <= 8):
            raise AssertionError(f"unknown case or row {case}, {row}")
        seed, group, wid = cases[case-1][row-1]
        owner = group, wid
        token = case, width, owner
        if token in seen:
            raise AssertionError(f"duplicate result {token}")
        seen.add(token)
        source = (row-1) // local
        place = {0: 0, 1: 0, 2: source, 4: ranks-1-source}[width]
        lane = (8-row if width == 4 else row-1)
        if rank != place or team not in (1, width) or worker != lane % team:
            raise AssertionError(f"wrong placement {token} on rank {rank}, worker {worker} of {team}")
        teams.add(team)
        if width in (2, 4):
            order.setdefault((case, width), []).append(row)
        key, start = ref.fresh(seed, group, wid)
        split = 4 + (row-1) % 4
        count = {0: 0, 1: 17, 2: split, 4: 17}[width]
        words, after, p = ref.take_words(key, start, 0, count)
        state = (1, 2, 1, group, wid, 0, 10, *key, *after, p)
        if tuple(result[:14]) != state:
            raise AssertionError(f"state {token} returned {result[:14]}, expected {state}")
        ref.check_words(result[14:], words[split:] if width == 4 else words)
        streams[token] = tuple(result[14:])
    if len(seen) != 4 * sum(map(len, cases)):
        raise AssertionError("incomplete records")
    for case, owners in enumerate(cases, 1):
        if order[case, 2] != list(range(1, 9)) or order[case, 4] != list(range(8, 0, -1)):
            raise AssertionError(f"wrong traversal order in case {case}")
        for _, group, wid in owners:
            owner = group, wid
            ref.check_words(streams[case, 2, owner] + streams[case, 4, owner], streams[case, 1, owner])
            if case in (2, 3):
                ref.check_words(streams[case, 1, owner], streams[1, 1, owner])
    changed = {owner for trial, width, owner in seen if trial == 4 and width == 1
               and streams[3, width, owner] != streams[4, width, owner]}
    if changed != {(0, 1)}:
        raise AssertionError(f"seed perturbation changed {changed}")
    return sorted(teams)


def controls(records, cases, ranks):
    # Reuse an equal-seed neighbour's words, lose the prefix, rewind the
    # partial cursor or lose a whole owner during the rank exchange.
    lookup = {values[:3]: j for j, (_, values) in enumerate(records)}
    def corrupt(width, start, replacement):
        index = lookup[1, width, 2]
        rank, row = records[index]
        trial = records.copy()
        trial[index] = rank, row[:start] + replacement + row[start+len(replacement):]
        return trial
    neighbour = records[lookup[1, 1, 1]][1]
    for wrong in (corrupt(1, 19, neighbour[19:]), corrupt(0, 16, (0,)),
                  corrupt(2, 18, (0,)), records[:-1]):
        try:
            check(wrong, cases, ranks)
        except AssertionError:
            continue
        raise AssertionError("undetected owner fault")


def run(executable, launcher):
    cases = inventories()
    ranks = 2 if launcher else 1
    command = [*launcher, "-np", "2", executable] if launcher else [executable]
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        rows = [str(len(cases))] + [" ".join(map(str, row)) for case in cases for row in case]
        (folder / "owners").write_text("\n".join(rows) + "\n")
        for mode in (["mpi"] if launcher else ["single", "threads"]):
            subprocess.run([*command, mode], cwd=folder, timeout=40, check=True)
            records = [(rank, tuple(map(int, line.split()))) for rank in range(ranks)
                       for line in (folder / f"rank-{rank}").read_text().splitlines()]
            teams = check(records, cases, ranks)
            controls(records, cases, ranks)
            if mode == "threads" and teams == [1]:
                mode = "serial only (OpenMP disabled)"
            print(f"PASS {mode}, {ranks} rank(s), teams {teams}, {len(records)} states, "
                  f"{sum(len(row)-19 for _, row in records)} words, four controls")


if __name__ == "__main__":
    run(str(Path(sys.argv[1]).resolve()), sys.argv[2:])
