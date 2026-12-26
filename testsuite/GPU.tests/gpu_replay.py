#!/usr/bin/env python3
"""The reading side of a replay: completion of a run, the recorded weights and the records against the checks.
A library of walkers/replay_contract.py (ctest walker-replay-contract), not registered as a test itself."""
import math, os, re
from pathlib import Path


def subdirs(d, groups):
    return [os.path.join(d, "Temp_%d" % k) for k in range(groups)] if groups else [d]


def completed(status, folder, groups):
    """Require normal process exit and a single completion marker from every group."""
    if status != 0:
        return False
    for group in subdirs(folder, groups):
        info = Path(group) / "info"
        if not info.is_file() or info.read_text(errors="replace").count("FIN TIME:") != 1:
            return False
    return True


# ES24.16 drops the exponent marker for three exponent digits.
WEIGHT = re.compile(r"([+-]?[0-9]\.[0-9]{16})(?:[EeDd]([+-][0-9]{2})|([+-][0-9]{3}))")


def decision_weight(token):
    match = WEIGHT.fullmatch(token)
    if not match:
        raise ValueError(f"incomplete recorded weight: {token}")
    value = float(match[1] + "E" + (match[2] or match[3]))
    if not math.isfinite(value):
        raise ValueError(f"nonfinite recorded weight: {token}")
    return value


def check_events(record, replay, device_local=False):
    """Match complete ordered decisions per rank and walker. Keep natural differences for reporting."""
    def rows(path):
        data = path.read_text()
        if data and not data.endswith("\n"):
            raise ValueError(f"{path.name}: incomplete last row")
        return [row.split() for row in data.splitlines()]

    sources = sorted(Path(record).glob("replay_decisions*.txt"))
    checks = sorted(Path(replay).glob("replay_check*.txt"))
    if [f.name.replace("replay_decisions", "replay_check", 1) for f in sources] != [f.name for f in checks]:
        raise ValueError("record and check files have different owners")
    weights, events = [], []
    for source, check in zip(sources, checks):
        expected, actual = rows(source), rows(check)
        if len(expected) != len(actual):
            raise ValueError(f"{check.name}: {len(actual)} decisions, expected {len(expected)}")
        for i, (src, event) in enumerate(zip(expected, actual), 1):
            where = f"{check.name} decision {i}"
            if len(src) != 3 or len(event) != 4 or src[:2] != event[:2]:
                raise ValueError(f"{where}: site or forced decision mismatch")
            if src[0] not in ("1", "2", "3", "4", "5", "6") or src[1] not in ("0", "1"):
                raise ValueError(f"{where}: malformed decision")
            if event[2:] == ["-1", "-1"]:
                if not device_local or src[0] != "1":
                    raise ValueError(f"{where}: missing host decision and weight")
                comparison = -1.0
            else:
                if event[2] not in ("0", "1"):
                    raise ValueError(f"{where}: malformed natural decision")
                comparison = decision_weight(event[3])
            weights.append(decision_weight(src[2]))
            events.append((*event[:3], comparison))
    return weights, events
