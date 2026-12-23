#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B15 (#377): schedules, predeclared run order, analysis and checks of the RNG comparison.

  rng_bench.py selftest                     planted faults, no ALF build needed
  rng_bench.py schedules <dir>              write the request schedules and print their hashes
  rng_bench.py check <91-rng-bench> <dir> [--require-offload]
                                            correctness of the harness against an independent reference (no timing)
  rng_bench.py declare ROOT --commit SHA --flags=FLAGS [--rehearsal]
  rng_bench.py {correctness,calibrate,run,repeat,profile,analyze} ROOT DECLARED_SHA256
  The session directory contains both arms. Only analyze issues the final tables.
"""
import copy
import hashlib
import json
import math
import re
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from statistics import median

import m4_machine as machine

SEEDS = (814342, 1048, 452938, 790789)  # IDs 0..3, as walker_reference.SEEDS_BY_ID
# Requests per owner: a quarter of P = 16 Ltrot L^2 of the production case (L=4, L=16).
CALLS = {"L4": 1280, "L16": 163840, "check": 64}
KINDS = ("uni", "mix", "skip", "spare")
WARMUPS, PAIRS, ROUNDS = 2, 8, 4
ROUTES = (("host", "1", "4", "2"), ("1", "2", "host", "4"), ("2", "4", "1", "host"), ("4", "host", "2", "1"))
CPU_LIMIT = 10.0  # percent of one core used by all foreign processes together
GAP_NS = 3_000_000_000  # longest accepted hole in the 1 s monitor log


def schedule(kind, calls):
    """One row per request: the demand of the four owners."""
    rows = []
    for i in range(calls):
        row = [3, 3, 3, 3]
        if kind == "mix":
            row = [2 + i % 2] * 4
        elif kind == "skip" and i % 4 == 3:
            row[(i // 4) % 4] = 0
        elif kind not in KINDS:
            raise ValueError(kind)
        rows.append(row)
    return rows


def demand(kind, calls):
    """Closed formulas for the draws of one owner (skip needs calls divisible by 16)."""
    return {"uni": 3 * calls, "mix": 5 * calls // 2, "skip": 3 * calls - 3 * calls // 16, "spare": 3 * calls}[kind]


def schedule_text(kind, size):
    rows = schedule(kind, CALLS[size])
    for owner in range(4):
        if sum(r[owner] for r in rows) != demand(kind, CALLS[size]):
            raise ValueError(f"{kind}-{size}: owner {owner} demand differs from the formula")
    return f"{kind} {len(rows)}\n" + "".join("%d %d %d %d\n" % tuple(r) for r in rows)


def write_schedules(out):
    out.mkdir(parents=True, exist_ok=True)
    hashes = {}
    for kind in KINDS:
        for size in CALLS:
            data = schedule_text(kind, size).encode()
            (out / f"{kind}-{size}").write_bytes(data)
            hashes[f"{kind}-{size}"] = hashlib.sha256(data).hexdigest()
    return hashes


# ---- declared cells and run order ---------------------------------------------------------------------------

M = 2147483647
# mode, target, generators. "grouped" and "e2e" are the main comparison: each generator used as ALF uses it
# (Fortran one number after the other per owner, Philox a group of owners at once). "scalar" separates the
# cost of the generator from the gain of grouping. The other modes are Philox only.
MODES = (("raw", "host", "P"), ("raw", "device", "P"), ("uniform", "host", "P"), ("uniform", "device", "P"),
         ("scalar", "host", "FP"), ("grouped", "host", "FP"), ("e2e", "device", "FP"))
WHY_NO_F = {"raw": "the intrinsic returns no raw words", "uniform": "the intrinsic has no separate conversion",
            "gaussian": "the intrinsic has no separate conversion", "spare": "spare reuse is unavailable for the intrinsic"}


def label(mode, width, kind):
    """What a ratio of this cell shows."""
    if mode == "e2e":
        grouping = "primitive-w1" if width == 1 else f"group width {width}"
        return (f"main, end to end, {grouping}: Fortran host draw plus upload against Philox served to a group "
                "on the device; effect of generator, grouping and device together")
    if mode == "grouped":
        return (f"main, host, width {width}: Fortran one draw after the other against Philox group protocol; "
                "effect of generator and grouping together (on the host a group is a loop over its owners)")
    if mode == "scalar" and kind != "spare":
        return f"additional: scalar Philox against scalar Fortran, the generator alone (width {width} only regroups)"
    return f"{mode} width {width}, Philox only, no ratio"


def cells():
    """The declared kernel-only cells and the ones that cannot exist."""
    out, missing = [], {}
    for size in ("L4", "L16"):
        for kind in KINDS:
            if kind == "spare":
                modes = (("scalar", "host", "P"),)
            else:
                modes = MODES + ((("gaussian", "host", "P"),) if kind == "uni" else ())
            for mode, target, gens in modes:
                for width in (1, 2, 4):
                    cid = f"kernel/{kind}-{size}/{mode}/{target}/w{width}"
                    if gens == "P":
                        missing[f"{cid}/F"] = WHY_NO_F["spare" if kind == "spare" else mode]
                    out.append(dict(id=cid, kind=kind, size=size, mode=mode, target=target, width=width, gens=gens,
                                    ranked=gens == "FP", label=label(mode, width, kind)))
    return out, missing


def sequence(gens):
    """(repetition, generator) as one process runs them: two warm-ups and eight pairs, alternating."""
    return [(rep, g) for rep in range(WARMUPS + PAIRS) for g in gens[::1 if rep % 2 == 0 else -1]]


def production_order(side, case, gens="FP"):
    """Rounds 1,3 run Fortran first, rounds 2,4 Philox first; routes as in resident_benchmark.ORDERS."""
    return [(rep, g, route) for rep in range(ROUNDS) for g in ("FP" if rep % 2 == 0 else "PF") if g in gens
            for route in ROUTES[rep]]


# ---- expected values ----------------------------------------------------------------------------------------

def digest(values):
    d = 0
    for x in values:
        d = (d * 1000003 + x % M) % M
    return d


def word_table(calls):
    """The words of the four owners, long enough for every mode of one size."""
    out = []
    for owner in range(4):
        stream = words(owner)
        out.append([next(stream) for _ in range(8 * calls + 8)])
    return out


def expected_stream(cell, table, rows):
    """Answers and continuation of Philox, from the independent reference. None: transcendental values."""
    mode = cell["mode"]
    if mode == "gaussian" or cell["kind"] == "spare":
        return None
    out = []
    for owner in range(4):
        w = table[owner]
        if mode == "raw":
            out.append(dict(count=8 * len(rows), value=digest(w[:8 * len(rows)])))
            continue
        d = sum(r[owner] for r in rows)
        entry = dict(count=d, value=digest(bits(uniform(w[2 * i], w[2 * i + 1])) for i in range(d)))
        if mode in ("scalar", "grouped", "e2e"):
            entry["next"] = bits(uniform(w[2 * d], w[2 * d + 1]))
        out.append(entry)
    return out


def expected_counts(cell, gen, calls):
    """Closed formulas of one measurement; '-' means that the quantity does not exist for this arm."""
    mode, kind, width = cell["mode"], cell["kind"], cell["width"]
    draws = [demand(kind, calls)] * 4
    total = sum(draws)
    c = dict(requests=4 * calls, completed=4 * calls, groups=calls * 4 // width, uniforms="-", gaussians="-",
             words_generated="-", words_used="-", group_uniforms=0, bytes_up=0, bytes_down=0)
    if mode == "raw":
        c.update(words_generated=32 * calls, words_used=32 * calls)
    elif mode == "gaussian":
        c.update(gaussians=8 * calls, words_used=16 * calls)
    elif kind == "spare":
        c.update(gaussians=total, words_used=sum(4 * ((d + 1) // 2) for d in draws))
    else:
        c["uniforms"] = total
        if gen == "P":
            c["words_used"] = 2 * total
        if gen == "P" and mode in ("grouped", "e2e"):
            c["words_generated"] = 32 * calls
        if mode == "e2e":
            if gen == "P":
                c.update(group_uniforms=total, bytes_up=256 * calls, bytes_down=128 * calls)
            else:
                c["bytes_up"] = 128 * calls
    return c


def declaration():
    out, missing = cells()
    tables = {size: word_table(CALLS[size]) for size in {c["size"] for c in out}}
    cache = {}
    for cell in out:
        calls = CALLS[cell["size"]]
        key = (cell["kind"], cell["size"], "stream" if cell["mode"] in ("scalar", "grouped", "e2e") else cell["mode"])
        if "P" in cell["gens"] and key not in cache:
            cache[key] = expected_stream(cell, tables[cell["size"]], schedule(cell["kind"], calls))
        cell["expected"] = cache.get(key)
        cell["counts"] = {g: expected_counts(cell, g, calls) for g in cell["gens"]}
    return out, missing


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---- analysis -----------------------------------------------------------------------------------------------

RNG = {"F": "fortran", "P": "philox"}
LINE = re.compile(r"^(initial device=[TF]|(run|rep|digest|value)( \w+=[\w.+-]+)+|end)$")
# The oneMKL backend names its device on stdout when it first selects it: in a run that maps groups, after the header.
BACKEND_LINE = re.compile(r"^ linalg_mod: oneMKL device: \S.*$")
DEVICE_HEADER = re.compile(r"^run( \w+=[\w.+-]+)* target=device( \w+=[\w.+-]+)*$")


def read_stdout(text):
    """Parse one process. Any other line means that another stream got into stdout.

    The only line read over is the backend's device line, once, directly after the header of an offloaded device run."""
    found = dict(initial=None, run=None, reps=[], digests=[], values=[])
    lines = text.splitlines()
    offloaded = len(lines) > 2 and lines[0] == "initial device=F" and DEVICE_HEADER.match(lines[1])
    if offloaded and BACKEND_LINE.match(lines[2]):
        del lines[2]
    for line in lines:
        if not LINE.match(line) or len(re.findall(r" (\w+)=", line)) != len(set(re.findall(r" (\w+)=", line))):
            raise ValueError(f"foreign line in stdout: {line[:60]!r}")
        head, _, rest = line.partition(" ")
        fields = dict(x.split("=", 1) for x in rest.split() if "=" in x)
        if line.startswith("initial device="):
            found["initial"] = line[-1]
        elif head == "run":
            found["run"] = fields
        elif head != "end":
            found[head + "s"].append(fields)
    if not lines or lines[-1] != "end":
        raise ValueError("stdout without end record")
    if sum(x.startswith("initial device=") for x in lines) != 1 or sum(x.startswith("run ") for x in lines) != 1:
        raise ValueError("missing or duplicate header")
    return found


def process_faults(cell, out, require_offload, reps=WARMUPS + PAIRS):
    """Everything one process claims, against the declared cell. Returns (faults, times per generator)."""
    faults, times = [], {g: [] for g in cell["gens"]}
    calls = CALLS[cell["size"]]
    header = dict(mode=cell["mode"], target=cell["target"], width=str(cell["width"]), schedule=cell["kind"],
                  calls=str(calls), gens=cell["gens"], reps=str(reps))
    for key, want in header.items():
        if (out["run"] or {}).get(key) != want:
            faults.append(f"wrong {key}: {(out['run'] or {}).get(key)} for {want}")
    if cell["target"] == "device" and require_offload and out["initial"] != "F":
        faults.append("device cell run without offload")
    want = sequence(cell["gens"])[:reps * len(cell["gens"])]
    got = [(int(r.get("index", -1)), r.get("gen")) for r in out["reps"]]
    if sorted(got) != sorted(want):
        faults.append(f"missing or duplicate repetition: {len(got)} of {len(want)}")
    elif got != want:
        faults.append("wrong order of repetitions")
    for r, (rep, gen) in zip(out["reps"], got):
        if gen not in times:
            faults.append(f"undeclared generator {gen}")
            continue
        if r.get("rng") != RNG[gen]:
            faults.append(f"generator not switched: {r.get('rng')} for {gen}")
        for name, value in cell["counts"][gen].items():
            if r.get(name) != str(value):
                faults.append(f"wrong {name}: {r.get(name)} for {value}")
        if not r.get("ns", "").isdigit() or int(r["ns"]) <= 0:
            faults.append("no time for a repetition")
        elif rep >= WARMUPS:  # which repetitions are warm-ups comes from the declaration
            times[gen].append(int(r["ns"]))
    answers = {}
    for d in out["digests"]:
        answers.setdefault((int(d.get("index", -1)), d.get("gen"), int(d.get("owner", -1))), []).append(d)
    if sorted(answers) != sorted((rep, g, o) for rep, g in want for o in range(4)) or \
            any(len(v) != 1 for v in answers.values()):
        faults.append("missing or duplicate answers")
    per_owner = 8 * calls if cell["mode"] == "raw" else 2 * calls if cell["mode"] == "gaussian" else \
        demand(cell["kind"], calls)
    first = {}
    for (rep, gen, owner), entries in answers.items():
        d = entries[0]
        if gen not in times or not 0 <= owner < 4:
            continue
        continuation = cell["mode"] in ("scalar", "grouped", "e2e")
        if (set(d) != {"index", "gen", "owner", "count", "value", "reference", "next", "nextref"}
                or not all(d.get(key, "").isdigit() and 0 <= int(d[key]) < M for key in ("value", "reference"))
                or any(not re.fullmatch(r"-?\d+" if continuation else "-", d.get(key, ""))
                       for key in ("next", "nextref"))):
            faults.append("missing digest or invalid continuation")
        if d.get("value") != d.get("reference"):
            faults.append("answers differ from the second stream")
        if d.get("next") != d.get("nextref"):
            faults.append("continuation differs from the second stream")
        same = (d.get("count"), d.get("value"), d.get("next"))
        if first.setdefault((gen, owner), same) != same:
            faults.append("answers change between repetitions")
        if d.get("count") != str(per_owner):
            faults.append(f"wrong answer count: {d.get('count')} for {per_owner}")
        if gen == "P" and cell["expected"]:
            ref = cell["expected"][owner]
            if d.get("value") != str(ref["value"]):
                faults.append("answers differ from the independent reference")
            if "next" in ref and d.get("next") != str(ref["next"]):
                faults.append("continuation differs from the independent reference")
    return sorted(set(faults)), times


def judged(sample):
    """The CPU load of a sample that the limit applies to: on a node that the job has alone the load of users, whose
    services are recorded beside it (rng_monitor.by_owner), on every other node the whole foreign load."""
    return sample.get("users_percent" if sample.get("exclusive") is True else "cpu_percent")


def bracketed(samples, start, end):
    """The samples of the window with the last one before and the first one after it, empty without one of these."""
    ordered = sorted(samples, key=lambda s: s["ns"])
    before = [s for s in ordered if s["ns"] <= start]
    after = [s for s in ordered if s["ns"] >= end]
    return [before[-1]] + [s for s in ordered if start < s["ns"] < end] + [after[0]] if before and after else []


def services(samples, start, end):
    """Marks of a window on a node that the job has alone, {} on every other: the largest load of the node's services in
    the samples that busy() judges, and whether it reached the limit. They change no validity, status or number."""
    inside = [s for s in bracketed(samples, start, end) if s["ns"] >= start and s.get("exclusive") is True]
    loads = [s["services_percent"] for s in inside if s.get("services_percent") is not None]
    return dict(services_spike=max(loads) >= CPU_LIMIT, services_percent_max=max(loads)) if loads else {}


def services_flagged(marks):
    """How many of the cells with marks have a services sample at the limit, None if no cell has marks."""
    spikes = [m["services_spike"] for m in marks if "services_spike" in m]
    return dict(cells=sum(spikes), of=len(spikes)) if spikes else None


def services_line(count):
    return f"Cells with a services sample at or above {CPU_LIMIT:g} %: " + (
        f"{count['cells']} of {count['of']}" if count else "not applicable (node not exclusive)")


def busy(samples, start, end):
    """Reason why the window [start,end] was not idle, or None. Never looks at a run time.

    CPU covers the preceding interval. GPU includes overlapping queries and the right bracket."""
    ordered = sorted(samples, key=lambda s: s["ns"])
    bracket = bracketed(samples, start, end)
    if not bracket:
        return "gap in the monitor log"
    if any(b["ns"] - a["ns"] > GAP_NS for a, b in zip(bracket, bracket[1:])):
        return "gap in the monitor log"
    # A query starting before the window can still see a PID inside it, even at equality.
    gpu = [s for s in ordered if s["ns"] <= bracket[-1]["ns"] and
           (not isinstance(s.get("gpu_end_ns"), int) or s["gpu_end_ns"] < s["ns"] or s["gpu_end_ns"] >= start)]
    if any(not isinstance(s.get("gpu_end_ns"), int) or s["gpu_end_ns"] < s["ns"] or
           not isinstance(s.get("gpu_pids"), list) for s in gpu):
        return "GPU query unreadable"
    if any(s["gpu_pids"] for s in gpu):
        return "foreign GPU process"
    inside = [s for s in bracket if s["ns"] >= start]
    loads = [judged(s) for s in inside]
    if any(not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0 for x in loads):
        return "gap in the monitor log"
    if any(x >= CPU_LIMIT for x in loads):
        return "foreign CPU load"
    return None


def jsonl(path):
    return [json.loads(x) for x in Path(path).read_text().splitlines()] if Path(path).exists() else []


def monitor_samples(dest):
    """A killed sampler may leave an incomplete final line. Never bridge two segments with a CPU estimate."""
    samples = []
    for path in sorted(dest.glob("monitor*.jsonl"), key=lambda p: (len(p.name), p.name)):
        lines = path.read_bytes().splitlines(keepends=True)
        samples.extend(json.loads(line) for line in lines if line.endswith(b"\n"))
    return samples


def check_gpu(declared, record):
    m = declared["machine"]
    expected = machine.check(m, record.get("allocation"))
    gpu = record.get("gpu")
    if (record.get("machine") != m or record.get("host") != record["allocation"]["node"]
            or not isinstance(gpu, str) or "\n" in gpu or gpu.rpartition(", ")[0] != expected
            or not gpu.rpartition(", ")[2] or (m["access"] == "ssh" and gpu != declared["gpu"])):
        raise ValueError("wrong declared GPU")


def session_faults(declared, declared_path, evidence, attempt):
    try:
        session = json.loads((evidence / "session.json").read_text())
    except (OSError, ValueError):
        return ["no session record"]
    faults = []
    if session.get("declared") != sha(declared_path):
        faults.append("session ran against another declared list")
    try:
        if "machine" in declared:
            check_gpu(declared, session)
        elif session.get("machine") is not None or session.get("gpu") is not None:
            raise ValueError("unexpected machine")
    except ValueError:
        faults.append("wrong declared GPU")
    if session.get("binary") != declared["binary"]:
        faults.append("wrong binary")
    if session.get("tools") != declared["tools"]:
        faults.append("changed tools")
    if session.get("check") != "passed":
        faults.append("no passed correctness check of this binary before the session")
    if session.get("attempt") != attempt:
        faults.append("wrong attempt number")
    for name, want in declared["schedules"].items():
        path = evidence / "schedules" / name
        if not path.exists() or sha(path) != want:
            faults.append(f"changed or missing schedule {name}")
    return faults


def read_attempt(declared, declared_path, evidence, attempt):
    evidence = Path(evidence)
    return dict(dir=evidence, rows=jsonl(evidence / "runs.jsonl"), samples=monitor_samples(evidence),
                stopped=bool(jsonl(evidence / "stops.jsonl")),
                faults=session_faults(declared, declared_path, evidence, attempt))


def repeat_list(declared, evidence):
    """The cells of a second attempt, from the load log alone: no output and no time is read."""
    rows = jsonl(Path(evidence) / "runs.jsonl")
    samples = monitor_samples(Path(evidence))
    stopped = bool(jsonl(Path(evidence) / "stops.jsonl"))
    out = []
    for cell in declared["cells"]:
        mine = [r for r in rows if r["cell"] == cell["id"]]
        if any(busy(samples, r["start_ns"], r["end_ns"]) for r in mine) or (stopped and not mine):
            out.append(cell["id"])
    return out


SERVICES = ("services_spike", "services_percent_max")
FIELDS = {"cell", "attempt", "exe_sha256", "rc", "out", "err", "argv", "start_ns", "end_ns"}


def cell_attempt(cell, run, declared, number):
    mine = [r for r in run["rows"] if r["cell"] == cell["id"]]
    faults, loads, times = list(run["faults"]), [], {}
    if not mine and run["stopped"]:
        loads.append("not run: the runner stopped for load")
    elif len(mine) != 1:
        faults.append("not run" if not mine else "run more than once")
    for row in mine:
        if set(row) != FIELDS:
            faults.append("unexpected or missing field in the run record")
        if row.get("exe_sha256") != declared["binary"]:
            faults.append("wrong binary")
        if row.get("attempt") != number:
            faults.append("wrong attempt number")
        why = busy(run["samples"], row["start_ns"], row["end_ns"])
        if why:
            loads.append(why)
        if row.get("rc") != 0:
            faults.append(f"exit code {row.get('rc')}")
            continue
        try:
            more, times = process_faults(cell, read_stdout((run["dir"] / row["out"]).read_text()),
                                         declared["require_offload"])
            faults += more
        except (ValueError, OSError, KeyError, TypeError) as exc:
            faults.append(f"unreadable output: {exc}")
    return dict(attempt=number, faults=sorted(set(faults)), load=sorted(set(loads)), times_ns=times)


def grouping_effect(report, declared):
    """Width 1 over width w of the grouped Philox arm: separate processes, so medians and no pairs."""
    out = {}
    for cell in declared["cells"]:
        if cell["mode"] not in ("grouped", "e2e") or cell["width"] == 1 or report[cell["id"]]["status"] != "valid":
            continue
        one = report[cell["id"].rsplit("/", 1)[0] + "/w1"] if cell["id"].rsplit("/", 1)[0] + "/w1" in report else None
        if one and one["status"] == "valid":
            out[cell["id"]] = dict(speed_over_width_1=one["P"]["median_ns"] / report[cell["id"]]["P"]["median_ns"],
                                   effect="gain of grouping alone, Philox against itself, unpaired medians")
    return out


def kernel_report(declared_path, first, second=None, windows=None):
    """The judge: every declared cell with its values, or the reason why it has none."""
    declared = json.loads(Path(declared_path).read_text())
    runs = [read_attempt(declared, declared_path, first, 1)]
    errors = []
    repeat = repeat_list(declared, first)
    if windows is not None:
        repeat = [cid for cid, w in windows["run"].items() if w["load"] and cid.startswith("kernel/")]
    if second:
        runs.append(read_attempt(declared, declared_path, second, 2))
        extra = {r["cell"] for r in runs[1]["rows"]} - set(repeat)
        if extra:
            errors.append(f"a repeat that the load rule does not allow: {sorted(extra)}")
    ids = [c["id"] for c in declared["cells"]]
    for number, run in enumerate(runs, 1):
        strangers = {r["cell"] for r in run["rows"]} - set(ids)
        if strangers:
            errors.append(f"runs of undeclared cells: {sorted(strangers)}")
        ran = iter(ids)
        if not all(r["cell"] in ran for r in sorted(run["rows"], key=lambda r: r["start_ns"])):
            errors.append(f"wrong order across cells in attempt {number}")
    report = {}
    for cell in declared["cells"]:
        entry = report[cell["id"]] = dict(label=cell["label"], status="invalid", reasons=[], attempts=[])
        tries = entry["attempts"]
        tries.append(cell_attempt(cell, runs[0], declared, 1))
        if second and cell["id"] in repeat:
            tries.append(cell_attempt(cell, runs[1], declared, 2))
        if windows is not None:
            for stage, attempt in zip(windows, tries):
                w = windows[stage][cell["id"]]
                attempt.update({key: w[key] for key in SERVICES if key in w})
                why = w["load"]
                if why and why not in attempt["load"]:
                    attempt["load"].append(why)
        head, last = tries[0], tries[-1]
        entry.update({key: last[key] for key in SERVICES if key in last})
        if head["faults"]:  # final: a repeat cannot remove a fault that is not load
            entry["reasons"] = head["faults"] + head["load"]
        elif head["load"] and len(tries) == 1:
            if windows is not None:
                entry.update(status="missing", reasons=head["load"] + ["incomplete repeat"])
            else:
                entry["reasons"] = head["load"] + ["not repeated"]
        elif last["faults"]:
            entry["reasons"] = last["faults"]
        elif last["load"]:
            entry.update(status="missing", reasons=last["load"])
        elif errors:
            entry["reasons"] = list(errors)
        elif not declared["data"]:
            entry.update(status="checked", reasons=["correctness only, no data"])
        else:
            entry["status"] = "valid"
            entry.update(statistics(last["times_ns"], cell["ranked"]))
            entry["rates"] = {g: rates(cell["counts"][g], entry[g]["median_ns"]) for g in cell["gens"]}
    grouping = grouping_effect(report, declared)
    for cid, why in declared["unavailable"].items():
        report[cid] = dict(status="unavailable", reasons=[why], attempts=[])
    return dict(errors=errors, data=declared["data"], section="kernel-only", repeat_list=repeat, cells=report,
                grouping_effect=grouping)


def statistics(times, ranked=True):
    if len({len(v) for v in times.values()}) != 1:
        raise ValueError("unequal numbers of repetitions")
    out = {}
    for gen, values in times.items():
        if values:
            out[gen] = dict(times_ns=values, median_ns=median(values), min_ns=min(values), max_ns=max(values),
                            coverage=1 - 2.0**(1 - len(values)))
    if ranked and len(out) == 2:
        q = [f / p for f, p in zip(times["F"], times["P"])]
        out["speed_P_over_F"] = dict(paired=q, median=median(q), low=min(q), high=max(q))
        out["verdict"] = "gain" if min(q) > 1 else "regression" if max(q) < 1 else "null"
    return out


def rates(counts, median_ns, accepted=None, no_accepted="the kernel harness has no Metropolis step"):
    """Rates under separate names. Completed requests and accepted proposals are never mixed."""
    names = dict(completed="completed_requests_per_s", words_generated="generated_words_per_s",
                 words_used="used_words_per_s", uniforms="uniforms_per_s", gaussians="gaussians_per_s")
    out = {new: counts[old] * 1e9 / median_ns if counts.get(old, "-") != "-" else "unavailable"
           for old, new in names.items()}
    out["accepted_proposals_per_s"] = accepted * 1e9 / median_ns if accepted is not None \
        else f"unavailable: {no_accepted}"
    return out


# ---- independent reference and harness check ----------------------------------------------------------------

def block(key, counter):
    """Philox4x32-10, written from the Random123 definition; checked against its outputs in selftest."""
    k0, k1 = key
    c0, c1, c2, c3 = counter
    for _ in range(10):
        p0, p1 = 0xD2511F53 * c0, 0xCD9E8D57 * c2
        c0, c1, c2, c3 = (p1 >> 32) ^ c1 ^ k0, p1 & 0xffffffff, (p0 >> 32) ^ c3 ^ k1, p0 & 0xffffffff
        k0, k1 = (k0 + 0x9E3779B9) & 0xffffffff, (k1 + 0xBB67AE85) & 0xffffffff
    return c0, c1, c2, c3


def words(owner):
    n = 0
    while True:
        yield from block((SEEDS[owner], 0), (n & 0xffffffff, n >> 32, owner, 0))
        n += 1


def uniform(a, b):
    return (2 * ((a << 20) + (b >> 12)) + 1) * 2.0**-53


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def reference(mode, rows, owner):
    """Expected words or uniform bits of one owner."""
    stream = words(owner)
    out = []
    for row in rows:
        if mode == "raw":  # one window of eight words per request and owner
            out += [next(stream) for _ in range(8)]
        else:
            out += [bits(uniform(next(stream), next(stream))) for _ in range(row[owner])]
    return out


def gaussians(rows, owner):
    stream, spare = words(owner), None
    for row in rows:
        for _ in range(row[owner]):
            if spare is not None:
                value, spare = spare, None
            else:
                w = [next(stream) for _ in range(4)]
                radius = math.sqrt(-2 * math.log(uniform(w[0], w[1])))
                angle = 6.283185307179586 * uniform(w[2], w[3])
                value, spare = radius * math.cos(angle), radius * math.sin(angle)
            yield value


def check_values(text, mode, kind, rows):
    """Compare every dumped answer of one process with the reference. Raises ValueError on the first difference."""
    out = read_stdout(text)
    values = {}
    for v in out["values"]:
        values.setdefault((v["index"], v["gen"], int(v["owner"])), []).append(int(v["bits"]))
    for d in out["digests"]:
        if d["value"] != d["reference"] or d["next"] != d["nextref"]:
            raise ValueError(f"owner {d['owner']}: differs from a second unrestarted stream or continuation")
    if not values or len(values) != len(out["digests"]):
        raise ValueError("no answers")
    cache = {}
    for (index, gen, owner), got in values.items():
        if gen == "F":
            continue
        if owner not in cache:
            if mode == "gaussian":  # one pair per request
                cache[owner] = list(gaussians([[2, 2, 2, 2]] * len(rows), owner))
            elif kind == "spare":
                cache[owner] = list(gaussians(rows, owner))
            else:
                cache[owner] = reference(mode, rows, owner)
        want = cache[owner]
        if len(got) != len(want):
            raise ValueError(f"owner {owner}: {len(got)} answers, expected {len(want)}")
        if mode == "gaussian" or kind == "spare":
            got = [struct.unpack("<d", struct.pack("<q", x))[0] for x in got]
            if any(not math.isfinite(a) or abs(a - b) > 2.0**-44 for a, b in zip(got, want)):
                raise ValueError(f"owner {owner}: Gaussian outside 2^-44")
        elif got != want:
            raise ValueError(f"owner {owner}: wrong {mode} answers")


def command(exe, schedule_file, cell, reps=WARMUPS + PAIRS, output="sum", fault="none"):
    return [str(exe), str(schedule_file), cell["mode"], cell["target"], str(cell["width"]), cell["gens"], str(reps),
            output, fault]


def recorded_run(own, cmd, work, pass_fds):
    """subprocess.run of a check; afterwards `own` is told the PID with the wall time before the spawn and after the end."""
    start = time.time_ns()
    with subprocess.Popen(cmd, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, pass_fds=pass_fds) as child:
        try:
            out, err = child.communicate(timeout=120)
        except subprocess.TimeoutExpired:
            child.kill()
            child.communicate()
            raise
        finally:
            child.wait()
            own.launched(child.pid, start, time.time_ns())
    return subprocess.CompletedProcess(cmd, child.returncode, out, err)


def check(exe, work, require_offload=False, before=None, replay=False, pass_fds=(), own=None):
    """The short correctness matrix is checked from raw streams both at acquisition and at final review.
    `own`, if given, is told every process that was run, after its end (PID, wall time of start and end)."""
    work = Path(work)
    if not replay:
        write_schedules(work)
    todo = [c for c in cells()[0] if c["size"] == "L4"]
    calls = CALLS["check"]
    table = word_table(calls)

    def run(cell, fault="none"):
        cmd = command(exe, work / f"{cell['kind']}-check", cell, reps=2, output="dump", fault=fault)
        prefix = work / (cell["id"].replace("/", "-") + "-" + fault)
        if not replay:
            if before:
                before()
            if own:
                done = recorded_run(own, cmd, work, pass_fds)
            else:
                done = subprocess.run(cmd, cwd=work, capture_output=True, timeout=120, pass_fds=pass_fds)
            prefix.with_suffix(".out").write_bytes(done.stdout)
            prefix.with_suffix(".err").write_bytes(done.stderr)
            prefix.with_suffix(".json").write_text(json.dumps(dict(argv=cmd, rc=done.returncode, exe=sha(exe))))
        record = json.loads(prefix.with_suffix(".json").read_text())
        if record != dict(argv=cmd, rc=0, exe=sha(exe)) or not prefix.with_suffix(".err").is_file():
            raise RuntimeError(f"{cmd[1:]}: failed launch or mismatched binary")
        text = prefix.with_suffix(".out").read_text()
        if require_offload and cell["target"] == "device" and "initial device=F" not in text:
            raise RuntimeError(f"{cmd[1:]}: device run without offload")
        if fault == "none":
            short = dict(cell, size="check", expected=expected_stream(cell, table, schedule(cell["kind"], calls)),
                         counts={g: expected_counts(cell, g, calls) for g in cell["gens"]})
            faults, _ = process_faults(short, read_stdout(text), require_offload, reps=2)
            if faults:
                raise ValueError(str(faults))
        return text

    failures = 0
    for cell in todo:
        try:
            check_values(run(cell), cell["mode"], cell["kind"], schedule(cell["kind"], CALLS["check"]))
        except (ValueError, RuntimeError) as exc:
            failures += 1
            print(f"FAIL {cell['id']}: {exc}")
    controls = [("raw", "host", 4, "word"), ("scalar", "host", 2, "skip"), ("grouped", "host", 4, "swap"),
                ("raw", "device", 4, "word"), ("e2e", "device", 4, "skip")]
    for mode, target, width, fault in controls:
        cell = next(c for c in todo if (c["kind"], c["mode"], c["target"], c["width"]) == ("uni", mode, target, width))
        try:
            check_values(run(cell, fault), mode, "uni", schedule("uni", CALLS["check"]))
        except ValueError as exc:
            print(f"control {fault} {mode} {target} detected: {exc}")
        except RuntimeError as exc:
            failures += 1
            print(f"FAIL control {fault} did not run: {exc}")
        else:
            failures += 1
            print(f"FAIL control {fault} {mode} {target} NOT detected")
    print(f"checked {len(todo)} cells and {len(controls)} controls, {failures} failures")
    return 1 if failures else 0


# ---- selftest ---
IDS = ("kernel/uni-L4/grouped/host/w1", "kernel/uni-L4/e2e/device/w2")


def clean_evidence(root, ids=IDS):
    """A clean evidence set of declared cells, built from the declaration itself."""
    table = word_table(CALLS["L4"])
    chosen = []
    for cell in cells()[0]:
        if cell["id"] in ids:
            cell["expected"] = expected_stream(cell, table, schedule("uni", CALLS["L4"]))
            cell["counts"] = {g: expected_counts(cell, g, CALLS["L4"]) for g in cell["gens"]}
            chosen.append(cell)
    hashes = write_schedules(root / "schedules")
    declared = dict(data=True, require_offload=True, binary="a" * 64, tools={"x": "b" * 64}, schedules=hashes,
                    unavailable={"kernel/x/F": "none"}, cells=chosen)
    runs, outs, t = [], {}, 10**12
    for i, cell in enumerate(chosen):
        lines = ["initial device=F", "run mode=%s target=%s width=%d schedule=%s calls=%d gens=%s reps=10"
                 % (cell["mode"], cell["target"], cell["width"], cell["kind"], CALLS["L4"], cell["gens"])]
        for rep, g in sequence(cell["gens"]):
            lines.append(f"rep index={rep} gen={g} rng={RNG[g]} ns={100 + rep + (g == 'F') * 100} " +
                         " ".join(f"{k}={v}" for k, v in cell["counts"][g].items()))
            for owner in range(4):
                ref = cell["expected"][owner] if g == "P" else dict(count=demand("uni", CALLS["L4"]), value=7, next=9)
                lines.append(f"digest index={rep} gen={g} owner={owner} count={ref['count']} value={ref['value']} "
                             f"reference={ref['value']} next={ref['next']} nextref={ref['next']}")
        outs[f"{i}.out"] = "\n".join(lines + ["end"]) + "\n"
        runs.append(dict(cell=cell["id"], attempt=1, exe_sha256="a" * 64, rc=0, out=f"{i}.out", err=f"{i}.err",
                         argv=[], start_ns=t, end_ns=t + 10**9))
        t += 2 * 10**9
    samples = [dict(ns=10**12 - 10**9 + k * 10**9, gpu_pids=[], cpu_percent=0.0) for k in range(2 * len(chosen) + 4)]
    for sample in samples:
        sample["gpu_end_ns"] = sample["ns"]
    return dict(declared=declared, rows=runs, outs=outs, samples=samples, stops=[], session={}, schedules={})


def evaluate(data, root, second=None):
    """Write one or two evidence directories and judge them."""
    declared = root / "declared.json"
    declared.write_text(json.dumps(data["declared"]))
    dirs = []
    for number, d in enumerate([data] + ([second] if second else []), 1):
        where = Path(tempfile.mkdtemp(dir=root))
        session = dict(declared=sha(declared), binary=data["declared"]["binary"], tools=data["declared"]["tools"],
                       check="passed", attempt=number)
        session.update(d["session"])
        (where / "session.json").write_text(json.dumps(session))
        (where / "schedules").mkdir()
        for path in (root / "schedules").iterdir():
            (where / "schedules" / path.name).write_bytes(path.read_bytes() + d["schedules"].get(path.name, b""))
        for name, rows in (("runs", d["rows"]), ("monitor", d["samples"]), ("stops", d["stops"])):
            (where / f"{name}.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
        for name, text in d["outs"].items():
            (where / name).write_text(text)
        dirs.append(where)
    return kernel_report(declared, *dirs)


def selftest():
    failed = []

    def test(name, ok):
        print(("PASS " if ok else "FAIL ") + name)
        if not ok:
            failed.append(name)

    reference_path = Path(__file__).resolve().parents[1] / "Prog.tests" / "philox_reference.py"
    scope = dict(__name__="ref")
    exec(compile(reference_path.read_text(), str(reference_path), "exec"), scope)
    test("Philox oracle matches the 22 Random123 blocks",
         len(scope["BLOCKS"]) == 22 and all(block(k, c) == x for (k, c), x in scope["BLOCKS"].items()))
    sums = lambda rows: [sum(r[k] for r in rows) for k in range(4)]
    for kind in KINDS:
        test(f"schedule {kind}: demand equals formula",
             all(sums(schedule(kind, n)) == [demand(kind, n)] * 4 for n in CALLS.values()))
    changed = schedule("uni", 64)
    changed[5][2] = 2
    test("schedule with one changed entry is rejected", sums(changed) != [demand("uni", 64)] * 4)
    test("2 warm-ups and 8 pairs, alternating", "".join(g for _, g in sequence("FP")) == "FPPF" * 5)
    all_cells, missing = cells()
    ranked = {c["mode"] for c in all_cells if c["ranked"]}
    test("138 cells; grouped, e2e and scalar are ranked at widths 1, 2, 4; every label names its effect",
         len(all_cells) == 138 and ranked == {"scalar", "grouped", "e2e"} and "kernel/uni-L4/raw/host/w1/F" in missing
         and all(c["ranked"] for c in all_cells if c["mode"] in ("grouped", "e2e"))
         and all(("effect" in c["label"] or "generator alone" in c["label"]) == c["ranked"] for c in all_cells
                 if c["kind"] != "spare"))
    full = production_order(4, "mz0")
    test("production: generator order alternates by round",
         "".join(full[i][1] for i in range(0, 32, 4)) == "FPPFFPPF" and len(full) == 32)

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        clean = clean_evidence(root)
        got = evaluate(clean, root)
        entries = list(got["cells"].values())
        test("clean evidence is valid and ranked", not got["errors"] and [c["status"] for c in entries] ==
             ["valid", "valid", "unavailable"] and all("speed_P_over_F" in c for c in entries[:2]))
        first = entries[0]
        test("warm-ups excluded and rates named apart", len(first["F"]["times_ns"]) == 8
             and first["F"]["times_ns"][0] == 202 and isinstance(first["rates"]["P"]["completed_requests_per_s"], float)
             and first["rates"]["P"]["accepted_proposals_per_s"].startswith("unavailable")
             and first["rates"]["F"]["generated_words_per_s"] == "unavailable")
        sub = root / "widths"
        sub.mkdir()
        widths = evaluate(clean_evidence(sub, ("kernel/uni-L4/grouped/host/w1", "kernel/uni-L4/grouped/host/w4")), sub)
        test("grouping effect is reported separately", list(widths["grouping_effect"]) == ["kernel/uni-L4/grouped/host/w4"]
             and "grouping alone" in widths["grouping_effect"]["kernel/uni-L4/grouped/host/w4"]["effect"])

        def plant(name, change, needle, cell=0, status="invalid"):
            data = copy.deepcopy(clean)
            change(data)
            try:
                result = evaluate(data, root)
            except Exception as exc:  # the judge must name a fault, never crash
                test(f"{name} (crash {exc!r})", False)
                return
            entry = list(result["cells"].values())[cell]
            text = json.dumps(entry["reasons"] + result["errors"])
            test(name, needle in text and entry["status"] == status and "speed_P_over_F" not in entry)

        def edit(old, new, cell=0, count=1):
            def change(d):
                assert old in d["outs"][f"{cell}.out"], old
                d["outs"][f"{cell}.out"] = d["outs"][f"{cell}.out"].replace(old, new, count)
            return change

        plant("wrong width", edit("width=1", "width=4"), "wrong width")
        plant("shorter schedule", edit("calls=1280", "calls=64"), "wrong calls")
        plant("wrong schedule", edit("schedule=uni", "schedule=mix"), "wrong schedule")
        plant("wrong mode", edit("mode=grouped", "mode=assist"), "wrong mode")
        plant("wrong target", edit("target=host", "target=device"), "wrong target")
        plant("generator not switched", edit("gen=P rng=philox", "gen=P rng=fortran"), "generator not switched")
        p = clean["declared"]["cells"][0]["expected"][0]
        plant("extra draw in a timed run", edit(f"next={p['next']} nextref={p['next']}", "next=1 nextref=1"),
              "continuation differs from the independent")
        plant("value differs from the second stream", edit("reference=7", "reference=8"), "differ from the second")
        plant("continuation differs", edit("nextref=9", "nextref=8"), "continuation differs from the second")
        plant("both streams wrong", edit(f"value={p['value']} reference={p['value']}", "value=3 reference=3"),
              "independent reference")
        plant("Fortran digest omitted throughout", edit(" value=7 reference=7", "", count=999),
              "missing digest")
        plant("Fortran continuation omitted throughout", edit(" next=9 nextref=9", "", count=999),
              "missing digest")
        plant("completed halved", edit("completed=5120", "completed=2560"), "wrong completed")
        plant("uniforms halved", edit("uniforms=15360", "uniforms=7680"), "wrong uniforms")
        plant("fewer draws", edit("count=3840", "count=3839"), "wrong answer count")
        plant("transfer bytes differ", edit("bytes_up=327680", "bytes_up=0", cell=1, count=99), "wrong bytes_up", cell=1)
        plant("no time record", edit(" ns=100 ", " "), "no time")
        plant("empty output with exit 0", lambda d: d["outs"].update({"0.out": ""}), "without end")
        plant("time field in the run record", lambda d: d["rows"][0].update(time_ns=5), "unexpected or missing field")

        def lines_of(d, start):
            text = d["outs"]["0.out"].splitlines(True)
            return text, [i for i, x in enumerate(text) if x.startswith(start)]

        def relabel_warm(d):  # a warm-up measurement presented as a pair
            text, at = lines_of(d, "rep index=0 ")
            text[at[0]] = text[at[0]].replace("index=0", "index=2")
            d["outs"]["0.out"] = "".join(text)

        def swap_reps(d):
            text, (i, j) = lines_of(d, "rep index=2 ")
            text[i], text[j] = text[j], text[i]
            d["outs"]["0.out"] = "".join(text)

        plant("warm-up counted as repetition", relabel_warm, "missing or duplicate repetition")
        plant("wrong order of repetitions", swap_reps, "wrong order of repetitions")
        plant("wrong order of cells", lambda d: d["rows"][0].update(start_ns=10**12 + 3 * 10**9,
              end_ns=10**12 + 4 * 10**9), "wrong order across cells")
        plant("missing cell", lambda d: d["rows"].pop(0), "not run")
        plant("cell run twice", lambda d: d["rows"].append(d["rows"][0]), "more than once")
        plant("failed run", lambda d: d["rows"][0].update(rc=3), "exit code 3")
        plant("device cell on the host", edit("initial device=F", "initial device=T", cell=1), "without offload", cell=1)
        plant("wrong binary", lambda d: d["rows"][0].update(exe_sha256="c" * 64), "wrong binary")
        plant("session with another binary", lambda d: d["session"].update(binary="c" * 64), "wrong binary")
        plant("changed tools", lambda d: d["session"].update(tools={}), "changed tools")
        plant("another declared list", lambda d: d["session"].update(declared="0"), "another declared list")
        plant("no correctness check", lambda d: d["session"].update(check="failed"), "correctness check")
        plant("schedule file altered", lambda d: d["schedules"].update({"uni-L4": b"\n"}), "changed or missing schedule")
        plant("merged streams", lambda d: d["outs"].update({"0.out": "Resident group mapping\n" + d["outs"]["0.out"]}),
              "foreign line")
        named = " linalg_mod: oneMKL device: Some (R) Device 1\n"

        def insert(text, at=2, cell=1):  # a line into the output of one cell, in front of line `at`
            def change(d):
                lines = d["outs"][f"{cell}.out"].splitlines(True)
                lines[at:at] = [text]
                d["outs"][f"{cell}.out"] = "".join(lines)
            return change

        data = copy.deepcopy(clean)
        insert(named)(data)
        got = evaluate(data, root)
        test("the backend's device line after the header of an offloaded device run is read over",
             not got["errors"] and [c["status"] for c in got["cells"].values()][:2] == ["valid", "valid"])
        plant("backend's device line in a host run", insert(named, cell=0), "foreign line")
        plant("backend's device line twice", insert(named * 2), "foreign line", cell=1)
        plant("backend's device line before the header", insert(named, at=1), "foreign line", cell=1)
        plant("backend's device line after a repetition", insert(named, at=3), "foreign line", cell=1)
        plant("backend's device line without a name", insert(named[:28] + "\n"), "foreign line", cell=1)
        plant("another line at that place", insert(" linalg (other): device Some (R) Device 1\n"), "foreign line",
              cell=1)

        def not_offloaded(d):
            insert(named)(d)
            edit("initial device=F", "initial device=T", cell=1)(d)

        plant("backend's device line in a run without offload", not_offloaded, "foreign line", cell=1)
        plant("foreign GPU process", lambda d: d["samples"][1].update(gpu_pids=[1]), "foreign GPU")
        plant("unreadable GPU query", lambda d: d["samples"][1].update(gpu_pids=None), "unreadable")
        plant("foreign CPU load", lambda d: d["samples"][2].update(cpu_percent=10.0), "foreign CPU")
        plant("monitor gap", lambda d: d["samples"].__delitem__(slice(1, 5)), "gap in the monitor")

        def repeated(name, change, status, needle, disturbed=False):
            data = copy.deepcopy(clean)
            change(data)
            again = copy.deepcopy(clean)
            again["rows"] = [dict(again["rows"][0], attempt=2)]
            if disturbed:
                again["samples"][2]["cpu_percent"] = 50.0
            result = evaluate(data, root, again)
            entry = next(iter(result["cells"].values()))
            test(name, entry["status"] == status and needle in json.dumps(entry["reasons"] + result["errors"]))

        def loaded(d):
            d["samples"][1]["gpu_pids"] = [1]

        def loaded_and_wrong(d):
            loaded(d)
            edit("gen=P rng=philox", "gen=P rng=fortran")(d)

        repeated("documented second attempt is used and the first stays", loaded, "valid", "")
        repeated("faulty and loaded first attempt stays invalid", loaded_and_wrong, "invalid", "generator not switched")
        repeated("two disturbed attempts: missing", loaded, "missing", "foreign CPU", disturbed=True)
        repeated("repeat without load is refused", lambda d: None, "invalid", "does not allow")
        plant("flagged cell not repeated", loaded, "not repeated")
        data = copy.deepcopy(clean)
        data["rows"].pop()
        data["stops"] = [dict(ns=1, stop="busy")]
        test("a cell lost to the runner's stop is on the repeat list",
             evaluate(data, root)["repeat_list"] == [IDS[1]])
        data = copy.deepcopy(clean)
        data["outs"]["0.out"] = data["outs"]["0.out"].replace(" ns=104 ", " ns=10000000 ")
        entry = next(iter(evaluate(data, root)["cells"].values()))
        test("outliers stay", max(entry[g]["max_ns"] for g in "FP") == 10**7)
        data = copy.deepcopy(clean)
        data["declared"].update(data=False, require_offload=False)
        entry = next(iter(evaluate(data, root)["cells"].values()))
        test("a correctness-only list gives no ratio and no rate",
             entry["status"] == "checked" and "rates" not in entry and "speed_P_over_F" not in entry)

    print(f"selftest: {len(failed)} failures")
    return 1 if failed else 0


def main(argv):
    flags = dict((a[2:].split("=", 1) + [""])[:2] for a in argv if a.startswith("--"))
    args = [a for a in argv if not a.startswith("--")]
    if args[:1] == ["selftest"]:
        return selftest()
    if args[:1] == ["schedules"]:
        print(json.dumps(write_schedules(Path(args[1])), indent=1))
        return 0
    if args[:1] == ["check"]:
        return check(Path(args[1]).resolve(), Path(args[2]).resolve(), "require-offload" in flags)
    from rng_session import main as session_main
    return session_main(argv)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
