#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Declared full simulations. Reconstruct the checks from the individual process directories."""
from dataclasses import replace
import json
import re
import tempfile
from pathlib import Path
from statistics import median

import resident_benchmark as bench
import resident_science as science
import rng_bench as kernel
import rng_profile
from walker_reference import SEEDS_BY_ID, require

ROUTES = ("host", "1", "2", "4")
NAMES = ("mz0", "mz1", "su2_0", "su2_1")
FILES = ("parameters", "seeds", "accel")
ERRORS = (OSError, ValueError, KeyError, TypeError, IndexError, OverflowError, ArithmeticError)


def settings(route, diagnostic=False):
    return dict(width=1 if route == "host" else int(route), disabled=route == "host",
                settings=["allow_experimental = .true.", "gpu_fuse_n = 0"] if diagnostic else None)


def inputs(path):
    require(not (path / "debug").exists(), "unexpected debug input")
    return science.ref.restart.hashes(path, FILES)


def specification(args, side, name, phase="production"):
    require(bench.ORDERS == kernel.ROUTES, "benchmark order differs from the declared rotations")
    case = bench.workload(side, name)
    area = case.slices * case.vertices
    p = 16 * area
    native = bench.intrinsic(args.demand, area) if phase == "production" else {}
    order = []
    hashes = {}
    with tempfile.TemporaryDirectory() as work:
        def add(g, label, route, edits=None, diagnostic=False):
            key = g + "-" + label
            spec = dict(key=key, gen=g, route=route, edits=edits or {}, diagnostic=diagnostic)
            opts = settings(route, diagnostic)
            path, _ = science.prepare_inputs(args, Path(work), case, key, opts["width"], SEEDS_BY_ID,
                                             edits, opts["disabled"], kernel.RNG[g], opts["settings"])
            hashes[key] = inputs(path)
            order.append(spec)

        if phase == "production":
            for g in "FP":
                add(g, "warm", "host", dict(NSweep=10))
                add(g, "null", "host", dict(Nwrap=5))
            for rep, g, route in kernel.production_order(side, name):
                add(g, f"{rep}-{route}", route)
            for g in "FP":
                add(g, "diagnostic", "1", diagnostic=True)
        elif phase == "correctness":
            # Independent fresh-start controls only. Never used as the null of a measured run.
            for g in "FP":
                add(g, "null", "host", dict(Nwrap=5))
                for route in ROUTES:
                    add(g, route, route)
        else:
            for route in ROUTES:
                add("F", route, route, dict(NBin=1) if side == 16 else {})
    return dict(id=f"L{side}-{name}", side=side, name=name, parameters=case.edits, seeds=list(SEEDS_BY_ID),
                generators="F" if phase == "calibration" else "FP", phase=phase, order=order, inputs=hashes,
                native=native, demand=dict(proposals=p, uniforms=3*p, words_used=6*p,
                                         grouped_words_generated=8*p, request_bytes=64*p, draw_bytes=32*p))


def check_demand(result, cell, spec):
    g, route = spec["gen"], spec["route"]
    d = cell["demand"]
    p = d["proposals"]
    require(p == 16*cell["side"]**2 * round(cell["parameters"]["Beta"] / cell["parameters"]["Dtau"])
            and d["uniforms"] == 3*p and d["words_used"] == 6*p and d["grouped_words_generated"] == 8*p
            and d["request_bytes"] == 64*p and d["draw_bytes"] == 32*p, "inconsistent declared demand")
    if spec["key"].endswith("-warm"):
        p *= 10
    if spec["edits"].get("NBin") == 1:
        p //= 2
    if cell["phase"] == "production":
        require(result.progress[2] == (20 if spec["key"].endswith("-warm") else 22), "wrong source schedule")
    if route != "host":
        science.gate.expect(result.info, "GPU local totals", proposals=p)
    if g == "F" and cell["native"]:
        bench.verify_native(result, cell["native"][str(result.progress[2])])
    if g == "P":
        # read_states has also checked the cursor, key and counts for each ID.
        before = (p // 16 * 121 if result.progress[2] == 22 else
                  int(cell["demand"]["proposals"] // 16))
        for raw in result.states:
            pos = int(re.search(rb"\nrng/position (\d+)\n", raw)[1])
            require(pos - before == 3*p//4, "wrong Philox demand")
    copies = re.findall(r"(?m)^[ \t]*(.+?)[ \t]+to (device|host)\s+(\d+)/(\d+)\s+(\d+)/(\d+)[ \t]*$",
                        result.info)
    issued = [(name, direction, int(n), int(b)) for name, direction, _, n, _, b in copies if "Philox" in name]
    grouped = g == "P" and route in ("2", "4")
    launches = p // int(route) if grouped else 0
    require(sorted(issued) == sorted([("resident Philox requests", "device", launches, 64*p),
                                      ("resident Philox draws", "host", launches, 32*p)] if grouped else []),
            f"wrong Philox transfers {issued}")
    return dict(proposals=p, uniforms=3*p, per_owner=3*p//4, words_used=6*p if g == "P" else "unavailable",
                words_generated=8*p if grouped else "unavailable", launches=launches, transfers=copies,
                allocation=science.gate.record(result.info, "GPU resident memory") if route in ("2", "4") else None)


def acquire(args, cell, root, layout, execute, specs=None, warm=None):
    """Leave every process, including a refused null, in place. Continue other independent routes."""
    root.mkdir()
    case = bench.workload(cell["side"], cell["name"])
    warm = {} if warm is None else warm
    with (root / "runs.jsonl").open("x") as out:
        for spec in (specs if specs is not None else cell["order"]):
            g, key = spec["gen"], spec["key"]
            if spec["diagnostic"] and specs is None:
                continue
            row = dict(key=key, generator=g, route=spec["route"])
            previous = cell["phase"] == "production" and not key.endswith("-warm")

            def launch(exe, path, initial):
                row.update(inputs=inputs(path), initial=initial)
                require(row["inputs"] == cell["inputs"][key], "changed parameters, seeds or accel")
                row.update(execute(exe, path))
                return row["rc"], row["start_ns"], row["end_ns"], row["process_s"]

            try:
                require(not previous or g in warm, "missing warm state")
                trial = science.run_case(args, root, layout, case, key, edits=spec["edits"],
                                         previous=warm.get(g) if previous else None, generator=kernel.RNG[g],
                                         execute=launch, **settings(spec["route"], spec["diagnostic"]))
                if previous:
                    bench.fixed_inputs(trial, warm[g])
                if key.endswith("-warm"):
                    warm[g] = trial
                row.update(demand=check_demand(trial, cell, spec), published=trial.published,
                           sweeps_s=bench.times(trial)["sweeps_s"])
            except ERRORS as exc:
                row["error"] = str(exc)
            print(json.dumps(row, allow_nan=False), file=out, flush=True)


def check_clock(row, monotonic_ns):
    start, end = monotonic_ns
    require(end > start and row["process_s"] == (end-start)/1e9, f"{row['key']}: changed process timing")


def inspect(args, cell, root, layout, binary, specs=None, warm=None, partial=False, kind="timed"):
    case = bench.workload(cell["side"], cell["name"])
    require(cell["parameters"] == case.edits and cell["seeds"] == list(SEEDS_BY_ID), "wrong declared parameters")
    rows = kernel.jsonl(root / "runs.jsonl")
    wanted = specs if specs is not None else [x for x in cell["order"] if not x["diagnostic"]]
    require([r["key"] for r in rows] == [x["key"] for x in (wanted[:len(rows)] if partial else wanted)],
            "missing, repeated or misordered production runs (both generators and width 1 required)")
    folders = {p.name for p in root.iterdir() if p.is_dir()}
    keys = {r["key"] for r in rows}
    # A stop at the pre-launch GPU query may leave exactly the next prepared input folder.
    if partial and len(rows) < len(wanted):
        next_key = wanted[len(rows)]["key"]
        if next_key in folders and not (root / next_key / "stdout").exists():
            folders.remove(next_key)
    require(folders == keys, "extra or missing run directory")
    runs, failures = {}, {}
    warm = {} if warm is None else warm
    for spec, row in zip(wanted, rows):
        key, g = spec["key"], spec["gen"]
        path = root / key
        try:
            require((row["generator"], row["route"]) == (g, spec["route"]), "wrong generator or route")
            require(row.get("binary") == binary, "wrong binary")
            require(row.get("kind") == kind and row["argv"] == [str(args.exe.resolve())], "wrong launch command")
            require(row.get("inputs") == cell["inputs"][key] == inputs(path), "changed parameters, seeds or accel")
            require(row["start_ns"] < row["end_ns"] and row["process_s"] > 0, "missing process clock")
            require(row["command"] == rng_profile.command(row["argv"], kind, args.resident == "device", args.cpu),
                    "unexpected profiler or launch command")
            require((path / "stdout").is_file() and (path / "stderr").is_file(), "missing output stream")
            previous = warm.get(g) if cell["phase"] == "production" and not key.endswith("-warm") else None
            if cell["phase"] == "production" and not key.endswith("-warm"):
                require(previous is not None and row["initial"] == previous.published, "changed warm input")
            else:
                require(row["initial"] == {}, "unexpected initial state")
            require((path / "exit").read_text().strip() == str(row["rc"]), "wrong exit record")
            if key == "P-null" and previous and bench.refused_null(path, row["rc"]):
                raise ValueError("Q4: refused half-wrap null, unranked")
            require(row["rc"] == 0 and "error" not in row, str(row.get("error", row["rc"])))
            opts = settings(spec["route"])
            result = science.inspect_run(args, path, layout, case, dict(case.edits, **spec["edits"]),
                                         opts["width"], SEEDS_BY_ID, previous, opts["disabled"], kernel.RNG[g],
                                         row["initial"], row["rc"], row["start_ns"], row["end_ns"], row["process_s"])
            require(result.published == row["published"], "changed published set")
            require(bench.times(result)["sweeps_s"] == row["sweeps_s"], "changed ALF time")
            observed = json.loads(json.dumps(check_demand(result, cell, spec)))
            require(row["demand"] == observed, "wrong demand or transfer report")
            if key.endswith("-warm"):
                warm[g] = result
            runs[key] = result
        except ERRORS as exc:
            failures[key] = str(exc)
    return rows, runs, failures


def control_tolerance(host, null):
    """The two independent *fresh* starts encode their distinct q:nwrap in model_id.
    Require that exact difference and identical bytes in every other checkpoint field.
    No checkpoint is rewritten or supplied for continuation by this control.
    """
    def parts(raw, wrap):
        lines = raw.splitlines(keepends=True)
        require(lines[11].startswith(b"model_id "), "missing model identity")
        model = bytes.fromhex(lines[11].split()[1].decode())
        marker = f"q:nwrap=i:{wrap}\n".encode()
        require(model.count(marker) == 1, "wrong fresh-control Nwrap")
        return lines[:11], model.split(marker), lines[12:]

    return science.tolerance(replace(host, states=[parts(x, 10) for x in host.states]),
                             replace(null, states=[parts(x, 5) for x in null.states]))


def comparisons(cell, runs, failures):
    """A missing host or null invalidates its dependent routes. Keep unrelated routes."""
    bad = {route: [] for route in ROUTES}
    for key, why in failures.items():
        route = key.split("-")[-1]
        for target in ([route] if route in ("1", "2", "4") else ROUTES):
            bad[target].append(f"{key}: {why}")
    for g in cell["generators"]:
        for rep in (range(4) if cell["phase"] == "production" else [None]):
            prefix = f"{g}-{rep}-" if rep is not None else f"{g}-"
            if prefix+"host" not in runs:
                continue
            host = runs[prefix+"host"]
            if g+"-null" not in runs:
                # The exact per-owner trajectory is still independently checkable without a null.
                for route in ("1", "2", "4"):
                    if prefix+route in runs:
                        try:
                            science.ref.match_states(runs[prefix+route].states, host.states)
                        except ERRORS as exc:
                            bad[route].append(f"{prefix}{route}: {exc}")
                continue
            try:
                check = control_tolerance if cell["phase"] == "correctness" and g == "P" else science.tolerance
                tol = check(host, runs[g+"-null"])
            except ERRORS as exc:
                for route in ROUTES:
                    bad[route].append(f"{prefix}host null: {exc}")
                continue
            for route in ("1", "2", "4"):
                if prefix+route in runs:
                    try:
                        science.compare(runs[prefix+route], host, tol)
                    except ERRORS as exc:
                        bad[route].append(f"{prefix}{route}: {exc}")
    return bad


def summary(rows, route, valid):
    result = {}
    for clock in ("process_s", "sweeps_s"):
        def values(g, mode):
            return [r[clock] for r in rows if r["key"] in {f"{g}-{i}-{mode}" for i in range(4)}]
        samples = {g: values(g, route) for g in "FP"}
        require(all(len(s) == 4 for s in samples.values()), "incomplete pairs")
        stats = kernel.statistics({g: [s*1e9 for s in v] for g, v in samples.items()})
        for g in "FP":
            work = next(r["demand"] for r in rows if r["key"] == f"{g}-0-{route}")
            stats[g]["rates"] = kernel.rates(dict(work, completed=work["proposals"]), stats[g]["median_ns"],
                                              no_accepted="ALF emits an acceptance ratio only")
            for base in ("host", "1"):
                if base in valid:
                    paired = [a/b for a, b in zip(values(g, base), samples[g])]
                    stats[g]["vs_"+base] = dict(paired=paired, median=median(paired), low=min(paired), high=max(paired))
        result[clock] = stats
    return result


def unranked(rows, route):
    """Descriptive spreads of complete arms only. No ratios or rates on excluded attempts."""
    out = {}
    for g in "FP":
        keys = [f"{g}-{i}-{route}" for i in range(4)]
        part = [r for r in rows if r["key"] in keys and "error" not in r]
        if [r["key"] for r in part] != keys:
            continue
        out[g] = {}
        for clock in ("process_s", "sweeps_s"):
            values = [r[clock] for r in part]
            out[g][clock] = dict(median=median(values), low=min(values), high=max(values))
    return out
