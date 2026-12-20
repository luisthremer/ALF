#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Matched A16 experiment. Retain all times, inputs, checkpoints and ALF reports.

sweeps_s uses ALF's system clock from Control_init through Control_Print,
including bin I/O and walker teardown. process_s includes startup too.
"""
import hashlib
import json
import math
import re
from pathlib import Path
from statistics import median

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


def summarize(rows, sweeps):
    require(len(rows) == len(ORDERS) and all(set(r) == set(ORDERS[0]) for r in rows), "incomplete timing matrix")
    summary = {}
    for route in ("host", "1", "2", "4"):
        summary[route] = {}
        for clock in ("sweeps_s", "process_s"):
            seconds = [r[route][clock] for r in rows]
            entry = dict(seconds=seconds, min_s=min(seconds), max_s=max(seconds), median_s=median(seconds),
                         owner_sweeps_per_s=sweeps / median(seconds))
            for base in ("host", "1"):
                paired = [r[base][clock] / r[route][clock] for r in rows]
                entry["vs_" + base] = dict(paired=paired, low=min(paired), median=median(paired), high=max(paired))
            summary[route][clock] = entry
    return summary


def benchmark(args, root, layout):
    side = args.resident_lattice
    print(f"Matched benchmark in {root}", flush=True)
    identity = dict(binary=hashlib.sha256(Path(args.exe).read_bytes()).hexdigest(), target=args.resident,
                    L=side, seeds=SEEDS_BY_ID, orders=ORDERS)
    print(json.dumps(identity), flush=True)
    failures = []
    for name in ("mz0", "mz1", "su2_0", "su2_1"):
        case = workload(side, name)
        count = case.edits["NSweep"] * case.edits["NBin"] * len(SEEDS_BY_ID)
        rows = []
        previous_failures = len(failures)

        def launch(label, mode, **kwargs):
            width = 1 if mode == "host" else int(mode)
            return run_case(args, root, layout, case, f"{name}-{label}", width, disabled=mode == "host", **kwargs)

        # 20 warm-up sweeps per logical owner. No observations from the
        # warm-up or the half-wrap null enter the timing sample.
        warm = launch("warm", "host", edits=dict(NSweep=10))
        null = launch("null", "host", previous=warm, edits=dict(Nwrap=5))
        fixed_inputs(null, warm)
        inputs = None
        with (root / f"{name}.jsonl").open("x") as log:
            def save(row):
                encoded = json.dumps(row, allow_nan=False)
                print(encoded, file=log, flush=True)
                print(encoded, flush=True)

            save(dict(identity, case=name, parameters=case.edits, sweeps=count,
                      initial=[hashlib.sha256(state).hexdigest() for state in warm.states]))
            for rep, order in enumerate(ORDERS):
                runs, scores = {}, {}
                for mode in order:
                    result = launch(f"{rep}-{mode}", mode, previous=warm)
                    supplied = fixed_inputs(result, warm)
                    if inputs is None:
                        inputs = supplied
                    require(supplied == inputs, "changed parameters or seeds")
                    score = times(result)
                    save(dict(case=name, round=rep, route=mode, **score))
                    runs[mode], scores[mode] = result, score
                rows.append(scores)
                host = runs["host"]
                try:
                    tol = tolerance(host, null)
                except ValueError as exc:
                    failures.append(str(exc))
                    save(dict(case=name, round=rep, error=str(exc), route="host null"))
                    continue
                for mode in ("1", "2", "4"):
                    try:
                        worst = compare(runs[mode], host, tol)
                    except ValueError as exc:
                        failures.append(str(exc))
                        save(dict(case=name, round=rep, route=mode, error=str(exc), tol=tol))
                    else:
                        save(dict(case=name, round=rep, route=mode, scaled=worst, tol=tol))
            valid = len(failures) == previous_failures
            save(dict(case=name, valid=valid, summary=summarize(rows, count) if valid else None))
    require(not failures, f"benchmark comparisons outside the rule: {failures}")
    print(f"L={side} benchmark complete")
    return 0
