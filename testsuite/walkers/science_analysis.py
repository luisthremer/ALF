#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 analysis of the production cohort (issue 376, protocol comments 1 and 2). Stdlib only, runs no ALF.

usage: science_analysis.py <repo> <runs folder>        reads <runs>/ledger.json, exit 0 only for PASS
       science_analysis.py --selftest <repo>
"""
import hashlib
import json
import math
import os
import random
import re
import shutil
import sys
import tempfile
from pathlib import Path

import science_plan as plan
import science_v2 as v2
from science_plan import require

FILES = tuple(name + "_scal" for name in plan.OBSERVABLES)
POWER80 = 4.89
SCRIPTS = ("science_plan.py", "science_v2.py", "science_analysis.py", "science_run.py", "walker_reference.py",
           "resident_science.py", "resident_gate.py", "resident_benchmark.py")
BAD_OUTPUT = re.compile(r"(?i)error|abort|segmentation|backtrace|fatal|unstable|exception|signal|warning|\bSTOP\b|\bnan\b")
NOTE = ("Power: under equal Gaussian variances a two-sided four-estimated-SE rule has about 51% power at four "
        "population SE and 80% near 4.89 SE; normality and equal variance are planning assumptions only. A passing "
        "screen bounds detectable disagreement under these assumptions and does not prove identical distributions. "
        "Part: at half filling Re(Part)/L^2 = 1 on every configuration, so the two Part comparisons can only screen "
        "rounding. The screen alone cannot see a lost owner; that rests on the one-owner (Fortran) and MPI 4x1 "
        "(Philox) controls of every replicate. A control uses the same seeds as its replicate, is no independent "
        "sample and never enters a statistic. Known A16 discrepancies stay open and are not changed by this result: "
        "KNOWN_ISSUES G7/G9, issue #357, RG14, MG11.")


def script_hashes():
    return {name: sha((Path(__file__).resolve().parent / name).read_bytes()) for name in SCRIPTS}


def control_names(cell):
    """The control processes of one replicate."""
    workload, generator, replicate = cell
    base = "%s/r%02d/" % (workload, replicate)
    return [base + "owner%d" % i for i in range(plan.OWNERS)] if generator == "fortran" else [base + "mpi4"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


# ---------------------------------------------------------------- analysis

def scalar_bins(path):
    """[(complex value, sign)] of every bin. The leading 2 of a record is its shape (one value and the sign)."""
    out = []
    for line in path.read_text().splitlines():
        m = re.fullmatch(r"\s*(\d+)\s+\(\s*([^\s,()]+)\s*,\s*([^\s,()]+)\s*\)\s+(\S+)\s*", line)
        require(m and m[1] == "2", "%s: record shape" % path.name)
        numbers = [float(x.replace("D", "E")) for x in m.group(2, 3, 4)]
        require(all(map(math.isfinite, numbers)), "%s: nonfinite value" % path.name)
        out.append((complex(*numbers[:2]), numbers[2]))
    require(len(out) == plan.BINS, "%s: %d bins, expected %d" % (path.name, len(out), plan.BINS))
    return out


def observable_rows(path):
    """Every number of an observable file, line by line: real and imaginary parts, signs and headers."""
    rows = []
    for line in path.read_text().splitlines():
        row = [float(x.replace("D", "E")) for x in line.replace("(", " ").replace(")", " ").replace(",", " ").split()]
        require(all(map(math.isfinite, row)), "%s: nonfinite value" % path.name)
        rows.append(row)
    return rows


def observable_names(folder):
    return sorted(p.name for p in folder.iterdir() if p.name.endswith(("_scal", "_eq", "_tau")))


def pooled(together, alone):
    """Every number of every observable file of `together` is the mean of that number over the folders `alone`."""
    names = observable_names(together)
    require(set(FILES) <= set(names) and all(observable_names(f) == names for f in alone), "observable files differ")
    for name in names:
        got = observable_rows(together / name)
        parts = [observable_rows(f / name) for f in alone]
        require(all([len(r) for r in p] == [len(r) for r in got] for p in parts), "%s: layouts differ" % name)
        for i, row in enumerate(got):
            for j, value in enumerate(row):
                expected = math.fsum(p[i][j] for p in parts) / len(parts)
                require(abs(value - expected) <= plan.CONTROL_TOL * max(1., abs(expected)),
                        "%s line %d: pooled value differs from the control" % (name, i + 1))


def check_commit(info, commit):
    commits = re.findall(r"This executable represents commit ([0-9a-f]{7,40}) of branch", info)
    require(isinstance(commit, str) and re.fullmatch("[0-9a-f]{40}", commit) and
            len(commits) == 1 and commit.startswith(commits[0]),
            "the executable does not name the pinned commit: %s" % commits)


def check_warnings(info, allowed=()):
    unexpected = [line for line in info.splitlines() if re.search(r"\bwarning\b", line, re.I)
                  and line.strip() not in allowed]
    require(not unexpected, f"info warning: {unexpected[:1]}")


def check_settings(folder, workload, info, width):
    """P16. ALF prints the cell count, so also check both lengths in the sealed input."""
    import resident_science
    expected = dict(plan.settings(workload), NBin=plan.BINS, NSweep=plan.NSWEEP)
    case = resident_science.Hubbard(expected)
    resident_science.verify_settings(info, case, expected)
    for label, value in (("Model is", "Hubbard"), ("Lattice is", "Square"), ("Measure Int.", "1 20")):
        rows = re.findall(r"(?m)^[ \t]*" + re.escape(label) + r"[ \t]*:[ \t]*(.+)$", info)
        require([" ".join(row.split()) for row in rows] == [value], f"expected {label} {value}")
    coupling = "z-component of spin" if expected["Mz"] else "density"
    require(re.findall(r"(?m)^\s*HS +couples to (.+)$", info) == [coupling], "wrong Mz")
    require("Finite temperture version" in info and info.count("Space-sequential Time-sequential moves") == 1
            and not re.search(r"Space-global|MALA Update|Propose Ising", info), "unexpected update scheme")
    printed(info, "Nt_sequential_start", 1)
    printed(info, "Nt_sequential_end", case.vertices)
    for key, wanted in (("Sequential_scheme", "standard"), ("walker_group_size", str(width))):
        require(re.findall(r"(?m)^\s*" + key + r"\s*=\s*(\S+)", info) == [wanted], "unexpected " + key)
    if width == 1:
        require("Walkers (chains) per process" not in info, "control must have one walker per process")
    text = (folder / "parameters").read_text()
    for key, wanted in (("L1", expected["L1"]), ("L2", expected["L2"]), ("N_walkers", width)):
        found = re.findall(r"(?im)^[ \t]*" + key + r"[ \t]*=[ \t]*(\d+)[ \t]*(?:!.*)?$", text)
        require(found == [str(int(wanted))], f"wrong {key}")


def check_record(folder, key, books, ledger, ledger_sha, binary):
    """One process: completed, the pinned binary, inputs and ledger, nothing changed since. Returns info."""
    record = json.loads((folder / "record.json").read_text())
    require(record["key"] == key, "record belongs to another run")
    require(record["ledger_sha256"] == ledger_sha, "run made under another ledger")
    require(record["exit_code"] == 0, "exit code %s" % record["exit_code"])
    require(record["binary_sha256"] == binary, "other binary")
    if "commands" in ledger:
        route = "mpi" if key.startswith("control/") and key.endswith("/mpi4") else "serial"
        require(record["argv"] == ledger["commands"][route], "unexpected command")
    require(record["host"] == ledger["host"], "other host")
    present = {p.name for p in folder.iterdir()} - {"record.json"}
    require(present == set(record["files"]) and all(sha((folder / n).read_bytes()) == h
            for n, h in record["files"].items()), "files changed after the run")
    require(not list(folder.glob("confin*")), "confin present: not a fresh replicate")
    for name in ("parameters", "accel", "seeds"):
        require(record["files"][name] == books[name + "_sha256"], "%s differs from the ledger" % name)
    for stream in ("stdout", "stderr"):
        bad = [line for line in (folder / stream).read_text(errors="replace").splitlines() if BAD_OUTPUT.search(line)]
        require(not bad, "%s: %s" % (stream, bad[:1]))
    info = (folder / "info").read_text()
    require(info.count("FIN TIME:") == 1, "missing completion")
    require(not re.search(r"\b(?:nan|inf(?:inity)?)\b", info, re.I), "nonfinite info")
    check_warnings(info)
    if ledger.get("rehearsal") is not True:
        check_commit(info, ledger["commit"])
    return info


def printed(info, label, value):
    found = re.findall(r"(?m)^\s*%s\s*:\s*(\d+)\s*$" % re.escape(label), info)
    require(found == [str(value)], "%s: %s, expected %d" % (label, found, value))


def check_identity(folder, cell, ids, info):
    """The executable selected the declared generator, group, IDs, seeds and width, and counted what it should."""
    workload, generator, _ = cell
    found = re.findall(r"(?m)^\s*RNG requested=(\S+) effective=(\S+) stream=1 state=1\s*$", info)
    require(found == [(generator, generator)], "wrong generator: %s" % found)
    require(len(re.findall(r"(?m)^\s*RNG mode=fresh ", info)) == 1, "not a fresh run")
    block = [int(x) for x in (folder / "seeds").read_text().split()]
    require(block == list(reversed(ids)), "seeds file is not the declared block")
    printed(info, "Walkers (chains) per process", plan.OWNERS)
    require(len(re.findall(r"(?m)^\s*walker_group_size\s*=\s*%d\s" % plan.OWNERS, info)) == 1, "group width")
    printed(info, "Sweeps", plan.NSWEEP)
    printed(info, "Bins", plan.BINS)
    manifest = folder / "confout.manifest"
    if generator == "fortran":
        seeds = [int(x) for x in re.findall(r"No initial configuration, Seed_in\s+(-?\d+)", info)]
        require(seeds == list(ids), "wrong seed or ID order in info: %s" % seeds)
        require(not manifest.exists(), "wrong generator: a Fortran start wrote a v2 manifest")
        require({p.name for p in folder.glob("confout*")} == {"confout_%d" % i for i in range(plan.OWNERS)},
                "missing or unexpected owner checkpoint")
        states = [(folder / ("confout_%d" % i)).read_bytes() for i in range(plan.OWNERS)]
        require(len(set(states)) == plan.OWNERS, "an owner state is used twice within the run")
        printed(info, "Walker groups, slices done in one slot call per group", plan.WRAP_SLICES)
        printed(info, "Walker groups, equal-time measurements in one slot call per group", plan.EQUAL_COUNT)
        return
    entries = v2.decode_manifest(manifest, folder)
    require([(e["group"], e["id"]) for e in entries] == [(0, i) for i in range(plan.OWNERS)], "wrong owners")
    for e, seed in zip(entries, ids):
        r = e["record"]
        require(r["rng/algorithm"] == 2 and r["rng/key"] == [seed % 2**32, 0] and r["rng/counter"][2:] == [e["id"], 0],
                "wrong generator, seed or ID in the record of owner %d" % e["id"])
        v2.check_cursor(r)
        counts = (r["bins"], r["sweeps"], r["equal_count"], r["tau_count"])
        expected = (plan.BINS, plan.SWEEPS, plan.EQUAL_COUNT, plan.TAU_COUNT[workload])
        require(counts == expected, "owner %d: bins/sweeps/equal/tau %s, expected %s" % (e["id"], counts, expected))
    states = [json.dumps(e["record"]["configuration"]) for e in entries]
    require(len(set(states)) == plan.OWNERS, "an owner state is used twice within the run")


def estimate(name, part, sites):
    """(real, imaginary) of one replicate: signed bins divided by the sites times the sum of their signs."""
    denominator = math.fsum(s for _, s in part)
    require(denominator > 0, "%s_scal: denominator" % name)
    return (math.fsum(v.real for v, _ in part) / (sites * denominator),
            math.fsum(v.imag for v, _ in part) / (sites * denominator))


def check_run(folder, cell, books, ledger, ledger_sha):
    """All checks of one first attempt. Returns {observable: (x_r, imaginary, first half, second half)}."""
    info = check_record(folder, plan.key(cell), books, ledger, ledger_sha, ledger["binary_sha256"])
    check_identity(folder, cell, books["ids"], info)
    check_settings(folder, cell[0], info, plan.OWNERS)
    sites = plan.SIDE[cell[0]]**2
    out = {}
    for name in plan.OBSERVABLES:
        bins = scalar_bins(folder / (name + "_scal"))
        require(all(abs(s - 1.) <= plan.SIGN_TOL for _, s in bins), "%s_scal: sign not one" % name)
        if name == "Part":
            require(all(abs(v.real / (sites * s) - 1.) <= plan.PART_TOL for v, s in bins),
                    "Part_scal: particle number per site is not one")
        else:
            require(len({(v, s) for v, s in bins}) == len(bins), "%s_scal: a bin occurs twice" % name)
        measured = bins[plan.SKIP:]

        half = len(measured) // 2
        out[name] = (*estimate(name, measured, sites), estimate(name, measured[:half], sites)[0],
                     estimate(name, measured[half:], sites)[0])
    return out


def check_control(root, cell, ids, ledger, ledger_sha):
    """Controls of one replicate: owners alone (Fortran) or 4 ranks x 1 walker (Philox). No statistics."""
    workload, generator, replicate = cell
    grouped = root / plan.key(cell) / "attempt1"
    folders = []
    for name in control_names(cell):
        folder = root / "control" / name / "attempt1"
        require((folder / "record.json").exists(), "control %s: no first attempt" % name)
        binary = ledger["binary_sha256" if generator == "fortran" else "control_binary_sha256"]
        info = check_record(folder, "control/" + name, ledger["controls"][name], ledger, ledger_sha, binary)
        check_settings(folder, workload, info, 1)
        folders.append((folder, info))
    for folder, info in folders:
        require(info.count(f"RNG requested={generator} effective={generator} stream=1 state=1") == 1
                and info.count("RNG mode=fresh input=none") == 1, "wrong control generator or mode")
    if generator == "fortran":
        for owner, (folder, info) in enumerate(folders):
            require(re.findall(r"Seed_in\s+(-?\d+)", info) == [str(ids[owner])], "control: wrong selected seed")
            require((folder / "seeds").read_text().split() == [str(ids[owner])], "control: wrong seed")
            require({p.name for p in folder.glob("confout*")} == {"confout_0"} and
                    (folder / "confout_0").read_bytes() == (grouped / ("confout_%d" % owner)).read_bytes(),
                    "control: field or random state of owner %d differs" % owner)
    else:
        folder, info = folders[0]
        printed(info, "Number of mpi-processes", plan.OWNERS)
        require([int(x) for x in (folder / "seeds").read_text().split()] == list(reversed(ids)), "control: wrong seeds")
        alone = v2.decode_manifest(folder / "confout.manifest", folder)
        together = v2.decode_manifest(grouped / "confout.manifest", grouped)
        require(len(alone) == len(together) == plan.OWNERS, "control: owners")
        for a, b in zip(alone, together):
            differ = [k for k in b["record"] if k != "generation" and a["record"].get(k) != b["record"][k]]
            require(a["id"] == b["id"] and not differ, "control: owner %d state differs in %s" % (b["id"], differ))
    pooled(grouped, [folder for folder, _ in folders])


def mean_variance(x):
    mean = math.fsum(x) / len(x)
    return mean, math.fsum((v - mean)**2 for v in x) / (len(x) - 1)


def compare(fortran, philox):
    (mf, vf), (mp, vp) = mean_variance(fortran), mean_variance(philox)
    delta, se = mp - mf, math.sqrt(vf / len(fortran) + vp / len(philox))
    return dict(n=[len(fortran), len(philox)], mean_fortran=mf, mean_philox=mp, delta=delta, se=se,
                flag=abs(delta) > 4. * se if se else delta != 0., precise=4. * se <= 0.02 * max(1., abs(mf)),
                detectable_51pc=4. * se, detectable_80pc=POWER80 * se)


def unit_signs(outputs, sites):
    for name, (plain, _) in outputs.items():
        if name.endswith("_scal"):
            signs = plain[1::2]
        else:
            header = 5 if name.endswith("_tau") else 3
            signs = plain[::header + 2 * sites]
        require(len(signs) == plan.BINS and all(abs(s - 1.) <= plan.SIGN_TOL for s in signs),
                name + ": wrong sign or bin count")


def full_output(folder, workload):
    """Check the absolute shapes and all signs even when both paths drop the same record."""
    import walker_reference as ref
    sites = plan.SIDE[workload]**2
    case = ref.CASES["mz0" if workload == "L4_mz0" else "su2_1"]
    unit_signs(ref.read_outputs(folder, case.outputs, plan.BINS, cells=sites), sites)


def analyse(ledger, root, mapping, ledger_sha, *, synthetic_files=False):
    """Every problem is collected. A failed run keeps its row and its cell stays INCOMPLETE."""
    root = Path(root)
    problems, values, seen, controlled = [], {}, {}, []
    keys = [plan.key(c) for c in mapping]
    if ledger["controls"].keys() != {k for c in mapping for k in control_names(c)}:
        problems.append("ledger: wrong control inventory")
    if ledger["scripts"] != script_hashes():
        problems.append("ledger: the analysis scripts are not the pinned ones")
    if ledger["seeds_sha256"] != plan.SEEDS_SHA256:
        problems.append("ledger: other seeds file")
    if sorted(ledger["cells"]) != sorted(keys):
        problems.append("ledger: %d rows, expected the %d planned keys" % (len(ledger["cells"]), len(keys)))
    for cell, (_, ids) in mapping.items():
        key = plan.key(cell)
        if key in ledger["cells"] and ledger["cells"][key]["ids"] != list(ids):
            problems.append(key + ": the ledger has not the declared seeds by ID")
    # A directory outside the plan can hide a discarded result even without a record.
    bases = {Path(key) for key in keys} | {Path("control") / n for c in mapping for n in control_names(c)}
    parents = {p for base in bases for p in base.parents}
    for path in sorted(root.rglob("*")):
        rel = path.relative_to(root)
        if rel.parts[0] == "inputs" or rel in bases or rel in parents or not path.is_dir():
            continue
        if rel.parent not in bases or not re.fullmatch(r"attempt[1-9]\d*", path.name):
            problems.append(f"unplanned folder: {rel}")
    later = []
    later += [str(p.relative_to(root)) for p in sorted(root.rglob("attempt*"))
              if p.name != "attempt1" and p.relative_to(root).parts[0] != "inputs"]
    errors = (ValueError, OSError, KeyError, IndexError)
    for cell, (_, ids) in mapping.items():
        key = plan.key(cell)
        folder = root / key / "attempt1"
        if key not in ledger["cells"]:
            continue
        if not (folder / "record.json").exists():
            problems.append(key + ": no first attempt with a record")
            continue
        try:
            result = check_run(folder, cell, ledger["cells"][key], ledger, ledger_sha)
            if not synthetic_files:
                full_output(folder, cell[0])
            fingerprint = {"seeds": (folder / "seeds").read_bytes(),
                           "observables": b"".join((folder / n).read_bytes() for n in FILES),
                           "measured": repr(scalar_bins(folder / "Ener_scal")[plan.SKIP:]).encode()}
            fingerprint.update({"checkpoint %d" % i: p.read_bytes()
                                for i, p in enumerate(sorted(folder.glob("confout_*")))})
            for label, data in fingerprint.items():
                other = seen.setdefault((label.split()[0], sha(data)), key)
                require(other == key, "%s used twice, also by %s" % (label, other))
            values[cell] = result
        except errors as exc:
            problems.append("%s: %s" % (key, exc))
        try:
            check_control(root, cell, ids, ledger, ledger_sha)
            if not synthetic_files:
                for name in control_names(cell):
                    full_output(root / "control" / name / "attempt1", cell[0])
            controlled.append(cell)
        except errors as exc:
            problems.append("%s: %s" % (key, exc))

    cell_state, comparisons = {}, []
    for workload, _, _ in plan.WORKLOADS:
        cohort = {g: [values[c] for c in plan.cells() if c[:2] == (workload, g) and c in values]
                  for g in plan.GENERATORS}
        for g, runs in cohort.items():
            cell_state["%s/%s" % (workload, g)] = "COMPLETE" if len(runs) == plan.REPLICATES else "INCOMPLETE"
        for name in plan.OBSERVABLES:
            f, p = ([r[name] for r in cohort[g]] for g in plan.GENERATORS)
            row = dict(workload=workload, observable=name, n=[len(f), len(p)])
            if min(len(f), len(p)) >= 2:
                xf, xp = [v[0] for v in f], [v[0] for v in p]
                row.update(compare(xf, xp))
                imaginary = [mean_variance([v[1] for v in s]) for s in (f, p)]
                row["imaginary"] = [m for m, _ in imaginary]
                row["imaginary_se"] = [math.sqrt(v / len(s)) for (_, v), s in zip(imaginary, (f, p))]
                row["halves"] = [compare([v[h] for v in f], [v[h] for v in p])["delta"] for h in (2, 3)]
                left = [compare(xf[:i] + xf[i + 1:], xp)["delta"] for i in range(len(xf)) if len(xf) > 2]
                left += [compare(xf, xp[:i] + xp[i + 1:])["delta"] for i in range(len(xp)) if len(xp) > 2]
                row["leave_one_out"] = [min(left), max(left)] if left else None
                if row["flag"]:
                    problems.append("%s %s: |delta|=%.6g above 4 SE=%.6g (n=%s)" % (
                        workload, name, abs(row["delta"]), 4. * row["se"], row["n"]))
            comparisons.append(row)
    if problems:
        verdict = "FAIL"
    elif all(row.get("precise") for row in comparisons):
        verdict = "PASS"
    else:
        verdict = "INSUFFICIENT PRECISION"
    missing = [k for cell in mapping for k in control_names(cell)
               if not (root / "control" / k / "attempt1/record.json").exists()]
    if missing:
        problems.extend("missing control " + k for k in missing)
        verdict = "FAIL"
    if ledger.get("rehearsal"):
        verdict = "NOT-DATA " + verdict
    return dict(verdict=verdict, controls_planned=len(mapping), processes_planned=sum(len(control_names(c)) for c in mapping),
                missing_controls=missing, planned=len(keys), passed_checks=len(values), controls_passed=len(controlled),
                cells=cell_state, problems=problems, later_attempts=later, comparisons=comparisons, note=NOTE)


# ---------------------------------------------------------------- selftest

def put(path, text):
    """Replace a fixture file. The case folders are hard links to the clean cohort, so never write in place."""
    temporary = path.with_name(path.name + ".new")
    temporary.write_text(text)
    os.replace(temporary, path)


def write_record(folder, key, ledger_sha, binary, exit_code=0, host="h"):
    files = {p.name: sha(p.read_bytes()) for p in sorted(folder.iterdir()) if p.name != "record.json"}
    put(folder / "record.json", json.dumps({"key": key, "exit_code": exit_code, "binary_sha256": binary,
                                             "ledger_sha256": ledger_sha, "host": host, "files": files}))


def line(value, sign=1.0):
    return "2 (%.17e,%.17e) %.17e\n" % (value.real, value.imag, sign)


def fixture_settings(side, width):
    """Output of the two square Hubbard fixtures, independent of P16 generation."""
    return ["Model is : Hubbard", "Lattice is : Square", f"# unit cells : {side*side}",
            "N_FL : " + ("2" if side == 4 else "1"), "N_SUN : 2", "Beta : 2.", "Stabilization,Wrap : 10",
            "Ltau : " + ("0" if side == 4 else "1"), "Flux_1 : 0.", "Ham_U : 4.", "Ham_chem : 0.", "t : 1.",
            f"# of interacting Ops per time slice : {side*side}", "dtau,Ltrot_eff : 0.1 20", "Checkerboard : T",
            "Symm. decomp : T", "Measure Int. : 1 20", "Finite temperture version",
            "HS  couples to " + ("z-component of spin" if side == 4 else "density"),
            "Space-sequential Time-sequential moves", "Nt_sequential_start : 1", f"Nt_sequential_end : {side*side}",
            "Sequential_scheme = standard (file)", f"walker_group_size = {width} (file)", "Sweeps : 10", "Bins : 10"]


def synthetic(repo, root, value=None):
    """A clean cohort with its controls, made-up numbers. v2 records come from the independent B8 fixture writer.
    value(cell, bin, observable) -> complex per site, or None for the default."""
    sys.path.insert(0, str(Path(repo) / "testsuite/Prog.tests"))
    import restart_fixtures as fixtures
    seeds = plan.read_seeds(repo)
    ledger = {"binary_sha256": "a" * 64, "control_binary_sha256": "c" * 64, "seeds_sha256": plan.SEEDS_SHA256,
              "scripts": script_hashes(), "commit": "0123456789" * 4, "host": "h", "cells": {}, "controls": {}}
    todo = []

    def process(folder, key, books, inputs, info, binary):
        folder.mkdir(parents=True)
        width = 1 if key.startswith("control/") else 4
        side = 4 if "L4_mz0" in key else 8
        inputs["parameters"] += f"L1 = {side}\nL2 = {side}\nN_walkers = {width}\n"
        info = info + fixture_settings(side, width)
        inputs.update(info="\n".join(info + [" This executable represents commit 01234567 of branch x .",
                                              " FIN TIME: x", ""]), stdout="",
                      stderr=" Setting N_FL = 2 since this is mandatory for Mz-Hubbard model\n")
        for name, text in inputs.items():
            (folder / name).write_text(text)
        books.update({n + "_sha256": sha(inputs[n].encode()) for n in ("parameters", "accel", "seeds")})
        todo.append((folder, key, binary))

    def checkpoints(folder, cell, by_id):
        workload = cell[0]
        rows = []
        for owner, seed in enumerate(by_id):
            record = fixtures.example(owner)
            record.update({"bins": plan.BINS, "sweeps": plan.SWEEPS, "equal_count": plan.EQUAL_COUNT,
                           "tau_count": plan.TAU_COUNT[workload], "rng/key": [seed, 0],
                           "rng/position": 11, "rng/counter": [5, 0, owner, 0]})
            record["configuration"][0][0] = [float(owner), 0.]
            path = folder / ("confout_%d.g7" % owner)
            fixtures.text_record(record, path)
            data = path.read_bytes()
            rows.append("owner 0 %d 7 . - %d %016X %d %d %d %d" % (
                owner, len(data), v2.fnv1a64(data), plan.BINS, plan.SWEEPS, plan.EQUAL_COUNT, plan.TAU_COUNT[workload]))
        (folder / "confout.manifest").write_text("ALF-restart-manifest 1\n" + "\n".join(rows) + "\nend\n")

    for cell, (lines, by_id) in plan.seed_map(seeds).items():
        workload, generator, replicate = cell
        sites = plan.SIDE[workload]**2
        rng = random.Random(plan.key(cell))
        common = {"parameters": "! %s\n" % workload, "accel": 'rng = "%s"\n' % generator}
        head = [" RNG requested=%s effective=%s stream=1 state=1" % (generator, generator),
                " RNG mode=fresh input=none"]
        values, owners = {}, [{} for _ in by_id]
        for name, mean in zip(plan.OBSERVABLES, (-1.1, -1.3, 0.2, 1.0)):
            rows = []
            for b in range(plan.BINS):
                v = value(cell, b, name) if value else None
                if v is None:
                    v = complex(mean + (0. if name == "Part" else rng.gauss(0, 0.01)), 0.)
                rows.append(sites * v)
            values[name + "_scal"] = "".join(map(line, rows))
            for i, files in enumerate(owners):
                offset = 1. if name == "Part" else 1. + 0.01 * (i - 1.5)
                files[name + "_scal"] = "".join(line(v * offset) for v in rows)
        values["Green_tau"] = "1 1 (%.17e,0.5)\n" % replicate
        for files in owners:
            files["Green_tau"] = values["Green_tau"]
        block = "".join("%d\n" % seeds[n - 1] for n in lines)
        info = head + [" Walkers (chains) per process : 4",
                       " Walker groups, slices done in one slot call per group: %d" % plan.WRAP_SLICES,
                       " Walker groups, equal-time measurements in one slot call per group: %d" % plan.EQUAL_COUNT]
        if generator == "fortran":
            info += [" No initial configuration, Seed_in %d" % s for s in by_id]
        folder = root / plan.key(cell) / "attempt1"
        books = ledger["cells"][plan.key(cell)] = {"ids": list(by_id)}
        state = {"confout_%d" % i: "%s %d\n" % (plan.key(cell), i) for i in range(plan.OWNERS)}
        process(folder, plan.key(cell), books, {**common, "seeds": block, **values,
                                                **(state if generator == "fortran" else {})}, info, "a" * 64)
        if generator == "philox":
            checkpoints(folder, cell, by_id)
        for i, name in enumerate(control_names(cell)):
            control = root / "control" / name / "attempt1"
            books = ledger["controls"][name] = {}
            if generator == "fortran":
                process(control, "control/" + name, books,
                        {**common, "seeds": "%d\n" % by_id[i], "confout_0": state["confout_%d" % i], **owners[i]},
                        head + [" No initial configuration, Seed_in %d" % by_id[i]], "a" * 64)
            else:
                process(control, "control/" + name, books, {**common, "seeds": block, **values},
                        head + [" Number of mpi-processes : 4"], "c" * 64)
                checkpoints(control, cell, by_id)
    ledger_sha = sha(json.dumps(ledger, sort_keys=True).encode())
    for folder, key, binary in todo:
        write_record(folder, key, ledger_sha, binary)
    return ledger, ledger_sha


def selftest(repo):
    mapping = plan.seed_map(plan.read_seeds(repo))
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        clean = tmp / "clean"
        ledger, ledger_sha = synthetic(repo, clean)
        report = analyse(ledger, clean, mapping, ledger_sha, synthetic_files=True)
        require(report["verdict"] == "PASS" and len(report["comparisons"]) == 8 and not report["problems"]
                and report["controls_passed"] == 96, "clean cohort: %s %s" % (report["verdict"], report["problems"][:3]))
        for words in ("51% power", "4.89 SE", "G7/G9", "#357", "RG14", "MG11", "screen rounding", "no independent sample"):
            require(words in report["note"], "report text lacks " + words)
        root = tmp / "mutants"
        shutil.copytree(clean, root, copy_function=os.link)

        def case(label, verdict, reason, change=None, keys=(), seal=True, books=None, with_controls=False):
            for key in keys:
                folder = root / key / "attempt1"
                change(folder)
                if seal and folder.exists():
                    old = json.loads((folder / "record.json").read_text())
                    write_record(folder, key, ledger_sha, old["binary_sha256"])
            got = analyse(books or ledger, root, mapping, ledger_sha, synthetic_files=True)
            found = " | ".join(got["problems"])
            require(got["verdict"] == verdict and re.search(reason, found),
                    "missed planted error: %s (%s: %s)" % (label, got["verdict"], found[:300]))
            # Keep the clean control independent. Rebuild only the mutated replicates.
            restore = set(keys)
            if with_controls:
                restore.update("control/" + n for c in mapping if plan.key(c) in restore for n in control_names(c))
            for key in restore:
                shutil.rmtree(root / key)
                shutil.copytree(clean / key, root / key, copy_function=os.link)
            print("Detected %s: %s" % (label, verdict))
            return got

        def rows(folder, name, edit):
            path = folder / name
            put(path, "".join(edit(i, row) for i, row in enumerate(path.read_text().splitlines(True))))

        def parts(row):
            real, imag = row.split("(")[1].split(")")[0].split(",")
            return complex(float(real), float(imag))

        def scaled(factor, bins_=range(plan.BINS)):
            return lambda i, row: line(parts(row) * factor) if i in bins_ else row

        def on(name, edit):
            return lambda folder: rows(folder, name, edit)

        fortran = ["L4_mz0/fortran/r%02d" % r for r in range(plan.REPLICATES)]
        philox = ["L4_mz0/philox/r%02d" % r for r in range(plan.REPLICATES)]
        owner = "control/L4_mz0/r05/owner2"
        mpi = "control/L4_mz0/r05/mpi4"
        case("null production commit", "FAIL", "pinned commit", books={**ledger, "commit": None, "rehearsal": False})
        for key in (fortran[0], owner, mpi):
            case("changed U " + key, "FAIL", "Ham_U", on("info", lambda i, row: row.replace("Ham_U : 4.", "Ham_U : 2.")), [key])
        case("warning in info", "FAIL", "info warning", on("info", lambda i, row:
             row + " WARNING: parameters changed: Nwrap 10 -> 5\n" if i == 0 else row), philox[:1])
        for extra in ("L4_mz0/fortran/r24", "L4_mz0/fortran/r00b", "control/L4_mz0/r00/owner4"):
            (root / extra).mkdir()
            case(extra, "FAIL", "unplanned folder: " + extra)
            (root / extra).rmdir()
        case("biased contribution", "FAIL", "Ener: .*above 4", on("Ener_scal", scaled(1.02)), philox)
        for name in ("Ener_scal", "Pot_scal"):
            case("lost owner, numerator only, one bin of " + name, "FAIL", "pooled value",
                 on(name, scaled(0.75, [5])), fortran[5:6])
        case("lost particle contribution", "FAIL", "particle number", on("Part_scal", scaled(0.75, [5])), fortran[5:6])
        case("wrong L^2 or swapped workload", "FAIL", "particle number", on("Part_scal", scaled(4.)), philox[:1])

        def three(folder):
            def edit(i, row):
                return line(parts(row) * (1. + 0.01 * (-0.5))) if i == 5 else row  # mean of owners 0..2

            rows(folder, "Kin_scal", edit)

        case("owner lost from numerator and denominator", "FAIL", "pooled value", three, fortran[3:4])
        case("imaginary part lost", "FAIL", "pooled value",
             on("Kin_scal", lambda i, row: line(parts(row) + 0.5j) if i == 4 else row), fortran[2:3])
        case("time-displaced contribution lost", "FAIL", "Green_tau",
             on("Green_tau", lambda i, row: row.replace("0.5)", "0.375)")), fortran[2:3])
        case("control: other state", "FAIL", "state of owner 2", lambda f: put(f / "confout_0", "other\n"), [owner])
        case("control: one owner differs", "FAIL", "pooled value", on("Ener_scal", scaled(1.001)), [owner])
        case("control missing", "FAIL", "no first attempt", lambda f: shutil.rmtree(f), [owner], seal=False)
        case("Philox control: other pooled bins", "FAIL", "pooled value", on("Ener_scal", scaled(1.001)), [mpi])

        def other_state(folder):
            path = folder / "confout_1.g7"
            put(path, path.read_text().replace("rng/p 2", "rng/p 1"))
            data = path.read_bytes()
            rows(folder, "confout.manifest", lambda i, row: row if i != 2 else " ".join(
                row.split()[:6] + [str(len(data)), "%016X" % v2.fnv1a64(data)] + row.split()[8:]) + "\n")

        case("Philox control: next word differs", "FAIL", "state differs", other_state, [mpi])
        for name, value_ in (("sweeps", 90), ("equal_count", 3800)):
            def few(folder, name=name, value_=value_):
                entries = []
                for i in range(plan.OWNERS):
                    path = folder / ("confout_%d.g7" % i)
                    put(path, re.sub(r"(?m)^%s \d+$" % name, "%s %d" % (name, value_), path.read_text()))
                    data = path.read_bytes()
                    entries.append("owner 0 %d 7 . - %d %016X 10 %d %d 0" % (
                        i, len(data), v2.fnv1a64(data), value_ if name == "sweeps" else 100,
                        value_ if name == "equal_count" else plan.EQUAL_COUNT))
                put(folder / "confout.manifest", "ALF-restart-manifest 1\n" + "\n".join(entries) + "\nend\n")

            case("every Philox owner: too few " + name, "FAIL", "expected", few, philox[:1])
        case("too few Fortran measurements", "FAIL", "equal-time",
             on("info", lambda i, row: row.replace("group: %d" % plan.EQUAL_COUNT, "group: 3861")), fortran[:1])
        case("owner state twice in one run", "FAIL", "used twice within",
             lambda f: put(f / "confout_1", (f / "confout_0").read_text()), fortran[:1])
        case("owner state of another replicate", "FAIL", "checkpoint . used twice",
             lambda f: put(f / "confout_0", (f.parents[1] / "r01/attempt1/confout_0").read_text()), fortran[:1])
        case("wrong sign with matching denominator", "FAIL", "sign",
             on("Ener_scal", lambda i, row: line(-parts(row), -1.) if i == 4 else row), fortran[:1])
        case("sign off by 1e-6", "FAIL", "sign",
             on("Ener_scal", lambda i, row: line(parts(row) * (1 - 1e-6), 1 - 1e-6) if i == 4 else row), fortran[:1])

        def reuse(folder):
            for name in FILES:
                put(folder / name, (folder.parents[1] / "r01/attempt1" / name).read_text())

        case("reused owner output", "FAIL", "used twice", reuse, fortran[:1])
        case("duplicated bin", "FAIL", "occurs twice",
             lambda f: rows(f, "Kin_scal", lambda i, row: (f / "Kin_scal").read_text().splitlines(True)[5]
                            if i == 6 else row), fortran[:1])
        case("reused seeds", "FAIL", "seeds",
             lambda f: put(f / "seeds", (f.parents[1] / "r01/attempt1/seeds").read_text()), fortran[:1])
        case("swapped generator", "FAIL", "generator",
             on("info", lambda i, row: row.replace("philox", "fortran")), philox[:1])
        case("missing bin", "FAIL", "9 bins", on("Kin_scal", lambda i, row: "" if i == 9 else row), fortran[:1])
        case("NaN imaginary part", "FAIL", "nonfinite",
             on("Pot_scal", lambda i, row: row.replace("0.00000000000000000e+00)", "NaN)")), fortran[:1])
        case("output changed after the run", "FAIL", "changed after", on("Pot_scal", scaled(1.001)), fortran[:1],
             seal=False)
        case("runtime error on stderr", "FAIL", "stderr",
             lambda f: put(f / "stderr", "At line 1: Fortran runtime error\n"), fortran[:1])
        case("other commit", "FAIL", "pinned commit", on("info", lambda i, row: row.replace("01234567", "89abcdef")),
             fortran[:1])
        case("nonzero exit", "FAIL", "exit code", lambda f: write_record(f, fortran[0], ledger_sha, "a" * 64, 1),
             fortran[:1], seal=False)
        case("warm start", "FAIL", "confin", lambda f: put(f / "confin_0", "x"), fortran[:1])

        def second_attempt(folder):
            shutil.copytree(folder, folder.parent / "attempt2")
            put(folder / "stderr", "Fortran runtime error\n")

        got = case("good second attempt after a failed first", "FAIL", "stderr", second_attempt, fortran[:1])
        require(got["later_attempts"] == [fortran[0] + "/attempt2"], "later attempts are listed")
        got = case("missing run", "FAIL", "no first attempt", lambda f: shutil.rmtree(f), fortran[:1], seal=False)
        require(got["cells"]["L4_mz0/fortran"] == "INCOMPLETE" and got["comparisons"][0]["n"] == [23, 24],
                "the denominator of an incomplete cell")
        case("removed ledger row", "FAIL", "ledger", books={**ledger, "cells": {
            k: v for k, v in ledger["cells"].items() if k != fortran[0]}})
        other = json.loads(json.dumps(ledger))
        other["cells"][fortran[0]]["ids"].reverse()
        case("ledger with other seeds", "FAIL", "not the declared seeds", books=other)
        case("changed analysis script", "FAIL", "pinned ones",
             books={**ledger, "scripts": {**ledger["scripts"], "science_analysis.py": "0" * 64}})

        def noisy(folder):
            r = int(folder.parent.name[1:])
            for f in [folder] + [folder.parents[3] / "control" / name / "attempt1"
                                 for name in control_names(("L4_mz0", folder.parents[1].name, r))]:
                rows(f, "Ener_scal", scaled(1. + 0.2 * (-1)**r))
                if f != folder:
                    old = json.loads((f / "record.json").read_text())
                    write_record(f, old["key"], ledger_sha, old["binary_sha256"])

        case("variance above the gate", "INSUFFICIENT PRECISION", "", noisy, fortran + philox, with_controls=True)

        hand_cohort(repo, mapping, tmp / "hand")

    # The denominator is the sum of the signs, not the number of bins: (2+i, 0.5), (4, 1) on two sites.
    require(estimate("x", [(2 + 1j, 0.5), (4 + 0j, 1.0)], 2) == (2.0, 1. / 3.), "sign-sum denominator")

    # Hand values: x = (1,3) and (2,4): means 2 and 3, variances 2, SE = sqrt(2/2+2/2) = sqrt(2).
    got = compare([1., 3.], [2., 4.])
    require(got["delta"] == 1. and math.isclose(got["se"], math.sqrt(2.)) and not got["flag"], "hand values")
    require(compare([1.] * 24, [2.] * 24)["flag"] and not compare([1.] * 24, [1.] * 24)["flag"], "zero error")
    # The addendum: 4 SE <= 2% with equal variances means sqrt(v) <= 0.01732051 of the scale.
    for factor, precise in ((0.999999, True), (1.000001, False)):
        half = 0.01732051 * factor * math.sqrt(23. / 24.)
        data = [half, -half] * 12
        require(compare(data, data)["precise"] is precise, "precision limit %s" % factor)
    print("science_analysis selftest passed")


def hand_cohort(repo, mapping, root):
    """Every reported number of one comparison, computed by hand.

    L4 energy per site: Fortran x_r = -1.1 + r/1000, Philox the same plus D, with -1/1000 in bins 3-6 and
    +1/1000 in bins 7-10; the two warm-up bins are far off. Variance of r/1000 over r = 0..23 is 50e-6."""
    se = math.sqrt(2 * 50e-6 / 24)
    d = 4.5 * se  # above the four-SE screen, below five

    def value(cell, b, name):
        workload, generator, r = cell
        if workload != "L4_mz0" or name != "Ener":
            return None
        warm = 7. if b < 2 else 0.
        jitter = 1e-9 * b  # ten distinct bins; symmetric about each half below
        if generator == "fortran":
            return complex(-1.1 + r * 1e-3 + warm + jitter, 0.001)
        return complex(-1.1 + r * 1e-3 + d + (-1e-3 if b < 6 else 1e-3) + warm + jitter, 0.002)

    ledger, ledger_sha = synthetic(repo, root, value)
    report = analyse(ledger, root, mapping, ledger_sha, synthetic_files=True)
    row = report["comparisons"][0]
    mean = -1.1 + 0.0115 + 5.5e-9  # measured bins b = 2..9, mean jitter 5.5e-9
    expected = dict(mean_fortran=mean, mean_philox=mean + d, delta=d, se=se, detectable_51pc=4 * se,
                    detectable_80pc=4.89 * se)
    for name, number in expected.items():
        require(math.isclose(row[name], number, rel_tol=1e-9), "hand value %s: %r != %r" % (name, row[name], number))
    for name, numbers in (("imaginary", [0.001, 0.002]), ("halves", [d - 1e-3 - 2e-9, d + 1e-3 + 2e-9]),
                          ("leave_one_out", [d - 0.0005, d + 0.0005])):
        require(len(row[name]) == 2 and all(math.isclose(a, b, rel_tol=1e-6) for a, b in zip(row[name], numbers)),
                "hand value %s: %r != %r" % (name, row[name], numbers))
    require(row["n"] == [24, 24] and row["flag"] and row["precise"] and report["verdict"] == "FAIL", "hand verdict")
    require(math.isclose(row["imaginary_se"][0], 0., abs_tol=1e-12) and row["observable"] == "Ener", "hand row")
    print("hand-computed cohort reproduced")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--selftest"]:
        selftest(sys.argv[2])
    else:
        runs = Path(sys.argv[2])
        raw = (runs / "ledger.json").read_bytes()
        result = analyse(json.loads(raw), runs, plan.seed_map(plan.read_seeds(sys.argv[1])), sha(raw))
        print(json.dumps(result, indent=1))
        sys.exit(0 if result["verdict"] == "PASS" else 1)
