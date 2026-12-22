#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B14 real-file matrix. The CLI and frozen row inventory live in science_suite.py."""
import importlib.util
import json
import math
import os
import re
import shutil
import shlex
import struct
import time
from dataclasses import dataclass
from pathlib import Path

import resident_gate as gate
import resident_science as science
import science_plan as plan
import science_run as runner
import science_v2 as v2
import walker_reference as ref
from science_plan import require
from science_v2 import check_cursor
from walker_gate import close
import h5mini
import philox_reference

REVIEW_SHA = "14c13b9187944560622aeb25ff14ae0d9faa230be2aa47a7d454a587832e2d3a"
FORMATS = ("text", "hdf5")
CROSS = ("mz1", "su2_1")
HOST = (*CROSS, "projector", "mixed")
LAYOUTS = ((1, 1), (2, 2), (4, 4), (2, 1), (2, 4))


def review_reader(path):
    """The reviewer's unmodified reader. Redirect its Mac-specific tool and scratch paths only."""
    require(runner.sha(path) == REVIEW_SHA, "unexpected review5 decoder")
    spec = importlib.util.spec_from_file_location("review5", path)
    reader = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reader)
    reader.h5 = v2.h5dump  # CLI transport only, bounded on every platform
    return reader


def check_independent(record, other):
    """Compare two independently decoded records, including signed zeros."""
    expected = dict(record)
    expected.pop("restart_version")
    expected["configuration"] = [tuple(pair) for row in expected["configuration"] for pair in row]
    if "rng/spare" in expected:
        expected["rng/spare"] = struct.pack(">d", expected["rng/spare"])

    def exact(value):
        if isinstance(value, (tuple, list)):
            return tuple(map(exact, value))
        return struct.pack(">d", value) if isinstance(value, float) else value

    require(expected.keys() == other.keys(), "independent decoder inventory")
    for name in expected:
        require(exact(expected[name]) == exact(other[name]), "independent decoder mismatch " + name)


def write_json(path, data):
    with path.open("x") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)


def hashes(folder):
    return {p.name: runner.sha(p) for p in sorted(folder.iterdir()) if p.is_file()}


def checked(argv, path, *, refusal=None, timeout=180, guard=None, importing=False, empty_range=False, hmc_alone=False,
            nwrap_change=None):
    """Seal the inputs before starting the process and keep the original streams, even on failure."""
    if guard:
        timeout = min(timeout, guard())
    before = hashes(path)
    write_json(path / "launch.json", dict(argv=list(map(str, argv)), binary=runner.sha(argv[-1] if argv[-1] != "next"
               else argv[-2]), inputs=before, started=time.time()))
    if guard:
        status, pid = runner.command(argv, path, timeout, with_pid=True)
        ended = time.time()
        try:
            guard(pid)
        finally:
            write_json(path / "exit.json", dict(status=status, pid=pid, files=hashes(path), ended=ended))
    else:
        status = runner.command(argv, path, timeout)
        write_json(path / "exit.json", dict(status=status, files=hashes(path), ended=time.time()))
    output = "\n".join((path / name).read_text(errors="replace") for name in ("stdout", "stderr"))
    if refusal:
        require(isinstance(status, int) and status > 0 and refusal in output, f"{path}: expected {refusal}, rc={status}")
        runner.analysis.check_warnings(output)
        if (path / "info").exists():
            runner.analysis.check_warnings((path / "info").read_text())
        after = hashes(path)
        inventory = lambda h: {k: v for k, v in h.items() if k.startswith("conf") or k.endswith(("_scal", "_tau", "_eq", ".h5"))}
        require(inventory(before) == inventory(after), "refusal changed checkpoints or measurements")
        return
    require(status == 0, f"{path}: rc={status} {output[-350:]}")
    notices = {"WARNING: importing the configuration of a Philox run: the new run starts new streams from seeds",
               "WARNING: configuration import: ALF cannot verify that the seeds differ from those that produced the "
               "source files. Use new seeds for independent statistics."} if importing else set()
    if hmc_alone:
        notices.add("Warning: HMC without Sequential and without Global_moves is not ergodic")
    if empty_range:
        notices.add("Warning: Nt_sequential_end is smaller than Nt_sequential_start")
    info = (path / "info").read_text()
    if nwrap_change:
        old, new = nwrap_change
        notice = f"WARNING: restart Nwrap old={old} new={new}"
        require(all(sum(line.strip() == notice for line in text.splitlines()) == 1 for text in (info, output)),
                f"{path}: expected one {notice} in info and one on the error unit")
        require("RNG mode=continue input=v2-" in info and "Seed_in" not in info, "expected set continuation")
        notices.add(notice)
    bad = [line for line in output.splitlines() if runner.analysis.BAD_OUTPUT.search(line) and line.strip() not in notices]
    require(not bad, f"{path}: {bad[:2]}")
    runner.analysis.check_warnings(info, notices)
    return info


def inventory(path, owners, hdf, versioned):
    ext = ".h5" if hdf else ""
    manifest = path / "confout.manifest"
    require(manifest.exists() == versioned, f"{path}: wrong publication format")
    if versioned:
        entries = v2.decode_manifest(manifest, path)
        require(len(entries) == owners and all(e["group"] == 0 and e["folder"] == "." and
                e["suffix"] == ("h5" if hdf else "-") for e in entries), "encoding or owner inventory")
        return [path / e["file"] for e in entries], [e["record"] for e in entries]
    members = [path / f"confout_{i}{ext}" for i in range(owners)]
    require(set(path.glob("confout*")) == set(members), "wrong plain owner inventory")
    return members, []


def stage(previous, path, importing=False):
    """Copy a published set as-is. Imports and plain continuation alone use plain names."""
    require(not list(path.glob("conf*")), "stale checkpoint")
    files = previous.members
    if previous.records and not importing:
        files = [*files, previous.path / "confout.manifest"]
        pairs = [(src, path / src.name) for src in files]
    else:
        pairs = [(src, path / ("confin_%d" % i + (".h5" if src.suffix == ".h5" else "")))
                 for i, src in enumerate(files)]
    for src, dst in pairs:
        shutil.copyfile(src, dst)
        require(runner.sha(src) == previous.seal[src.name] == runner.sha(dst), "checkpoint changed during transfer")


def legacy(member, case, layout):
    if member.suffix == ".h5":
        require({n for n, _, _ in h5mini.datasets(member)} == {"seed", "configuration"}, "legacy HDF5 inventory")
        _, words = h5mini.values(member, "seed")
        dims, flat = h5mini.values(member, "configuration")
        require(dims == (case.slices, case.vertices, 2) and all(x == 0. for x in flat[1::2]), "legacy complex shape")
        fields = flat[::2]
    else:
        rows = member.read_bytes().splitlines()
        n = len(layout.widths)
        words = [int(x) for line in rows[:n] for x in line.split()]
        fields = rows[n:]
        if not case.spin:
            fields = list(map(int, fields))
    require(len(words) == sum(layout.widths), "native vector length")
    require(len(fields) == case.slices * case.vertices, "wrong field count")
    require(case.spin or all(x in (-2, -1, 1, 2) for x in fields), "invalid discrete field")
    return tuple(words), tuple(fields)


def state(record):
    """Keep signed zero and spare bits. Compare model identity separately for half-wrap nulls."""
    def exact(x):
        if isinstance(x, list):
            return tuple(map(exact, x))
        return v2.bits(x) if isinstance(x, float) else x
    return (tuple(sorted((k, exact(v)) for k, v in record.items() if k.startswith("rng/"))),
            exact(record["configuration"]), record.get("cache_id"), exact(record.get("restart_cache")),
            tuple(record[k] for k in ("walker_id", "parameter_group", "bins", "sweeps", "equal_count", "tau_count")))


def read_h5(path, case, bins):
    out = {}
    for key, dims, raw in h5mini.datasets(path / "data.h5"):
        name, kind = key.split("/")
        require(name in case.outputs and kind in ("sign", "obser", "back"), "unexpected dataset " + key)
        size = case.outputs[name]
        nt = (21 if case.edits.get("Projector") else case.slices + 1) if name.endswith("_tau") else 1
        shapes = {"sign": (bins,), "back": (bins, size, 2),
                  "obser": (bins, size, 2) if name.endswith("_scal") else (bins, size, size, nt, case.sites, 2)}
        require(dims == shapes[kind], f"{key} dimensions {dims}")
        values = struct.unpack("<%dd" % math.prod(dims), raw)
        require(all(map(math.isfinite, values)), "nonfinite " + key)
        out[key] = (values, ()) if kind == "sign" else ((), values)
    expected = {name + "/" + k for name in case.outputs for k in ("sign", "obser", "back")
                if k != "back" or not name.endswith("_scal")}
    require(out.keys() == expected, f"HDF5 inventory differs {expected ^ out.keys()}")
    return out


@dataclass
class Result:
    path: Path
    info: str
    members: list
    records: list
    states: list
    bins: dict
    rates: list
    seal: dict
    draws: tuple = ()
    nwrap: int = 0


def assert_draws(record, words):
    expected = philox_reference.take_words(record["rng/key"], record["rng/counter"], record["rng/p"], 8)[0]
    require(tuple(words) == expected, f"stream corruption at ID {record['walker_id']}: wrong next raw words")


def probe(result, source, argv, path, guard, nwrap_change=None):
    path.mkdir()
    for name in ("parameters", "accel"):
        shutil.copyfile(source / name, path / name)
    params = path / "parameters"
    params.write_text(params.read_text().replace("Restart_import_configuration = .true.", "Restart_import_configuration = .false."))
    # The helper restores a copy without consuming replay events or adding a recording.
    if (source / "debug").exists():
        params.write_text(re.sub(r'(?im)^(\s*Debug_file\s*=\s*)"debug"', r'\1""', params.read_text()))
    stage(result, path)
    for i, row in enumerate(result.states):
        if not result.records or result.records[i]["rng/algorithm"] == 1:
            words = result.records[i]["rng/words"] if result.records else row[0]
            (path / f"native-{i}").write_text(" ".join(map(str, words)) + "\n")
    checked([*argv, "next"], path, guard=guard, hmc_alone="HMC without Sequential" in result.info,
            nwrap_change=nwrap_change)
    draws = []
    for i in range(len(result.states)):
        words = tuple(int(x, 16) for x in (path / f"next-{i}").read_text().split())
        require(len(words) == 8, "truncated draw probe")
        if result.records and result.records[i]["rng/algorithm"] == 2:
            assert_draws(result.records[i], words)
        draws.append(words)
    return tuple(draws)


class Run:
    """One generator, workload and encoding. All launches use new directories."""
    def __init__(self, args, root, rng, case, fmt="text", first=None, diag=False):
        self.args, self.root, self.rng, self.case = args, root, rng, case
        self.hdf = fmt == "hdf5"
        self.gpu = args.target != "cpu"
        self.diag = diag
        self.build = getattr(args, ("dh" if self.hdf else "dev") if self.gpu else ("h5" if self.hdf else "cpu"))
        self.mpi = args.mh if self.hdf else args.mpi
        if self.hdf:
            os.environ["ALF_H5TOOL"] = str(self.build / "testsuite/check/Prog.tests/restart-h5tool")
        first = first or (1251 if args.rehearse or getattr(args, "phase", None) == "trial" else 101)
        seeds = plan.read_seeds(args.repo)
        self.ids = plan.ids(seeds, range(first, first + 4))
        self.perturb = (self.ids[0], seeds[first + 3], *self.ids[2:])
        self.import_ids = plan.ids(seeds, range(first + 5, first + 9))
        self.guard = args.guard

    def prepare(self, name, width, ids, ranks, active, edits, rng):
        require(not (self.root / name).exists(), "attempt exists")
        settings = [f'rng = "{rng}"']
        if self.diag and active:
            settings += ["gpu_fuse_n = 0"]
            if width == 1:
                settings += ["allow_experimental = .true."]
        path = gate.setup(self.args.repo, self.root, name, width, self.case, ids=ids[:len(ids)//ranks],
                          edits=edits, settings=settings, resident=active and width > 1, strict=active,
                          disabled=self.gpu and not active)
        (path / "seeds").write_text("".join(f"{seed}\n" for seed in reversed(ids)))
        return path

    def __call__(self, name, width=1, *, ids=None, ranks=0, active=False, previous=None, edits=None,
                 importing=False, fault=None, refusal=None, publish=False, words=False, reverse=False,
                 record=False, force=None, review=False, a1=False):
        ids = ids or (self.import_ids if importing else self.ids)
        count = len(ids)
        case = self.case
        changes = {**ref.COMMON, **case.edits, **(edits or {})}
        if record or force is not None:
            changes["Debug_file"] = "debug"
        build = self.mpi if ranks else self.build
        requested = ("fortran" if self.rng == "philox" else "philox") if fault == "rng" else self.rng
        path = self.prepare(name, width, ids, ranks or 1, active, changes, requested)
        if previous:
            stage(previous, path, importing)
            if importing:
                p = path / "parameters"
                p.write_text(p.read_text().replace("&VAR_QMC", "&VAR_QMC\nRestart_import_configuration = .true.", 1))
            else:
                (path / "seeds").unlink()
            if fault == "swap":
                p = path / "confout.manifest"
                p.write_text(p.read_text().replace("owner 0 0 ", "owner 0 X ").replace("owner 0 3 ", "owner 0 0 ")
                             .replace("owner 0 X ", "owner 0 3 "))
            if fault == "damage":
                with (path / previous.members[-1].name).open("ab") as stream:
                    stream.write(b"!")
        else:
            require(not list(path.glob("conf*")), "not a fresh directory")
        if record or force is not None:
            mode = "record" if record else "replay"
            (path / "debug").write_text(f"&DEBUG\nreplay = '{mode}'\n/\n")
        if force is not None:
            for f in force.glob("replay_decisions*.txt"):
                shutil.copyfile(f, path / f.name)
        prefix = [*shlex.split(getattr(self.args, "mpiexec", "mpiexec")), "-n", str(ranks)] if ranks else []
        check = build / "testsuite/check"
        tool = check / "Lowrank.tests/restart-seed"
        exe = tool if publish else (check / "GPU.tests/resident-reverse" if reverse else build / "Prog/ALF.out")
        if hasattr(self.args, "exe_override"):
            exe = (Path(self.args.resident_reverse).resolve() if reverse else
                   self.args.mpi_override if ranks else self.args.exe_override)
        # Only an explicit edit on a set can change the interval. The after probe reads the new identity.
        nwrap_change = None
        if previous and previous.records and not importing and not refusal and edits and "Nwrap" in edits:
            if previous.nwrap != edits["Nwrap"]:
                nwrap_change = (previous.nwrap, edits["Nwrap"])
        if words and previous and not importing:
            actual = probe(previous, path, [*prefix, tool], self.root / (name + "-before"), self.guard, nwrap_change)
            require(actual == previous.draws, "stream corruption on transfer")
        info = checked([*prefix, exe], path, refusal=refusal, guard=self.guard, importing=importing, empty_range=not case.vertices,
                       hmc_alone=bool(changes.get("HMC")), timeout=3600 if changes["NBin"] > 10 else 180,
                       nwrap_change=nwrap_change)
        if refusal:
            return
        need = f"RNG requested={requested} effective={self.rng} stream=1 state=1"
        require(info.count(need) == 1, "wrong stream")
        mode = "import" if importing else ("continue" if previous else "fresh")
        require(info.count("RNG mode=" + mode + " ") == 1, "wrong start mode")
        if not previous or importing:
            seeds = list(map(int, re.findall(r"Seed_in\s+(-?\d+)", info)))
            require(seeds == list(ids[:count//(ranks or 1)]), f"selected seeds {seeds} expected {ids}")
        if ranks:
            runner.analysis.printed(info, "Number of mpi-processes", ranks)
        require(re.findall(r"(?m)^\s*walker_group_size\s*=\s*(\d+)\b", info) == [str(width)], "wrong width")
        nb = 0 if publish else changes["NBin"]
        versioned = publish or self.rng == "philox" or bool(previous and previous.records and not importing)
        members, records = inventory(path, count, self.hdf, versioned)
        if review and records:
            self.args.reader.HERE = str(self.root)
            decoded = self.args.reader.manifest(str(path), str(path / "confout.manifest"), "confout")
            require(len(decoded) == count, "independent inventory")
            for independent, _, _ in decoded:
                check_independent(records[independent["walker_id"]], independent)
        if records:
            ns = nb * changes["NSweep"]
            eq = 2*case.slices - 1 if not case.edits.get("Projector") else 40
            increments = (nb, ns, ns * eq, ns * changes["Ltau"])
            if changes.get("HMC"):
                increments = (nb, ns, ns * 27, ns * 2) if changes["Global_MALA_moves"] else (nb, ns, ns * 9, ns)
            for i, r in enumerate(records):
                if self.rng == "philox":
                    require(r["rng/algorithm"] == 2 and r["rng/key"] == [ids[i], 0] and
                            r["rng/counter"][2:] == [i, 0], f"wrong stream at ID {i}")
                    check_cursor(r)
                else:
                    require(r["rng/algorithm"] == 1, "wrong native stream")
                keys = ("bins", "sweeps", "equal_count", "tau_count")
                old = previous.records[i] if previous and previous.records and not importing else {}
                require(all(r[k] == old.get(k, 0) + v for k, v in zip(keys, increments)), f"progress {i}: {increments}")
                require((r["n_op"], r["n_time"]) == (case.vertices, case.slices), "field layout")
                if changes.get("HMC"):
                    check_cache(r, changes["Global_MALA_moves"])
                else:
                    require(not r["cache_length"], "unexpected cache for discrete workload")
                if old:
                    expected = old["model_id"]
                    if nwrap_change:
                        saved, current = (f"\nq:nwrap=i:{n}\n".encode() for n in nwrap_change)
                        require(expected.count(saved) == 1, "wrong saved Nwrap")
                        expected = expected.replace(saved, current)
                    require(expected == r["model_id"], "model identity changed")
            states = [state(r) for r in records]
        else:
            states = [legacy(p, case, self.args.layout) for p in members]
            if not self.hdf:
                ref.read_states(path, count, case, self.args.layout)
        result = Result(path, info, members, records, states, {}, [], hashes(path), nwrap=changes["Nwrap"])
        if words:
            result.draws = probe(result, path, [*prefix, tool], self.root / (name + "-after"), self.guard)
        if publish:
            return result
        require(info.count("FIN TIME:") == 1 and not re.search(r"\b(?:nan|inf(?:inity)?)\b", info, re.I), "completion")
        runner.analysis.printed(info, "Sweeps", changes["NSweep"])
        runner.analysis.printed(info, "Bins", nb)
        if self.gpu and not case.edits.get("Projector") and not case.edits.get("Global_moves"):
            if active and self.args.target == "device":
                self.args.offload(info)
            gate.verify(info, self.args.target, width, case, bins=nb, sweeps=changes["NSweep"], owners=count,
                        nwrap=changes["Nwrap"], window=(1, case.slices), disabled=not active)
            science.verify_settings(info, case, changes)
        if self.diag and active:
            require(re.search(r"(?m)^\s*gpu_fuse_n\s*=\s*0\b", info), "diagnostic did not disable fusion")
        if reverse:
            visits = re.findall(r"(?m)^\s*Resident order ([\d ]+)$", (path / "stdout").read_text())
            require([list(map(int, x.split())) for x in visits] == [[2, 3], [0, 1]] * (nb * changes["NSweep"]),
                    "resident order")
        if changes.get("HMC"):
            result.rates = [float(x.replace("D", "E")) for x in re.findall(
                r"(?m)^\s*(?:HMC Acceptance|Global Acceptance_MALA)\s*:\s*(\S+)", info)]
            require(len(result.rates) == 1 + int(changes["Global_MALA_moves"]) and
                    all(0 <= x <= 1 for x in result.rates), "invalid HMC or MALA acceptance")
        elif a1 and not ranks:
            result.rates = ref.check_info(info, 0, case, count, width, nb, self.gpu)
        else:
            result.rates = [float(x.replace("D", "E")) for x in re.findall(
                r"(?m)^\s*(?:(?:Effective|Glob) )?Acceptance\s*:\s*(\S+)", info)]
            require(len(result.rates) == (2 + int(bool(case.edits.get("Global_moves"))) if case.vertices else 0)
                    and all(0 <= x <= 1 for x in result.rates), "invalid acceptance")
        result.bins = read_h5(path, case, nb) if self.hdf else ref.read_outputs(
            path, case.outputs, nb, cells=case.sites, tau_points=21 if case.edits.get("Projector") else case.slices+1,
            dtau=changes["Dtau"])
        return result


def match(left, right, *, null=False):
    """Separate draw corruption from field, metadata and numerical failures."""
    require(len(left.states) == len(right.states) > 0, "missing owner")
    require(left.draws == right.draws, "stream corruption: next draws")
    for i, (x, y) in enumerate(zip(left.states, right.states)):
        require(x[0] == y[0], f"stream corruption: state or spare at ID {i}")
        require(x[1] == y[1], f"trajectory divergence: fields at ID {i}")
        require(x[2:] == y[2:], f"cache or progress at ID {i}")
    if left.path and right.path:
        for name in left.bins:
            if "/" not in name:
                meta = name + "_info"
                require((left.path / meta).read_bytes() == (right.path / meta).read_bytes(), f"{name}: metadata")
        if not left.records and left.members and left.members[0].suffix != ".h5":
            require([left.seal[p.name] for p in left.members] == [right.seal[p.name] for p in right.members],
                    "legacy checkpoint bytes")
    if not null:
        require([r["model_id"] for r in left.records] == [r["model_id"] for r in right.records], "model identity")


def difference(actual, expected):
    require(actual.keys() == expected.keys() and actual, "different output inventory")
    worst = 0.
    for name in actual:
        for x, y in zip(actual[name], expected[name]):
            require(len(x) == len(y), f"bin shape {name}")
            for a, b in zip(x, y):
                require(math.isfinite(a) and math.isfinite(b), f"nonfinite {name}")
                worst = max(worst, abs(a-b) / max(1., abs(b)))
    return worst


def check_bins(got, expected, tol=None):
    if tol is None:
        # HDF5 stores signs and complex values separately.
        for key in got:
            if "/" in key:
                require(key in expected, "missing dataset")
                i = 0 if key.endswith("/sign") else 1
                x, y = got[key][i], expected[key][i]
                require(len(x) == len(y) > 0 and all(abs(a-b) <= 1.e-10 * max(abs(a), abs(b), 1. if i else 1.e-300)
                        for a, b in zip(x, y)), "host HDF5 mismatch " + key)
        if all("/" not in name for name in got):
            ref.compare_bins(got, expected)
        require(got.keys() == expected.keys() and got, "host bin inventory")
    else:
        worst = difference(got, expected)
        require(worst <= tol, f"physical discrepancy {worst} exceeds {tol}")
        print(f"scaled difference {worst:.9g}, tolerance {tol:.9g}")


def compare(got, expected, tol=None):
    match(got, expected)
    require(close(got.rates, expected.rates) or not got.rates and not expected.rates, "acceptance")
    check_bins(got.bins, expected.bins, tol)


def split_compare(first, last, full, tol=None):
    match(last, full)
    require(first.bins.keys() == last.bins.keys(), "missing split bins")
    joined = {n: [list(a) + list(b) for a, b in zip(first.bins[n], last.bins[n])] for n in first.bins}
    check_bins(joined, full.bins, tol)


def tolerance(host, null):
    match(null, host, null=True)
    pg = science.e2e.green_precision(host.path)
    require(pg and math.isfinite(pg[0]) and pg[0] >= 0., "invalid host Precision Green mean")
    floor = difference(host.bins, null.bins)
    print(f"host PG {pg[0]:.9g}, half-wrap null {floor:.9g}")
    return science.e2e.tolerance_rule(pg[0], floor)


def a1(run):
    if run.case.spin and run.rng == "philox":
        run("type4", 2, refusal="fields of type 4")
        return

    def reference(label, ids, previous=None, bins=2):
        if run.rng == "philox":
            return run(label, ranks=4, ids=ids, previous=previous, edits=dict(NBin=bins), words=True)
        return [run(f"{label}-{i}", ids=(seed,), a1=True, previous=previous[i] if previous else None,
                    edits=dict(NBin=bins), words=True) for i, seed in enumerate(ids)]

    def against(got, controls):
        if run.rng == "philox":
            compare(got, controls)
        else:
            science.references(controls, got)

    controls = reference("controls", run.ids)
    groups = [run(f"group-{width}", width, a1=True, words=True) for width in (1, 2, 4)]
    for group in groups:
        against(group, controls)
        compare(group, groups[0])
    perturbed = run("perturb", 4, ids=run.perturb, a1=True, words=True)
    against(perturbed, reference("altered", run.perturb))
    require([i for i in range(4) if perturbed.states[i] != groups[0].states[i]] == [1], "seed isolation")
    previous = separate = None
    for width in (2, 4):
        separate = reference(f"ref-{width}", run.ids, separate, 1)
        previous = run(f"part-{width}", width, previous=previous, edits=dict(NBin=1), a1=True, words=True)
        against(previous, separate)
    match(previous, groups[0])


def host_split(run, layout=None, retain=False):
    # The zero-bin helper publishes a Fortran state; subsequent ALF runs must preserve v2.
    start = run("publish", 2, publish=True, words=True, review=True) if retain else None
    full = run("whole", 4, words=True, previous=start)
    n, m = layout or (0, 0)
    first = run("first", 4//n if n else 2, ranks=n, edits=dict(NBin=1), words=True, previous=start,
                review=not layout and not retain and run.case == ref.CASES["mz1"])
    last = run("last", 4//m if m else 4, ranks=m, previous=first, edits=dict(NBin=1), words=True)
    split_compare(first, last, full)
    if layout:
        whole = run("mpi-whole", 4//n, ranks=n, words=True)
        compare(whole, full)
        split_compare(first, last, whole)


def incompatible(run, fault):
    mpi = 2 if fault in ("swap", "damage") else 0
    source = run("source", 2, edits=dict(NBin=1), ranks=mpi)
    if fault == "import":
        imported = run("import", 4, previous=source, importing=True, words=True)
        require(all(a[0] != b[0] for a, b in zip(imported.states, source.states)), "import reused streams")
        run("resume-import", 4, ids=run.import_ids, previous=imported, edits=dict(NBin=1), words=True)
    else:
        reason = "conflicts with the saved RNG" if fault == "rng" else (
            "a file of the set named in confout.manifest is missing or changed: ")
        run("refuse", 2, previous=source, ranks=mpi, fault=fault, refusal=reason)


def controls():
    """Mutate already decoded outputs so hashes alone cannot pass the test."""
    import copy
    import restart_fixtures
    record = restart_fixtures.example(0)
    v2.rejected("wrong force cache", lambda: check_cache(record, True), "cache identity")
    assert_draws(record, [0xBC57AC4C, 0x9B00DBD8, *philox_reference.block((0, 0), (1, 0, 0, 0)),
                          *philox_reference.block((0, 0), (2, 0, 0, 0))[:2]])
    v2.rejected("wrong next raw word", lambda: assert_draws(record, [0]*8), "stream corruption")
    want = Result(None, "", [], [record], [state(record)], {"x": ([1.], [2., 3.])}, [0.5], {})
    for key, bad, reason in (("rng/p", 3, "stream"), ("rng/spare", -0., "spare"),
                             ("cache_id", b"other", "cache"), ("bins", 4, "progress"),
                             ("model_id", b"other", "identity"), ("configuration", [], "trajectory")):
        got = copy.deepcopy(want)
        got.records[0][key] = bad
        got.states[0] = state(got.records[0])
        v2.rejected(key, lambda: compare(got, want), reason)
    got = copy.deepcopy(want)
    got.bins["x"][1][-1] += 1.e-6
    v2.rejected("imaginary component", lambda: compare(got, want, 1.e-11), "physical")
    v2.rejected("swapped walkers", lambda: ref.match_states([1, 0, 2, 3], [0, 1, 2, 3]), "ID")
    v2.rejected("missing bin", lambda: check_bins({"x": ([1.], [])}, want.bins), "count")


def check_cache(record, mala):
    # DESIGN, Layout of restart_cache. B11 odd Kagome fixture, 243 fields and two flavours.
    identity = b"ALF-cache/1 main=hmc mala=" + (b"T" if mala else b"F") + b" nop=27 nt=9 ndim=27 nfl=2 step=F"
    require(record.get("cache_id") == identity, "HMC cache identity")
    size = 1 + 2*243 + (27+2)*2
    require(record["cache_length"] == size * (2 if mala else 1), "HMC cache length")
    for start in range(0, record["cache_length"], size):
        block = record["restart_cache"][start:start + size]
        require(len(block) == size and (block[0] == 2 or not any(block)), "HMC force block")


class Kagome(science.Hubbard):
    @property
    def vertices(self):
        return 3 * self.sites

    @property
    def outputs(self):
        return {key: 1 if key.endswith("_scal") else 3 for key in super().outputs}


def continuous(run, mala):
    run.case = Kagome(dict(Lattice_type="Kagome", L1=3, L2=3, Beta=.9,
        Dtau=.1, Nwrap=5, Phi_X=0., NSweep=3, NBin=2, Ltau=1, Mz=True, ham_U=4., ham_T=1.,
        ham_chem=0., Checkerboard=False, Symm=True, Continuous=True, Sequential=False, HMC=True,
        Leapfrog_steps=2, Delta_t_Langevin_HMC=.1, Global_MALA_moves=mala, N_Global_MALA_sweeps=2,
        Delta_t_MALA_global=.1, Max_Force_MALA_global=1.5))
    ids = run.ids[-1:]
    whole = run("whole", ids=ids, words=True)
    split = run("first", ids=ids, words=True, edits=dict(NBin=1), review=True)
    if not mala:
        require(split.records[0]["rng/has_spare"] == 1, "no spare at HMC boundary")
    last = run("last", ids=ids, words=True, edits=dict(NBin=1), previous=split)
    split_compare(split, last, whole)
