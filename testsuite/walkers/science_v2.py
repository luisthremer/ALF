#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Independent reader of v2 text restart records and of confout.manifest (issue 376, review addendum).

Written from the record table in docs/ai/DESIGN.md ("Version 2 restart record") and the manifest
specification in "Restart set files, byte by byte". HDF5 uses h5dump.
usage: science_v2.py <repo> --selftest
"""
import copy
import glob
import math
from functools import lru_cache
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


INTEGER = re.compile(r"-?[1-9][0-9]*|0")
HEX = re.compile(r"(?:[0-9A-F]{2})*")
DOUBLE = re.compile(r"[0-9A-F]{16}")


def integer(token, low, high):
    require(INTEGER.fullmatch(token) and token != "-0" and low <= int(token) <= high, "bad integer " + token)
    return int(token)


def double(token):
    require(DOUBLE.fullmatch(token), "bad binary64 " + token)
    value = struct.unpack(">d", bytes.fromhex(token))[0]
    require(math.isfinite(value), "nonfinite value")
    return value


def decode_text(path):
    """The complete record as a dict with the names of the DESIGN.md table. Any deviation raises ValueError."""
    raw = Path(path).read_bytes()
    require(raw.endswith(b"\n") and raw.isascii(), "missing final newline or not ASCII")
    lines = raw.decode().split("\n")[:-1]
    at = [0]

    def line():
        require(at[0] < len(lines), "record ends early")
        at[0] += 1
        tokens = lines[at[0] - 1].split(" ")
        require(all(tokens), "malformed line")
        return tokens

    def named(name, count):
        tokens = line()
        require(tokens[0] == name and len(tokens) == 1 + count, "expected %s with %d values" % (name, count))
        return tokens[1:]

    def number(name, low=0, high=2**63 - 1):
        record[name] = integer(named(name, 1)[0], low, high)
        return record[name]

    def numbers(name, count, low, high):
        record[name] = [integer(t, low, high) for t in named(name, count)]

    def text(name):
        token = named(name, 1)[0]
        require(HEX.fullmatch(token), "bad byte string " + name)
        record[name] = bytes.fromhex(token)

    record = {}
    require(line() == ["#ALF_RESTART", "2"], "not a version 2 record")
    record["restart_version"] = 2
    for name in ("walker_id", "parameter_group"):
        number(name, 0, 2**31 - 1)
    number("generation", 1)
    for name in ("bins", "sweeps", "equal_count", "tau_count", "n_op"):
        number(name)
    number("n_time", 1)
    number("cache_length")
    text("model_id")
    if record["cache_length"]:
        text("cache_id")
    algorithm = number("rng/algorithm", 1, 2)
    number("rng/state_version", 1, 1)
    number("rng/stream_version", 1, 1)
    number("rng/position")
    if algorithm == 2:
        number("rng/rounds", 10, 10)
        numbers("rng/key", 2, 0, 2**32 - 1)
        numbers("rng/counter", 4, 0, 2**32 - 1)
        require(record["rng/key"][1] == 0 and
                record["rng/counter"][2:] == [record["walker_id"], record["parameter_group"]], "stream owner prefix")
        if number("rng/p", 0, 4) == 4:
            require(record["rng/counter"][:2] == [2**32-1] * 2, "cursor past block")
        number("rng/has_spare", 0, 1)
        token = named("rng/spare", 1)[0]
        record["rng/spare"] = double(token)
        require(record["rng/has_spare"] or token == "0" * 16, "spare without flag")
    else:
        text("rng/runtime")
        bits = number("rng/word_bits", 8, 64)
        require(at[0] < len(lines), "record ends early")
        count = number("rng/word_count", 1, len(lines[at[0]]))
        numbers("rng/words", count, -2**(bits - 1), 2**(bits - 1) - 1)
    require(line() == ["configuration"], "expected configuration")
    require(record["n_op"] * record["n_time"] <= len(lines) - at[0], "configuration ends early")
    rows = []
    for _ in range(record["n_time"]):
        row = []
        for _ in range(record["n_op"]):
            pair = line()
            require(len(pair) == 2, "expected a complex pair")
            row.append([double(pair[0]), double(pair[1])])
        rows.append(row)
    record["configuration"] = rows
    if record["cache_length"]:
        require(line() == ["restart_cache"] and record["cache_length"] <= len(lines) - at[0], "expected restart_cache")
        values = [line() for _ in range(record["cache_length"])]
        require(all(len(v) == 1 for v in values), "malformed cache row")
        record["restart_cache"] = [double(v[0]) for v in values]
    require(at[0] == len(lines), "trailing data")
    return record


def check_cursor(record):
    """Ordinary B14 trajectories consume whole uniforms. Raw-word probes run on disposable copies."""
    lo, hi = record["rng/counter"][:2]
    position = record["rng/position"]
    require(lo + (hi << 32) == position // 2 and record["rng/p"] == 2 * (position % 2),
            "stream cursor inconsistent with uniform count")


@lru_cache(maxsize=1)
def h5tool():
    root = os.environ.get("ALF_HDF5_DIR", "")
    found = glob.glob(root + "/**/bin/h5dump", recursive=True) if root else []
    return found[0] if found else shutil.which("h5dump")


def h5dump(*args):
    tool = h5tool()
    require(tool, "no h5dump")
    done = subprocess.run([tool, *map(str, args)], capture_output=True, text=True, timeout=30)
    require(done.returncode == 0, "h5dump failed: " + done.stderr.strip()[:200])
    return done.stdout


INTEGERS = ("H5T_STD_I64LE", "q", 8)
DOUBLES = ("H5T_IEEE_F64LE", "d", 8)
BYTES = ("H5T_STD_U8LE", "B", 1)
TYPES = {"model_id": (BYTES, 1), "cache_id": (BYTES, 1), "rng/runtime": (BYTES, 1), "rng/key": (INTEGERS, 1),
         "rng/counter": (INTEGERS, 1), "rng/words": (INTEGERS, 1), "rng/spare": (DOUBLES, 0),
         "configuration": (DOUBLES, 3), "restart_cache": (DOUBLES, 1)}  # all others: scalar integers
HEAD = ("walker_id", "parameter_group", "generation", "bins", "sweeps", "equal_count", "tau_count", "n_op",
        "n_time", "cache_length", "model_id")


def h5_dataset(path, name, tmp):
    """(values, dimensions) of one dataset stored in the file itself with the declared type and rank."""
    (kind, code, size), rank = TYPES.get(name, (INTEGERS, 0))
    header = h5dump("-p", "-H", "-d", "/" + name, path)
    require(re.search(r"DATATYPE\s+%s\b" % kind, header), "%s: wrong type" % name)
    space = re.search(r"DATASPACE\s+(SCALAR|SIMPLE \{ \(([0-9, ]+)\))", header)
    require(space, "%s: dataspace" % name)
    dims = [] if space[1] == "SCALAR" else [int(x) for x in space[2].split(",")]
    require(len(dims) == rank, "%s: rank" % name)
    count = math.prod(dims)
    require(re.search(r"\bSIZE %d\b" % (count * size), header), "%s: not fully written" % name)
    out = Path(tmp) / "value"
    h5dump("-d", "/" + name, "-b", "LE", "-o", out, path)
    data = out.read_bytes()
    require(len(data) == count * size, "%s: length" % name)
    return list(struct.unpack("<%d%s" % (count, code), data)), dims


def decode_hdf5(path):
    """The record of a v2 HDF5 file through h5dump. Exact member set, no links, then the rules of the text record."""
    header = h5dump("-p", "-H", path)
    require(not re.search(r"HARDLINK|SOFTLINK|EXTERNAL|VIRTUAL", header), "link or external storage")
    members = []
    for row in h5dump("-n", "1", path).splitlines():
        words = row.split()
        if words[:1] and words[0] in ("group", "dataset", "attribute"):
            require(len(words) == 2, "unexpected object " + row.strip())
            members.append((words[0], words[1]))
        else:
            require(not words or words[0] in ("HDF5", "FILE_CONTENTS", "}"), "link or unknown object " + row.strip())
    version = h5dump("-a", "/restart_version", path)
    require(re.search(r"DATATYPE\s+H5T_STD_I64LE", version) and "SCALAR" in version
            and re.search(r"\(0\): 2\b", version), "not a version 2 record")
    with tempfile.TemporaryDirectory() as tmp:
        get = lambda name: h5_dataset(path, name, tmp)
        algorithm, cache = get("rng/algorithm")[0][0], get("cache_length")[0][0]
        names = list(HEAD) + (["cache_id"] if cache else [])
        names += ["rng/algorithm", "rng/state_version", "rng/stream_version", "rng/position"]
        names += (["rng/rounds", "rng/key", "rng/counter", "rng/p", "rng/has_spare", "rng/spare"] if algorithm == 2
                  else ["rng/runtime", "rng/word_bits", "rng/word_count", "rng/words"])
        names += ["configuration"] + (["restart_cache"] if cache else [])
        expected = [("group", "/"), ("attribute", "/restart_version"), ("group", "/rng")]
        expected += [("dataset", "/" + n) for n in names]
        require(sorted(members) == sorted(expected), "members differ: %s" % sorted(set(members) ^ set(expected)))
        lines, values = ["#ALF_RESTART 2"], {}
        for name in names:
            data, dims = get(name)
            values[name] = data
            if name == "configuration":
                require(dims == [values["n_time"][0], values["n_op"][0], 2], "configuration extent")
                lines.append(name)
                lines += ["%s %s" % tuple(map(bits, data[i:i + 2])) for i in range(0, len(data), 2)]
            elif name == "restart_cache":
                require(dims == [cache], "restart_cache extent")
                lines += [name, *map(bits, data)]
            elif TYPES.get(name, (INTEGERS, 0))[0] is BYTES:
                lines.append("%s %s" % (name, bytes(data).hex().upper()))
            else:
                lines.append(" ".join([name, *(bits(x) if isinstance(x, float) else str(x) for x in data)]))
        text = Path(tmp) / "record"
        text.write_text("\n".join(lines) + "\n")
        return decode_text(text)


def decode_record(path):
    return decode_hdf5(path) if str(path).endswith(".h5") else decode_text(path)


def bits(value):
    return struct.pack(">d", value).hex().upper()


def decode_manifest(path, root):
    """Follow only named members. Owner rows may occur in any order (ADR 0015)."""
    raw = Path(path).read_bytes()
    require(raw.isascii() and raw.endswith(b"\n") and b"\r" not in raw, "manifest framing")
    lines = raw.decode().split("\n")[:-1]
    require(len(lines) >= 3 and lines[0] == "ALF-restart-manifest 1" and lines[-1] == "end", "manifest header/end")
    entries = []
    for row in lines[1:-1]:
        fields = row.split(" ")
        require(len(fields) == 12 and fields[0] == "owner" and all(fields), "malformed owner line")
        folder, suffix, digest = fields[4], fields[5], fields[7]
        names = ("group", "id", "G", "bytes", "bins", "sweeps", "equal", "tau")
        values = fields[1:4] + fields[6:7] + fields[8:]
        entry = {k: integer(v, int(k == "G"), 2**63 - 1) for k, v in zip(names, values)}
        require(folder in (".", "Temp_%d" % entry["group"]), "manifest folder")
        require(suffix in ("-", "h5") and DOUBLE.fullmatch(digest), "manifest suffix or digest")
        name = "confout_%d.g%d" % (entry["id"], entry["G"]) + (".h5" if suffix == "h5" else "")
        member = Path(root) / folder / name
        require(not member.parent.is_symlink() and not member.is_symlink() and member.is_file(), "missing " + name)
        data = member.read_bytes()
        require(len(data) == entry["bytes"] and fnv1a64(data) == int(digest, 16), name + ": length or digest")
        record = decode_record(member)
        for manifest_name, record_name in (("id", "walker_id"), ("group", "parameter_group"), ("G", "generation"),
                                           ("bins", "bins"), ("sweeps", "sweeps"), ("equal", "equal_count"),
                                           ("tau", "tau_count")):
            require(entry[manifest_name] == record[record_name], "manifest and record differ in " + record_name)
        entries.append({**entry, "file": str(Path(folder) / name), "suffix": suffix, "folder": folder, "record": record})
    owners = [(e["group"], e["id"]) for e in entries]
    require(owners and len(owners) == len(set(owners)), "missing or duplicate owner")
    require(len({(e["G"], e["suffix"], e["bins"], e["record"]["rng/algorithm"]) for e in entries}) == 1,
            "inconsistent publication")
    for group in {g for g, _ in owners}:
        part = [e for e in entries if e["group"] == group]
        require(sorted(e["id"] for e in part) == list(range(len(part))), "owner inventory")
        require(len({(e["folder"], e["sweeps"], e["equal"], e["tau"]) for e in part}) == 1, "group counts")
    return sorted(entries, key=lambda e: (e["group"], e["id"]))


def fnv1a64(data):
    value = 0xcbf29ce484222325
    for byte in data:
        value = ((value ^ byte) * 0x100000001b3) % 2**64
    return value


def rejected(label, check, reason=""):
    try:
        check()
    except ValueError as exc:
        require(re.search(reason, str(exc)), "%s: wrong reason %s" % (label, exc))
        print("Detected %s: %s" % (label, exc))
        return
    raise ValueError("missed planted error: " + label)




def selftest_hdf5(fixtures, tmp, philox, native, bare):
    """Fixtures: the independent B8 writer (restart_fixtures.hdf_record) on a small ctypes stand-in for h5py."""
    import science_h5
    if not science_h5.available() or not h5tool():
        print("HDF5 selftest NOT RUN: needs a shared libhdf5 and h5dump")
        return
    sys.modules["h5py"] = science_h5.Writer
    number = [0]

    def write(record, extra=None):
        number[0] += 1
        path = tmp / ("record%d.h5" % number[0])
        fixtures.hdf_record(record, path)
        if extra:
            extra(path)
        return path

    for label, record in (("Philox", philox), ("Fortran", native), ("no cache", bare)):
        got = decode_hdf5(write(record))
        require(got == record, "HDF5 %s: %r" % (label, got))

    def changed(label, reason, extra=None, **change):
        record = copy.deepcopy(philox)
        for name, value in change.items():
            record[name.replace("__", "/")] = value
        path = write(record, extra)
        rejected(label, lambda: decode_hdf5(path), reason)

    changed("HDF5 version 3", "version", restart_version=3)
    changed("HDF5 extra member", "members", extra_entry=1)
    changed("HDF5 soft link", "link|members", science_h5.soft_link)
    changed("HDF5 hard link", "link|members", science_h5.hard_link)
    changed("HDF5 nonfinite cache", "nonfinite", restart_cache=[1.25, float("inf")])
    changed("HDF5 word above 32 bit", "bad integer", rng__key=[2**32, 0])
    changed("HDF5 configuration extent", "configuration", n_time=3)
    changed("HDF5 wrong type", "type", bins=2.5)


def selftest(repo):
    sys.path.insert(0, str(Path(repo) / "testsuite/Prog.tests"))
    import restart_fixtures as fixtures  # independent B8 writer, not ALF
    # Published FNV-1a 64 values of the empty string, "a" and "foobar".
    require([fnv1a64(x) for x in (b"", b"a", b"foobar")] ==
            [0xcbf29ce484222325, 0xaf63dc4c8601ec8c, 0x85944171f73967e8], "FNV-1a64")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        number = [0]

        def write(record):
            number[0] += 1
            path = tmp / ("record%d" % number[0])
            fixtures.text_record(record, path)
            return path

        philox = fixtures.example(1)
        got = decode_text(write(philox))
        for name, value in philox.items():
            require(got[name] == value, "%s: %r != %r" % (name, got[name], value))
        native = {k: v for k, v in philox.items() if not k.startswith("rng/")}
        head = list(native)[:list(native).index("configuration")]
        rng = {"rng/algorithm": 1, "rng/state_version": 1, "rng/stream_version": 1, "rng/position": 0,
               "rng/runtime": b"gfortran", "rng/word_bits": 32, "rng/word_count": 3, "rng/words": [0, -5, 7]}
        native = {**{k: native[k] for k in head}, **rng,
                  "configuration": native["configuration"], "restart_cache": native["restart_cache"]}
        require(decode_text(write(native))["rng/words"] == [0, -5, 7], "Fortran words")
        bare = copy.deepcopy(philox)
        bare["cache_length"] = 0
        del bare["cache_id"], bare["restart_cache"]
        require("restart_cache" not in decode_text(write(bare)), "empty cache")

        text = write(philox).read_text()

        def mutated(old, new, count=1):
            require(old in text, "fixture has no " + old)
            number[0] += 1
            path = tmp / ("mutated%d" % number[0])
            path.write_text(text.replace(old, new, count))
            return lambda: decode_text(path)

        bits = fixtures.bits
        rejected("version 3", mutated("#ALF_RESTART 2", "#ALF_RESTART 3"))
        rejected("leading zero", mutated("walker_id 1", "walker_id 01"))
        rejected("plus sign", mutated("bins 3", "bins +3"))
        rejected("missing entry", mutated("sweeps 9\n", ""))
        rejected("swapped entries", mutated("generation 7\nbins 3", "bins 3\ngeneration 7"))
        rejected("lower-case hex", mutated("666978747572652D41", "666978747572652d41"))
        rejected("NaN field", mutated(bits(-0.75), bits(float("nan"))))
        last = bits(-0.5) + "\n"  # the last cache value; the same word also occurs in the configuration
        require(text.endswith(last), "fixture cache")
        for label, tail, reason in (("short cache", "", "record ends early|cache"), ("trailing data", last + "x\n", "trailing"),
                                    ("no final newline", last[:-1], "newline")):
            path = tmp / label.replace(" ", "_")
            path.write_text(text[:-len(last)] + tail)
            rejected(label, lambda: decode_text(path), reason)
        rejected("rounds", mutated("rng/rounds 10", "rng/rounds 7"))
        rejected("word above 32 bit", mutated("rng/key 0 0", "rng/key 4294967296 0"))
        rejected("block position", mutated("rng/p 2", "rng/p 4"))
        rejected("negative zero spare", mutated("rng/spare " + bits(0.), "rng/spare " + bits(-0.)))
        rejected("negative count", mutated("equal_count 18", "equal_count -1"))

        # Manifest, built from the design text: header, one line per owner, end line.
        folder = tmp / "run"
        folder.mkdir()
        lines = []
        for owner in (0, 1):
            data = write(fixtures.example(owner)).read_bytes()
            (folder / ("confout_%d.g7" % owner)).write_bytes(data)
            lines.append("owner 0 %d 7 . - %d %016X 3 9 18 9" % (owner, len(data), fnv1a64(data)))
        manifest = folder / "confout.manifest"

        def put(rows):
            manifest.write_text("ALF-restart-manifest 1\n" + "".join(r + "\n" for r in rows) + "end\n")
            return lambda: decode_manifest(manifest, folder)

        entries = put(lines)()
        require([(e["id"], e["record"]["walker_id"], e["sweeps"]) for e in entries] == [(0, 0, 9), (1, 1, 9)], "manifest")
        rejected("duplicate owner", put([lines[0], lines[0]]))
        rejected("manifest counts differ from record", put([lines[0].replace(" 3 9 18 9", " 3 8 18 9"), lines[1]]))
        rejected("length", put([lines[0].replace(" - ", " - 1"), lines[1]]))
        rows = lines[0].split()
        rows[7] = "%016X" % (int(rows[7], 16) ^ 1)
        rejected("digest", put([" ".join(rows), lines[1]]))
        rejected("no end line", lambda: (manifest.write_text("ALF-restart-manifest 1\n" + lines[0] + "\n"),
                                         decode_manifest(manifest, folder)))
        short = tmp / "short"
        whole = write(native).read_text()
        short.write_text(whole[:whole.index("rng/word_count")])
        rejected("truncated record", lambda: decode_text(short), "ends early")
        selftest_hdf5(fixtures, tmp, philox, native, bare)
    print("science_v2 selftest passed")


if __name__ == "__main__":
    selftest(sys.argv[1])
