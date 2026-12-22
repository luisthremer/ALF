#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""ADR 0015 inventories and the serial, discrete Hubbard subset of ADR 0014."""
import hashlib
import re
import shutil
from pathlib import Path

MANIFEST = "confout.manifest"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def inventory(root, name=MANIFEST):
    """Return canonical relative paths. Never follow a folder or file symlink out of the set."""
    file = root / name
    check(not file.is_symlink(), "linked manifest")
    lines = file.read_bytes().decode("ascii").split("\n")
    check(lines[0] == "ALF-restart-manifest 1" and lines[-2:] == ["end", ""], "bad manifest")
    rows = {}
    common = set()
    for line in lines[1:-2]:
        tag, group, owner, gen, folder, ext, size, digest, *counts = line.split(" ")
        check(tag == "owner" and len(counts) == 4 and ext in ("-", "h5") and
              all(re.fullmatch("0|[1-9][0-9]*", v) for v in [group, owner, gen, size, *counts])
              and re.fullmatch("[0-9A-F]{16}", digest) and int(gen) > 0, "bad owner line")
        check(folder in (".", f"Temp_{group}") and not (root / folder).is_symlink(), "bad set folder")
        path = Path(folder) / (f"confout_{owner}.g{gen}" + (".h5" if ext == "h5" else ""))
        key = (int(group), int(owner))
        check(key not in rows and not (root / path).is_symlink() and (root / path).stat().st_size == int(size),
              f"duplicate owner, link or wrong size for {path}")
        common.add((gen, ext, counts[0]))
        rows[key] = (path, tuple(map(int, [gen, *counts])), digest)
    check(len(common) == 1 and len({r[0] for r in rows.values()}) == len(rows), "inconsistent restart set")
    return rows


def hashes(root, names):
    return {str(name): hashlib.sha256((root / name).read_bytes()).hexdigest() for name in names}


def copy_initial(src, dst, owners):
    file = src / MANIFEST
    if file.exists() or file.is_symlink():
        names = [Path(MANIFEST)] + [r[0] for r in inventory(src).values()]
        for name in names:
            (dst / name).parent.mkdir(exist_ok=True)
            shutil.copyfile(src / name, dst / name)
        return hashes(dst, names)
    for i in range(owners):
        shutil.copyfile(src / f"confout_{i}", dst / f"confin_{i}")
    return hashes(dst, [f"confin_{i}" for i in range(owners)])


def outputs(root, n):
    if not (root / MANIFEST).exists():
        expected = {f"confout_{i}" for i in range(n)}
        current = None
    else:
        expected = set()
        for suffix in ("", ".previous", ".start"):
            name = MANIFEST + suffix
            if suffix and not (root / name).exists():
                continue
            entries = inventory(root, name)
            check(set(entries) == {(0, i) for i in range(n)}, "missing or unexpected owner")
            check(len({row[1] for row in entries.values()}) == 1, "inconsistent progress")
            expected.add(name)
            expected.update(str(row[0]) for row in entries.values())
            if not suffix:
                current = entries
    check({f.name for f in root.glob("confout*")} == expected and
          all((root / name).stat().st_size > 0 for name in expected), "missing or unexpected walker ID")
    return current


def philox_state(raw, owner, case, progress, seed=None):
    """Validate a whole-uniform stream, including cursor and the two sweep legs per site."""
    check(not raw.startswith(b"\x89HDF\r\n\x1a\n"), "HDF5 state unsupported by the B15 text reader")
    header, separator, fields = raw.partition(b"\nconfiguration\n")
    generation, bins, sweeps, equal, tau = progress
    area = case.vertices * case.slices
    position = area * (1 + 6 * sweeps)  # fresh field + 2 directions * 3 draws per proposal
    block = position // 2
    expected = {"walker_id": owner, "parameter_group": 0, "generation": generation, "bins": bins,
                "sweeps": sweeps, "equal_count": equal, "tau_count": tau, "n_op": case.vertices,
                "n_time": case.slices, "cache_length": 0, "model_id": None, "rng/algorithm": 2,
                "rng/state_version": 1, "rng/stream_version": 1, "rng/position": position, "rng/rounds": 10,
                "rng/key": None if seed is None else f"{seed % 2**32} 0",
                "rng/counter": f"{block % 2**32} {block // 2**32} {owner} 0", "rng/p": position % 2 * 2,
                "rng/has_spare": 0, "rng/spare": "0000000000000000"}
    rows = header.decode("ascii").split("\n")
    check(separator and rows[0] == "#ALF_RESTART 2" and len(rows) == len(expected)+1, "bad v2 header")
    for line, (label, value) in zip(rows[1:], expected.items()):
        key, _, saved = line.partition(" ")
        check(key == label and (saved == str(value) if value is not None else
              re.fullmatch(r"(?:[0-9A-F]{2})+" if label == "model_id" else r"[0-9]+ 0", saved)),
              f"wrong {label} for owner {owner}")
    allowed = {real + b" 0000000000000000" for real in
               (b"3FF0000000000000", b"BFF0000000000000", b"4000000000000000", b"C000000000000000")}
    check(fields.endswith(b"\n") and fields.count(b"\n") == area and set(fields.split(b"\n")[:-1]) <= allowed,
          "invalid Hubbard configuration")
    return position


def read_set(root, entries, case, progress, seeds):
    states = []
    for i in range(len(entries)):
        path, counts, digest = entries[0, i]
        check(path.suffix != ".h5", f"{path}: HDF5 set unsupported by the B15 text reader")
        check(progress is None or counts == progress, f"{path}: wrong absolute progress {counts} vs {progress}")
        raw = (root / path).read_bytes()
        philox_state(raw, i, case, counts, seeds[i] if seeds else None)
        h = 0xCBF29CE484222325
        for b in raw:
            h = ((h ^ b) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
        check(f"{h:016X}" == digest, f"{path}: digest mismatch")
        states.append(raw)
    return states
