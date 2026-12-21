#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Independent B8 inventories for B9/B10 readers and B11 collective preflight.

The target has vertex types 1,4,2 and four time slices. Damage the last
owner only so a reader that commits early cannot pass a rollback test.
"""
import struct


def example(owner):
    """Stream version 1 after one uniform, with half the first block left."""
    return {
        "restart_version": 2, "walker_id": owner, "parameter_group": 0,
        "generation": 7, "bins": 3, "sweeps": 9, "equal_count": 18, "tau_count": 9,
        "n_op": 3, "n_time": 4, "cache_length": 2,
        "model_id": b"fixture-A", "cache_id": b"L4-A",
        "rng/algorithm": 2, "rng/state_version": 1, "rng/stream_version": 1,
        "rng/position": 1, "rng/rounds": 10, "rng/key": [0, 0],
        "rng/counter": [0, 0, owner, 0], "rng/p": 2, "rng/has_spare": 0, "rng/spare": 0.,
        "configuration": [
            [[1, 0], [2, -0.5], [-1, 0]],
            [[-1, 0], [-2, 0.25], [1, 0]],
            [[1, 0], [-1, -0.75], [1, 0]],
            [[-1, 0], [1, 0.375], [-1, 0]],
        ],
        "restart_cache": [1.25, -0.5],
    }


def bits(value):
    return struct.pack(">d", value).hex().upper()


def text_record(record, path):
    with path.open("x", encoding="ascii") as f:
        for name, value in record.items():
            if name == "restart_version":
                print("#ALF_RESTART", value, file=f)
            elif name == "configuration":
                print(name, file=f)
                for row in value:
                    for real, imag in row:
                        print(bits(real), bits(imag), file=f)
            elif name == "restart_cache":
                print(name, *map(bits, value), sep="\n", file=f)
            elif isinstance(value, bytes):
                print(name, value.hex().upper(), file=f)
            elif isinstance(value, list):
                print(name, *value, file=f)
            else:
                print(name, bits(value) if isinstance(value, float) else value, file=f)


def hdf_record(record, path):
    import h5py
    with h5py.File(path, "x") as h:
        for name, value in record.items():
            if name == "restart_version":
                h.attrs.create(name, value, dtype="<i8")
            elif isinstance(value, bytes):
                h.create_dataset(name, data=list(value), dtype="u1")
            elif name in ("rng/spare", "configuration", "restart_cache"):
                h.create_dataset(name, data=value, dtype="<f8")
            else:
                h.create_dataset(name, data=value, dtype="<i8")


def inventory(folder, hdf=False, fault=None):
    """Write into an empty directory, refusing to replace prior evidence."""
    records = [example(0), example(1)]
    last = records[1]
    if fault == "duplicate":
        records[1] = example(0)
    elif fault == "field":
        last["configuration"][2][1][1] = float("nan")
    elif fault == "truncated":
        last["restart_cache"].pop()
    elif fault not in (None, "orphan", "mixed"):
        key, value = {
            "version": ("restart_version", 3), "state": ("rng/state_version", 2),
            "model": ("model_id", b"fixture-B"), "cache": ("cache_id", b"L4-B"),
            "length": ("cache_length", 2**63 - 1), "cursor": ("rng/p", 4),
            "generation": ("generation", 6),
        }[fault]
        last[key] = value
    for i, record in enumerate(records):
        if i == 0 and fault == "orphan":
            continue
        if hdf != (i == 1 and fault == "mixed"):
            hdf_record(record, folder / f"confin_{i}.h5")
        else:
            text_record(record, folder / f"confin_{i}")
