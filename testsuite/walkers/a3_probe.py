#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A3. Compare live host destinations before normalisation, then the actual bin files.

REF: weighted particle number, Hubbard local and density channels, and both
components of the direct Spin_Peierls field loops. SELF: compare every entry
(including every background) against runs where only one ID contributes.
"""
import argparse
import math
import re
import subprocess
from pathlib import Path
import tempfile

from a1_probe import check_raw
from walker_gate import execute, make_text, prepare, with_group, with_scheme
from walker_reference import CASES, PAIR, require
from compare_schemes import find_h5dump, print_run_output

START = Path(__file__).resolve().parents[2] / "Scripts_and_Parameters_files" / "Start"
NS, NT, NW = 16, 3, 4
IDS = range(NW)
BINS = (1, 2)


def samples(ib, local, perturb, tau=False):
    """(particle number, x field, signed weight, complex multiplier).

    In bin 1 the phases (1+i)/sqrt(2), 1 and (-1+i)/sqrt(2) multiply
    the weights 1/2, 1 and 1/4 after division by |Re phase|. In bin 2
    the second pass adds only time-displaced measurements.
    """
    b = (3 + 3j, 7) if perturb else (3 + 1j, 2)
    if ib == 1:
        return {0: [(2 + 1j, 1, .5, .5 + .5j), (1 - 1j, 4, 1, 1)],
                1: [(*b, -.25, -.25 + .25j)]}.get(local, [])
    rows = {1: [(*b, -1, -1 + 1j)], 2: [(5 - 3j, 3, 1, 1)]}.get(local, [])
    if tau:
        rows += [(z, x, s / 2, w / 2) for z, x, s, w in rows]
    return rows


def inventory(spin):
    case = CASES["fields" if spin else "mz1"]
    shapes = case.outputs
    if not spin:
        shapes["SpinZ_local"] = 1
    return shapes


def read_raw(path, spin, rank, bins=BINS, reverse=None):
    """Retain the complete complex vectors in Fortran element order."""
    shapes = inventory(spin)
    records = {}
    pairs = []
    for line in path.read_text().splitlines():
        name, *fields = line.split()
        if name == "pair":
            pairs.append(tuple(map(int, fields)))
        elif name == "owner":
            key = tuple(map(int, fields))
            require(key not in records, f"duplicate owner {key}")
            records[key] = {}
        elif name.endswith("_field"):
            require(int(fields[0]) == key[1], f"{key} crossed {name}")
            require(name not in records[key], f"{key} duplicate {name}")
            records[key][name] = None
        else:
            require(name not in records[key], f"{key} duplicate channel {name}")
            m = shapes[name]
            size = m if name.endswith("_scal") else NS * m
            if name.endswith(("_eq", "_tau")):
                size = NS * m**2 * (NT if name.endswith("_tau") else 1) + m
            n, sign, *values = fields
            require(len(values) == 2 * size, f"{key} {name} component count")
            it = map(float, values)
            payload = tuple(map(complex, it, it))
            require(math.isfinite(float(sign)) and all(math.isfinite(abs(z)) for z in payload),
                    f"{key} {name} nonfinite")
            records[key][name] = int(n), float(sign), payload
    # The pooled answer alone cannot prove both lane orders were exercised.
    first, second = NW*rank+1, NW*rank+2
    expected = [(first, second), (second, first)] if reverse is not None else []
    require(pairs == (expected[::-1] if reverse else expected), f"rank {rank} pair order {pairs}, reverse={reverse}")
    require(records.keys() == {(ib, NW*rank+i) for ib in bins for i in IDS}, "owner inventory")
    for key, record in records.items():
        require(record.keys() == shapes.keys() | {"eq_field", "tau_field"}, f"{key} channel inventory")
        del record["eq_field"], record["tau_field"]
    return records


def compare_row(expected, actual, label):
    n, sign, values = expected
    count, weight, observed = actual
    require(len(values) == len(observed) > 0, label + " shape")
    for k, (ref, got) in enumerate(zip(values, observed)):
        check_raw((n, sign, ref), (count, weight, got), f"{label}[{k}]")


def check_reference(record, spin, rank, ib, local, perturb):
    """Check independent raw values for isolated contributors and empty bins."""
    for name, actual in record.items():
        tau = name.endswith("_tau")
        rows = samples(ib, local, perturb, tau)
        n = len(rows)
        sign = sum(s for _, _, s, _ in rows)
        label = f"bin {ib} local ID {local} {name}"
        require(actual[:2] == (n, sign), label + " count or sign")
        nt = NT if tau else 1
        part = sum(z*w for z, _, _, w in rows) * (rank + 1)
        if not rows:
            values = [0j] * len(actual[2])
        elif name == "Part_scal":
            values = [part]
        elif name == "SpinZ_local":
            values = [part / NS] * NS
        elif name == "Green_tau":
            total = NS * sum(w for _, _, _, w in rows) - part/2
            for t in range(nt):
                got = sum(actual[2][t*NS:(t+1)*NS])
                check_raw((n, sign, (t+1)*total), (n, sign, got), f"{label} displacement {t}")
            continue
        elif name in ("Den_eq", "Den_tau"):
            # sum_i <n_i(t)> for each displacement. Sum over separations
            # to avoid assuming a particular numbering of the lattice sites.
            # The diagonal contraction at displacement t has a factor t+1.
            for t in range(nt):
                charges = [(z*(rank+1), w) for z, _, _, w in rows]
                density = sum((z*z + (t+1)*z*(1-z/NS))*w for z, w in charges)
                got = sum(actual[2][t*NS:(t+1)*NS])
                check_raw((n, sign, density), (n, sign, got), f"{label} displacement {t}")
            check_raw((n, sign, nt*part), (n, sign, actual[2][-1]), label + " background")
            continue
        elif name in ("PhiXY_scal", "Phi_eq", "Phi_tau"):
            # Uniform x and y fields. Each separation occurs NS times;
            # each displacement contributes to the same background.
            fields = [((x, -x-1), w) for _, x, _, w in rows]
            vector = [sum(v[j]*w for v, w in fields) for j in range(2)]
            if name == "PhiXY_scal":
                values = vector
            else:
                values = [NS * sum(v[i]*v[j]*w for v, w in fields)
                          for j in range(2) for i in range(2) for _ in range(NS*nt)]
                values += [NS*nt*x for x in vector]
        else:
            continue
        compare_row((n, sign, values), actual, label)


def compare_owners(expected, actual, label):
    require(actual.keys() == expected.keys(), label + " owner inventory")
    errors = []
    for key, record in expected.items():
        require(record.keys() == actual[key].keys(), f"{label} {key} channel inventory")
        for name, row in record.items():
            try:
                compare_row(row, actual[key][name], f"{label} bin {key[0]} ID {key[1]} {name}")
            except ValueError as exc:
                errors.append(str(exc))
    if errors:
        idle = (1, 2)
        raise ValueError(f"{len(errors)} mismatched owner channels, first: {errors[0]}. "
                         f"Bin 1 idle ID 2 Part (N, sign, sum) = {actual[idle]['Part_scal']}, "
                         f"expected {expected[idle]['Part_scal']}")


def controls(ref, spin):
    """Cross only backgrounds, leaving even their complex pooled sum intact."""
    key1, key2 = (1, 0), (1, 1)
    name = "Phi_tau" if spin else "Den_tau"
    a, b = ref[key1][name], ref[key2][name]
    require(a[2][-1] != b[2][-1], "background control has no contrast")
    bad = {key: record.copy() for key, record in ref.items()}
    for key, old, other in [(key1, a, b), (key2, b, a)]:
        bad[key][name] = (*old[:2], old[2][:-1] + other[2][-1:])
    require(sum(bad[key][name][2][-1] for key in (key1, key2)) == a[2][-1] + b[2][-1],
            "cross changed the pooled background")

    def rejected(candidate, reason):
        try:
            compare_owners(ref, candidate, "planted")
        except ValueError as exc:
            require(reason in str(exc), f"unexpected rejection: {exc}")
            return
        raise ValueError(f"missed planted error: {reason}")

    rejected(bad, name)
    rejected({key: record for key, record in ref.items() if key != key1}, "owner inventory")
    rejected({**ref, key1: ref[key2]}, "ID 0")  # duplicate ID 1 contribution
    n, s, (z,) = ref[key1]["Part_scal"]
    for row in [(n, s, (z.real,)), (2*n, 2*s, (2*z,)), (n, s, (0j,))]:
        rejected({**ref, key1: {**ref[key1], "Part_scal": row}}, "Part_scal")
    for key in [(2, 0), key2]:  # stale reset, crossed destinations
        rejected({**ref, key: ref[key1]}, f"ID {key[1]}")


def hdf5_bins(path, shapes):
    """Read the actual doubles and shape of each bin dataset, including sign/back."""
    exe = find_h5dump()
    require(exe, "h5dump required to read HDF5 bins")
    expected = {}
    for name, m in shapes.items():
        nt = NT if name.endswith("_tau") else 1
        expected[name + "/sign"] = (2,)
        if name.endswith("_scal"):
            shape = (2, m, 2)
        elif name.endswith("_local"):
            shape = (2, m, nt, NS, 2)
        else:
            shape = (2, m, m, nt, NS, 2)
            expected[name + "/back"] = (2, m, 2)
        expected[name + "/obser"] = shape
    options = [opt for key in expected for opt in ("-d", "/" + key)]
    dump = subprocess.check_output([exe, "-y", "-m", "%.17g", *options, path], text=True)
    data = {}
    for block in dump.split('DATASET "/')[1:]:
        key = block.split('"')[0]
        dims = re.search(r"SIMPLE\s*\{\s*\(([^)]*)\)", block)
        require(dims and tuple(map(int, dims[1].split(","))) == expected[key], key + " HDF5 shape")
        values = re.search(r"DATA\s*\{([^}]*)\}", block)
        numbers = list(map(float, values[1].replace(",", " ").split()))
        count = 1
        for extent in expected[key]:
            count *= extent
        require(len(numbers) == count and all(map(math.isfinite, numbers)), key + " length or nonfinite")
        if key.endswith("/sign"):
            data[key] = numbers
        else:
            it = iter(numbers)
            data[key] = list(map(complex, it, it))
    require(data.keys() == expected.keys(), "HDF5 dataset inventory")
    for name in shapes:
        obs = data[name + "/obser"]
        back = data.get(name + "/back", [])
        for i, sign in enumerate(data[name + "/sign"]):
            def bin_part(values):
                length = len(values) // 2
                return values[i*length:(i+1)*length]

            yield name, i+1, sign, bin_part(back) + bin_part(obs)


def text_block(lines, name, size, nt, backgrounds, stride):
    """Distinguish two-real coordinates from the complex rows that follow."""
    pairs = []
    for i, line in enumerate(lines):
        fields = PAIR.sub(" ", line).split()
        values = PAIR.findall(line)
        if i == 0 and name.endswith("_scal"):
            require(len(fields) == 2 and int(fields[0]) == size+1 and len(values) == size,
                    name + " vector shape")
            sign = float(fields[-1])
        elif i == 0:
            header = [size, NS] + ([nt, .1] if nt > 1 else [])
            require(not values and list(map(float, fields[1:])) == header, name + " lattice shape")
            sign = float(fields[0])
        elif i > backgrounds and (i-1-backgrounds) % stride == 0:
            require(not values and len(fields) == 2, f"{name} row {i} coordinate shape")
            require(all(map(math.isfinite, map(float, fields))), f"{name} row {i} nonfinite coordinate")
        else:
            require(not fields and len(values) == 1, f"{name} row {i} complex shape")
        pairs.extend(complex(float(x), float(y)) for x, y in values)
    require(math.isfinite(sign) and all(math.isfinite(abs(z)) for z in pairs), name + " nonfinite")
    return sign, pairs


def text_bins(directory, shapes):
    for name, size in shapes.items():
        local = name.endswith("_local")
        nt = NT if name.endswith("_tau") else 1
        backgrounds = 0 if local else size
        stride = 1 + nt*(size if local else size**2)
        length = 1 if name.endswith("_scal") else 1 + backgrounds + NS*stride
        lines = (directory / name).read_text().replace("D", "E").replace("d", "e").splitlines()
        require(len(lines) == 2*length, name + " output record count")
        for ib in BINS:
            block = lines[(ib-1)*length:ib*length]
            layout = name, size, nt, backgrounds, stride
            sign, pairs = text_block(block, *layout)
            if ib == 1 and name in ("Green_tau", "SpinZ_local"):
                k = backgrounds + 1
                bad = block.copy()
                bad[k], bad[k+1] = bad[k+1], bad[k]
                must_reject("coordinate shape", text_block, bad, *layout)
                bad = block.copy()
                bad[k] = "NaN 0"
                must_reject("nonfinite coordinate", text_block, bad, *layout)
            yield name, ib, sign, pairs


def must_reject(reason, check, *args):
    try:
        check(*args)
    except ValueError as exc:
        require(reason in str(exc), f"unexpected {check.__name__} rejection: {exc}")
        return
    raise ValueError(f"{check.__name__} missed planted {reason} error")


def check_green(values, rows, ranks, ib, hdf5):
    """The two-flavour average of GT0 is diagonal. Its transform is k independent.

    At displacement t the diagonal is (t+1) * (1 - charge/(2*NS)).
    Rank r multiplies the input charge by r+1. The raw origin has a
    further factor NS cancelled by the Fourier normalisation.
    """
    factor = sum((1 - z*(ranks+1)/(4*NS))*w for z, _, _, w in rows) / len(rows)
    expected = [0j]  # zero background
    for i in range(NS*NT):
        t = i // NS if hdf5 else i % NT
        expected.append((t+1)*factor)
    compare_row((1, 1, expected), (1, 1, values), f"bin {ib} Green_tau")


def green_controls(values, rows, ranks, hdf5):
    """Plant output corruption in the native layout after a successful check."""
    slot = 1 + (NS if hdf5 else 1)
    for reason in ("imaginary", "real", "nonfinite"):
        bad = values.copy()
        if reason == "imaginary":
            bad[1] = bad[1].real
        elif reason == "real":
            bad[1], bad[slot] = bad[slot], bad[1]  # swap displacements
        else:
            bad[-1] = complex(float("nan"), 0)
        must_reject(reason, check_green, bad, rows, ranks, 1, hdf5)


def check_phi(values, rows, name, ib, hdf5):
    """Uniform bond fields have Fourier weight only at zero momentum.

    The square 4x4 mesh enumerates (-1,0,1,2) in each direction, so the
    origin is site 5 (zero based). Each separation receives NS products.
    The Fourier transform averages over the NS equivalent separations.
    """
    nt = NT if name == "Phi_tau" else 1
    fields = [((x, -x-1), w) for _, x, _, w in rows]
    expected = [0j] * (NS*nt*4)
    for i in range(2):
        for j in range(2):
            product = NS * sum(v[i]*v[j]*w for v, w in fields) / len(fields)
            for t in range(nt):
                # HDF5 stores [j,i,t,k], text stores [k,t,i,j].
                index = ((2*j+i)*nt+t)*NS+5 if hdf5 else ((5*nt+t)*2+i)*2+j
                expected[index] = product
    compare_row((1, 1, expected), (1, 1, values), f"bin {ib} {name} lattice")


def check_output(directory, spin, ranks, perturb, hdf5):
    """One normalisation per rank. Each rank has the same sample counts."""
    shapes = inventory(spin)
    records = hdf5_bins(directory / "data.h5", shapes) if hdf5 else text_bins(directory, shapes)
    for name, ib, got_sign, pairs in records:
        rows = [r for i in IDS for r in samples(ib, i, perturb, name.endswith("_tau"))]
        n = len(rows)
        sign = sum(s for _, _, s, _ in rows) / n
        part = sum(z*w for z, _, _, w in rows) / n * (ranks+1)/2
        require(got_sign == sign, f"{name} bin {ib} sign {got_sign} expected {sign}")
        if name == "Green_tau":
            check_green(pairs, rows, ranks, ib, hdf5)
            if ib == 1 and not perturb:
                green_controls(pairs, rows, ranks, hdf5)
        if name == "Part_scal":
            compare_row((n, sign, [part]), (n, got_sign, pairs), f"bin {ib} Part")
        if name == "SpinZ_local":
            compare_row((n, sign, [part / NS]*NS), (n, got_sign, pairs), f"bin {ib} local")
        if name in ("Den_eq", "Den_tau"):
            check_raw((n, sign, part / NS), (n, got_sign, pairs[0]), f"bin {ib} {name} background")
        if name in ("PhiXY_scal", "Phi_eq", "Phi_tau"):
            phi = [sum((x, -x-1)[j]*w for _, x, _, w in rows) / n for j in range(2)]
            compare_row((n, sign, phi), (n, got_sign, pairs[:2]), f"bin {ib} {name} fields")
            if name != "PhiXY_scal":
                check_phi(pairs[2:], rows, name, ib, hdf5)
                if ib == 1 and not perturb:
                    must_reject(name + " lattice", check_phi, [0j]*(len(pairs)-2), rows, name, ib, hdf5)


def check_order(directory, hdf5):
    """IDs 0,1,2 add 2**54, -2**54, 1. Reverse traversal loses the unit."""
    shapes = {"Part_scal": 1}
    records = hdf5_bins(directory / "data.h5", shapes) if hdf5 else text_bins(directory, shapes)
    for _, ib, sign, values in records:
        compare_row((3, 1, [1/3]), (3, sign, values), f"bin {ib} stable ID order")


def check_empty(args, directory, ranks, rc):
    """Refuse an empty model bin before printing its first channel.

    An MPI run with an empty last rank must fail collectively even with
    samples on root. Tempering acceptance is outside the model inventory.
    """
    if args.check == "empty-rank":
        for rank in range(ranks):
            records = read_raw(directory / f"raw-{rank}", False, rank, bins=(1,))
            require(any(record["Part_scal"][0] > 0 for record in records.values()),
                    f"rank {rank}: expected a measured scalar")
            has_tau = any(record["Green_tau"][0] > 0 for record in records.values())
            require(has_tau == (rank < ranks-1), f"rank {rank}: wrong empty-channel setup")
    files = set(inventory(False))
    written = {name for name in files if (directory / name).exists()}
    path = directory / "data.h5"
    if args.hdf5 and path.exists():
        dump = subprocess.check_output([find_h5dump(), "-n", path], text=True)
        written.update(set(re.findall(r"dataset\s+/(\w+)/(?:obser|sign|back)\b", dump)) & files)
    log = (directory / "stdout").read_text()
    require(rc != 0 and not written,
            f"{args.check}: expected refusal before output, got exit {rc}, written {sorted(written)}")
    require(re.search(r"(?i)(?:no measurements|empty (?:model |observable )?(?:bin|channel|observable)|"
                      r"(?:zero|no) (?:samples|contributions)|measurement count.*zero)", log),
            f"missing empty-bin diagnostic: {log[-600:]}")


def run(args, spin, only=-1, reverse=False, perturb=False):
    ranks = 2 if args.mpiexec else 1
    options = CASES["fields"].edits if spin else dict(ham_h0=.25, Ltau=1, Mz=True)
    edits = dict(L1=4, L2=4, Beta=.2, Dtau=.1, Nwrap=1, NSweep=1, NBin=2,
                 N_walkers=NW, Symm=spin, **options)
    empty = args.check in ("empty-rank", "global-only", "no-updates")
    # A GPU build computes only the independent flavours and rebuilds the other one where particle-hole symmetry holds. The
    # probe hands both Green functions to the slot, so break the symmetry (ham_chem enters no observable of the probe).
    if args.gpu_build and not spin:
        edits.update(ham_chem=0.1)
    if empty:
        edits.update(NBin=1)
    if args.check in ("global-only", "no-updates"):
        edits.update(N_walkers=1, Sequential=False, Global_moves=args.check == "global-only", N_Global=1)
    text, missing = make_text((START / "parameters").read_text(), edits)
    require(not missing, f"unknown settings {missing}")
    text = with_group(with_scheme(text, "standard", 0), min(2, edits["N_walkers"]), args.gpu_build)
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp) / "run"
        prepare(directory, [text], START / "seeds", ranks, "mpi" if args.mpiexec else "serial")
        (directory / "selection").write_text(f"{only}\n")
        if args.check in ("empty-rank", "order"):
            (directory / args.check).touch()
        if reverse:
            (directory / "reverse").touch()
        if perturb:
            (directory / "perturb").touch()
        rc = execute(str(args.exe.resolve()), directory, args.mpiexec, ranks)
        if empty:
            return check_empty(args, directory, ranks, rc)
        if rc != 0:
            print_run_output(directory)
            raise ValueError(f"exit {rc}, spin={spin}, only={only}, reverse={reverse}, perturb={perturb}")
        require("FIN TIME:" in (directory / "info").read_text(), "incomplete probe")
        if args.check == "order":
            return check_order(directory, args.hdf5)
        if only == -1:
            check_output(directory, spin, ranks, perturb, args.hdf5)
        result = {}
        for rank in range(ranks):
            records = read_raw(directory / f"raw-{rank}", spin, rank, reverse=reverse if only == -1 else None)
            for (ib, wid), record in records.items():
                if only == -1:
                    result[ib, wid] = record
                elif wid == NW*rank + only:
                    check_reference(record, spin, rank, ib, only, perturb)
                    result[ib, wid] = record
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("check", choices=["controls", "ownership", "order", "empty-rank", "global-only", "no-updates"])
    parser.add_argument("--gpu-build", action="store_true")
    parser.add_argument("--hdf5", action="store_true")
    parser.add_argument("--mpiexec")
    args = parser.parse_args()
    if args.check not in ("controls", "ownership"):
        run(args, spin=False)
        print("PASS:", args.check)
        return
    errors = []
    for spin in (False, True):
        ref = {}
        for i in IDS:
            ref.update(run(args, spin, only=i))
        controls(ref, spin)
        changed = {**ref, **run(args, spin, only=1, perturb=True)}
        require(changed[1, 1]["Part_scal"] != ref[1, 1]["Part_scal"], "no particle perturbation")
        for reverse, perturb in [(False, False), (True, False), (True, True)]:
            label = f"{'Spin_Peierls' if spin else 'Hubbard'} reverse={reverse} perturb={perturb}"
            actual = run(args, spin, reverse=reverse, perturb=perturb)
            if args.check == "ownership":
                try:
                    compare_owners(changed if perturb else ref, actual, label)
                except ValueError as exc:
                    errors.append(str(exc))
    if errors:
        raise ValueError("\n".join(errors))
    print("PASS: weighted two-bin", args.check)


if __name__ == "__main__":
    main()
