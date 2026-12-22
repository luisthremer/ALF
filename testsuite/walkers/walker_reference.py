#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A1 reference workload for #342 and B14, serial text files, legacy Fortran streams.

SELF compares four independent processes with production groups. The equal
measurement counts in *these* cases permit averaging individual output bins.
This does not test unequal-count accumulation or expose per-ID contributions
inside a grouped bin. Those need raw state before formatting (A3). Grouping,
completion and refusal checks are RULE. Exact.tests supplies the physics REF.
"""
import restart_inventory as restart
import math
import os
import re
import shlex
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

BASE = "9d6dcf8396c1609da1446e80f58bfeb6bc7c4739"
TEMPLATE_SHA256 = "490098717934277043cd12358b27dfb0dabdf25477051c760ccc727b64d2293d"
# In this parameter group stable ID c reads line 4-c of Start/seeds, writes
# confout_c and resumes from confin_c. A separate process uses line 1 and file 0.
SEEDS_BY_ID = (814342, 1048, 452938, 790789)
PERTURBED = (814342, 227372, 452938, 790789)  # only ID 1, use line 5
COMMON = dict(L1=4, L2=4, Beta=2., Dtau=0.1, Nwrap=6, NSweep=1, NBin=2, Phi_X=0.17)


@dataclass(frozen=True)
class Case:
    edits: dict
    scheme: str = "standard"

    @property
    def spin(self):
        return self.edits.get("Model") == "Spin_Peierls"

    @property
    def flavours(self):
        return 2 if not self.spin and self.edits.get("Mz", True) else 1

    @property
    def slices(self):
        return 60 if self.edits.get("Projector") else 20  # (Beta + 2 Theta)/Dtau

    @property
    def sites(self):
        return 16

    @property
    def vertices(self):
        # Square Hubbard has one vertex per site. The A1 Spin_Peierls fixture stays at 4 x 4.
        if self.spin:
            return 48
        return self.edits.get("L1", COMMON["L1"]) * self.edits.get("L2", COMMON["L2"])

    @property
    def outputs(self):
        """Name -> scalar vector length or orbitals per lattice cell (Alloc_obs)."""
        if self.spin:
            scalars = dict(Pot=1, Part=1, PhiXY=2)
            lattice = dict(SpinZ=1, Phi=2, Dimer=2)
        else:
            scalars = dict(Kin=1, Pot=1, Part=1, Ener=1)
            lattice = dict(Green=1, SpinZ=1, Den=1)
            if self.flavours == 2:
                lattice.update(SpinXY=1, SpinT=1)
        files = {f"{key}_scal": n for key, n in scalars.items()}
        for key, n in lattice.items():
            files[f"{key}_eq"] = n
            if self.edits["Ltau"]:
                files[f"{key}_tau"] = n
        return files


CASES = {
    "mz0": Case(dict(Mz=True, Ltau=0)),
    "mz1": Case(dict(Mz=True, Ltau=1)),
    "su2_0": Case(dict(Mz=False, Ltau=0)),
    "su2_1": Case(dict(Mz=False, Ltau=1)),
    "projector": Case(dict(Projector=True, Theta=2., Ltau=1)),
    "fields": Case(dict(Model="Spin_Peierls", ham_U=1.5, ham_Lambda=0.1, Ham_omega0=0.5, Phi_X=0., Ltau=1)),
    "delayed": Case(dict(Ltau=1), "delayed"),
    "submatrix": Case(dict(Ltau=1), "submatrix"),
    "mixed": Case(dict(Global_moves=True, N_Global=3, Global_tau_moves=True, N_Global_tau=1,
                       Nt_sequential_start=1, Nt_sequential_end=16, ham_U=1., Ltau=1)),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_baseline(base, current, files):
    """Compare single-walker production bytes from clean, like-for-like builds."""
    info = (base / "info").read_text()
    commits = re.findall(r"This executable represents commit ([0-9a-f]{7,40}) of branch", info)
    require(len(commits) == 1 and BASE.startswith(commits[0]), f"{base}: expected clean baseline SHA {BASE}")
    for name in (*files, "confout_0"):
        require((base / name).read_bytes() == (current / name).read_bytes(),
                f"{current}: production bytes differ from baseline for {name}")


def check_info(text, rc, case, n, width, bins, gpu):
    require(rc == 0, f"abnormal exit rc={rc}")
    require(text.count("FIN TIME:") == 1, "missing or repeated FIN TIME")
    require(not re.search(r"\b(?:nan|inf(?:inity)?)\b", text, re.I), "nonfinite info")
    lines = [" ".join(line.split()) for line in text.splitlines()]

    def value(key, separator=":"):
        pattern = re.compile(re.escape(key) + " *" + separator + " *(.*)")
        found = [m.group(1) for m in map(pattern.fullmatch, lines) if m]
        require(len(found) == 1, f"expected one {key}, got {found}")
        return found[0]

    def expect(key, wanted):
        actual = value(key)
        require(actual == str(wanted), f"{key}: expected {wanted}, got {actual}")

    scheme = case.scheme + ("_host" if gpu else "")
    for key, wanted in (("walker_group_size", width), ("Sequential_scheme", scheme)):
        require(value(key, "=").split()[0] == str(wanted), f"wrong {key}, expected {wanted}")
    if gpu:
        require(value("gpu_disable", "=").split()[0] == ".true.", "expected gpu_disable")
    expect("N_FL", case.flavours)
    if not case.spin:
        require(float(value("Flux_1")) == COMMON["Phi_X"], "wrong twist Flux_1")
    require(list(map(float, value("dtau,Ltrot_eff").split())) == [COMMON["Dtau"], case.slices],
            "wrong dtau or Ltrot")
    expect("Measure Int.", "21 40" if case.edits.get("Projector") else "1 20")
    expect("Sweeps", 1)
    expect("Bins", bins)
    expect("Stabilization,Wrap", 6)
    expect("Nstm", (case.slices + 5) // 6)
    expect("Ltau", case.edits["Ltau"])
    expect("# of interacting Ops per time slice", case.vertices)
    if n > 1:
        expect("Walkers (chains) per process", n)
    else:
        require("Walkers (chains)" not in text, "expected a single walker")
    if width == 1:
        require("Walker groups," not in text, "grouped calls at width one")
    else:
        # Measure 1..20 then 19..1. The projector measures 21..40 both ways.
        groups = n // width * bins
        one = "one slot call per group"
        reason = None
        if case.spin:
            reason = "a vertex that is not diagonal with a discrete field (type 1 or 2)"
        elif case.scheme != "standard":
            reason = f"Sequential_scheme = {scheme} serves one walker per call"
        elif case.edits.get("Global_tau_moves"):
            reason = "global tau moves"
        expect("Walker groups, wrap and local update", f"loop over the walkers ({reason})" if reason else one)
        expect("Walker groups, equal-time measurement", one)
        expect("Walker groups, slices done in one slot call per group", 0 if reason else 2 * case.slices * groups)
        expect("Walker groups, equal-time measurements in one slot call per group",
               groups * (40 if case.edits.get("Projector") else 39))
    if case.scheme != "standard":
        require(value("N_delay", "=").split()[0] == "3", "wrong N_delay")
        counts = value("Low-rank update counts (host path)")
        counts = re.fullmatch(r"proposals (\d+), accepted (\d+), flushes (\d+)", counts)
        require(counts and int(counts[1]) == n * bins * 2 * case.slices * case.vertices
                and int(counts[2]) and int(counts[3]), "missing low-rank work")
    keys = ["Acceptance", "Effective Acceptance"]
    if case.edits.get("Global_moves"):
        expect("N_Global_tau", 1)
        expect("# moves / sweep", 3)
        keys.append("Glob Acceptance")
    rates = [float(value(key).replace("D", "E")) for key in keys]
    require(all(0 <= x <= 1 for x in rates), f"invalid acceptance {rates}")
    return rates


@dataclass(frozen=True)
class SeedLayout:
    widths: tuple
    limit: int


def seed_layout(probe):
    """Use a separate program from the same toolchain. Never infer the boundary from a checkpoint."""
    with tempfile.TemporaryDirectory(prefix="alf-seeds-") as work:
        if probe:
            exe = Path(probe).resolve()
        else:
            # Standalone --a1 also works after configure.sh and make, before building the tests.
            exe = Path(work) / "probe"
            compiler = shlex.split(os.environ.get("ALF_FC", "gfortran"))
            source = Path(__file__).resolve().with_name("seed_layout.F90")
            subprocess.run([*compiler, str(source), "-o", str(exe)], cwd=work, check=True, timeout=60)
        subprocess.run([str(exe)], cwd=work, check=True, timeout=60)
        header, *records = (Path(work) / "layout").read_text().splitlines()
    n, limit = map(int, header.split())
    widths = tuple(len(row.split()) for row in records)
    require(n > 0 and sum(widths) == n and all(widths), "incomplete intrinsic seed probe")
    expected = [(limit - i) * (1 if i % 2 else -1) for i in range(1, n + 1)]
    require([int(x) for row in records for x in row.split()] == expected, "damaged intrinsic seed probe")
    print(f"Intrinsic seed: {n} words, record widths {widths}")
    return SeedLayout(widths, limit)


def read_states(directory, n, case, layout, *, progress=None, seeds=None):
    if (directory / restart.MANIFEST).exists():
        return restart.read_set(directory, restart.outputs(directory, n), case, progress, seeds)
    files = [directory / f"confout_{c}" for c in range(n)]
    require(set(directory.glob("confout*")) == set(files), "missing or unexpected walker ID")
    states = []
    for path in files:
        state = path.read_bytes()
        rows = state.splitlines()
        first_field = len(layout.widths)
        require(len(rows) == first_field + case.vertices * case.slices, f"{path}: wrong record count")
        for row, width in zip(rows, layout.widths):
            words = row.split()
            require(len(words) == width and all(re.fullmatch(rb"-?\d+", x) and
                    -layout.limit - 1 <= int(x) <= layout.limit for x in words), f"{path}: invalid RNG state")
        require(not re.search(rb"\b(?:nan|inf(?:inity)?)\b", state, re.I), f"{path}: nonfinite state")
        for row in rows[first_field:]:
            field = row.strip()
            if case.spin and field.startswith(b"("):
                pair = PAIR.fullmatch(field.decode().replace("D", "E"))
                require(pair and all(math.isfinite(float(x)) for x in pair.groups()), f"{path}: invalid phonon field")
            else:
                require(field in (b"1", b"-1", b"2", b"-2"), f"{path}: invalid field")
        states.append(state)
    return states


def match_states(got, expected):
    require(len(got) == len(expected) == 4, "missing or unexpected walker ID")
    require(len(set(got)) == len(set(expected)) == 4, "duplicate walker state")
    for c, (a, b) in enumerate(zip(got, expected)):
        require(a == b, f"field or RNG mismatch at ID {c}")


PAIR = re.compile(r"\(([^(),]+),([^(),]+)\)")


def read_outputs(directory, shape, bins, *, cells=16, tau_points=21, dtau=0.1):
    """Check both inventories against the workload, even on identical files."""
    files = {p.name for p in directory.iterdir() if p.name.endswith(("_scal", "_eq", "_tau"))}
    require(files and files == shape.keys(), f"wrong observable files: {files ^ shape.keys()}")
    out = {}
    for name, size in shape.items():
        path = directory / name
        lines = path.read_text().replace("D", "E").replace("d", "e").splitlines()
        scalar = name.endswith("_scal")
        nt = tau_points if name.endswith("_tau") else 1
        # One header, one mean per orbital, then one momentum per cell
        # followed by nt complex numbers for every pair of orbitals.
        records = 1 if scalar else 1 + size + cells * (1 + nt * size**2)
        require(len(lines) == bins * records, f"{path}: wrong record count")
        plain, components = [], []
        for i, line in enumerate(lines):
            j = i % records
            if scalar:
                require(int(line.split()[0]) == size + 1, f"{path}: vector length")
                n_real, n_complex = 2, size
            elif j == 0:
                header = [size, cells] + ([nt, dtau] if nt > 1 else [])
                require(list(map(float, line.split()[1:])) == header, f"{path}: lattice shape")
                n_real, n_complex = 1 + len(header), 0
            elif j > size and (j - size - 1) % (1 + nt * size**2) == 0:
                n_real, n_complex = 2, 0
            else:
                n_real, n_complex = 0, 1
            pairs = PAIR.findall(line)
            fields = PAIR.sub(" ", line).split()
            require(len(pairs) == n_complex and len(fields) == n_real, f"{path}:{i + 1}: record shape")
            plain.extend(map(float, fields))
            components.extend(float(x) for pair in pairs for x in pair)
        require(all(map(math.isfinite, plain)) and all(map(math.isfinite, components)), f"{path}: nonfinite")
        out[name] = plain, components
    return out


def pooled(columns):
    """Only for this fixed number of contributions per walker."""
    require(len(columns) == 4 and len(columns[0]) and len({len(c) for c in columns}) == 1,
            "empty or incomplete comparison")
    return [math.fsum(row) / 4 for row in zip(*columns)]


def pool_bins(singles):
    require(len(singles) == 4 and singles[0] and all(s.keys() == singles[0].keys() for s in singles),
            "empty or incomplete single-walker references")
    return {name: [pooled([s[name][i] for s in singles]) for i in range(2)] for name in singles[0]}


def compare_bins(got, reference):
    require(got and got.keys() == reference.keys(), "empty or incomplete observable comparison")
    comparisons, worst = 0, 0.
    for name, values in got.items():
        for k, (kind, floor) in enumerate((("plain", 1e-300), ("complex", 1.0))):
            expected = reference[name][k]
            require(len(values[k]) == len(expected) > 0, f"{name}: {kind} count")
            for i, (x, y) in enumerate(zip(values[k], expected)):
                error = abs(x - y) / max(floor, abs(x), abs(y))
                require(error <= 1e-10, f"{name}: {kind} index {i}: got {x}, expected {y}")
                worst = max(worst, error)
            comparisons += len(expected)
    return comparisons, worst
