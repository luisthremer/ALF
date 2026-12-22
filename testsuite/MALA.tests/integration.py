#!/usr/bin/env python3
"""Short, deterministic sampling regressions using the normal ALF executable."""

import argparse
import itertools
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def parameters(*, ltau=0, projector=False, hmc=False, mala_sweeps=1, coupling=4.0, complex_phase=False,
               sweeps=8, bins=2, langevin=False, global_mala=True):
    def logical(value):
        return ".true." if value else ".false."

    return f"""&VAR_ham_name
ham_name = 'Hubbard'
/
&VAR_lattice
Lattice_type = 'N_leg_ladder', Model = 'Hubbard', L1 = 4, L2 = 1
/
&VAR_Model_Generic
Checkerboard = .false., Symm = .true., Dtau = 0.1, Beta = 1.0
Projector = {logical(projector)}, Theta = 2.0
/
&VAR_Hubbard
ham_T = 1.0, ham_Tperp = 0.0, ham_U = {coupling}, Mz = {logical(not complex_phase)}, Continuous = .true., ham_chem = {1.5 if complex_phase else 0.0}
/
&VAR_QMC
Nwrap = 5, NSweep = {sweeps}, NBin = {bins}, Ltau = {ltau}
Sequential = .false., Global_MALA_moves = {logical(global_mala)}, Langevin = {logical(langevin)}, Max_Force = 5.0
N_Global_MALA_sweeps = {mala_sweeps}, Delta_t_MALA_global = 0.1
Max_Force_MALA_global = 1.0
HMC = {logical(hmc)}, N_HMC_sweeps = 1, Leapfrog_steps = 1
Delta_t_Langevin_HMC = 0.1
/
"""


def run(binary, directory, *, previous=None, edited=False, **options):
    """edited: the confin is not the checkpoint as written, so its step record would name another file."""
    directory.mkdir(parents=True)
    (directory / "parameters").write_text(parameters(**options))
    (directory / "seeds").write_text("8752143\n")
    if previous is not None:
        shutil.copyfile(previous / "confout_0", directory / "confin_0")
        # As a user does for a Langevin run: the step record goes with its checkpoint. An edited checkpoint
        # has none; ALF then reads the step history the previous run wrote.
        step = "Langevin_time_steps" if edited else "Langevin_step_0"
        if (previous / step).is_file():
            shutil.copyfile(previous / step, directory / step)
    with (directory / "stdout").open("w") as log:
        result = subprocess.run([str(binary)], cwd=directory, stdout=log,
                                stderr=subprocess.STDOUT, timeout=30, check=False)
    if result.returncode:
        raise AssertionError(f"ALF failed in {directory}:\n"
                             + (directory / "stdout").read_text())
    return directory


def numbers(path):
    assert path.is_file() and path.stat().st_size, f"Missing/empty observable: {path}"
    values = [float(token.replace("D", "E").replace("d", "e"))
              for token in re.split(r"[\s(),]+", path.read_text().strip()) if token]
    assert all(math.isfinite(value) for value in values), f"Non-finite output: {path}"
    return values


def close(a, b, description):
    assert len(a) == len(b), f"Different lengths: {description}"
    error = max((abs(x-y) for x, y in zip(a, b)), default=0.0)
    assert error < 1e-10, f"{description}: max absolute difference {error}"


def compare_configs(a, b):
    # Configuration lines only: the "#restart_cache" block of Langevin/HMC runs is checked by restart-exact.
    lines_a = (a / "confout_0").read_text().split("#restart_cache")[0].splitlines()
    lines_b = (b / "confout_0").read_text().split("#restart_cache")[0].splitlines()
    assert lines_a[0].split() == lines_b[0].split(), "Different final RNG states"
    close([float(x) for x in lines_a[1:]], [float(x) for x in lines_b[1:]],
          "Final configurations")


def measurements(binary, root):
    for projector, hmc, moves in itertools.product([False, True], [False, True], [1, 3]):
        runs = []
        for ltau in [0, 1]:
            name = f"projector-{projector}_hmc-{hmc}_moves-{moves}_ltau-{ltau}"
            directory = run(binary, root / name, projector=projector, hmc=hmc,
                            mala_sweeps=moves, ltau=ltau)
            for observable in ["Ener_scal", "Kin_scal", "Pot_scal", "Part_scal", "Green_eq"]:
                numbers(directory / observable)
            if ltau:
                numbers(directory / "Green_tau")
            runs.append(directory)
        # Time-displaced measurement must not alter the Markov chain. For finite
        # temperature it also visits the same equal-time measurement slices;
        # comparison detects extra counting of the post-MALA state in mixed runs.
        compare_configs(*runs)
        if not projector:
            for observable in ["Ener_scal", "Kin_scal", "Pot_scal", "Part_scal"]:
                close(numbers(runs[0] / observable), numbers(runs[1] / observable), observable)


def restart(binary, root):
    for ltau, moves in itertools.product([0, 1], [1, 3]):
        directory = root / f"ltau-{ltau}_moves-{moves}"
        whole = run(binary, directory / "continuous", hmc=True, ltau=ltau,
                    mala_sweeps=moves, sweeps=10, bins=1)
        previous = None
        for step in range(10):
            previous = run(binary, directory / f"restart-{step}", previous=previous,
                           hmc=True, ltau=ltau, mala_sweeps=moves, sweeps=1, bins=1)
        compare_configs(whole, previous)


def cache_identity(binary, root):
    """Same-length L4 data from another model must be treated as a cache miss."""
    failures = []
    for hmc, ltau in [(True, 0), (True, 1), (False, 1)]:
        options = dict(langevin=not hmc, hmc=hmc, ltau=ltau, global_mala=False, bins=1, sweeps=4)
        folder = root / f"hmc-{hmc}-ltau-{ltau}"
        source = run(binary, folder / "source", coupling=16.0, **options)
        path = source / "confout_0"
        raw = path.read_text()
        fields, cache = raw.split("#restart_cache")
        lines = cache.splitlines(keepends=True)
        assert int(lines[1]) == len(lines)-2 and float(lines[2]) == 1+ltau
        cases = ["model", "force", "nan", "field", "flag", "length"]
        if hmc:
            cases += ["det", "phase"]
        # The L4 block contains real and imaginary force arrays followed
        # by Ndim x N_FL determinant logs and N_FL complex phases.
        # Four sites, ten slices. The seed vector may span several records.
        nfields = 4 * 10
        det = 3 + 2 * nfields
        for kind in cases:
            coupling = 1.0 if kind == "model" else 16.0
            data = fields
            block = lines.copy()
            if kind == "field":
                values = data.splitlines(keepends=True)
                values[-nfields] = f"{float(values[-nfields]) + 0.75}\n"
                data = "".join(values)
            if kind == "force":
                block[3] = "3.5\n"
            if kind == "nan":
                block[det if hmc else 3] = "NaN\n"
            if kind == "det":
                block[det] = "300.0\n"
            if kind == "phase":
                block[det+4*2] = "0.5\n"
            if kind == "flag":
                block[2] = f"{2-ltau}\n"
            if kind == "length":
                block[1] = f"{int(lines[1])-1}\n"
                block.pop()
            path.write_text(data)
            reference = run(binary, folder / (kind+"-bare"), previous=source, edited=True, coupling=coupling, **options)
            path.write_text(data+"#restart_cache"+"".join(block))
            candidate = run(binary, folder / kind, previous=source, edited=True, coupling=coupling, **options)
            # The HMC Ltau=0 validation pass already computes the first force from the
            # loaded fields. A corrupt block must cost no extra device pass or transfer.
            if hmc and not ltau:
                pattern = r"device force passes\s+(\d+)"
                expected = re.findall(pattern, (reference / "info").read_text())
                actual = re.findall(pattern, (candidate / "info").read_text())
                info = (reference / "info").read_text()
                if re.search(r"langevin_forces +\S+ +device", info) and expected != ["9"]:
                    failures.append(f"{folder.name}/{kind}/expected nine device passes, got {expected}")
                if actual != expected:
                    failures.append(f"{folder.name}/{kind}/force passes {actual} vs {expected}")
            names = ["confout_0", "Ener_scal", "Green_eq"]
            if ltau:
                names.append("Green_tau")
            for name in names:
                if (candidate / name).read_bytes() != (reference / name).read_bytes():
                    failures.append(f"{folder.name}/{kind}/{name}")
    # With a complex determinant the phase at the end of the force pass and
    # after resetting storage can differ in the last bits. The first kick of
    # a cache miss uses the former. Exercise both host and device witnesses.
    for coupling in (1.0, 4.0):
        options = dict(hmc=True, global_mala=False, bins=1, sweeps=3, coupling=coupling, complex_phase=True)
        folder = root / f"complex-{coupling}"
        source = run(binary, folder / "source", **options)
        path = source / "confout_0"
        fields, cache = path.read_text().split("#restart_cache")
        block = cache.splitlines(keepends=True)
        block[3] = "5.2\n"
        path.write_text(fields)
        reference = run(binary, folder / "bare", previous=source, edited=True, **options)
        path.write_text(fields + "#restart_cache" + "".join(block))
        candidate = run(binary, folder / "corrupt", previous=source, edited=True, **options)
        for name in ("confout_0", "Ener_scal", "Green_eq"):
            if (candidate / name).read_bytes() != (reference / name).read_bytes():
                failures.append(f"{folder.name}/{name}")
    assert not failures, "cache identity or force pass count: " + ", ".join(failures)


def restart_exact(binary, root):
    """KNOWN_ISSUES L4: a run split into one-sweep restarts must give a byte-identical confout_0 (configuration,
    random number generator state and the stored forces) for Langevin and HMC, with Ltau = 0 and 1."""
    cases = [(scheme, ltau, projector, False) for scheme, ltau, projector in
             itertools.product(["langevin", "hmc"], [0, 1], [False, True])]
    # HMC with global MALA: determinism check only (both caches are discarded by the updates, qmc_driver_mod)
    cases += [("hmc", ltau, False, True) for ltau in [0, 1]]
    for scheme, ltau, projector, mala in cases:
        options = dict(langevin=scheme == "langevin", hmc=scheme == "hmc", ltau=ltau, projector=projector,
                       global_mala=mala, bins=1)
        directory = root / f"{scheme}_ltau-{ltau}_projector-{projector}_mala-{mala}"
        whole = run(binary, directory / "continuous", sweeps=6, **options)
        previous = None
        for step in range(6):
            previous = run(binary, directory / f"restart-{step}", previous=previous, sweeps=1, **options)
        a = (whole / "confout_0").read_bytes()
        b = (previous / "confout_0").read_bytes()
        assert a == b, f"{directory.name}: restarted confout_0 differs from the continuous run"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("scenario", choices=["measurements", "restart", "restart-exact", "cache-identity"])
    args = parser.parse_args()
    # Keep failed runs for inspection; successful test runs clean up their files.
    root = Path(tempfile.mkdtemp(prefix=f"alf-mala-{args.scenario}-"))
    print(f"Test runs: {root}", flush=True)
    {"measurements": measurements, "restart": restart, "restart-exact": restart_exact, "cache-identity": cache_identity}[args.scenario](args.binary.resolve(), root)
    shutil.rmtree(root)
    print(f"MALA {args.scenario} checks passed")
