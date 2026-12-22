#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""A16 and ADR 0009 on the initial target or under the manager's RTX session."""
import shutil
from functools import lru_cache

import resident_exact as exact
import resident_science as science
import restart_matrix as matrix
import walker_reference as ref
from science_plan import require

NATURAL = ("mz0", "mz1", "su2_0", "su2_1")
RINGS = (("ring4_U4_mu03", True, 4., 0.3, 0), ("ring4_U2_mu0", False, -2., 0., 1))


def free(run, mz, width):
    run.case = science.Hubbard(dict(L1=4, L2=4, Beta=2., Dtau=0.1, Nwrap=10, Phi_X=0., NSweep=1,
                                    NBin=2, Ltau=1, Mz=mz, ham_U=0., ham_T=1., ham_chem=0. if mz else 0.3,
                                    Checkerboard=False, Symm=False))
    host = run("host")
    exact.free_check(host, run.case)
    null = run("null", edits=dict(Nwrap=5))
    tol = matrix.tolerance(host, null)
    actual = run("trial", width, active=True)
    matrix.compare(actual, host, tol)
    exact.free_check(actual, run.case)
    science.expect_failure("shifted chemical potential", lambda: exact.free_check(actual, run.case, offset=0.01))


@lru_cache(maxsize=2)
def reference(label):
    from ref_hubbard_enum import CASES, enumerate_hubbard
    result = enumerate_hubbard(*CASES[label])
    require(abs(result.pop("avg_sign") - 1.) < 1.e-12, "enumeration sign")
    return result


def ring(run, index, width):
    label, mz, coupling, mu, tau = RINGS[index]
    values = reference(label).copy()
    if not mz:
        values["Pot"] -= 4.
        values["Ener"] -= 4.
    bins, sweeps = (4, 1) if run.args.rehearse else (100, 25)
    run.case = science.Hubbard(dict(Lattice_type="N_leg_ladder", L1=4, L2=1, ham_Tperp=0., Beta=1.,
                                    Dtau=0.5, Nwrap=2, Phi_X=0., NSweep=sweeps, NBin=bins, Ltau=tau,
                                    Mz=mz, ham_U=coupling, ham_T=1., ham_chem=mu, Checkerboard=False, Symm=False))
    result = run("sample", width or 1, active=bool(width))
    bad = exact.ring_statistics(result.path, values, bins)
    if width == 4:
        require(exact.ring_statistics(result.path, {"Pot": -values["Pot"]}, bins) == ["Pot"], "Pot sign control")
        lost = run.root / "lost"
        lost.mkdir()
        (lost / "Pot_scal").write_text("2 (0.5,0.) 0.5\n" * bins)
        science.expect_failure("lost half of both sums", lambda: exact.ring_statistics(lost, {"Pot": 1.}, bins))
    require(not bad, f"ring outside predeclared band {bad}")


def host_reference(run, label, ids, record=False):
    host = run(label, ids=ids, record=record)
    if run.rng == "fortran":
        separate = [run(f"{label}-{i}", ids=(seed,), record=record) for i, seed in enumerate(ids)]
        science.references(separate, host)
        if record:
            for i, single in enumerate(separate):
                require((single.path / "replay_decisions.txt").read_bytes() ==
                        (host.path / f"replay_decisions_walker_{i}.txt").read_bytes(), "host record owner")
    return host


def natural(run, mode):
    if mode == "split":
        cross(run, "DD")
        return
    ids = run.perturb if mode == "perturb" else run.ids
    host = host_reference(run, "host", ids)
    if mode == "perturb":
        base = run("base")
        require([i for i in range(4) if host.states[i] != base.states[i]] == [1], "seed isolation")
    null = run("null", ids=ids, edits=dict(Nwrap=3))
    width = {"perturb": 4, "reverse": 2}.get(mode, mode)
    tol = matrix.tolerance(host, null)
    trial = run("natural", width, ids=ids, active=True, reverse=mode == "reverse")
    matrix.compare(trial, host, tol)
    if mode == "reverse":
        swapped = trial.states.copy()
        swapped[0], swapped[2] = swapped[2], swapped[0]
        science.expect_failure("swapped walkers", lambda: ref.match_states(swapped, host.states))
        key = "Green_tau" if "Green_tau" in trial.bins else "Green_eq"
        trial.bins[key][1][-1] += 123.
        science.expect_failure("lost imaginary component", lambda: matrix.compare(trial, host, tol))


def replay(run, width):
    per_owner = 2 * run.case.slices * run.case.vertices * ref.COMMON["NBin"] * ref.COMMON["NSweep"]
    host = host_reference(run, "record", run.ids, record=True)
    source = host.path
    for i in range(4):
        lines = (source / f"replay_decisions_walker_{i}.txt").read_text().splitlines()
        require(len(lines) == per_owner, f"missing decisions at ID {i}")
    null = run("null", edits=dict(Nwrap=3), force=source)
    science.check_forcing(source, null, per_owner, None)
    tol = matrix.tolerance(host, null)
    trial = run("forced", width, active=True, force=source)
    matrix.match(trial, host)
    flips = science.check_forcing(source, trial, per_owner, tol)
    matrix.write_json(run.root / "forced.json", dict(natural_flips=flips, events=4*per_owner, stream_equal=True))
    matrix.compare(trial, host, tol)
    if width != 2:
        return
    # Mutations live in copies. Keep every pristine event and score file.
    bad = run.root / "weight"
    bad.mkdir()
    for path in trial.path.glob("replay_check*.txt"):
        shutil.copyfile(path, bad / path.name)
    check = bad / "replay_check_walker_1.txt"
    rows = check.read_text().splitlines()
    fields = rows[0].split()
    wrong = 0.25 if science.gpu_replay.decision_weight(fields[-1]) >= 0.5 else 0.75
    rows[0] = " ".join([*fields[:3], str(wrong)])
    check.write_text("\n".join(rows) + "\n")
    from dataclasses import replace
    science.expect_failure("weight", lambda: science.check_forcing(source, replace(trial, path=bad), per_owner, tol))
    change = run.root / "decisions"
    change.mkdir()
    for path in source.glob("replay_decisions*.txt"):
        shutil.copyfile(path, change / path.name)
    owner = change / "replay_decisions_walker_1.txt"
    rows = owner.read_text().splitlines()
    last = rows[-1]
    site, toggle, weight = last.split()
    rows[-1] = f"{site} {1-int(toggle)} {weight}"
    owner.write_text("\n".join(rows) + "\n")
    flipped = run("flipped", 2, active=True, force=change)
    science.check_forcing(change, flipped, per_owner, tol)
    require([i for i in range(4) if flipped.states[i] != host.states[i]] == [1], "wrong forced walker")
    a, b = host.states[1], flipped.states[1]
    require(a[0] == b[0] and a[2:] == b[2:], "changed stream after forced flip")
    require(sum(x != y for x, y in zip(a[1], b[1])) == 1, "wrong forced field")
    science.expect_failure("wrong decision", lambda: matrix.compare(flipped, host, tol))
    rows[-1] = last
    other = next(i for i, row in enumerate(rows) if row.split()[1] != toggle)
    rows[other], rows[-1] = rows[-1], rows[other]
    owner.write_text("\n".join(rows) + "\n")
    science.expect_failure("reordered events", lambda: science.gpu_replay.check_events(change, trial.path))


def cross(run, route):
    """Split host controls and nulls each keep their own Nwrap identity."""
    full = run("whole", 4, words=True)
    null = run("whole-null", 4, edits=dict(Nwrap=3), words=True)
    tol = matrix.tolerance(full, null)
    if route == "DD":
        uninterrupted = run("uninterrupted-device", 4, active=True, words=True)
        matrix.compare(uninterrupted, full, tol)
    previous = host = floor = None
    parts = []
    for side, width in zip(route, (2, 4)):
        edits = dict(NBin=1)
        host = run(f"host-{width}", width, previous=host, edits=edits, words=True)
        floor = run(f"null-{width}", width, previous=floor, edits=dict(edits, Nwrap=3), words=True)
        part_tol = matrix.tolerance(host, floor)
        previous = run(f"part-{width}", width, previous=previous, active=side == "D", edits=edits, words=True)
        matrix.compare(previous, host, part_tol)
        parts.append(previous)
    matrix.split_compare(*parts, full, tol)
    if route == "DD":
        matrix.split_compare(*parts, uninterrupted, tol)


def forced_cross(run, route):
    """Use a separate host recording on each side of the file boundary."""
    host = null = trial = None
    per_owner = 2 * run.case.slices * run.case.vertices
    for side, width in zip(route, (2, 4)):
        edit = dict(NBin=1)
        host = run(f"record-{width}", width, previous=host, edits=edit, record=True, words=True)
        null = run(f"null-{width}", width, previous=null, edits=dict(edit, Nwrap=3), force=host.path, words=True)
        science.check_forcing(host.path, null, per_owner, None)
        tol = matrix.tolerance(host, null)
        trial = run(f"forced-{width}", width, active=side == "D", previous=trial, edits=edit,
                    force=host.path, words=True)
        matrix.match(trial, host)
        flips = science.check_forcing(host.path, trial, per_owner, tol)
        matrix.write_json(run.root / f"forced-{width}.json",
                          dict(natural_flips=flips, events=4*per_owner, stream_equal=True))
        matrix.compare(trial, host, tol)
