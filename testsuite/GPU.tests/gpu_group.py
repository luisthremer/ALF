"""Device walker groups: replay the host decisions in slice order and check natural decisions too."""
from pathlib import Path
import math
import sys
import tempfile

import gpu_e2e as e

GROUP = 'allow_experimental = .true.\nSequential_scheme = "group_device"\npropagate_slice = "group_device"\n'
HOST = 'Sequential_scheme = "standard_host"\npropagate_slice = "host"\n'
e.DEBUG_BUILD = True


def case(base, exe, start, nw, width, mz):
    edits = dict(N_walkers=nw, Mz=mz, Ltau=0, Beta=2, NSweep=1, NBin=2, Phi_X=0.17)
    seeds = (start / "seeds").read_text().split()[:nw]

    def prep(name, accel, pars=edits, seed=seeds):
        d = base / name
        e.prepare(d, start, pars)
        (d / "accel_base").write_text(accel)
        (d / "seeds").write_text("\n".join(seed) + "\n")
        return d

    def run(d, mode=None, host=False, refuse=None, fault=None):
        opts = {"ALF_GPU_DISABLE": "1"} if host else {}
        if mode:
            opts["ALF_REPLAY"] = mode
        if fault:
            opts.update(ALF_GPU_DEBUG="1", ALF_GPU_FAULT=fault)
        rc = e.run(exe, d, opts, None)
        out = (d / "stdout").read_text(errors="replace")
        if refuse:
            assert rc and refuse in out, (d, out[-1200:])
        else:
            assert not rc, (d, out[-1200:])
        return d

    ref = run(prep("ref", HOST), host=True)
    null = run(prep("null", HOST, e.null_edits(edits)), host=True)
    tol = e.tolerance_rule(e.green_precision(ref)[0], e.null_level(ref, null))
    singles = []
    for w in range(nw):
        d = run(prep(f"single{w}", HOST, dict(edits, N_walkers=1), [seeds[-1-w]]), "record", True)
        assert (d / "confout_0").read_bytes() == (ref / f"confout_{w}").read_bytes()
        singles.append((d / "replay_decisions.txt").read_text().splitlines())
        assert len(singles[-1]) == 2 * 40 * 16
    assert singles[0] != singles[1]
    # One sweep per bin. A group draws proposals walker by walker for each slice.
    expected = [singles[w][s * 16 + v] for b in range(2) for g in range(0, nw, width)
                for s in range(40*b, 40*(b+1)) for w in range(g, g+width) for v in range(16)]
    accel = GROUP + f"walker_group_size = {width}\n"
    d = prep("device", accel)
    (d / "replay_decisions.txt").write_text("\n".join(expected) + "\n")
    run(d, "replay")
    info = (d / "info").read_text()
    count = 80 * (nw // width)
    for marker in (f"Grouped local launches: {count}\n", f"Grouped hopping launches: {count}\n"):
        assert marker in info, marker
    for item in ("local update: walker groups", "stabilisation per walker", "measurement per walker",
                 "hopping: walker groups"):
        assert any(line.split() == ["device", *item.split()] for line in info.splitlines()), item
    assert any("host-assisted" in line and "proposal and group staging" in line for line in info.splitlines())
    checks = (d / "replay_check.txt").read_text().splitlines()
    assert len(checks) == len(expected)
    worst = 0.
    for i, (orig, chk) in enumerate(zip(expected, checks)):
        site, decision, weight = orig.split()
        kind, forced, natural, value = chk.split()
        assert site == kind and decision == forced == natural, (i, orig, chk)
        err = abs(float(value)-float(weight))/max(1., abs(float(weight)))
        assert math.isfinite(err) and err <= tol, (i, orig, chk, tol)
        worst = max(worst, err)
    bin_error = 0.
    for test in (d, run(prep("natural", accel))):
        for w in range(nw):
            file = f"confout_{w}"
            assert (test/file).read_bytes() == (ref/file).read_bytes(), (test, file)
        assert e.files(ref) == [f for f in e.files(test) if not f.startswith("replay_")]
        files = [f for f in e.files(ref) if f.endswith(("_scal", "_eq"))]
        assert files
        for f in e.files(ref):
            if f.startswith("confout_"):
                continue
            diff = e.numdiff(test/f, ref/f)
            assert diff and math.isfinite(diff[1]) and diff[1] <= tol, (test, f, diff, tol)
            bin_error = max(bin_error, diff[1])
    print(f"walkers={nw} width={width} Mz={mz} decisions={len(checks)} worst={worst:.3g} "
          f"tol={tol:.3g} launches per slot={count} files={len(files)} bins_max={bin_error:.3g}", flush=True)
    if nw == 4 and width == 2:
        # Regroup after a restart. A saved stack or random stream cannot be indexed by local lane.
        restart = prep("restart", GROUP + "walker_group_size = 4\ncoverage_strict = .true.\n")
        host_restart = prep("restart-host", HOST)
        for w in range(nw):
            (restart/f"confin_{w}").write_bytes((d/f"confout_{w}").read_bytes())
            (host_restart/f"confin_{w}").write_bytes((ref/f"confout_{w}").read_bytes())
        run(restart)
        run(host_restart, host=True)
        for w in range(nw):
            assert (restart/f"confout_{w}").read_bytes() == (host_restart/f"confout_{w}").read_bytes()
        assert "Host variants: 0" in (restart/"info").read_text()
    if nw == 2:
        # Force the last decision to change. Its natural value must survive in the log.
        changed = prep("changed", accel)
        site, original, weight = expected[-1].split()
        opposite = str(1 - int(original))
        record = expected[:-1] + [f"{site} {opposite} {weight}"]
        (changed/"replay_decisions.txt").write_text("\n".join(record) + "\n")
        run(changed, "replay")
        assert (changed/"replay_check.txt").read_text().splitlines()[-1].split()[1:3] == [opposite, original]
        assert (changed/"confout_1").read_bytes() != (ref/"confout_1").read_bytes()
        assert (changed/"confout_0").read_bytes() == (ref/"confout_0").read_bytes()
        # Skip stack restoration, then separately corrupt an observable under the same replay.
        for fault in ("walker", "obs"):
            wrong = prep(fault, accel)
            (wrong/"replay_decisions.txt").write_text("\n".join(expected) + "\n")
            if fault == "walker":
                run(wrong, "replay", fault=fault, refuse="Unstable matrix")
            else:
                run(wrong, "replay", fault=fault)
                err = max(e.numdiff(wrong/f, ref/f)[1] for f in files)
                assert err > tol, (fault, err, tol)
                print(f"fault {fault} detected {err:.3g} > {tol:.3g}", flush=True)
        bad = prep("cut", accel)
        (bad/"replay_decisions.txt").write_text(expected[0]+"\n")
        run(bad, "replay", refuse="decisions out of sync")
        run(prep("strict", accel + 'measure = "host"\ncoverage_strict = .true.\n'),
            refuse="this run would use host variants")
        run(prep("record", accel), "record", refuse="group_device requires")
        run(prep("tau", accel, dict(edits, Ltau=1)), refuse="group_device requires")
        run(prep("one", GROUP, dict(edits, N_walkers=1)), refuse="group_device requires")
        run(prep("partial", accel, dict(edits, Propose_S0=".true.")), refuse="group_device requires")
        run(prep("unpaired", 'allow_experimental = .true.\nSequential_scheme = "group_device"\nwalker_group_size = 2\n'),
            refuse="group_device requires")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as work:
        for nw, width, mz in [(2, 2, ".true."), (4, 2, ".false."), (4, 4, ".true.")]:
            case(Path(work)/f"{nw}-{width}", str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]), nw, width, mz)
