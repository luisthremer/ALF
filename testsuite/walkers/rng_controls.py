#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Negative controls on a disposable B15 rehearsal. Never rewrite a measurement."""
import json
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import resident_benchmark as bench
import resident_science as science
import walker_reference as ref


def continuation(repo, exe, probe, demand, root):
    args = SimpleNamespace(repo=repo, exe=exe, resident="initial")
    layout = ref.seed_layout(probe)
    case = bench.workload(4, "mz1")
    for gen in ("fortran", "philox"):
        def run(label, **options):
            return science.run_case(args, root, layout, case, gen + label, 1, disabled=True, generator=gen, **options)
        warm = run("warm", edits=dict(NSweep=10))
        host = run("host", previous=warm)
        bench.fixed_inputs(host, warm)
        null = run("null", previous=warm, edits=dict(Nwrap=5))
        bench.fixed_inputs(null, warm)
        science.tolerance(host, null)
        if gen == "fortran":
            expected = bench.intrinsic(demand, 320)
            bench.verify_native(host, expected["22"])
            bench.verify_native(warm, expected["20"])
            expected["22"][0][0] += 1
            science.expect_failure("wrong intrinsic demand", lambda: bench.verify_native(host, expected["22"]))
        else:
            assert host.initial == warm.published and len(host.initial) == 5
            assert null.initial == warm.published
            assert null.info.count("WARNING: restart Nwrap old=10 new=5") == 1
            science.expect_failure("Nwrap plus changed U", lambda: run(
                "refusal", previous=warm, edits=dict(Nwrap=5, ham_U=5.)))
            assert (root / "philoxrefusal/exit").read_text().strip() == "5"
            assert "restart inventory: cannot continue from" in (root / "philoxrefusal/stderr").read_text()
            for key, old, new in (("walker_id", "0", "1"), ("sweeps", "22", "4"), ("rng/position", "42560", "42561")):
                path = host.path / "confout_0.g4"
                raw = path.read_text()
                bad = raw.replace(f"{key} {old}\n", f"{key} {new}\n")
                assert bad != raw
                science.expect_failure(key, lambda: ref.restart.philox_state(bad.encode(), 0, case, (4, 4, 22, 858, 22)))
            host.initial.pop("confout.manifest")
            science.expect_failure("lost prelaunch manifest", lambda: bench.fixed_inputs(host, warm))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        continuation(*sys.argv[1:], Path(tmp))
