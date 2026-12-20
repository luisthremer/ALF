#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""Negative controls for A1. Use tiny hand-written records, independent of ALF."""
import tempfile
import unittest
from pathlib import Path

import walker_reference as ref


class WalkerControls(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_production_baseline(self):
        # Even two identical outputs are insufficient without the pinned build.
        base, current = self.root / "base", self.root / "current"
        for path in (base, current):
            path.mkdir()
            (path / "Ener_scal").write_bytes(b"2 (1.,2.) 1.")
            (path / "confout_0").write_bytes(b"101")
        info = base / "info"
        for commit in ("deadbeef", ref.BASE[:8] + "-dirty"):
            info.write_text(f"This executable represents commit {commit} of branch test.")
            with self.assertRaisesRegex(ValueError, "baseline SHA"):
                ref.check_baseline(base, current, ["Ener_scal"])
        info.write_text(f"This executable represents commit {ref.BASE[:8]} of branch test.")
        ref.check_baseline(base, current, ["Ener_scal"])
        (current / "Ener_scal").write_bytes(b"2 (1.,2.000000000000001) 1.")
        with self.assertRaisesRegex(ValueError, "Ener_scal"):
            ref.check_baseline(base, current, ["Ener_scal"])

    def test_inventory(self):
        # Both sides losing the same file or the second bin must not pass.
        shape = {"Ener_scal": 1, "Part_scal": 1}
        good = "2 ( 1.0D+00, 2.0D+00) 1.0\n2 ( 4.0, -1.0) -1.0\n"
        energy = self.root / "Ener_scal"
        energy.write_text(good)
        with self.assertRaisesRegex(ValueError, "Part_scal"):
            ref.read_outputs(self.root, shape, 2)
        (self.root / "Part_scal").write_text(good)
        pristine = ref.read_outputs(self.root, shape, 2)
        ref.compare_bins(pristine, ref.pool_bins([pristine] * 4))
        for change, error in [
            (good.splitlines()[0], "record count"),
            (good.replace("2.0D+00", "NaN"), "nonfinite"),
            (good.replace("2 (", "3 ("), "vector length"),
            (good.replace("-1.0)", "-9.0)"), "complex"),
            (good.replace("-1.0\n", "1.0\n"), "plain"),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                energy.write_text(change)
                ref.compare_bins(ref.read_outputs(self.root, shape, 2), ref.pool_bins([pristine] * 4))
        with self.assertRaisesRegex(ValueError, "empty"):
            ref.compare_bins({}, {})

    def test_ids(self):
        expected = [b"a", b"b", b"c", b"d"]
        ref.match_states(expected, expected)
        for records, error in [
            ([b"b", b"a", b"c", b"d"], "ID 0"),
            (expected[:-1], "missing"),
            ([b"a", b"a", b"c", b"d"], "duplicate"),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                ref.match_states(records, expected)

    def test_state_records(self):
        path = self.root / "confout_0"
        case = ref.CASES["mz1"]
        good = "1 -2 3\n" + "1\n" * 320
        path.write_text(good)
        self.assertEqual(ref.read_states(self.root, 1, case, ref.SeedLayout((3,), 2**31 - 1)), [good.encode()])
        for broken, error in [(good[:-2], "record count"),
                              (good.replace("1 -2 3", ""), "RNG"),
                              (good[:-2] + "\n", "field"),
                              (good[:-2] + "Inf\n", "nonfinite")]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                path.write_text(broken)
                ref.read_states(self.root, 1, case, ref.SeedLayout((3,), 2**31 - 1))

    def test_seed_records(self):
        # Independent 34-word, six-record example. A valid field is also a valid integer.
        path = self.root / "confout_0"
        case = ref.CASES["mz1"]
        layout = ref.SeedLayout((6, 6, 6, 6, 6, 4), 2**31 - 1)
        fields = ["1"] * 320
        words = ["0", "-2147483648", "2147483647"] + [str(i) for i in range(3, 34)]
        rows = [" ".join(words[i:i + 6]) for i in range(0, 34, 6)]

        def check(lines):
            path.write_text("\n".join(lines) + "\n")
            return ref.read_states(self.root, 1, case, layout)

        self.assertEqual(check(rows + fields), [path.read_bytes()])
        for name, broken in (
            ("short", rows[:-1] + ["30 31 32"] + fields),
            ("long", rows[:-1] + ["30 31 32 33 1"] + fields),
            ("invalid", rows[:-1] + ["30 31 32 3*2"] + fields),
            ("overflow", rows[:-1] + ["30 31 32 2147483648"] + fields),
            ("shift", rows[:-2] + ["24 25 26 27 28", "29 30 31 32 33"] + fields),
            ("missing field", rows + fields[:-1]),
            ("extra field", rows + fields + ["2"]),
            ("field as seed", rows[:-1] + ["30 31 32", "1 1"] + fields[1:]),
        ):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "RNG|record count"):
                check(broken)
        check(rows + fields)
        path.rename(self.root / "confout_1")
        with self.assertRaisesRegex(ValueError, "walker ID"):
            ref.read_states(self.root, 1, case, layout)

    def test_execution(self):
        info = """\
 Sequential_scheme = standard (file)
 walker_group_size = 2 (file)
 N_FL : 2
 Flux_1 : 0.17
 dtau,Ltrot_eff: 0.1 20
 Measure Int. : 1 20
 Sweeps : 1
 Bins : 2
 Stabilization,Wrap : 6
 Nstm : 4
 Ltau : 1
 # of interacting Ops per time slice : 16
 Walkers (chains) per process : 4
 Walker groups, wrap and local update: one slot call per group
 Walker groups, equal-time measurement: one slot call per group
 Walker groups, slices done in one slot call per group: 160
 Walker groups, equal-time measurements in one slot call per group: 156
 Acceptance : 0.5
 Effective Acceptance : 0.5
 FIN TIME: 2026-12-18T00:00:00
"""
        def check(text, rc=0):
            return ref.check_info(text, rc, ref.CASES["mz1"], 4, 2, 2, False)
        self.assertEqual(check(info), [0.5, 0.5])
        # The trace driver uses host variants directly, without Device_setup.
        gpu = info.replace("= standard ", "= standard_host ") + "gpu_disable = .true. (file)\n"
        self.assertEqual(ref.check_info(gpu, 0, ref.CASES["mz1"], 4, 2, 2, True), [0.5, 0.5])
        with self.assertRaisesRegex(ValueError, "gpu_disable"):
            ref.check_info(gpu.replace(".true.", ".false."), 0, ref.CASES["mz1"], 4, 2, 2, True)
        with self.assertRaisesRegex(ValueError, "rc=134"):
            check(info, 134)
        for old, new, error in [
            (" = 2 ", " = 4 ", "walker_group_size"),
            ("per process : 4", "per process : 1", "Walkers"),
            ("Flux_1 : 0.17", "Flux_1 : 0.0", "Flux_1"),
            ("0.1 20", "0.1 21", "Ltrot"),
            ("160", "80", "slices"),
            ("156", "0", "measurements"),
            ("one slot call per group", "loop over the walkers", "wrap"),
            ("Effective Acceptance : 0.5", "", "Effective Acceptance"),
            ("Acceptance : 0.5", "Acceptance : NaN", "nonfinite"),
            ("FIN TIME:", "", "FIN TIME"),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                check(info.replace(old, new))


if __name__ == "__main__":
    unittest.main(verbosity=2)
