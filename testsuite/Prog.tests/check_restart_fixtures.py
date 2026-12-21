#!/usr/bin/env python3
#  Copyright (C) 2026 The ALF project. GPL v3 or later; see LICENSE and LICENSES/LicenseRef-ALF-additional-terms.txt.
"""B8 fixture controls. These check the oracle, never an ALF reader."""
from pathlib import Path
import importlib.util
import math
import struct
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import philox_reference as ref
from restart_fixtures import inventory


class Fixtures(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_text(self):
        inventory(self.root)
        rows = (self.root / "confin_0").read_text().splitlines()
        self.assertEqual(rows[0], "#ALF_RESTART 2")
        self.assertEqual(rows[1:3], ["walker_id 0", "parameter_group 0"])
        self.assertIn("model_id 666978747572652D41", rows)
        self.assertIn("rng/p 2", rows)
        self.assertIn("rng/counter 0 0 0 0", rows)
        i = rows.index("configuration")
        self.assertEqual(rows[i+2], "4000000000000000 BFE0000000000000")
        self.assertEqual(rows[i+5], "C000000000000000 3FD0000000000000")
        self.assertEqual(rows[i+13:], ["restart_cache", "3FF4000000000000", "BFE0000000000000"])
        self.assertIn("rng/counter 0 0 1 0", (self.root / "confin_1").read_text().splitlines())

    def test_mutations(self):
        for fault in ("orphan", "duplicate", "version", "model", "cache", "length",
                      "cursor", "field", "state", "generation", "truncated"):
            folder = self.root / fault
            folder.mkdir()
            inventory(folder, fault=fault)
            self.assertEqual((folder / "confin_0").exists(), fault != "orphan")
            self.assertTrue((folder / "confin_1").is_file())
        self.assertEqual(len({f.read_bytes() for f in self.root.glob("*/confin_1")}), 11)

    def test_paired(self):
        import h5py
        inventory(self.root)
        inventory(self.root, hdf=True)
        for owner in (0, 1):
            text = (self.root / f"confin_{owner}").read_text().splitlines()
            with h5py.File(self.root / f"confin_{owner}.h5") as h:
                self.assertEqual(h.attrs["restart_version"], 2)
                self.assertEqual(h.attrs.get_id("restart_version").dtype.str, "<i8")
                self.assertEqual(h["configuration"].shape, (4, 3, 2))
                self.assertEqual(h["configuration"].dtype.str, "<f8")
                self.assertEqual(h["rng/counter"].dtype.str, "<i8")
                self.assertEqual(h["rng/key"].shape, (2,))
                self.assertEqual(h["model_id"][:].tobytes(), b"fixture-A")
                self.assertEqual(h["rng/counter"][:].tolist(), [0, 0, owner, 0])
                i = text.index("configuration")
                pairs = [struct.unpack(">dd", bytes.fromhex(line)) for line in text[i+1:i+13]]
                self.assertEqual(pairs, [tuple(pair) for pair in h["configuration"][:].reshape(-1, 2)])
                words, counter, p = ref.take_words(tuple(map(int, h["rng/key"][:])),
                                                   tuple(map(int, h["rng/counter"][:])),
                                                   int(h["rng/p"][()]), 2)
                self.assertEqual(words, [(0xbc57ac4c, 0x9b00dbd8), (0x0f19c053, 0x83f875f0)][owner])
                self.assertEqual((counter, p), ((1, 0, owner, 0), 0))
                if owner == 0:
                    self.assertEqual(ref.uniform(*words).hex(), "0x1.78af58993601bp-1")
        for fault in ("orphan", "duplicate", "version", "model", "cache", "length",
                      "cursor", "field", "state", "generation", "truncated", "mixed"):
            folder = self.root / fault
            folder.mkdir()
            inventory(folder, hdf=True, fault=fault)
            self.assertEqual((folder / "confin_0.h5").exists(), fault != "orphan")
            self.assertEqual((folder / "confin_1.h5").exists(), fault != "mixed")
            if fault == "mixed":
                self.assertTrue((folder / "confin_1").is_file())
                continue
            with h5py.File(folder / "confin_1.h5") as h:
                self.assertEqual(h.attrs["restart_version"], 3 if fault == "version" else 2)
                self.assertEqual(h["walker_id"][()], 0 if fault == "duplicate" else 1)
                self.assertEqual(h["generation"][()], 6 if fault == "generation" else 7)
                self.assertEqual(h["rng/state_version"][()], 2 if fault == "state" else 1)
                self.assertEqual(h["rng/p"][()], 4 if fault == "cursor" else 2)
                self.assertEqual(h["cache_length"][()], 2**63 - 1 if fault == "length" else 2)
                self.assertEqual(h["restart_cache"].size, 1 if fault == "truncated" else 2)
                self.assertEqual(h["model_id"][:].tobytes(), b"fixture-B" if fault == "model" else b"fixture-A")
                self.assertEqual(h["cache_id"][:].tobytes(), b"L4-B" if fault == "cache" else b"L4-A")
                self.assertEqual(math.isnan(h["configuration"][2, 1, 1]), fault == "field")


if __name__ == "__main__":
    if sys.argv[1:] == ["Fixtures.test_paired"] and importlib.util.find_spec("h5py") is None:
        sys.exit(77)
    unittest.main()
