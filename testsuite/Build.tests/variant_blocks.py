#!/usr/bin/env python3
"""Program-variant switches (TEMPERING, PARALLEL_PARAMS) live in their own module (ticket luisthremer/ALF#11, spec #2
"Preprocessor classes").

The tempering exchange, its acceptance observable, its set-up checks, file names and info lines are in
Prog/montecarlo/tempering/tempering_mod.F90. The modules that call it have no `#if` on the variant. The set REMAINING
names the files that still carry such a block (run-time namelist reading, the observables, the control statistics,
model code); a file that loses its last block must leave the set, a new file must not join it.
"""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Prog")
EXCLUDED = os.sep + os.path.join("Hamiltonians", "Not_supported") + os.sep
MODULE = os.path.join("montecarlo", "tempering", "tempering_mod.F90")
REMAINING = {
    os.path.join("init", "QMC_runtime_var_mod.F90"),
    os.path.join("montecarlo", "control_mod.F90"),
    os.path.join("montecarlo", "stabilisation", "udv_state_mod.F90"),
    os.path.join("observables", "observables_mod.F90"),
    os.path.join("model", "Fields_mod.F90"),
    os.path.join("model", "Predefined_Hop_mod.F90"),
    "parse_ham_mod.py",
}
SWITCH = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(TEMPERING|PARALLEL_PARAMS)\b")


def files_with_block():
    found = set()
    for folder, _, names in os.walk(ROOT):
        if EXCLUDED in folder + os.sep:
            continue
        for name in names:
            path = os.path.join(folder, name)
            rel = os.path.relpath(path, ROOT)
            if not name.endswith((".F90", ".f90", ".h", ".py")) or rel.startswith("Hamiltonians" + os.sep):
                continue
            with open(path, encoding="utf-8", errors="replace") as f:
                if any(SWITCH.match(line) for line in f):
                    found.add(rel)
    return found


class VariantBlocks(unittest.TestCase):
    def test_module_exists(self):
        self.assertTrue(os.path.isfile(os.path.join(ROOT, MODULE)))

    def test_only_module_and_known_files_have_blocks(self):
        extra = files_with_block() - REMAINING - {MODULE}
        self.assertEqual(sorted(extra), [])

    def test_remaining_list_has_no_stale_entry(self):
        stale = REMAINING - files_with_block()
        self.assertEqual(sorted(stale), [])


if __name__ == "__main__":
    unittest.main()
