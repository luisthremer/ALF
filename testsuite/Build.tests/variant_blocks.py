#!/usr/bin/env python3
"""Program-variant switches (TEMPERING, PARALLEL_PARAMS) live in their own modules (ticket luisthremer/ALF#11, spec #2
"Preprocessor classes").

Prog/montecarlo/tempering/program_variant_mod.F90 (constants `tempering_enabled`, `parallel_params_enabled` and the
folder name `Tempering_folder`) and tempering_mod.F90 (exchange step, VAR_TEMP, set-up checks, info lines) are the only
files with a preprocessor block on these switches; everything else asks the constants. Predefined_Hop_mod is the one
exception: the spec leaves the predefined hopping modules untouched. Hamiltonians/Not_supported is not built.
"""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Prog")
EXCLUDED = os.sep + os.path.join("Hamiltonians", "Not_supported") + os.sep
MODULES = {os.path.join("montecarlo", "tempering", name) for name in ("tempering_mod.F90", "program_variant_mod.F90")}
# Spec #2: the predefined hopping modules stay untouched.
EXEMPT = {os.path.join("model", "Predefined_Hop_mod.F90")}
SWITCH = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(TEMPERING|PARALLEL_PARAMS)\b")


def files_with_block():
    found = set()
    for folder, _, names in os.walk(ROOT):
        if EXCLUDED in folder + os.sep:
            continue
        for name in names:
            path = os.path.join(folder, name)
            rel = os.path.relpath(path, ROOT)
            if not name.endswith((".F90", ".f90", ".h", ".py")):
                continue
            with open(path, encoding="utf-8", errors="replace") as f:
                if any(SWITCH.match(line) for line in f):
                    found.add(rel)
    return found


class VariantBlocks(unittest.TestCase):
    def test_modules_exist(self):
        for module in MODULES:
            self.assertTrue(os.path.isfile(os.path.join(ROOT, module)), module)

    def test_only_the_modules_have_blocks(self):
        extra = files_with_block() - MODULES - EXEMPT
        self.assertEqual(sorted(extra), [])

    def test_exempt_list_has_no_stale_entry(self):
        stale = EXEMPT - files_with_block()
        self.assertEqual(sorted(stale), [])


if __name__ == "__main__":
    unittest.main()
