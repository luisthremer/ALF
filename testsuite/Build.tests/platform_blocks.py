#!/usr/bin/env python3
"""No MPI or HDF5 preprocessor block in the simulation tree (ticket luisthremer/ALF#10, spec #2 "Preprocessor classes").

Platform switches (MPI, HDF5) live only in the library adapters (Libraries/Modules/comm_mod.F90,
mpi_shared_mem_mod_v2.F90, io_adapter_mod.F90). Prog/ calls them and has no `#if` on MPI or HDF5, no `use mpi`,
`use hdf5`, `use h5lt`, `use alf_hdf5` and no MPI_ call or h5*_f call of its own. Program variants (TEMPERING,
PARALLEL_PARAMS) and numerical variants (STAB*, ...) are not checked here. Hamiltonians/Not_supported is not built.
"""
import os
import re
import unittest

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Prog")
EXCLUDED = os.sep + os.path.join("Hamiltonians", "Not_supported") + os.sep
SOURCE = (".F90", ".f90", ".h", ".py")
# The tempering exchange step calls MPI point-to-point itself (inside `#if defined(TEMPERING)`); comm_mod has no
# send/receive. Since ticket #11 it lives in its own module.
TEMPERING_EXCHANGE = os.path.join("montecarlo", "tempering", "tempering_mod.F90")

SWITCH = re.compile(r"^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(MPI|HDF5)\b")
LIBRARY_USE = re.compile(r"^\s*use\s+(mpi|hdf5|h5lt|alf_hdf5)\b", re.IGNORECASE)
LIBRARY_CALL = re.compile(r"\bMPI_(?!shared_memory)[A-Za-z_]+\s*\(|\bh5[a-z0-9_]+_f\s*\(", re.IGNORECASE)


def sources():
    for folder, _, names in os.walk(ROOT):
        if EXCLUDED in folder + os.sep:
            continue
        for name in names:
            if name.endswith(SOURCE):
                yield os.path.join(folder, name)


def offences(pattern, strip_comments=True, allow_tempering=False):
    found = []
    for path in sources():
        if allow_tempering and path.endswith(TEMPERING_EXCHANGE):
            continue
        with open(path, encoding="utf-8", errors="replace") as f:
            for number, line in enumerate(f, 1):
                code = line
                if strip_comments and not path.endswith(".py"):
                    code = re.sub(r"!.*", "", re.sub(r"\"[^\"]*\"|'[^']*'", '""', line))
                if pattern.search(code):
                    found.append("%s:%d: %s" % (os.path.relpath(path, ROOT), number, line.strip()))
    return found


class PlatformBlocks(unittest.TestCase):
    def test_no_mpi_or_hdf5_preprocessor_block(self):
        self.assertEqual(offences(SWITCH, strip_comments=False), [])

    def test_no_mpi_or_hdf5_module(self):
        self.assertEqual(offences(LIBRARY_USE, allow_tempering=True), [])

    def test_no_mpi_or_hdf5_call(self):
        self.assertEqual(offences(LIBRARY_CALL, allow_tempering=True), [])


if __name__ == "__main__":
    unittest.main()
