#!/usr/bin/env python3
"""Prog/main.F90 holds the run, not its set-up (ticket luisthremer/ALF#9, ADR 0008).

Set-up and clean-up live in QMC_init / QMC_finalize (Prog/init/qmc_init_mod.F90); main.F90 keeps the bin, sweep
and walker loops with every algorithm call, and no platform switch (#if) of its own.
"""
import os
import re
import unittest

MAIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Prog", "main.F90")

# Calls that belong to the set-up or clean-up of a run (all in qmc_init_mod since #9)
SET_UP = ["MPI_INIT", "MPI_FINALIZE", "MPI_COMM_SPLIT", "Set_Group_Comm", "mpi_shared_memory_init",
          "Init_Entanglement_replicas", "Write_info_start", "Write_info_parameters", "Write_info_end",
          "read_and_broadcast", "Setup_model", "Setup_walker_fields", "Setup_update_schemes", "Init_hdf5_file",
          "Alloc_obs", "Walker_layout", "Walker_dealloc", "Clear_Ham_state", "Control_Print", "RUNNING"]


def code_lines():
    """Lines of main.F90 without comments (a '!' outside a string ends the code)."""
    with open(MAIN) as f:
        return [re.sub(r"!.*", "", line) for line in f]


class MainCallsOnly(unittest.TestCase):
    def test_no_preprocessor_switch(self):
        switches = [l.strip() for l in code_lines() if re.match(r"\s*#\s*(if|ifdef|ifndef|include)\b", l)]
        self.assertEqual(switches, [])

    def test_no_mpi(self):
        mpi = [l.strip() for l in code_lines() if re.search(r"\buse\s+mpi\b|\bMPI_", l, re.IGNORECASE)]
        self.assertEqual(mpi, [])

    def test_no_set_up_calls(self):
        code = "".join(code_lines())
        found = [name for name in SET_UP if re.search(r"\b" + name + r"\b", code, re.IGNORECASE)]
        self.assertEqual(found, [])

    def test_run_is_framed_by_init_and_finalize(self):
        code = "".join(code_lines())
        for name in ("QMC_init", "QMC_finalize"):
            self.assertTrue(re.search(r"(?i)call\s+" + name + r"\s*\(", code), "no call of " + name)


if __name__ == "__main__":
    unittest.main()
