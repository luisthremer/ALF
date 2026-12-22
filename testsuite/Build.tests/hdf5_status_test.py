#!/usr/bin/env python3
"""The HDF5 status check passes on ALF and reports planted faults (#372)."""
from pathlib import Path
import tempfile
import unittest

from check_hdf5_status import PARENT, SMOD, problems

ALF = Path(__file__).resolve().parents[2]


class Status(unittest.TestCase):
    def planted(self, path, old, new):
        texts = {p: (ALF / p).read_text() for p in (SMOD, PARENT)}
        self.assertIn(old, texts[path])
        texts[path] = texts[path].replace(old, new, 1)
        with tempfile.TemporaryDirectory() as root:
            for p, text in texts.items():
                (Path(root) / p).parent.mkdir(parents=True, exist_ok=True)
                (Path(root) / p).write_text(text)
            return problems(root)

    def test_alf(self):
        self.assertEqual(problems(ALF), [])

    def test_write_status(self):
        self.assertTrue(self.planted(SMOD, "Call h5dwrite_f(dset,mtype,buf,err)\n       Call Check(s,err)",
                                     "Call h5dwrite_f(dset,mtype,buf,err)"))

    def test_flush_status(self):
        self.assertTrue(self.planted(SMOD, "H5F_SCOPE_LOCAL_F,err)\n    Call Check(s,err)", "H5F_SCOPE_LOCAL_F,err)"))

    def test_close_status(self):
        self.assertTrue(self.planted(SMOD, "s%n = s%n - 1\n    Call Check(s,err)", "s%n = s%n - 1"))

    def test_status_dropped_at_the_source(self):
        self.assertTrue(self.planted(SMOD, "Call h5_status(err)", "Continue"))

    def test_unchecked_new_call(self):
        self.assertTrue(self.planted(SMOD, "Call Flush_file(s,file)\n",
                                     "Call h5fflush_f(file,H5F_SCOPE_LOCAL_F,err)\n       Call Flush_file(s,file)\n"))

    def test_private_parent_procedure(self):
        self.assertTrue(self.planted(PARENT, "    contains\n", "    contains\n      Subroutine Check(x)\n"
                                     "      End Subroutine Check\n"))

    def test_private_typed_function(self):
        self.assertTrue(self.planted(PARENT, "    contains\n", "    contains\n      Integer(Kind=Kind(0)) Function Check(x)\n"
                                     "      End Function\n"))

    def test_private_derived_variable(self):
        self.assertTrue(self.planted(PARENT, "    contains\n", "      Type(restart_target_t) :: h5_open\n    contains\n"))

    def test_call_in_adapter(self):
        self.assertTrue(self.planted(PARENT, "Call Legacy_decode_h5(", "call h5open_f(ios)\n        Call Legacy_decode_h5("))


if __name__ == "__main__":
    unittest.main()
