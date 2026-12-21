#!/usr/bin/env python3
"""CI check "every declared acceleration setting is read" (ticket luisthremer/ALF#15): check_accel_settings.dead_settings()
on small trees, and one run on the real repository."""
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_accel_settings as chk  # noqa: E402


def write(root, path, text):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(text)


DECL = """subroutine decl()
  call Accel_declare_slot('My_slot', 'a')
  call Accel_declare_variant('My_slot', 'a', ACCEL_STABLE)
  call Accel_declare_int('My_slot', 'a', &
       &                 'Block_size', 4, 1, 64)   ! N_unused in a comment is no declaration
end subroutine decl
"""


class AccelSettings(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name
        write(self.root, "Prog/montecarlo/x_mod.F90", DECL)

    def tearDown(self):
        self.tmp.cleanup()

    def test_all_read_passes(self):
        write(self.root, "Prog/init/setup.F90", "call init(Accel_get_str('my_slot'), Accel_get_int( \"BLOCK_SIZE\"))\n")
        self.assertEqual(chk.dead_settings(self.root), [])

    def test_unread_setting_fails(self):
        write(self.root, "Libraries/a.F90", "x = Accel_get_str('My_slot')\n")
        dead = chk.dead_settings(self.root)
        self.assertEqual(len(dead), 1)
        self.assertIn("Block_size", dead[0])

    def test_read_only_in_a_comment_does_not_count(self):
        write(self.root, "Prog/init/setup.F90", "x = Accel_get_str('My_slot') ! Accel_get_int('Block_size')\n")
        self.assertEqual(len(chk.dead_settings(self.root)), 1)

    def test_settings_of_no_variant(self):
        write(self.root, "Prog/gpu/g_mod.F90", "call Accel_declare_flag('Gpu_flag', .false., ACCEL_STABLE)\n"
              "call Accel_declare_number('Gpu_num', 4, 1, 9, &\n  & ACCEL_EXPERIMENTAL)\ncall Accel_declare_real('Gpu_real', 0.5d0, 0.d0, 1.d0, ACCEL_STABLE)\n")
        write(self.root, "Prog/init/setup.F90", "call init(Accel_get_str('my_slot'), Accel_get_int('block_size'), Accel_get_log('gpu_flag'))\n")
        dead = sorted(d.split(": ")[1] for d in chk.dead_settings(self.root))
        self.assertEqual(dead, ["setting Gpu_num is declared but read by no Accel_get_*",
                                "setting Gpu_real is declared but read by no Accel_get_*"])

    def test_text_setting_requires_a_reader(self):
        path = "Prog/init/choice.F90"
        write(self.root, path, "call Accel_declare_text('rng', 'auto', ACCEL_STABLE)\n")
        self.assertIn(path + ": setting rng is declared but read by no Accel_get_*", chk.dead_settings(self.root))
        write(self.root, "Prog/init/read.F90", "call pick(Accel_get_text('RNG'))\n")
        self.assertFalse(any("setting rng " in line for line in chk.dead_settings(self.root)))

    def test_testsuite_is_not_scanned(self):
        write(self.root, "Prog/init/setup.F90", "x = Accel_get_str('My_slot'); n = Accel_get_int('Block_size')\n")
        write(self.root, "testsuite/t.F90", "call Accel_declare_int('s', 'v', 'test_n', 3, 1, 10)\n")
        self.assertEqual(chk.dead_settings(self.root), [])


class RealRepository(unittest.TestCase):
    def test_repository_has_no_dead_setting(self):
        self.assertEqual(chk.dead_settings(os.path.join(HERE, "..", "..")), [])


if __name__ == "__main__":
    unittest.main()
