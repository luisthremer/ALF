#!/usr/bin/env python3
"""T344-2. Exercise compiler-probe decisions on any host with a fake compiler."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
FLAG = "-fno-tree-loop-vectorize"
COMPILER = """#!/bin/sh
echo "compiler wrapper starting"
result=PASS
for word in "$@"; do
    case "$word" in
        */check_conjugate.f90) result=$PROBE; [ "$result" != FAIL ] || result=WRONG ;;
        -fno-tree-loop-vectorize) [ "$PROBE" != WRONG ] || result=PASS ;;
    esac
done
while [ "$#" -gt 0 ] && [ "$1" != -o ]; do shift; done
[ "$#" -ge 2 ] || exit 1
printf '#!/bin/sh\\necho %s\\n' "$result" > "$2"
chmod +x "$2"
"""


class OperatorFlags(unittest.TestCase):
    def configure(self, result, mode="noMPI"):
        with tempfile.TemporaryDirectory() as work:
            for fc in ("gfortran", "mpifort"):
                path = Path(work) / fc
                path.write_text(COMPILER)
                path.chmod(0o755)
            env = dict(os.environ, PATH=work + os.pathsep + os.environ["PATH"], PROBE=result,
                       ALF_FLAGS_OPERATOR="stale", ALF_FLAGS_EXT="")
            command = ('source ./configure.sh GNU "$1" NO-INTERACTIVE >&2 || {\n'
                       '  make test_compiler_set >&2 && exit 2\n'
                       '  test -z "$ALF_FLAGS_OPERATOR" || exit 3\n'
                       '  exit 1\n'
                       '}\n'
                       'printf "%s\\n" "$ALF_FLAGS_OPERATOR" "$ALF_FLAGS_PROG" "$ALF_FLAGS_MODULES"')
            return subprocess.run(["bash", "-c", command, "probe", mode], cwd=ROOT, env=env,
                                  text=True, capture_output=True)

    def test_scoped_flag(self):
        for mode in ("noMPI", "MPI"):
            with self.subTest(mode=mode):
                run = self.configure("WRONG", mode)
                self.assertEqual(run.returncode, 0, run.stderr)
                self.assertEqual(run.stdout.splitlines()[0], FLAG)
                self.assertEqual(run.stdout.count(FLAG), 1)

    def test_passing_compiler_clears_previous_setting(self):
        run = self.configure("PASS")
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(run.stdout.splitlines()[0], "")

    def test_failed_recheck_or_unknown_result_blocks_build(self):
        for result in ("FAIL", "unknown"):
            with self.subTest(result=result):
                self.assertEqual(self.configure(result).returncode, 1)


if __name__ == "__main__":
    unittest.main()
