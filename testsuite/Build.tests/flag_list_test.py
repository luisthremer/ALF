#!/usr/bin/env python3
"""The testsuite passes the flags of configure.sh to the compiler and the linker unchanged (ticket luisthremer/ALF#94,
KNOWN_ISSUES T20-1): with the Intel ahead-of-time flags (ALF_INTEL_AOT=pvc) the option -Xopenmp-target-backend comes
twice, and CMake drops repeated compile options, so ifx saw 'pvc' as a file name ("File not found: 'pvc'").

Configures a small C project with testsuite/cmake/alf_flag_list.cmake in both ways the testsuite uses FLAG_LIST (one
option per target_compile_options call, and the whole list in one call) and LIB_LIST (target_link_libraries), then
reads the compile and link lines CMake wrote."""
import os
import re
import shutil
import subprocess
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
MODULE = os.path.join(HERE, "..", "cmake", "alf_flag_list.cmake")
CMAKE = shutil.which("cmake")

# the offload flags of configure.sh for GPU=intel with ALF_INTEL_AOT=pvc, as ifx must see them
AOT = "-fiopenmp -fopenmp-targets=spir64_gen -Xopenmp-target-backend -device -Xopenmp-target-backend pvc"
FLAGS = "-cpp -O3 -I/opt/x/include " + AOT + " -DALF_GPU -DALF_LA_ONEMKL"
LIBS = "/opt/x/modules_90.a -qmkl " + AOT + " -lsycl -Wl,-rpath,/opt/x"

PROJECT = """cmake_minimum_required(VERSION 3.12)
project(flaglist C)
include("%s")
alf_flag_list(FLAG_LIST "$ENV{T_FLAGS}")
alf_flag_list(LIB_LIST "$ENV{T_LIBS}" LINK)
if(NOT "${FLAG_LIST}" MATCHES "-DALF_GPU")
  message(FATAL_ERROR "FLAG_LIST does not match -DALF_GPU")
endif()
add_executable(each a.c)
foreach(iflag ${FLAG_LIST})
  target_compile_options(each PRIVATE ${iflag})
endforeach()
target_link_libraries(each ${LIB_LIST})
add_executable(whole a.c)
target_compile_options(whole PRIVATE ${FLAG_LIST})
"""


def squash(s):
    return re.sub(r"\s+", " ", s)


@unittest.skipIf(CMAKE is None, "cmake not found")
class FlagList(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        src, build = os.path.join(cls.tmp.name, "src"), os.path.join(cls.tmp.name, "build")
        os.makedirs(src)
        with open(os.path.join(src, "CMakeLists.txt"), "w") as f:
            f.write(PROJECT % os.path.abspath(MODULE).replace("\\", "/"))
        with open(os.path.join(src, "a.c"), "w") as f:
            f.write("int main(void) { return 0; }\n")
        env = dict(os.environ, T_FLAGS=FLAGS, T_LIBS=LIBS)
        r = subprocess.run([CMAKE, "-G", "Unix Makefiles", "-S", src, "-B", build], env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if r.returncode != 0:
            raise AssertionError("cmake configure failed:\n" + r.stdout)
        cls.build = build

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def read(self, target, name):
        with open(os.path.join(self.build, "CMakeFiles", target + ".dir", name)) as f:
            return squash(f.read())

    def test_compile_line_one_option_per_call(self):
        self.assertIn(AOT, self.read("each", "flags.make"))

    def test_compile_line_whole_list(self):
        self.assertIn(AOT, self.read("whole", "flags.make"))

    def test_other_flags_kept(self):
        line = self.read("whole", "flags.make")
        for f in ("-cpp", "-O3", "-I/opt/x/include", "-DALF_GPU", "-DALF_LA_ONEMKL"):
            self.assertIn(f, line.split())

    def test_link_line(self):
        self.assertIn(AOT, self.read("each", "link.txt"))


if __name__ == "__main__":
    unittest.main()
