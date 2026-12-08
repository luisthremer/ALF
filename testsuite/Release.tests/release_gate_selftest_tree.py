"""Stand-in source tree for the machine gate (ticket #86): a configure.sh and Makefile that only make Prog/ALF.out, a
testsuite of trivial ctest tests. Used by release_gate_selftest.py and pipeline_selftest.py."""
import os

import release_gate as g

FAKE_CMAKE = """cmake_minimum_required(VERSION 3.16)
project(fake NONE)
enable_testing()
foreach(t %s)
  add_test(NAME ${t} COMMAND ${CMAKE_COMMAND} -E true)
endforeach()
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/seeded)
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/seeded/seeds "  790789\\n  452938\\n")
add_test(NAME seeded-test COMMAND ${CMAKE_COMMAND} -E true WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/seeded)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/big)
set(n "")
foreach(i RANGE 1 100)
  string(APPEND n "${i}\\n")
endforeach()
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/big/seeds "${n}")
add_test(NAME big-seeded-test COMMAND ${CMAKE_COMMAND} -E true WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/big)
add_test(NAME extra-test COMMAND ${CMAKE_COMMAND} -E %s)
%s
"""


def fake_tree(root, extra="true", more=""):
    src = os.path.join(root, "src")
    os.makedirs(os.path.join(src, "testsuite"))
    os.makedirs(os.path.join(src, "Prog"))
    open(os.path.join(src, "configure.sh"), "w").write('echo "$@" > configured_with\n')
    open(os.path.join(src, "Makefile"), "w").write("lib ana:\n\ttrue\nprogram:\n\tprintf '#!/bin/sh\\n' > Prog/ALF.out\n"
                                                 "\tchmod +x Prog/ALF.out\n")   # runs and writes nothing
    open(os.path.join(src, "GATE_COMMIT"), "w").write("c0ffee1\n")
    open(os.path.join(src, "testsuite", "CMakeLists.txt"), "w").write(FAKE_CMAKE % (" ".join(g.EXACT_TESTS), extra, more))
    return src
