# Release gate (ticket luisthremer/ALF#59, spec #49): self-test of release_gate.py (statistics, spec reader, report decision).
# The gate itself runs whole builds and runs on the GPU machines; see README.md here.
enable_testing()
find_package(Python3 COMPONENTS Interpreter)
add_test(NAME release-gate-selftest COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/release_gate_selftest.py)
add_test(NAME pipeline-selftest COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/pipeline_selftest.py)
# Self-test of the release cleanup script (KNOWN_ISSUES RG8); the script and its test are not part of a release export.
if(EXISTS "${PROJECT_SOURCE_DIR}/../release_tools/test_warp_release.py")  # removed-path data
  add_test(NAME warp-release-selftest COMMAND ${Python3_EXECUTABLE} "${PROJECT_SOURCE_DIR}/../release_tools/test_warp_release.py")  # removed-path data
endif()
