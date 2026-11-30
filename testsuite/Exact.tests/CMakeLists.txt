# T15: exact-numerics tests (ALF_EXACT_TESTS, serial non-HDF5 build; see testsuite/CMakeLists.txt).
# Python tests (stdlib only) run the plain ALF.out of the build against references that are hard-coded in the test files; the Fortran tests link
# the Prog objects like 44-Hubbard-pot-weights (object list from Prog/.deps.mk).  Every test has a negative control (a test that must detect a
# wrong reference or a wrong configuration).
set(PROG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
set(START_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start")
find_program(PYTHON_EXECUTABLE NAMES python3)
if(NOT PYTHON_EXECUTABLE)
  message(FATAL_ERROR "Exact tests require Python 3")
endif()
enable_testing()

# Python: U = 0 free fermions, enumeration references (finite dtau) and atomic limit
add_test(NAME exact-u0-free-fermions
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR})
add_test(NAME exact-u0-control-mu
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR} --control mu)
add_test(NAME exact-u0-control-beta
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR} --control beta)
add_test(NAME exact-enum-vs-qmc
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hubbard_enum_vs_qmc.py ${PROG_DIR}/ALF.out ${START_DIR})
add_test(NAME exact-enum-control-U
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hubbard_enum_vs_qmc.py ${PROG_DIR}/ALF.out ${START_DIR} --control U)
set_tests_properties(exact-u0-free-fermions exact-u0-control-mu exact-u0-control-beta exact-enum-vs-qmc exact-enum-control-U
  PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)

