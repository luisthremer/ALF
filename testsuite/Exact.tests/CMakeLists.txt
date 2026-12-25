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
# MPI builds (ticket #91): ALF.out and the Fortran tests run under mpiexec; exact_lib.py reads ALF_TEST_BUILD and ALF_TEST_MPIEXEC
# (TEMPERING: two processes at the same parameters, PARALLEL_PARAMS: one process with Temp_0/parameters)
set(test_env "OMP_NUM_THREADS=1")
set(launch)
if("${FLAG_LIST}" MATCHES "-DMPI")
  find_package(MPI REQUIRED COMPONENTS Fortran)
  if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
    set(build PARALLEL_PARAMS)
  elseif("${FLAG_LIST}" MATCHES "-DTEMPERING")
    set(build TEMPERING)
  else()
    set(build MPI)
  endif()
  list(APPEND test_env "ALF_TEST_BUILD=${build}" "ALF_TEST_MPIEXEC=${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG}")
  # no core binding: Open MPI (4: OMPI_, 5: PRTE_) and Intel MPI bind each one-process mpiexec to the same core, so the tests that
  # ctest -j runs side by side shared one core (melmac: 5-7x slower, exact-hmc-vs-exact past its timeout)
  list(APPEND test_env "OMPI_MCA_hwloc_base_binding_policy=none" "PRTE_MCA_hwloc_default_binding_policy=none" "I_MPI_PIN=0")
  set(launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS})
endif()

# Python: U = 0 free fermions, enumeration references (finite dtau) and atomic limit
add_test(NAME exact-u0-free-fermions
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR})
add_test(NAME exact-u0-control-mu
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR} --control mu)
add_test(NAME exact-u0-control-beta
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/u0_free_fermions.py ${PROG_DIR}/ALF.out ${START_DIR} --control beta)
# Device builds (CUDA, oneMKL, HIP): 100 bins instead of 400 and a longer timeout (KNOWN_ISSUES RG2: these 4-site runs take
# 4 ms (RTX 4060) to 16 ms (Arc B580) per sweep against 0.2 ms on a CPU core; 400 bins took 806 s on the RTX 4060 and
# 3161 s on the B580, each alone)
set(enum_args)
set(enum_timeout 300)
if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
  set(enum_args --nbin 100)
  set(enum_timeout 2400)
endif()
add_test(NAME exact-enum-vs-qmc
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hubbard_enum_vs_qmc.py ${PROG_DIR}/ALF.out ${START_DIR} ${enum_args})
add_test(NAME exact-enum-control-U
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hubbard_enum_vs_qmc.py ${PROG_DIR}/ALF.out ${START_DIR} --control U)
# HMC on continuous fields against the Fock-space reference (KNOWN_ISSUES HE1, #106); the reference code checked against the enumeration
add_test(NAME exact-fock-vs-enum
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/ref_hubbard_fock.py --check)
# Device builds (CUDA, oneMKL, HIP), #196: REDUCED PRECISION FOR NOW (owner decision 2026-12-11; follow-up issue restores it).
# On the A30 a sweep takes 0.04 s (0.2 s at beta = 5): 50 sweeps x 600/600/300 bins took ~5500 s. With 5 sweeps (~510 s) the error bars
# widen ~3x, so the error limit goes from 2 % to 10 %; the control runs 10 sweeps (~230 s) and needs z > 3 instead of 4.
set(hmc_args)
set(hmc_control_args)
if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
  set(hmc_args --nsweep 5 --err-frac 0.10)
  set(hmc_control_args --nsweep 10 --zcontrol 3)
endif()
add_test(NAME exact-hmc-vs-exact
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hmc_vs_exact.py ${PROG_DIR}/ALF.out ${START_DIR} ${hmc_args})
add_test(NAME exact-hmc-control-U
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/hmc_vs_exact.py ${PROG_DIR}/ALF.out ${START_DIR} --control U ${hmc_control_args})
set_tests_properties(exact-u0-free-fermions exact-u0-control-mu exact-u0-control-beta exact-fock-vs-enum
  PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 300)
# GPU builds (GPU=host included) run HMC about 7x slower than the CPU build: CI GNU serial GPU=host 300 s timeout against
# 47-75 s on CPU (exact-hmc-control-U 78-118 s against 10-15 s); on the A30 past 300 s as well (KNOWN_ISSUES MG11)
set(hmc_timeout 300)
set(hmc_control_timeout 300)
if("${FLAG_LIST}" MATCHES "-DALF_GPU")
  set(hmc_timeout 900)
  set(hmc_control_timeout 900)
endif()
# Device builds (#196): reduced workload above, ~510 s and ~230 s on the A30; margin for slower devices (B580)
if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
  set(hmc_timeout 1800)
  set(hmc_control_timeout 900)
endif()
set_tests_properties(exact-hmc-vs-exact PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT ${hmc_timeout})
set_tests_properties(exact-hmc-control-U PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT ${hmc_control_timeout})
set_tests_properties(exact-enum-vs-qmc exact-enum-control-U PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT ${enum_timeout})

# MALA (sequential, global tau, global) against exact diagonalisation at the run's dtau (KNOWN_ISSUES CI-2, ticket #102); the control moves the
# reference energy by 1 % and must be detected.  Global MALA is not registered in device builds (CUDA, oneMKL, HIP): one global move of this
# 4-site run takes about 0.25 s on the A30 (500 000 moves are needed for 1 %; CPU: 0.2 ms), KNOWN_ISSUES CI-2; release_gate.py knows this
set(mala_tests exact-mala-control-bias)
set(mala_variants sequential global-tau)
if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
  list(APPEND mala_variants global)
endif()
foreach(variant ${mala_variants})
  add_test(NAME exact-mala-${variant}
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mala_vs_ed.py ${PROG_DIR}/ALF.out ${START_DIR} ${variant})
  list(APPEND mala_tests exact-mala-${variant})
endforeach()
add_test(NAME exact-mala-control-bias
  COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/mala_vs_ed.py ${PROG_DIR}/ALF.out ${START_DIR} sequential --control bias)
set_tests_properties(${mala_tests} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 900)

# Projector, Ltau = 1: start of the time-displaced walk (#491) and its output for frozen fields (#425)
if(NOT "${build}" STREQUAL "TEMPERING")
  foreach(mode samples frozen moving)
    add_test(NAME exact-projector-tau-${mode}
      COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/projector_tau.py ${PROG_DIR}/ALF.out ${START_DIR} ${mode})
    set_tests_properties(exact-projector-tau-${mode} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 300)
  endforeach()
endif()

# Exchange of parameter sets with complex weights (#472)
if("${build}" STREQUAL "TEMPERING")
  add_test(NAME exact-tempering-vs-enum
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tempering_vs_enum.py ${PROG_DIR}/ALF.out ${START_DIR})
  add_test(NAME exact-tempering-control-mu
    COMMAND ${PYTHON_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tempering_vs_enum.py ${PROG_DIR}/ALF.out ${START_DIR} --control mu)
  set_tests_properties(exact-tempering-vs-enum exact-tempering-control-mu PROPERTIES ENVIRONMENT "${test_env}" PROCESSORS 2 TIMEOUT 1500)
endif()

# Fortran: links all Prog objects except main.o
file(READ "${PROG_DIR}/.deps.mk" dependencies)
string(FIND "${dependencies}" "\n\n" objects_end)
string(SUBSTRING "${dependencies}" 0 ${objects_end} object_list)
string(REGEX MATCHALL "[A-Za-z0-9_./+-]+\\.o" objects "${object_list}")
list(REMOVE_ITEM objects main.o)
set(prog_objects)
foreach(object ${objects})
  list(APPEND prog_objects "${PROG_DIR}/${object}")
endforeach()
foreach(prog exact-fixed-config exact-global-move exact-z2-matter-s0 exact-delta-s0)
  add_executable(${prog} ${prog}.F90)
  target_compile_options(${prog} PRIVATE ${FLAG_LIST})
  target_include_directories(${prog} PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(${prog} ${prog_objects} ${LIB_LIST})
endforeach()
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fixed-config" "${CMAKE_CURRENT_BINARY_DIR}/global-move/Temp_0" "${CMAKE_CURRENT_BINARY_DIR}/global-move-control/Temp_0")
configure_file(${START_DIR}/seeds ${CMAKE_CURRENT_BINARY_DIR}/global-move/seeds COPYONLY)
configure_file(${START_DIR}/seeds ${CMAKE_CURRENT_BINARY_DIR}/global-move-control/seeds COPYONLY)
add_test(NAME exact-fixed-config COMMAND ${launch} $<TARGET_FILE:exact-fixed-config> WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fixed-config")
add_test(NAME exact-fixed-config-control-field COMMAND ${launch} $<TARGET_FILE:exact-fixed-config> field WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fixed-config")
add_test(NAME exact-fixed-config-control-ratio COMMAND ${launch} $<TARGET_FILE:exact-fixed-config> ratio WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/fixed-config")
add_test(NAME exact-global-move COMMAND ${launch} $<TARGET_FILE:exact-global-move> WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/global-move")
add_test(NAME exact-global-move-control COMMAND ${launch} $<TARGET_FILE:exact-global-move> control WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/global-move-control")
foreach(variant gauge matter control)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/z2-matter-s0-${variant}/Temp_0")
  configure_file(${START_DIR}/seeds ${CMAKE_CURRENT_BINARY_DIR}/z2-matter-s0-${variant}/seeds COPYONLY)
  add_test(NAME exact-z2-matter-s0-${variant} COMMAND ${launch} $<TARGET_FILE:exact-z2-matter-s0> ${variant}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/z2-matter-s0-${variant}")
  set_tests_properties(exact-z2-matter-s0-${variant} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 120)
endforeach()
# The bare action of the models that couple fields (#471, #473, #294)
foreach(case LRC Spin_Peierls Z2 Z2_projector Z2_gauge Z2_matter)
  foreach(control "" control)
    set(name exact-delta-s0-${case})
    if(control)
      string(APPEND name "-control")
    endif()
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${name}/Temp_0")
    add_test(NAME ${name} COMMAND ${launch} $<TARGET_FILE:exact-delta-s0> ${case} ${control} WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 120)
  endforeach()
endforeach()
set_tests_properties(exact-fixed-config exact-fixed-config-control-field exact-fixed-config-control-ratio exact-global-move exact-global-move-control
  PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 120)
