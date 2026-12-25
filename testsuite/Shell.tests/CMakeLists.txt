# Tests of the shell of the sweep (docs/adr/0018): walker groups and the steps of Prog/montecarlo/sweep, one program per file.
# Each links all program objects except main.o (list from testsuite/CMakeLists.txt).
enable_testing()
if("${FLAG_LIST}" MATCHES "-DMPI")
  find_package(MPI REQUIRED COMPONENTS Fortran)
endif()

add_executable(walker_groups walker_groups.F90)
target_compile_options(walker_groups PRIVATE ${FLAG_LIST})
target_include_directories(walker_groups PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(walker_groups ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
foreach(case storage update taken owned released detached rebound)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME shell-walker-groups-${case} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:walker_groups> ${MPIEXEC_POSTFLAGS} ${case})
  else()
    add_test(NAME shell-walker-groups-${case} COMMAND walker_groups ${case})
  endif()
  set_tests_properties(shell-walker-groups-${case} PROPERTIES TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
endforeach()
set_tests_properties(shell-walker-groups-taken shell-walker-groups-owned PROPERTIES
  PASS_REGULAR_EXPRESSION "Walker has a Green function already" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
set_tests_properties(shell-walker-groups-released PROPERTIES
  PASS_REGULAR_EXPRESSION "Walker of a group was released" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
set_tests_properties(shell-walker-groups-detached PROPERTIES
  PASS_REGULAR_EXPRESSION "Walker left the Green function of its group" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
set_tests_properties(shell-walker-groups-rebound PROPERTIES
  PASS_REGULAR_EXPRESSION "Changed group order" FAIL_REGULAR_EXPRESSION "NOT STOPPED")

add_executable(measure_shell measure_shell.F90)
target_compile_options(measure_shell PRIVATE ${FLAG_LIST})
target_include_directories(measure_shell PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(measure_shell ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
foreach(case vanilla-symm-compare vanilla-plain-compare tv-symm-compare tv-plain-compare hubbard-symm-compare
    kondo-symm-compare vanilla-symm-fault-weight vanilla-symm-fault-half-step tv-symm-fault-weight
    tv-symm-fault-half-step hubbard-symm-no-owner)
  string(REGEX MATCH "^([a-z]+)-([a-z]+)-(.*)$" _ ${case})
  set(case_args ${CMAKE_MATCH_1} ${CMAKE_MATCH_2} ${CMAKE_MATCH_3})
  set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/measure_shell.${case}")
  file(MAKE_DIRECTORY "${run_dir}/Temp_0")          # TEMPERING builds read Temp_0/parameters
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME shell-measure-${case} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:measure_shell> ${MPIEXEC_POSTFLAGS} ${case_args} WORKING_DIRECTORY "${run_dir}")
  else()
    add_test(NAME shell-measure-${case} COMMAND measure_shell ${case_args} WORKING_DIRECTORY "${run_dir}")
  endif()
  set_tests_properties(shell-measure-${case} PROPERTIES TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
endforeach()
set_tests_properties(shell-measure-hubbard-symm-no-owner PROPERTIES
  PASS_REGULAR_EXPRESSION "Measurement of a walker without its own observable set" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
