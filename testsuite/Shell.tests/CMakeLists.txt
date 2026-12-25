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

# One time-displaced walk (luisthremer/ALF#506): finite temperature and projector against the two routines it replaced.
add_executable(tau_walk tau_walk.F90)
target_compile_options(tau_walk PRIVATE ${FLAG_LIST})
target_include_directories(tau_walk PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(tau_walk ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
foreach(case finite projector finite:late finite:swapped projector:late projector:swapped projector:repaired)
  string(REPLACE ":" ";" args ${case})
  string(REPLACE ":" "-" name ${case})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME shell-tau-walk-${name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:tau_walk> ${MPIEXEC_POSTFLAGS} ${args})
  else()
    add_test(NAME shell-tau-walk-${name} COMMAND tau_walk ${args})
  endif()
  set_tests_properties(shell-tau-walk-${name} PROPERTIES TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
endforeach()
