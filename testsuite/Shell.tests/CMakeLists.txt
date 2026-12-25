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
foreach(case storage update variants taken owned released gone detached rebound)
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
set_tests_properties(shell-walker-groups-gone PROPERTIES
  PASS_REGULAR_EXPRESSION "Walker 1 of a group was released .Walker_dealloc. and not allocated again" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
set_tests_properties(shell-walker-groups-detached PROPERTIES
  PASS_REGULAR_EXPRESSION "Walker left the Green function of its group" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
set_tests_properties(shell-walker-groups-rebound PROPERTIES
  PASS_REGULAR_EXPRESSION "Changed group order" FAIL_REGULAR_EXPRESSION "NOT STOPPED")

# Gather and flush of a block of vertex visits for a walker group (#510): GPU builds only. Links the one object it tests.
if("${FLAG_LIST}" MATCHES "-DALF_GPU")
  add_executable(tile_flush gpu/tile_flush.F90)
  target_compile_options(tile_flush PRIVATE ${FLAG_LIST})
  target_include_directories(tile_flush PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(tile_flush "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/gpu_tile_flush_mod.o" ${LIB_LIST})
  foreach(mode check idle)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME shell-tile-flush-${mode} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:tile_flush> ${MPIEXEC_POSTFLAGS} ${mode})
    else()
      add_test(NAME shell-tile-flush-${mode} COMMAND tile_flush ${mode})
    endif()
    set_tests_properties(shell-tile-flush-${mode} PROPERTIES TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
  endforeach()
  set_tests_properties(shell-tile-flush-check PROPERTIES PASS_REGULAR_EXPRESSION "tile flush test PASSED")
  set_tests_properties(shell-tile-flush-idle PROPERTIES
    PASS_REGULAR_EXPRESSION "a walker without sites cannot be active" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
endif()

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

# the stabilisation step (luisthremer/ALF#504)
add_executable(stabilise_shell stabilise_shell.F90)
target_compile_options(stabilise_shell PRIVATE ${FLAG_LIST})
target_include_directories(stabilise_shell PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(stabilise_shell ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
foreach(case compare threads rebuild order half swap)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME shell-stabilise-${case} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:stabilise_shell> ${MPIEXEC_POSTFLAGS} ${case})
  else()
    add_test(NAME shell-stabilise-${case} COMMAND stabilise_shell ${case})
  endif()
  set_tests_properties(shell-stabilise-${case} PROPERTIES TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
endforeach()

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

# Decisions of a block of vertex visits for a walker group (#509): GPU builds only. tile_chain_accept and tile_chain_visible are
# the same program with one planted fault each (acceptance rule; a visit that does not see the accepted visits before it), the
# mode "order" exchanges two visits: all three must be caught at widths 1 and 4. Both compile their own kernel. The faulty rule
# has a module name of its own: beside the library's module of the same name a device linker stops (amdflang).
if("${FLAG_LIST}" MATCHES "-DALF_GPU")
  set(shell_root "${CMAKE_CURRENT_SOURCE_DIR}/../..")
  set(shell_objs ${LOWRANK_UNIT_PROG_OBJS})
  list(FILTER shell_objs EXCLUDE REGEX ".*/gpu_tile_mod\\.o$")
  add_executable(tile_chain gpu/tile_chain.F90)
  set(fault_sources "")
  foreach(source Libraries/common/vertex_rules_mod Prog/montecarlo/offload/gpu_tile_mod)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${shell_root}/${source}.F90")
    file(READ "${shell_root}/${source}.F90" text)
    string(REPLACE "vertex_rules_mod" "vertex_rules_fault_mod" text "${text}")
    get_filename_component(name ${source} NAME)
    file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/fault_${name}.F90" "${text}")
    list(APPEND fault_sources "${CMAKE_CURRENT_BINARY_DIR}/fault_${name}.F90")
  endforeach()
  add_executable(tile_chain_accept gpu/tile_chain.F90 ${fault_sources})
  add_executable(tile_chain_visible gpu/tile_chain.F90 ${shell_root}/Prog/montecarlo/offload/gpu_tile_mod.F90)
  target_compile_definitions(tile_chain_accept PRIVATE ALF_MUTATE_ACCEPT ALF_RULE_TEST_BUILD)
  target_compile_definitions(tile_chain_visible PRIVATE ALF_MUTATE_VISIBLE ALF_RULE_TEST_BUILD)
  target_link_libraries(tile_chain ${LOWRANK_UNIT_PROG_OBJS})
  target_link_libraries(tile_chain_accept ${shell_objs})
  target_link_libraries(tile_chain_visible ${shell_objs})
  foreach(target tile_chain tile_chain_accept tile_chain_visible)
    target_compile_options(${target} PRIVATE ${FLAG_LIST})
    target_include_directories(${target} PRIVATE "${shell_root}/Prog" "${shell_root}/Libraries/Modules"
      "${shell_root}/Libraries/common" "${shell_root}/Libraries/accelerate")
    set_target_properties(${target} PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${target}_mod")
    target_link_libraries(${target} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
  endforeach()
  foreach(case check:tile_chain:check refuse:tile_chain:refuse order:tile_chain:order accept:tile_chain_accept:mutant
      visible:tile_chain_visible:mutant)
    string(REPLACE ":" ";" case ${case})
    list(GET case 0 name)
    list(GET case 1 target)
    list(GET case 2 mode)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME shell-tile-chain-${name} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS} ${mode})
    else()
      add_test(NAME shell-tile-chain-${name} COMMAND ${target} ${mode})
    endif()
    set_tests_properties(shell-tile-chain-${name} PROPERTIES TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp"
      PASS_REGULAR_EXPRESSION "tile chain fault CAUGHT at widths 1 and 4")
  endforeach()
  set_tests_properties(shell-tile-chain-check PROPERTIES PASS_REGULAR_EXPRESSION "tile chain test PASSED")
  set_tests_properties(shell-tile-chain-refuse PROPERTIES
    PASS_REGULAR_EXPRESSION "more than 8 sites need another update route" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
endif()
