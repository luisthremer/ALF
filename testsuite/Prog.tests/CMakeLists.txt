cmake_minimum_required(VERSION 3.5...4.2)
Project(matmod.tests C Fortran)

# add_executable(1-copy-sel-rows 1-copy-sel-rows.F90)
# add_executable(2-copy-sel-columns 2-copy-sel-columns.F90)
# add_executable(3-opmult 3-opmult.F90)
# add_executable(4-opmultct 4-opmultct.F90)
# add_executable(6-opexpmult-1 6-opexpmult-1.F90)
# add_executable(6-opexpmult-2 6-opexpmult-2.F90)
# add_executable(7-opexpmultct-1 7-opexpmultct-1.F90)
# add_executable(7-opexpmultct-2 7-opexpmultct-2.F90)
#add_executable(8-scalematrix-1 8-scalematrix-1.F90)
#add_executable(8-scalematrix-2 8-scalematrix-2.F90)
add_executable(9-Op-Phase 9-Op-Phase.F90)
add_executable(10-Op-mmultL 10-Op-mmultL.F90)
add_executable(11-Op-mmultR 11-Op-mmultR.F90)
add_executable(13-Op-Wrapup 13-Op-Wrapup.F90)
add_executable(14-Op-Wrapdo 14-Op-Wrapdo.F90)
add_executable(86-Op-wrap-dense 86-Op-wrap-dense.F90)
add_executable(15-cgr 15-cgr.F90)
add_executable(345-cgr-workspace 345-cgr-workspace.F90)
add_executable(16-get-blocks 16-get-blocks.F90)
add_executable(17-solve-extended-system 17-solve-extended-system.F90)
add_executable(18-ul-update-matrices 18-ul-update-matrices.F90)
add_executable(19-ur-update-matrices 19-ur-update-matrices.F90)
add_executable(20-qdrp 20-qdrp.F90)
add_executable(21-Op-make 21-Op-make.F90)
add_executable(22-sl-mat-mults 21-sl-mat-mults.F90)
add_executable(23-cgrp 23-cgrp.F90)
add_executable(24-udv 24-udv.F90)
add_executable(25-assign-UDV-state 25-assign-UDV-state.F90)
add_executable(26-Test-Polymorphic-Fortran 26-Test-Polymorphic-Fortran.F90)
add_executable(27-Op-mmultL-m1.F90 27-Op-mmultL-m1.F90)
add_executable(28-Op-validate 28-Op-validate.F90)
add_executable(29-Op-validate-hermitian-fail 29-Op-validate-hermitian-fail.F90)
add_executable(30-Op-validate-type-fail 30-Op-validate-type-fail.F90)
add_executable(31-Op-validate-projector-fail 31-Op-validate-projector-fail.F90)
add_executable(32-Op-validate-1x1-fail 32-Op-validate-1x1-fail.F90)
add_executable(33-Op-equal 33-Op-equal.F90)
add_executable(34-Op-V-symm-pass 34-Op-V-symm-pass.F90)
add_executable(35-Op-V-symm-fail 35-Op-V-symm-fail.F90)
add_executable(49-udv-det-phase 49-udv-det-phase.F90)
add_executable(53-Op-V-symm-fast 53-Op-V-symm-fast.F90)
add_executable(84-field-phi 84-field-phi.F90)
add_executable(54-qdrp-prepivot 54-qdrp-prepivot.F90)
# set(operatorparts 1-copy-sel-rows 2-copy-sel-columns 3-opmult 4-opmultct 5-FillExpOps 6-opexpmult-1 6-opexpmult-2 7-opexpmultct-1 7-opexpmultct-2 9-Op-Phase 10-Op-mmultL 11-Op-mmultR 13-Op-Wrapup 14-Op-Wrapdo 21-Op-make 22-sl-mat-mults)
set(operatorparts 9-Op-Phase 84-field-phi 10-Op-mmultL 11-Op-mmultR 13-Op-Wrapup 14-Op-Wrapdo 21-Op-make 22-sl-mat-mults 26-Test-Polymorphic-Fortran 27-Op-mmultL-m1.F90 28-Op-validate 29-Op-validate-hermitian-fail 30-Op-validate-type-fail 31-Op-validate-projector-fail 32-Op-validate-1x1-fail 33-Op-equal 34-Op-V-symm-pass 35-Op-V-symm-fail 53-Op-V-symm-fast)
list(APPEND operatorparts 86-Op-wrap-dense)
set(cgr2_2tests 16-get-blocks 17-solve-extended-system)
#set(cgr2_1tests 8-scalematrix-1 8-scalematrix-2)
set(cgr1tests 15-cgr 345-cgr-workspace 20-qdrp 23-cgrp 54-qdrp-prepivot)
set(udvstatetests 18-ul-update-matrices 19-ur-update-matrices 24-udv 25-assign-UDV-state 49-udv-det-phase)
set(progtests ${operatorparts} ${cgr1tests} ${cgr2_1tests} ${cgr2_2tests} ${udvstatetests})


foreach(iter ${operatorparts})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Operator_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Mat_subroutines_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Fields_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o)
endforeach(iter)

foreach(iter ${cgr2_2tests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr2_2_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
endforeach(iter)

#foreach(iter ${cgr2_1tests})
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr2_1.o)
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP.o)
#target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr1.o)
#endforeach(iter)

foreach(iter ${cgr1tests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/cgr1_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
endforeach(iter)

foreach(iter ${udvstatetests})
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/UDV_WRAP_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/udv_state_mod.o)
target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QDRP_decompose_mod.o)
endforeach(iter)

# Before the libraries: after them, a library list that names a library twice (seen in a device build with HDF5) makes CMake
# repeat these objects on the link line, and the link stops with "multiple definition".
target_link_libraries(26-Test-Polymorphic-Fortran ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/OpTTypes_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/DynamicMatrixArray_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ContainerElementBase_mod.o)

foreach(iter ${progtests})
  foreach(iflag ${FLAG_LIST})
    target_compile_options(${iter} PRIVATE ${iflag})
  endforeach(iflag)
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
  target_link_libraries(${iter} ${LIB_LIST})
endforeach(iter)


target_include_directories(26-Test-Polymorphic-Fortran PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
foreach(iflag ${FLAG_LIST})
  target_compile_options(26-Test-Polymorphic-Fortran PRIVATE ${iflag})
endforeach(iflag)

enable_testing()

# #363: offline known answers and failure controls, independent of the build variant.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME philox-reference
         COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/philox_reference.py -v)

add_executable(restart-schema restart_schema.F90)
target_link_libraries(restart-schema ${LIB_LIST})
target_compile_options(restart-schema PRIVATE ${FLAG_LIST})
target_include_directories(restart-schema PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME restart-schema COMMAND restart-schema)
add_test(NAME restart-fixtures-text COMMAND ${Python3_EXECUTABLE} -I -S -B
         ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_fixtures.py Fixtures.test_text Fixtures.test_mutations)
# The external HDF5 reader is optional, even in a non-HDF5 ALF build.
add_test(NAME restart-fixtures-paired COMMAND ${Python3_EXECUTABLE} -I -B
         ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_fixtures.py Fixtures.test_paired)
set_tests_properties(restart-fixtures-paired PROPERTIES SKIP_RETURN_CODE 77)

add_executable(restart-text-driver restart_text.F90 text_file_limit.c)
target_link_libraries(restart-text-driver ${LIB_LIST})
target_compile_options(restart-text-driver PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
target_include_directories(restart-text-driver PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME restart-text COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_text.py
         $<TARGET_FILE:restart-text-driver>)
set_tests_properties(restart-text PROPERTIES TIMEOUT 180)
# Directory listing, sync and digest of the restart preflight (#373).
add_executable(restart-dirlist restart_dirlist.F90)
target_link_libraries(restart-dirlist ${LIB_LIST})
target_compile_options(restart-dirlist PRIVATE ${FLAG_LIST})
target_include_directories(restart-dirlist PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME restart-dirlist COMMAND ${CMAKE_COMMAND} -E chdir ${CMAKE_CURRENT_BINARY_DIR}
         sh -c "rm -rf dl && $<TARGET_FILE:restart-dirlist>")
# HDF5 codec and publication of #372; without HDF5 only the explicit refusal is checked.
add_executable(restart-hdf5-driver restart_hdf5.F90 text_file_limit.c)
target_link_libraries(restart-hdf5-driver ${LIB_LIST})
target_compile_options(restart-hdf5-driver PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
target_include_directories(restart-hdf5-driver PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
if("${FLAG_LIST}" MATCHES "-DHDF5")
  foreach(part self fixtures)
    add_test(NAME restart-hdf5-${part} COMMAND ${Python3_EXECUTABLE} -I -B
             ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_hdf5.py $<TARGET_FILE:restart-hdf5-driver> ${part})
    set_tests_properties(restart-hdf5-${part} PROPERTIES SKIP_RETURN_CODE 77 TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
else()
  add_test(NAME restart-hdf5-disabled COMMAND ${Python3_EXECUTABLE} -I -S -B
           ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_hdf5.py $<TARGET_FILE:restart-hdf5-driver> disabled)
endif()
if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|HDF5|ALF_GPU)")
  add_executable(restart-publication restart_publication.F90 text_file_limit.c)
  target_link_libraries(restart-publication ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Fields_mod.o
                        ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o ${LIB_LIST})
  target_compile_options(restart-publication PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
  target_include_directories(restart-publication PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules"
                             "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
  add_test(NAME restart-text-publication COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_text.py
           $<TARGET_FILE:restart-publication> --publication)
  set_tests_properties(restart-text-publication PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
  add_test(NAME restart-text-legacy COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/check_restart_text.py
           $<TARGET_FILE:restart-text-driver> ${CMAKE_CURRENT_SOURCE_DIR}/../..)
  set_tests_properties(restart-text-legacy PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 400)
endif()

add_executable(philox-host-driver philox_host.F90)
target_link_libraries(philox-host-driver ${LIB_LIST})
target_compile_options(philox-host-driver PRIVATE ${FLAG_LIST})
target_include_directories(philox-host-driver PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME philox-host COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/philox_host.py
         $<TARGET_FILE:philox-host-driver>)
set_tests_properties(philox-host PROPERTIES TIMEOUT 1200)
# B13 (#375): the window and grouped cases of the fixed manifest as word requests to the same scalar driver.
add_test(NAME philox-b13-host COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/../GPU.tests/philox_cases.py
         host $<TARGET_FILE:philox-host-driver>)
set_tests_properties(philox-b13-host PROPERTIES TIMEOUT 1800)

add_executable(philox-draws-driver philox_draws.F90)
target_link_libraries(philox-draws-driver ${LIB_LIST})
target_compile_options(philox-draws-driver PRIVATE ${FLAG_LIST})
target_include_directories(philox-draws-driver PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME philox-draws COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/philox_draws.py
         $<TARGET_FILE:philox-draws-driver>)
set_tests_properties(philox-draws PROPERTIES TIMEOUT 120)

# add_test(1-copy-sel-rows 1-copy-sel-rows)
# add_test(2-copy-sel-columns 2-copy-sel-columns)
# add_test(3-opmult 3-opmult)
# add_test(4-opmultct 4-opmultct)
# add_test(6-opexpmult-1 6-opexpmult-1)
# add_test(6-opexpmult-2 6-opexpmult-2)
# add_test(7-opexpmultct-1 7-opexpmultct-1)
# add_test(7-opexpmultct-2 7-opexpmultct-2)
#add_test(8-scalematrix-1 8-scalematrix-1)
#add_test(8-scalematrix-2 8-scalematrix-2)
add_test(9-Op-Phase 9-Op-Phase)
add_test(10-Op-mmultL 10-Op-mmultL)
add_test(11-Op-mmultR 11-Op-mmultR)
add_test(13-Op-Wrapup 13-Op-Wrapup)
#set_tests_properties(13-Op-Wrapup PROPERTIES WILL_FAIL TRUE)
add_test(14-Op-Wrapdo 14-Op-Wrapdo)
add_test(86-Op-wrap-dense 86-Op-wrap-dense)
add_test(15-cgr 15-cgr)
add_test(345-cgr-workspace 345-cgr-workspace)
foreach(case reuse release completion already size stale invalid overflow)
  add_test(345-cgr-workspace-${case} 345-cgr-workspace ${case})
  set_tests_properties(345-cgr-workspace-${case} PROPERTIES
    PASS_REGULAR_EXPRESSION "CGR workspace: ${case}" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
endforeach()
add_test(16-get-blocks 16-get-blocks)
add_test(17-solve-extended-system 17-solve-extended-system)
add_test(18-ul-update-matrices 18-ul-update-matrices)
add_test(19-ur-update-matrices 19-ur-update-matrices)
add_test(20-qdrp 20-qdrp)
add_test(21-Op-make 21-Op-make)
add_test(22-sl-mat-mults 22-sl-mat-mults)
add_test(23-cgrp 23-cgrp)
add_test(24-udv 24-udv)
add_test(25-assign-UDV-state 25-assign-UDV-state)
# tracked det(U) of the UDV states (CGR phase without LU, ALF_CGR_LU): formula, decompose, N = 3200
add_test(49-udv-det-phase 49-udv-det-phase)
set_tests_properties(49-udv-det-phase PROPERTIES TIMEOUT 600)
add_test(26-Test-Polymorphic-Fortran 26-Test-Polymorphic-Fortran)
add_test(27-Op-mmultL-m1.F90 27-Op-mmultL-m1.F90)
add_test(28-Op-validate 28-Op-validate)
add_test(29-Op-validate-hermitian-fail 29-Op-validate-hermitian-fail)
set_tests_properties(29-Op-validate-hermitian-fail PROPERTIES WILL_FAIL TRUE)
add_test(30-Op-validate-type-fail 30-Op-validate-type-fail)
set_tests_properties(30-Op-validate-type-fail PROPERTIES WILL_FAIL TRUE)
add_test(31-Op-validate-projector-fail 31-Op-validate-projector-fail)
set_tests_properties(31-Op-validate-projector-fail PROPERTIES WILL_FAIL TRUE)
add_test(32-Op-validate-1x1-fail 32-Op-validate-1x1-fail)
set_tests_properties(32-Op-validate-1x1-fail PROPERTIES WILL_FAIL TRUE)
add_test(33-Op-equal 33-Op-equal)
add_test(34-Op-V-symm-pass 34-Op-V-symm-pass)
add_test(35-Op-V-symm-fail 35-Op-V-symm-fail)
set_tests_properties(35-Op-V-symm-fail PROPERTIES WILL_FAIL TRUE)
add_test(53-Op-V-symm-fast 53-Op-V-symm-fast)
# issue #331: Phi and Gama of one field value without a Fields object, against the analytic values; the control changes
# one expected value and must be detected
add_test(84-field-phi 84-field-phi)
add_test(84-field-phi-control 84-field-phi control)
set_tests_properties(84-field-phi-control PROPERTIES WILL_FAIL TRUE)
add_test(54-qdrp-prepivot 54-qdrp-prepivot)

# Hamiltonian smoke test: Alloc_Ham + Ham_set + Validate_Ham_Variables with
# default parameters, one ctest per model in Prog/Hamiltonians.list (and
# Prog/Hamiltonians.list.d/*), so newly registered models are covered
# automatically. The executable links all Prog objects except main.o (object
# list from Prog/.deps.mk, as in MALA.tests). Each model runs in its own
# directory because Ham_set reads ./parameters and writes ./info. With
# TEMPERING the parameters are read from Temp_<n>/, so the test is only
# built without it.
if("${FLAG_LIST}" MATCHES "-DTEMPERING")
  message(STATUS "Hamiltonian smoke tests skipped for TEMPERING builds")
else()
  if("${FLAG_LIST}" MATCHES "-DMPI")
    find_package(MPI REQUIRED COMPONENTS Fortran)
  endif()
  set(PROG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
  file(STRINGS "${PROG_DIR}/Hamiltonians.list" ham_lines)
  file(GLOB ham_list_d "${PROG_DIR}/Hamiltonians.list.d/*")
  foreach(list_file ${ham_list_d})
    file(STRINGS "${list_file}" more_lines)
    list(APPEND ham_lines ${more_lines})
  endforeach()
  set(ham_names)
  foreach(line ${ham_lines})
    string(STRIP "${line}" line)
    if(line AND NOT line MATCHES "^#")
      string(REGEX MATCH "^[^ \t]+" ham_name "${line}")
      list(APPEND ham_names ${ham_name})
      # source file of the model (default location as in Hamiltonians.list), read by the probe 70-S0-slice-local
      string(REGEX MATCH "[ \t]+[^ \t]+$" ham_src "${line}")
      string(STRIP "${ham_src}" ham_src)
      if(NOT ham_src)
        set(ham_src "Hamiltonians/Hamiltonian_${ham_name}_smod.F90")
      endif()
      set(ham_src_${ham_name} "${PROG_DIR}/${ham_src}")
    endif()
  endforeach()
  file(READ "${PROG_DIR}/.deps.mk" dependencies)
  string(FIND "${dependencies}" "\n\n" objects_end)
  string(SUBSTRING "${dependencies}" 0 ${objects_end} object_list)
  string(REGEX MATCHALL "[A-Za-z0-9_./+-]+\\.o" objects "${object_list}")
  list(REMOVE_ITEM objects main.o)
  set(prog_objects)
  foreach(object ${objects})
    list(APPEND prog_objects "${PROG_DIR}/${object}")
  endforeach()
  add_executable(36-Ham-smoke 36-Ham-smoke.F90)
  target_compile_options(36-Ham-smoke PRIVATE ${FLAG_LIST})
  target_include_directories(36-Ham-smoke PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(36-Ham-smoke ${prog_objects} ${LIB_LIST})
  foreach(ham_name ${ham_names})
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/36-Ham-smoke.${ham_name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 36-Ham-smoke-${ham_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:36-Ham-smoke> ${MPIEXEC_POSTFLAGS} ${ham_name}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 36-Ham-smoke-${ham_name} COMMAND 36-Ham-smoke ${ham_name}
        WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(36-Ham-smoke-${ham_name} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()
  # Issues #223 / #178: Compute_Ratio_Global with flavour reduction (Plain_Vanilla at half filling: N_FL = 2, N_FL_eff = 1); the control moves
  # the expected value and must be detected
  add_executable(78-global-nfeff 78-global-nfeff.F90)
  target_compile_options(78-global-nfeff PRIVATE ${FLAG_LIST})
  target_include_directories(78-global-nfeff PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(78-global-nfeff ${prog_objects} ${LIB_LIST})
  foreach(case nominal control)
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/78-global-nfeff.${case}")
    file(MAKE_DIRECTORY "${run_dir}/Temp_0")
    if(case STREQUAL "control")
      set(case_args control)
    else()
      set(case_args)
    endif()
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 78-global-nfeff-${case}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:78-global-nfeff> ${MPIEXEC_POSTFLAGS} ${case_args}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 78-global-nfeff-${case} COMMAND 78-global-nfeff ${case_args} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(78-global-nfeff-${case} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 78-global-nfeff"
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()
  # Issue #179: Fields_out writes confout_r through confout_r.tmp and a rename; no .tmp is left, a restart reads the file; the control
  # changes one field after the read and must be detected. Text builds only: HDF5 builds write confout_r.h5 (test 81 below)
  if(NOT "${FLAG_LIST}" MATCHES "-DHDF5")
  add_executable(80-confout-atomic 80-confout-atomic.F90)
  target_compile_options(80-confout-atomic PRIVATE ${FLAG_LIST})
  target_include_directories(80-confout-atomic PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(80-confout-atomic ${prog_objects} ${LIB_LIST})
  foreach(case nominal control)
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/80-confout-atomic.${case}")
    file(MAKE_DIRECTORY "${run_dir}/Temp_0")
    if(case STREQUAL "control")
      set(case_args control)
    else()
      set(case_args)
    endif()
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 80-confout-atomic-${case}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:80-confout-atomic> ${MPIEXEC_POSTFLAGS} ${case_args}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 80-confout-atomic-${case} COMMAND 80-confout-atomic ${case_args} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(80-confout-atomic-${case} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 80-confout-atomic"
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()
  endif()
  # Issue #179, HDF5 path: io_conf_write_h5 writes <file>.tmp and renames it over <file>; HDF5 builds only (control: must detect a change)
  if("${FLAG_LIST}" MATCHES "-DHDF5")
    add_executable(81-confout-h5-atomic 81-confout-h5-atomic.F90)
    target_compile_options(81-confout-h5-atomic PRIVATE ${FLAG_LIST})
    target_include_directories(81-confout-h5-atomic PRIVATE "${PROG_DIR}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
    target_link_libraries(81-confout-h5-atomic ${prog_objects} ${LIB_LIST})
    foreach(case nominal control)
      set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/81-confout-h5-atomic.${case}")
      file(MAKE_DIRECTORY "${run_dir}")
      if(case STREQUAL "control")
        set(case_args control)
      else()
        set(case_args)
      endif()
      add_test(NAME 81-confout-h5-atomic-${case} COMMAND 81-confout-h5-atomic ${case_args} WORKING_DIRECTORY "${run_dir}")
      set_tests_properties(81-confout-h5-atomic-${case} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 81-confout-h5-atomic"
        ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
    endforeach()
  endif()
  # T44-3: Spin_Peierls has SU(2) symmetry at Ham_h = 0 (its only supported case) and runs with N_FL = 1, N_SUN = 2
  # only; every other set must be refused at start-up (<N_SUN>:<N_FL>). The valid set must still start.
  foreach(sp_set 2:1:ok 2:2:refuse 1:1:refuse 4:1:refuse 1:2:refuse)
    string(REPLACE ":" ";" sp_set_l "${sp_set}")
    list(GET sp_set_l 0 sp_nsun)
    list(GET sp_set_l 1 sp_nfl)
    list(GET sp_set_l 2 sp_expect)
    set(sp_test 36-Ham-smoke-Spin_Peierls-N${sp_nsun}-F${sp_nfl})
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${sp_test}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${sp_test}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:36-Ham-smoke> ${MPIEXEC_POSTFLAGS} Spin_Peierls ${sp_nsun} ${sp_nfl}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${sp_test} COMMAND 36-Ham-smoke Spin_Peierls ${sp_nsun} ${sp_nfl} WORKING_DIRECTORY "${run_dir}")
    endif()
    if(sp_expect STREQUAL "ok")
      set(sp_regex "PASS: Spin_Peierls .* N_FL=${sp_nfl} N_SUN=${sp_nsun}")
    else()
      set(sp_regex "N_FL +has +to +be +equal +to +1")
    endif()
    set_tests_properties(${sp_test} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60
      PASS_REGULAR_EXPRESSION "${sp_regex}")
  endforeach()

  # Probe of the declaration S0_slice_local against the model's S0 (ADR 0010), one ctest per model.
  add_executable(70-S0-slice-local 70-S0-slice-local.F90)
  target_compile_options(70-S0-slice-local PRIVATE ${FLAG_LIST})
  target_include_directories(70-S0-slice-local PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(70-S0-slice-local ${prog_objects} ${LIB_LIST})
  foreach(ham_name ${ham_names})
    # own_S0: the model binds its own S0 (its probe must then see S0 ratios different from 1)
    set(s0_kind "base_S0")
    file(STRINGS "${ham_src_${ham_name}}" own_s0 REGEX "^[ \t]*procedure[ \t]*,[ \t]*nopass[ \t]*::[ \t]*S0[ \t]*(=>.*)?$")
    if(own_s0)
      set(s0_kind "own_S0")
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/70-S0-slice-local.${ham_name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 70-S0-slice-local-${ham_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:70-S0-slice-local> ${MPIEXEC_POSTFLAGS} ${ham_name} ${s0_kind}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 70-S0-slice-local-${ham_name} COMMAND 70-S0-slice-local ${ham_name} ${s0_kind}
        WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(70-S0-slice-local-${ham_name} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
  endforeach()

  add_executable(85-walker-fields 85-walker-fields.F90)
  target_compile_options(85-walker-fields PRIVATE ${FLAG_LIST})
  target_include_directories(85-walker-fields PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(85-walker-fields ${prog_objects} ${LIB_LIST})
  foreach(mode ordered crossed)
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/85-walker-fields.${mode}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 85-walker-fields-${mode}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:85-walker-fields> ${MPIEXEC_POSTFLAGS} ${mode} WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 85-walker-fields-${mode} COMMAND 85-walker-fields ${mode} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(85-walker-fields-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()
  set_tests_properties(85-walker-fields-crossed PROPERTIES PASS_REGULAR_EXPRESSION "wrong field at measurement 3")

  # #345: two independent walkers, through both stack orientations and the short final interval.
  add_executable(345-walker-work 345-walker-work.F90)
  target_compile_options(345-walker-work PRIVATE ${FLAG_LIST})
  target_include_directories(345-walker-work PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(345-walker-work ${prog_objects} ${LIB_LIST})
  foreach(mode completed overlap bad-G bad-phase bad-stack bad-tau nan-tau nan-phase nan-residual early-reuse stale teardown group-reuse group-overlap group-member group-partial group-scatter cgr-reuse
               wrong-stream wrong-report pending-draw pending-release pending-update active-view
               pending-ratio pending-lowrank pending-host-save pending-device-save)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 345-walker-work-${mode}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:345-walker-work> ${MPIEXEC_POSTFLAGS} ${mode})
    else()
      add_test(NAME 345-walker-work-${mode} COMMAND 345-walker-work ${mode})
    endif()
    set_tests_properties(345-walker-work-${mode} PROPERTIES TIMEOUT 60
      ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  endforeach()
  set_tests_properties(345-walker-work-early-reuse PROPERTIES PASS_REGULAR_EXPRESSION "Tau workspace: reuse")
  set_tests_properties(345-walker-work-cgr-reuse PROPERTIES PASS_REGULAR_EXPRESSION "CGR workspace: reuse")
  set_tests_properties(345-walker-work-active-view PROPERTIES PASS_REGULAR_EXPRESSION "Group workspace in use")
  set_tests_properties(345-walker-work-pending-ratio 345-walker-work-pending-lowrank
    PROPERTIES PASS_REGULAR_EXPRESSION "Pending proposal")
  set_tests_properties(345-walker-work-pending-host-save 345-walker-work-pending-device-save
    PROPERTIES PASS_REGULAR_EXPRESSION "Pending rollback")
  set_tests_properties(345-walker-work-wrong-stream PROPERTIES PASS_REGULAR_EXPRESSION "Wrong stream owner")
  set_tests_properties(345-walker-work-wrong-report PROPERTIES PASS_REGULAR_EXPRESSION "Wrong report owner")
  set_tests_properties(345-walker-work-pending-draw 345-walker-work-pending-release
    PROPERTIES PASS_REGULAR_EXPRESSION "Pending decision")
  set_tests_properties(345-walker-work-pending-update PROPERTIES PASS_REGULAR_EXPRESSION "accepted vertices pending")
  set_tests_properties(345-walker-work-group-scatter PROPERTIES PASS_REGULAR_EXPRESSION "Group workspace is idle")
  set_tests_properties(345-walker-work-group-reuse 345-walker-work-group-overlap 345-walker-work-group-member
    345-walker-work-group-partial PROPERTIES PASS_REGULAR_EXPRESSION "Group workspace in use")
  set_tests_properties(345-walker-work-teardown PROPERTIES PASS_REGULAR_EXPRESSION "Tau workspace: release")
  set_tests_properties(345-walker-work-stale PROPERTIES PASS_REGULAR_EXPRESSION "Tau workspace: inactive")
  set_tests_properties(345-walker-work-bad-G PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected G")
  set_tests_properties(345-walker-work-bad-phase PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected phase")
  set_tests_properties(345-walker-work-bad-stack PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected wrong stack side")
  set_tests_properties(345-walker-work-nan-tau PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected nonfinite G0T")
  set_tests_properties(345-walker-work-nan-phase PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected nonfinite phase")
  set_tests_properties(345-walker-work-nan-residual PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected nonfinite tau residual")
  set_tests_properties(345-walker-work-bad-tau PROPERTIES PASS_REGULAR_EXPRESSION "345 rejected G0T")

  # Unit test for qmc_walker_mod (walker layout, allocation, deallocation).
  add_executable(40-walker 40-walker.F90)
  target_compile_options(40-walker PRIVATE ${FLAG_LIST})
  target_include_directories(40-walker PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(40-walker ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 40-walker
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:40-walker> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME 40-walker COMMAND 40-walker)
  endif()
  # Control_Check_Phase must abort on a NaN phase (KNOWN_ISSUES.md, determinant phase underflow).
  add_executable(41-check-phase-fail 41-check-phase-fail.F90)
  target_compile_options(41-check-phase-fail PRIVATE ${FLAG_LIST})
  target_include_directories(41-check-phase-fail PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(41-check-phase-fail ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 41-check-phase-fail
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:41-check-phase-fail> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME 41-check-phase-fail COMMAND 41-check-phase-fail)
  endif()
  set_tests_properties(41-check-phase-fail PROPERTIES
    PASS_REGULAR_EXPRESSION "phase\\| /= 1: *\\( *NaN")

  # Ticket #13 of spec ALF#2: the eight lattice routines of Predefined_Obs keep their values and sign counting
  add_executable(67-predefined-obs-lattice 67-predefined-obs-lattice.F90)
  target_compile_options(67-predefined-obs-lattice PRIVATE ${FLAG_LIST})
  target_include_directories(67-predefined-obs-lattice PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(67-predefined-obs-lattice ${prog_objects} ${LIB_LIST})
  add_test(NAME 67-predefined-obs-lattice COMMAND 67-predefined-obs-lattice)
  set_tests_properties(67-predefined-obs-lattice PROPERTIES PASS_REGULAR_EXPRESSION "PASS: Predefined_Obs lattice routines")

  # The measurement schedule against counts and slices worked out by hand (luisthremer/ALF#458)
  add_executable(88-measure-schedule 88-measure-schedule.F90)
  target_compile_options(88-measure-schedule PRIVATE ${FLAG_LIST})
  target_include_directories(88-measure-schedule PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(88-measure-schedule ${prog_objects} ${LIB_LIST})
  add_test(NAME 88-measure-schedule COMMAND 88-measure-schedule)
  set_tests_properties(88-measure-schedule PROPERTIES PASS_REGULAR_EXPRESSION "PASS: measurement schedule")

  # The predicted phase of a move whose weight ratio under- or overflows, against its analytic value (luisthremer/ALF#526)
  add_executable(89-predicted-phase 89-predicted-phase.F90)
  target_compile_options(89-predicted-phase PRIVATE ${FLAG_LIST})
  target_include_directories(89-predicted-phase PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(89-predicted-phase ${prog_objects} ${LIB_LIST})
  add_test(NAME 89-predicted-phase COMMAND 89-predicted-phase)
  set_tests_properties(89-predicted-phase PROPERTIES PASS_REGULAR_EXPRESSION "PASS: predicted phase")

  # Ticket #113 (KNOWN_ISSUES PO1): one wrong SpinMz file name stops the run (eq and tau)
  add_executable(77-spinmz-filename 77-spinmz-filename.F90)
  target_compile_options(77-spinmz-filename PRIVATE ${FLAG_LIST})
  target_include_directories(77-spinmz-filename PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(77-spinmz-filename ${prog_objects} ${LIB_LIST})
  foreach(mode eq tau)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 77-spinmz-filename-${mode}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:77-spinmz-filename> ${MPIEXEC_POSTFLAGS} ${mode})
    else()
      add_test(NAME 77-spinmz-filename-${mode} COMMAND 77-spinmz-filename ${mode})
    endif()
    set_tests_properties(77-spinmz-filename-${mode} PROPERTIES
      PASS_REGULAR_EXPRESSION "SpinMz_measure: Wrong filename" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  endforeach()

  # Ticket #14 of spec ALF#2: entanglement replicas (Renyi entropy, mutual information); with MPI on 2 ranks
  add_executable(68-entanglement 68-entanglement.F90)
  target_compile_options(68-entanglement PRIVATE ${FLAG_LIST})
  target_include_directories(68-entanglement PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(68-entanglement ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 68-entanglement
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:68-entanglement> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME 68-entanglement COMMAND 68-entanglement)
  endif()
  set_tests_properties(68-entanglement PROPERTIES PASS_REGULAR_EXPRESSION "PASS: entanglement replicas")

  # Ticket #27 of spec ALF#2: seam S3 of the slot measure (host variant through the slot = the code before the slot)
  add_executable(69-slot-measure 69-slot-measure.F90)
  target_compile_options(69-slot-measure PRIVATE ${FLAG_LIST})
  target_include_directories(69-slot-measure PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(69-slot-measure ${prog_objects} ${LIB_LIST})
  foreach(case plain symm recon symm-recon)
    add_test(NAME slot-measure-${case} COMMAND 69-slot-measure ${case})   # no MPI call (as 67)
    set_tests_properties(slot-measure-${case} PROPERTIES PASS_REGULAR_EXPRESSION "slot-measure test passed: ${case}"
      TIMEOUT 60)
  endforeach()

  foreach(case busy release short)
    add_test(NAME slot-measure-symm-${case} COMMAND 69-slot-measure symm-${case})
    set_tests_properties(slot-measure-symm-${case} PROPERTIES TIMEOUT 60)
  endforeach()
  set_tests_properties(slot-measure-symm-busy PROPERTIES PASS_REGULAR_EXPRESSION "Measurement workspace: reuse")
  set_tests_properties(slot-measure-symm-release PROPERTIES PASS_REGULAR_EXPRESSION "Measurement workspace: release")
  set_tests_properties(slot-measure-symm-short PROPERTIES PASS_REGULAR_EXPRESSION "Measurement workspace: wrong shape")

  # Ticket #320 (KNOWN_ISSUES RA1): a slot operation stops a malformed walker group itself. The low-rank cases (#503) first
  # check a well-formed group of two against closed forms.
  add_executable(82-slot-group-guards 82-slot-group-guards.F90)
  target_compile_options(82-slot-group-guards PRIVATE ${FLAG_LIST})
  target_include_directories(82-slot-group-guards PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(82-slot-group-guards ${prog_objects} ${LIB_LIST})
  foreach(case gstore:slot_local_update_mod measure-eq:measure_mod
               measure-tau:measure_mod)   # measure: the host variant takes a group whose field count must equal nw
    string(REPLACE ":" ";" case_args "${case}")
    list(GET case_args 0 case_name)
    list(GET case_args 1 case_file)
    add_test(NAME slot-group-guard-${case_name} COMMAND 82-slot-group-guards ${case_name})   # no MPI call (as 69)
    set_tests_properties(slot-group-guard-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "${case_file}\\.F90 \\("
      FAIL_REGULAR_EXPRESSION "NOT STOPPED" TIMEOUT 60)
  endforeach()

  set_tests_properties(slot-group-guard-gstore PROPERTIES PASS_REGULAR_EXPRESSION "requires one walker")
  foreach(case "lowrank-wrap:one view per walker" "lowrank-ratio:update state for every walker"
               "lowrank-accept:update state for every walker" "lowrank-flush:a separate update state for every walker")
    string(REPLACE ":" ";" case_args "${case}")
    list(GET case_args 0 case_name)
    list(GET case_args 1 case_message)
    if("${FLAG_LIST}" MATCHES "-DMPI")   # MPI builds call MPI_Init: start with mpiexec (as 83-walker-group)
      add_test(NAME slot-group-guard-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:82-slot-group-guards> ${MPIEXEC_POSTFLAGS} ${case_name})
    else()
      add_test(NAME slot-group-guard-${case_name} COMMAND 82-slot-group-guards ${case_name})
    endif()
    set_tests_properties(slot-group-guard-${case_name} PROPERTIES
      PASS_REGULAR_EXPRESSION "Low-rank update of a walker group requires ${case_message}"
      FAIL_REGULAR_EXPRESSION "NOT STOPPED;NOT ACCEPTED" ENVIRONMENT "OMP_NUM_THREADS=1;FI_PROVIDER=tcp" TIMEOUT 60)
  endforeach()

  # luisthremer/ALF#327: one slot call per walker group. The host variant standard with nw > 1 against the slot with
  # nw = 1, and Update_slice at widths 1 and 4 against a slice written out in the test, bit for bit; "stop": a field count mismatch stops
  add_executable(83-walker-group 83-walker-group.F90)
  target_compile_options(83-walker-group PRIVATE ${FLAG_LIST})
  target_include_directories(83-walker-group PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(83-walker-group ${prog_objects} ${LIB_LIST})
  foreach(case ops slice masks guard1 guard4 stop standard delayed submatrix rollback unflushed committed)
    if("${FLAG_LIST}" MATCHES "-DMPI")   # MPI builds call MPI_Init: start with mpiexec (as 71-wrap-dense)
      add_test(NAME walker-group-${case}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:83-walker-group> ${MPIEXEC_POSTFLAGS} ${case})
      set(wg_env "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
    else()
      add_test(NAME walker-group-${case} COMMAND 83-walker-group ${case})
      set(wg_env "OMP_NUM_THREADS=1")
    endif()
    set_tests_properties(walker-group-${case} PROPERTIES ENVIRONMENT "${wg_env}" TIMEOUT 60)
  endforeach()
  set_tests_properties(walker-group-unflushed PROPERTIES PASS_REGULAR_EXPRESSION "planted omission: 1 accepted vertices pending"
    FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  set_tests_properties(walker-group-committed PROPERTIES PASS_REGULAR_EXPRESSION "no live rollback snapshot"
    FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  set_tests_properties(walker-group-guard1 PROPERTIES PASS_REGULAR_EXPRESSION "passed: 3.*issue #526" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  set_tests_properties(walker-group-guard4 PROPERTIES PASS_REGULAR_EXPRESSION "issue #526" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  set_tests_properties(walker-group-stop PROPERTIES PASS_REGULAR_EXPRESSION "upgrade_mod\\.F90 \\("
    FAIL_REGULAR_EXPRESSION "NOT STOPPED")

  # Ticket #99 of spec #82: Propagate_slice, Wrapgr_PlaceGR, Update_slice against a dense reference, with and without
  # checkerboard; the control cases plant a wrong vertex order, checkerboard order or sign on the dense side and must be detected
  add_executable(71-wrap-dense 71-wrap-dense.F90)
  target_compile_options(71-wrap-dense PRIVATE ${FLAG_LIST})
  target_include_directories(71-wrap-dense PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(71-wrap-dense ${prog_objects} ${LIB_LIST})
  foreach(case plain checkerboard plain:vorder plain:vsign checkerboard:vorder checkerboard:torder checkerboard:vsign)
    string(REPLACE ":" ";" case_args "${case}")
    string(REPLACE ":" "-control-" case_name "${case}")
    if("${FLAG_LIST}" MATCHES "-DMPI")   # MPI builds call MPI_Init (#112): start with mpiexec (an nvhpc Open MPI singleton fails)
      add_test(NAME 71-wrap-dense-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:71-wrap-dense> ${MPIEXEC_POSTFLAGS} ${case_args})
      set(wd_env "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")   # KNOWN_ISSUES TU98-1, as 72-ham-weights
    else()
      add_test(NAME 71-wrap-dense-${case_name} COMMAND 71-wrap-dense ${case_args})
      set(wd_env "OMP_NUM_THREADS=1")
    endif()
    set_tests_properties(71-wrap-dense-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 71-wrap-dense"
      ENVIRONMENT "${wd_env}" TIMEOUT 60)
  endforeach()

  # Ticket #100 of spec #82: the time-displaced pass TAU_M against the U = 0 closed form (case free) and a dense reference
  # (fixed fields, with and without checkerboard); the control cases plant a defect on the reference side and must be detected
  add_executable(74-tau-dense 74-tau-dense.F90)
  target_compile_options(74-tau-dense PRIVATE ${FLAG_LIST})
  target_include_directories(74-tau-dense PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(74-tau-dense ${prog_objects} ${LIB_LIST})
  foreach(case free plain checkerboard free:tsign free:flux plain:vorder plain:vsign checkerboard:torder checkerboard:vsign)
    string(REPLACE ":" ";" case_args "${case}")
    string(REPLACE ":" "-control-" case_name "${case}")
    add_test(NAME 74-tau-dense-${case_name} COMMAND 74-tau-dense ${case_args})   # no MPI call (as 67)
    set_tests_properties(74-tau-dense-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 74-tau-dense"
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()

  # Ticket #100 of spec #82: the lattice Fourier transforms (Fourier_R_to_K / Fourier_K_to_R, all variants, phase-table cache)
  # against a direct sum with an own k grid, and a plane wave against a Kronecker delta; controls plant a defect on the reference
  add_executable(75-fourier-direct 75-fourier-direct.F90)
  target_compile_options(75-fourier-direct PRIVATE ${FLAG_LIST})
  target_include_directories(75-fourier-direct PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(75-fourier-direct ${prog_objects} ${LIB_LIST})
  foreach(case direct ksign norm)
    add_test(NAME 75-fourier-direct-${case} COMMAND 75-fourier-direct ${case})   # no MPI call (as 67)
    set_tests_properties(75-fourier-direct-${case} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 75-fourier-direct"
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()

  # Ticket #107 (KNOWN_ISSUES M8): global tau proposals with T0_Proposal_ratio <= 1e-7 are skipped, as on master
  add_executable(76-global-tau-threshold 76-global-tau-threshold.F90)
  target_compile_options(76-global-tau-threshold PRIVATE ${FLAG_LIST})
  target_include_directories(76-global-tau-threshold PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(76-global-tau-threshold ${prog_objects} ${LIB_LIST})
  add_test(NAME 76-global-tau-threshold COMMAND 76-global-tau-threshold)   # no MPI call (as 67)
  set_tests_properties(76-global-tau-threshold PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 76-global-tau-threshold"
    FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)

  # #175 (Obs_Latt0 normalisation overflow), #186 (NaN cluster size)
  add_executable(78-numerics-guards 78-numerics-guards.F90)
  target_compile_options(78-numerics-guards PRIVATE ${FLAG_LIST})
  target_include_directories(78-numerics-guards PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(78-numerics-guards ${prog_objects} ${LIB_LIST})
  add_test(NAME 78-numerics-guards COMMAND 78-numerics-guards)   # no MPI call (as 67)
  set_tests_properties(78-numerics-guards PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 78-numerics-guards"
    FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)

  # Terminate_on_error flushes stdout/stderr before MPI_ABORT (KNOWN_ISSUES.md, CI1).
  add_executable(63-terminate-flush 63-terminate-flush.F90)
  target_compile_options(63-terminate-flush PRIVATE ${FLAG_LIST})
  target_include_directories(63-terminate-flush PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(63-terminate-flush ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 63-terminate-flush
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:63-terminate-flush> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME 63-terminate-flush COMMAND 63-terminate-flush)
  endif()
  set_tests_properties(63-terminate-flush PROPERTIES
    PASS_REGULAR_EXPRESSION "MARKER-STDOUT-BEFORE-ABORT" TIMEOUT 60)

  # Ticket #180: an array larger than shm_chunk_gb stops the run with a message naming shm_chunk_gb (2 MPI ranks, tiny
  # chunk); the case "fit" must still work. Shared memory exists only in MPI builds.
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_executable(79-shm-chunk-bounds 79-shm-chunk-bounds.F90)
    target_compile_options(79-shm-chunk-bounds PRIVATE ${FLAG_LIST})
    target_include_directories(79-shm-chunk-bounds PRIVATE "${PROG_DIR}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
    target_link_libraries(79-shm-chunk-bounds ${prog_objects} ${LIB_LIST})
    foreach(case fit real1d real2d real3d real4d cmplx1d cmplx2d cmplx3d cmplx4d)
      set(launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS})
      set(program $<TARGET_FILE:79-shm-chunk-bounds> ${MPIEXEC_POSTFLAGS} ${case})
      if(case STREQUAL "fit")
        add_test(NAME 79-shm-chunk-bounds-fit COMMAND ${launch} ${program})
        set_tests_properties(79-shm-chunk-bounds-fit PROPERTIES PASS_REGULAR_EXPRESSION "PASS: fit" TIMEOUT 60)
      else()
        # #496: an expected abort is judged from each rank's own file, not from what the launcher forwards.
        add_test(NAME 79-shm-chunk-bounds-${case}
          COMMAND ${Python3_EXECUTABLE} -I -B ${CMAKE_CURRENT_SOURCE_DIR}/proc_run.py
            "does not fit into one shared memory chunk of shm_chunk_gb = +1\\.00E-04 GB" "NOT STOPPED" 2
            ${launch} -- ${program})
        set_tests_properties(79-shm-chunk-bounds-${case} PROPERTIES TIMEOUT 60)
      endif()
    endforeach()
  endif()

  # Ham_Trotter_slices / Ham_Trotter_warn (KNOWN_ISSUES.md, Z12, Z13): range check before the nint, warning if
  # Beta or Theta is not a multiple of Dtau. Cases ok/warn must run through, the others must stop.
  add_executable(64-trotter-slices 64-trotter-slices.F90)
  target_compile_options(64-trotter-slices PRIVATE ${FLAG_LIST})
  target_include_directories(64-trotter-slices PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(64-trotter-slices ${prog_objects} ${LIB_LIST})
  foreach(case_msg "ok|slices = +50" "warn|Warning: Beta.*not a multiple of Dtau"
      "zero|Dtau must be > 0 and finite" "tiny|Beta/Dtau is too large" "theta|Theta/Dtau is too large" "big|Beta/Dtau is too large")
    string(REPLACE "|" ";" case_msg_list "${case_msg}")
    list(GET case_msg_list 0 case_name)
    list(GET case_msg_list 1 case_regex)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 64-trotter-slices-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:64-trotter-slices> ${MPIEXEC_POSTFLAGS} ${case_name})
    else()
      add_test(NAME 64-trotter-slices-${case_name} COMMAND 64-trotter-slices ${case_name})
    endif()
    set_tests_properties(64-trotter-slices-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "${case_regex}" TIMEOUT 60)
  endforeach()
  set_tests_properties(64-trotter-slices-ok PROPERTIES FAIL_REGULAR_EXPRESSION "Warning: Beta")
  foreach(case zero tiny theta big)
    set_property(TEST 64-trotter-slices-${case} APPEND PROPERTY FAIL_REGULAR_EXPRESSION "END-OF-CASE")
  endforeach()

  # Start-up checks outside QMC_runtime_var (KNOWN_ISSUES.md H4, M1, M3): each case must stop with its message.
  add_executable(43-prog-checks-fail 43-prog-checks-fail.F90)
  target_compile_options(43-prog-checks-fail PRIVATE ${FLAG_LIST})
  target_include_directories(43-prog-checks-fail PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(43-prog-checks-fail ${prog_objects} ${LIB_LIST})
  foreach(case_msg "field0|does not fit to type" "fieldnan|is NaN or Inf" "ltrot|Dtau must be > 0"
      "nwrap|Nwrap must be >= 1" "scale|Likely cause: extreme parameters")
    string(REPLACE "|" ";" case_msg_list "${case_msg}")
    list(GET case_msg_list 0 case_name)
    list(GET case_msg_list 1 case_regex)
    if(case_name STREQUAL "scale" AND "${FLAG_LIST}" MATCHES "-DSTABLOG")
      continue()   # no scale test in LOG builds
    endif()
    # one directory per case: field0 and fieldnan both write and read 'seeds' (raced under ctest -j, CT1)
    set(case_dir "${CMAKE_CURRENT_BINARY_DIR}/43-prog-checks-fail.run/${case_name}")
    file(MAKE_DIRECTORY "${case_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 43-prog-checks-fail-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:43-prog-checks-fail> ${MPIEXEC_POSTFLAGS} ${case_name}
        WORKING_DIRECTORY "${case_dir}")
    else()
      add_test(NAME 43-prog-checks-fail-${case_name} COMMAND 43-prog-checks-fail ${case_name}
        WORKING_DIRECTORY "${case_dir}")
    endif()
    set_tests_properties(43-prog-checks-fail-${case_name} PROPERTIES
      PASS_REGULAR_EXPRESSION "${case_regex}" TIMEOUT 60)
  endforeach()

  # Pot_scal weights of the Hubbard bilayer lattices (KNOWN_ISSUES.md H7)
  add_executable(44-Hubbard-pot-weights 44-Hubbard-pot-weights.F90)
  target_compile_options(44-Hubbard-pot-weights PRIVATE ${FLAG_LIST})
  target_include_directories(44-Hubbard-pot-weights PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(44-Hubbard-pot-weights ${prog_objects} ${LIB_LIST})
  foreach(lattice Bilayer_square Bilayer_honeycomb)
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/44-Hubbard-pot-weights.${lattice}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 44-Hubbard-pot-weights-${lattice}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:44-Hubbard-pot-weights> ${MPIEXEC_POSTFLAGS} ${lattice}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 44-Hubbard-pot-weights-${lattice} COMMAND 44-Hubbard-pot-weights ${lattice}
        WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(44-Hubbard-pot-weights-${lattice} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)
  endforeach()

  # Ticket #101 of spec #82: the weights of the seven models (scalar observables at a fixed Green function, S0 at a fixed
  # field configuration) against the documented Hamiltonian; <case>-control plants a wrong coupling on the reference side
  add_executable(72-ham-weights 72-ham-weights.F90)
  target_compile_options(72-ham-weights PRIVATE ${FLAG_LIST})
  target_include_directories(72-ham-weights PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(72-ham-weights ${prog_objects} ${LIB_LIST})
  foreach(case Hubbard Hubbard-mz Hubbard_Plain_Vanilla tV Kondo LRC Spin_Peierls Z2_Matter
          Hubbard-SU4 Hubbard-mz-SU4 Hubbard-2flavour Kondo-3x3 Kondo-SU4 LRC-SU4 LRC-ladder
          Hubbard:control Hubbard-mz:control Hubbard_Plain_Vanilla:control tV:control Kondo:control LRC:control
          Spin_Peierls:control Z2_Matter:control Hubbard-SU4:control Hubbard-mz-SU4:control Hubbard-2flavour:control
          Kondo-3x3:control Kondo-SU4:control LRC-SU4:control LRC-ladder:control)
    string(REPLACE ":" ";" case_args "${case}")
    string(REPLACE ":" "-" case_name "${case}")
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/72-ham-weights.${case_name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 72-ham-weights-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:72-ham-weights> ${MPIEXEC_POSTFLAGS} ${case_args}
        WORKING_DIRECTORY "${run_dir}")
      # KNOWN_ISSUES TU98-1: MPI_Finalize can hang on macOS with the default libfabric provider
      set(hw_env "OMP_NUM_THREADS=1;FI_PROVIDER=tcp")
    else()
      add_test(NAME 72-ham-weights-${case_name} COMMAND 72-ham-weights ${case_args} WORKING_DIRECTORY "${run_dir}")
      set(hw_env "OMP_NUM_THREADS=1")
    endif()
    set_tests_properties(72-ham-weights-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 72-ham-weights"
      ENVIRONMENT "${hw_env}" TIMEOUT 120)
  endforeach()

  # Ticket #24 of spec ALF#2: stabilisation dispatcher (Nwrap change between sweeps, scheme vs build layout (S4),
  # precision guard after every scheme)
  add_executable(69-stab-dispatch 69-stab-dispatch.F90)
  target_compile_options(69-stab-dispatch PRIVATE ${FLAG_LIST})
  target_include_directories(69-stab-dispatch PRIVATE "${PROG_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(69-stab-dispatch ${prog_objects} ${LIB_LIST})
  foreach(case_msg "nwrap|PASS: stab-dispatch nwrap" "layout|does not support the stabilisation storage of this build"
      "abort|is exceeding the threshold" "warn|Warning: Precision Green Max" "clean|PASS: stab-dispatch clean"
      "dup-scheme|stabilisation scheme householder_qr is registered twice"
      "dup-variant|variant host of slot stab_scheme is registered twice" "many|PASS: stab-dispatch many")
    string(REPLACE "|" ";" case_msg_list "${case_msg}")
    list(GET case_msg_list 0 case_name)
    list(GET case_msg_list 1 case_regex)
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/69-stab-dispatch.${case_name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 69-stab-dispatch-${case_name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:69-stab-dispatch> ${MPIEXEC_POSTFLAGS} ${case_name}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME 69-stab-dispatch-${case_name} COMMAND 69-stab-dispatch ${case_name} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(69-stab-dispatch-${case_name} PROPERTIES
      ENVIRONMENT "OMP_NUM_THREADS=1" PASS_REGULAR_EXPRESSION "${case_regex}" TIMEOUT 60)
  endforeach()
  set_tests_properties(69-stab-dispatch-nwrap 69-stab-dispatch-clean PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED|Warning")
  set_tests_properties(69-stab-dispatch-layout PROPERTIES FAIL_REGULAR_EXPRESSION "FAILED: the dispatcher accepted")
  set_tests_properties(69-stab-dispatch-abort PROPERTIES FAIL_REGULAR_EXPRESSION "PASS: stab-dispatch")
endif()

# Unit test for QMC_runtime_var (defaults, set/get round trip, lock).
# In MPI builds it is started with mpiexec, like 36-Ham-smoke.
if("${FLAG_LIST}" MATCHES "-DMPI")
  find_package(MPI REQUIRED COMPONENTS Fortran)
endif()
add_executable(37-QMC-runtime-var 37-QMC-runtime-var.F90)
target_compile_options(37-QMC-runtime-var PRIVATE ${FLAG_LIST})
target_include_directories(37-QMC-runtime-var PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(37-QMC-runtime-var
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QMC_runtime_var_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME 37-QMC-runtime-var
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:37-QMC-runtime-var> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME 37-QMC-runtime-var COMMAND 37-QMC-runtime-var)
endif()

# A setter after the lock must terminate the program.
add_executable(38-QMC-runtime-lock-fail 38-QMC-runtime-lock-fail.F90)
target_compile_options(38-QMC-runtime-lock-fail PRIVATE ${FLAG_LIST})
target_include_directories(38-QMC-runtime-lock-fail PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(38-QMC-runtime-lock-fail
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QMC_runtime_var_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME 38-QMC-runtime-lock-fail
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:38-QMC-runtime-lock-fail> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME 38-QMC-runtime-lock-fail COMMAND 38-QMC-runtime-lock-fail)
endif()
set_tests_properties(38-QMC-runtime-lock-fail PROPERTIES WILL_FAIL TRUE TIMEOUT 60)

# Start-up checks in QMC_runtime_var (KNOWN_ISSUES.md H3, M2, M4, M5): each case must stop with its message.
add_executable(42-QMC-runtime-checks-fail 42-QMC-runtime-checks-fail.F90)
target_compile_options(42-QMC-runtime-checks-fail PRIVATE ${FLAG_LIST})
target_include_directories(42-QMC-runtime-checks-fail PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(42-QMC-runtime-checks-fail
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/QMC_runtime_var_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
set(qmc_check_cases "nsweep|NSweep must be >= 1" "lobs|LOBS_ST > LOBS_EN" "projector|does not support Ltau = 1"
    "lobs_window|has no time slice in 1..10" "nbin|NBin = 0 \\(must be >= 1"
    "ntseq_start|Nt_sequential_start" "ntseq_end|Nt_sequential_end" "ltau|Ltau = 2 \\(must be 0 or 1\\)"
    "amplitude|Amplitude = 0 freezes" "langevin_dt|Langevin=.True. requires Delta_t_Langevin_HMC"
    "langevin_force|Langevin=.True. requires Max_Force" "hmc_dt|HMC=.True. requires Delta_t_Langevin_HMC"
    "hmc_leapfrog|HMC=.True. requires Leapfrog_steps" "hmc_sweeps|HMC=.True. requires N_HMC_sweeps")
list(APPEND qmc_check_cases "walkers_langevin|N_walkers > 1 is not supported \\(yet\\) with Langevin")
# GPU=amd/intel refuse N_walkers > 1 at the start of the run (gpu_state_setup, limit walkers of the backend, ticket #30),
# not in QMC_runtime_var: checked by walkers-gate --refused-build (Lowrank.tests, ticket #94)
foreach(case_msg ${qmc_check_cases})
  string(REPLACE "|" ";" case_msg_list "${case_msg}")
  list(GET case_msg_list 0 case_name)
  list(GET case_msg_list 1 case_regex)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 42-QMC-runtime-checks-fail-${case_name}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:42-QMC-runtime-checks-fail> ${MPIEXEC_POSTFLAGS} ${case_name})
  else()
    add_test(NAME 42-QMC-runtime-checks-fail-${case_name} COMMAND 42-QMC-runtime-checks-fail ${case_name})
  endif()
  set_tests_properties(42-QMC-runtime-checks-fail-${case_name} PROPERTIES
    PASS_REGULAR_EXPRESSION "${case_regex}" TIMEOUT 60)
endforeach()

# A namelist missing in the parameters file must stop with the file and the namelist name (KNOWN_ISSUES.md, Z10).
# (with PARALLEL_PARAMS the file is Temp_<g>/parameters, which a unit test does not have)
if(NOT "${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/42-namelist.run")
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME 42-QMC-runtime-checks-fail-namelist
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:42-QMC-runtime-checks-fail> ${MPIEXEC_POSTFLAGS} namelist
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/42-namelist.run")
  else()
    add_test(NAME 42-QMC-runtime-checks-fail-namelist COMMAND 42-QMC-runtime-checks-fail namelist
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/42-namelist.run")
  endif()
  set_tests_properties(42-QMC-runtime-checks-fail-namelist PROPERTIES
    PASS_REGULAR_EXPRESSION "cannot read namelist &VAR_QMC from file parameters" TIMEOUT 60)
endif()

# Unit test for the communication layer comm_mod (Libraries/Modules).
add_executable(39-comm-mod 39-comm-mod.F90)
target_compile_options(39-comm-mod PRIVATE ${FLAG_LIST})
target_include_directories(39-comm-mod PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(39-comm-mod ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME 39-comm-mod
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:39-comm-mod> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME 39-comm-mod COMMAND 39-comm-mod)
endif()

# Unstable_threshold (control_mod, tested through ALF_TEST_THRESHOLD): a deviation of 0.5 passes with the default (10) and with 1.0,
# aborts with 0.25; a non-positive or unparsable value ends the program with exit status 2 (alf_exit).
add_executable(45-unstable-threshold 45-unstable-threshold.F90)
target_compile_options(45-unstable-threshold PRIVATE ${FLAG_LIST})
target_include_directories(45-unstable-threshold PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(45-unstable-threshold "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
add_test(45-unstable-threshold-default 45-unstable-threshold)
set_tests_properties(45-unstable-threshold-default PROPERTIES ENVIRONMENT "ALF_TEST_THRESHOLD="
  PASS_REGULAR_EXPRESSION "PASS: deviation")
add_test(45-unstable-threshold-1.0 45-unstable-threshold)
set_tests_properties(45-unstable-threshold-1.0 PROPERTIES ENVIRONMENT "ALF_TEST_THRESHOLD=1.0"
  PASS_REGULAR_EXPRESSION "PASS: deviation")
if(NOT "${FLAG_LIST}" MATCHES "-DTEMPERING")
  # (with TEMPERING the abort branch first writes Temp_<igroup>/info, a directory a unit test does not have)
  add_test(45-unstable-threshold-0.25 45-unstable-threshold)
  set_tests_properties(45-unstable-threshold-0.25 PROPERTIES ENVIRONMENT "ALF_TEST_THRESHOLD=0.25"
    PASS_REGULAR_EXPRESSION "exceeding the threshold" FAIL_REGULAR_EXPRESSION "PASS: deviation" TIMEOUT 60)
endif()
set(EXPECT_EXIT ${CMAKE_CURRENT_SOURCE_DIR}/expect_exit.cmake)
foreach(bad abc -1 0)
  add_test(NAME 45-unstable-threshold-bad-${bad}
    COMMAND ${CMAKE_COMMAND} -DCMD=$<TARGET_FILE:45-unstable-threshold> -DEXPECTED=2
      -DENVVAR=ALF_TEST_THRESHOLD=${bad} "-DTEXT=not a positive number" -P ${EXPECT_EXIT})
  set_tests_properties(45-unstable-threshold-bad-${bad} PROPERTIES TIMEOUT 60)
endforeach()
add_test(45-unstable-threshold-nan-tau 45-unstable-threshold)
set_tests_properties(45-unstable-threshold-nan-tau PROPERTIES ENVIRONMENT "ALF_TEST_THRESHOLD=nan-tau" TIMEOUT 60
  PASS_REGULAR_EXPRESSION "Time-displaced Green function contains NaN or Inf" FAIL_REGULAR_EXPRESSION "NOT STOPPED")

# alf_exit (runtime_error_mod): exit status 0 / 1 / 2, and 1 for any other code.
add_executable(46-alf-exit 46-alf-exit.F90)
target_compile_options(46-alf-exit PRIVATE ${FLAG_LIST})
target_include_directories(46-alf-exit PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(46-alf-exit ${LIB_LIST})
foreach(pair "0;0" "1;1" "2;2" "7;1")
  list(GET pair 0 code)
  list(GET pair 1 expected)
  add_test(NAME 46-alf-exit-${code}
    COMMAND ${CMAKE_COMMAND} -DCMD=$<TARGET_FILE:46-alf-exit>\;${code} -DEXPECTED=${expected} -P ${EXPECT_EXIT})
  set_tests_properties(46-alf-exit-${code} PROPERTIES TIMEOUT 60)
endforeach()

# Trace_updates_mod: the trace line format of the ALF_TRACE_UPDATES debug build.
add_executable(47-trace-updates 47-trace-updates.F90)
target_compile_options(47-trace-updates PRIVATE ${FLAG_LIST})
target_include_directories(47-trace-updates PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
target_link_libraries(47-trace-updates "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Trace_updates_mod.o" ${LIB_LIST})
add_test(NAME 47-trace-updates COMMAND 47-trace-updates WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(47-trace-updates PROPERTIES PASS_REGULAR_EXPRESSION "PASS: trace" TIMEOUT 60)

# Prog/Makefile (KNOWN_ISSUES.md, MK): a changed .mod file of Libraries/Modules must rebuild the Prog objects.
# make -n -W pretends that runtime_error_mod.mod was just rewritten and prints the commands it would run.
# make -n still runs $(shell) and remakes the included .deps.mk: both stamp inputs from configure keep them as built (a
# ctest without configure.sh in its environment rewrote .alf_gpu_stamp and .deps.mk without the GPU sources, ticket #94).
find_program(ALF_MAKE NAMES make gmake)
if(ALF_MAKE)
  add_test(NAME 50-make-lib-deps
    COMMAND ${CMAKE_COMMAND} -E env "ALF_GPU=$ENV{ALF_GPU}" "ALF_FLAGS_OPERATOR=$ENV{ALF_FLAGS_OPERATOR}"
      ${ALF_MAKE} -n -W ../Libraries/Modules/runtime_error_mod.mod ALF.out
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog)
  set_tests_properties(50-make-lib-deps PROPERTIES PASS_REGULAR_EXPRESSION "-o [A-Za-z0-9_/]+\\.o " TIMEOUT 60)
  if(NOT "$ENV{ALF_FLAGS_OPERATOR}" STREQUAL "")
    set_tests_properties(50-make-lib-deps PROPERTIES
      PASS_REGULAR_EXPRESSION "$ENV{ALF_FLAGS_OPERATOR} -I\\. -o Operator_mod\\.o ")
  endif()
  # Top Makefile (KNOWN_ISSUES.md, MK1): ALF_FC with two words (like "mpiifort -fc=ifx") must pass test_compiler_set.
  add_test(NAME 55-make-compiler-two-words
    COMMAND ${CMAKE_COMMAND} -E env "ALF_FC=${CMAKE_COMMAND} -E" ${ALF_MAKE} test_compiler_set
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../..)
  # (the unquoted test of the old Makefile did not fail: it only printed "[: ...: binary operator expected")
  set_tests_properties(55-make-compiler-two-words PROPERTIES TIMEOUT 60
    FAIL_REGULAR_EXPRESSION "\\[: |does not exist|not set")
endif()

# Precision Green warning (control_mod, KNOWN_ISSUES.md M6): a deviation of 0.5 is reported, one of 1e-6 is not.
if(NOT "${FLAG_LIST}" MATCHES "-DTEMPERING")
  # (with TEMPERING Control_Print writes Temp_<igroup>/info, a directory a unit test does not have)
  add_executable(51-precision-green-warning 51-precision-green-warning.F90)
  target_compile_options(51-precision-green-warning PRIVATE ${FLAG_LIST})
  target_include_directories(51-precision-green-warning PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(51-precision-green-warning "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
  foreach(case large small)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/51-${case})
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME 51-precision-green-warning-${case}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:51-precision-green-warning> ${MPIEXEC_POSTFLAGS} ${case}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/51-${case})
    else()
      add_test(NAME 51-precision-green-warning-${case} COMMAND 51-precision-green-warning ${case}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/51-${case})
    endif()
  endforeach()
  set_tests_properties(51-precision-green-warning-large PROPERTIES
    PASS_REGULAR_EXPRESSION "Warning: Precision Green Max" TIMEOUT 60)
  set_tests_properties(51-precision-green-warning-small PROPERTIES
    PASS_REGULAR_EXPRESSION "PASS: summary written" FAIL_REGULAR_EXPRESSION "Warning: Precision Green" TIMEOUT 60)
endif()

# Z9: NaN/Inf guard over Ndim x Ndim without the product Ndim*Ndim
add_executable(65-control-finite 65-control-finite.F90)
target_compile_options(65-control-finite PRIVATE ${FLAG_LIST})
target_include_directories(65-control-finite PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(65-control-finite "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/control_mod.o" "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME 65-control-finite
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:65-control-finite> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME 65-control-finite COMMAND 65-control-finite)
endif()

# Story 15 (spec ALF#2): `Use Predefined_Obs` keeps re-exporting what external models relied on
add_executable(66-predefined-obs-reexport 66-predefined-obs-reexport.F90)
target_compile_options(66-predefined-obs-reexport PRIVATE ${FLAG_LIST})
target_include_directories(66-predefined-obs-reexport PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(66-predefined-obs-reexport ${LIB_LIST})
add_test(NAME 66-predefined-obs-reexport COMMAND 66-predefined-obs-reexport)
set_tests_properties(66-predefined-obs-reexport PROPERTIES PASS_REGULAR_EXPRESSION "PASS: Predefined_Obs re-exports")

# Weight, sign and count of a measurement (luisthremer/ALF#458), bit for bit against the expression the models had.
# observables_mod is compiled again here with strict arithmetic: the object of the program may be built with -ffast-math.
add_executable(87-obs-weights "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/observables/observables_mod.F90" 87-obs-weights.F90)
target_compile_options(87-obs-weights PRIVATE ${FLAG_LIST})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(87-obs-weights PRIVATE -fno-fast-math -ffp-contract=off)
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "^Intel")
  target_compile_options(87-obs-weights PRIVATE -fp-model=strict)
endif()
set_target_properties(87-obs-weights PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/87-obs-weights-mod")
target_include_directories(87-obs-weights PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(87-obs-weights "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/program_variant_mod.o" ${LIB_LIST})
add_test(NAME 87-obs-weights COMMAND 87-obs-weights)
set_tests_properties(87-obs-weights PROPERTIES PASS_REGULAR_EXPRESSION "PASS: Obs_weights and Obs_count_sign")

# H2 (KNOWN_ISSUES.md): Beta = 30 at U = 8 overflows the scaled matrix of CGR; the default build stops with the H2 message, the LOG build runs.
# Serial, non-HDF5 builds without STAB1/STAB2/STAB3 only (the run needs the plain ALF.out and its text output).
find_program(PYTHON_EXECUTABLE_H2 NAMES python3)
if(PYTHON_EXECUTABLE_H2 AND NOT "${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING|PARALLEL_PARAMS|HDF5|STAB1|STAB2|STAB3)")
  if("${FLAG_LIST}" MATCHES "-DSTABLOG")
    set(h2_mode log)
  else()
    set(h2_mode default)
  endif()
  add_test(NAME h2-large-beta COMMAND ${PYTHON_EXECUTABLE_H2} ${CMAKE_CURRENT_SOURCE_DIR}/h2_large_beta.py
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start ${h2_mode})
  set_tests_properties(h2-large-beta PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
endif()

# WF (KNOWN_ISSUES.md): WF_overlap normalises <Psi_L|Psi_R> to 1 also when the raw determinant under- or overflows (large N_part, small overlap)
if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING)")
  add_executable(55-wf-overlap 55-wf-overlap.F90)
  target_compile_options(55-wf-overlap PRIVATE ${FLAG_LIST})
  target_include_directories(55-wf-overlap PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(55-wf-overlap "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/WaveFunction_mod.o" ${LIB_LIST})
  add_test(NAME 55-wf-overlap COMMAND 55-wf-overlap)
  add_test(NAME 55-wf-overlap-control COMMAND 55-wf-overlap control)
  set_tests_properties(55-wf-overlap 55-wf-overlap-control PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
endif()

# #373: the restart preflight refuses a wrong inventory on every rank, changes nothing and accepts a
# continuation without seeds. Serial and MPI builds run the Hubbard cases, TEMPERING builds the Temp_<n> ones.
if(NOT "${FLAG_LIST}" MATCHES "-D(ALF_GPU|PARALLEL_PARAMS)")
  find_program(PYTHON_EXECUTABLE_373 NAMES python3)
  set(args_373 "")
  if("${FLAG_LIST}" MATCHES "-DMPI")
    find_program(MPIEXEC_373 NAMES mpiexec mpirun)
    set(flags_373 "-n")
    execute_process(COMMAND ${MPIEXEC_373} --version OUTPUT_VARIABLE mpi_version_373 ERROR_QUIET)
    if("${mpi_version_373}" MATCHES "Open MPI|OpenRTE")
      set(flags_373 "--allow-run-as-root --oversubscribe -n")
    endif()
    set(args_373 --mpiexec ${MPIEXEC_373} "--mpiexec-flags=${flags_373}")
  endif()
  if("${FLAG_LIST}" MATCHES "-DTEMPERING")
    list(APPEND args_373 --tempering ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start_Tempering)
  endif()
  if(PYTHON_EXECUTABLE_373 AND (MPIEXEC_373 OR NOT "${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING)"))
    add_test(NAME restart-preflight COMMAND ${PYTHON_EXECUTABLE_373} ${CMAKE_CURRENT_SOURCE_DIR}/restart_preflight.py
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${args_373})
    set_tests_properties(restart-preflight PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart preflight" TIMEOUT 600
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
  endif()
endif()

# The HDF5 cases of the restart tests read and edit files with this tool instead of h5py (#373).
set(RESTART_H5TOOL "")
if("${FLAG_LIST}" MATCHES "-DHDF5")
  add_executable(restart-h5tool restart_h5tool.F90)
  target_link_libraries(restart-h5tool ${LIB_LIST})
  target_compile_options(restart-h5tool PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
  set(RESTART_H5TOOL "ALF_H5TOOL=${CMAKE_CURRENT_BINARY_DIR}/restart-h5tool")
endif()

# #373: the Langevin step record and every state an interrupted run can leave. PARALLEL_PARAMS builds run the
# cases with Langevin in one, the other or both parameter sets on 2 and 4 ranks.
if(NOT "${FLAG_LIST}" MATCHES "-DALF_GPU" AND
   ("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS" OR NOT "${FLAG_LIST}" MATCHES "-DTEMPERING"))
  find_program(PYTHON_EXECUTABLE_373S NAMES python3)
  set(args_373s "")
  if("${FLAG_LIST}" MATCHES "-D(MPI|PARALLEL_PARAMS)")
    find_program(MPIEXEC_373S NAMES mpiexec mpirun)
    set(flags_373s "-n")
    execute_process(COMMAND ${MPIEXEC_373S} --version OUTPUT_VARIABLE mpi_version_373s ERROR_QUIET)
    if("${mpi_version_373s}" MATCHES "Open MPI|OpenRTE")
      set(flags_373s "--allow-run-as-root --oversubscribe -n")
    endif()
    set(args_373s --mpiexec ${MPIEXEC_373S} "--mpiexec-flags=${flags_373s}")
  endif()
  if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
    list(APPEND args_373s --sets)
    if("${FLAG_LIST}" MATCHES "-DHDF5")
      list(APPEND args_373s --hdf5)
    endif()
  endif()
  if(PYTHON_EXECUTABLE_373S AND (MPIEXEC_373S OR NOT "${FLAG_LIST}" MATCHES "-D(MPI|PARALLEL_PARAMS)"))
    add_test(NAME restart-steps COMMAND ${PYTHON_EXECUTABLE_373S} ${CMAKE_CURRENT_SOURCE_DIR}/restart_steps.py
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start/out_to_in.sh ${args_373s})
    set(step_tests restart-steps)
    if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
      # Link the same program objects with a Fortran MPI profiling wrapper. No preload or C ABI assumptions.
      set(step_main "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/main.o")
      if(NOT EXISTS "${step_main}" OR NOT LOWRANK_UNIT_PROG_OBJS OR NOT LOWRANK_UNIT_HAM_OBJS)
        message(FATAL_ERROR "alf-steps-probe needs Prog/main.o and the program and Hamiltonian objects. "
                            "Run make all in the ALF root before configuring the testsuite.")
      endif()
      add_executable(alf-steps-probe restart_steps_probe.F90)
      target_compile_options(alf-steps-probe PRIVATE ${FLAG_LIST})
      target_link_libraries(alf-steps-probe ${step_main} ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
      add_test(NAME restart-steps-probe COMMAND ${PYTHON_EXECUTABLE_373S} ${CMAKE_CURRENT_SOURCE_DIR}/restart_steps.py
        $<TARGET_FILE:alf-steps-probe> ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start/out_to_in.sh
        ${args_373s} --probe --only sets-2-0 sets-2-1 sets-4-0 sets-4-1 sets-4-01)
      list(APPEND step_tests restart-steps-probe)
    endif()
    set_tests_properties(${step_tests} PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart steps" TIMEOUT 900
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0;${RESTART_H5TOOL}")
  endif()
endif()

# #373: Restart_import_configuration starts a new run from stored fields: same bytes as a fresh run from that
# configuration and those seeds, refusals that change nothing, and the workflows that need it.
if(NOT "${FLAG_LIST}" MATCHES "-D(ALF_GPU|PARALLEL_PARAMS|TEMPERING)")
  find_program(PYTHON_EXECUTABLE_373I NAMES python3)
  set(args_373i "")
  if("${FLAG_LIST}" MATCHES "-DMPI")
    find_program(MPIEXEC_373I NAMES mpiexec mpirun)
    set(flags_373i "-n")
    execute_process(COMMAND ${MPIEXEC_373I} --version OUTPUT_VARIABLE mpi_version_373i ERROR_QUIET)
    if("${mpi_version_373i}" MATCHES "Open MPI|OpenRTE")
      set(flags_373i "--allow-run-as-root --oversubscribe -n")
    endif()
    set(args_373i --mpiexec ${MPIEXEC_373I} "--mpiexec-flags=${flags_373i}")
  endif()
  if(PYTHON_EXECUTABLE_373I AND (MPIEXEC_373I OR NOT "${FLAG_LIST}" MATCHES "-DMPI"))
    add_executable(restart-fresh-words ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/fresh_words.F90)
    target_compile_options(restart-fresh-words PRIVATE ${FLAG_LIST})
    target_include_directories(restart-fresh-words PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
    target_link_libraries(restart-fresh-words ${LIB_LIST})
    add_test(NAME restart-import COMMAND ${PYTHON_EXECUTABLE_373I} ${CMAKE_CURRENT_SOURCE_DIR}/restart_import.py
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:restart-fresh-words> ${args_373i})
    set_tests_properties(restart-import PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart import" TIMEOUT 900
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0;${RESTART_H5TOOL}")
  endif()
endif()

# #176: restart of a TEMPERING / PARALLEL_PARAMS run with confin_0 in some parameter-set folders only (a newly added Temp_<n>/) stops with a
# message instead of hanging in comm_recv (two MPI processes = two parameter sets; the script has the controls and the hang limit).
if("${FLAG_LIST}" MATCHES "-DTEMPERING" AND NOT "${FLAG_LIST}" MATCHES "-DHDF5")
  find_program(PYTHON_EXECUTABLE_176 NAMES python3)
  find_program(MPIEXEC_176 NAMES mpiexec mpirun)
  if(PYTHON_EXECUTABLE_176 AND MPIEXEC_176)
    set(mpiexec_176 ${MPIEXEC_176})
    execute_process(COMMAND ${MPIEXEC_176} --version OUTPUT_VARIABLE mpi_version_176 ERROR_QUIET)
    if("${mpi_version_176}" MATCHES "Open MPI|OpenRTE")
      list(APPEND mpiexec_176 --allow-run-as-root --oversubscribe)
    endif()
    list(APPEND mpiexec_176 -n)
    string(REPLACE ";" " " mpiexec_176_string "${mpiexec_176}")
    add_test(NAME restart-mixed-folders COMMAND ${PYTHON_EXECUTABLE_176} ${CMAKE_CURRENT_SOURCE_DIR}/restart_mixed_folders.py
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start_Tempering
      "${mpiexec_176_string}")
    set_tests_properties(restart-mixed-folders PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart with confin_0" TIMEOUT 600
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
  endif()
endif()

# #266: a failed HDF5 append stops the run before a checkpoint is published.
if("${FLAG_LIST}" MATCHES "-DHDF5" AND NOT "${FLAG_LIST}" MATCHES "-DALF_GPU")
  find_program(PYTHON_EXECUTABLE_266 NAMES python3)
  set(args_266 "")
  if("${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING|PARALLEL_PARAMS)")
    find_program(MPIEXEC_266 NAMES mpiexec mpirun)
    set(flags_266 "-n")
    execute_process(COMMAND ${MPIEXEC_266} --version OUTPUT_VARIABLE mpi_version_266 ERROR_QUIET)
    if("${mpi_version_266}" MATCHES "Open MPI|OpenRTE")
      set(flags_266 "--allow-run-as-root --oversubscribe -n")
    endif()
    set(args_266 --mpiexec ${MPIEXEC_266} "--mpiexec-flags=${flags_266}")
  endif()
  if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
    list(APPEND args_266 --sets)
  endif()
  add_executable(restart-undo restart_undo.F90)
  target_compile_options(restart-undo PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
  target_include_directories(restart-undo PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
  target_link_libraries(restart-undo ${LIB_LIST})
  list(APPEND args_266 --undo $<TARGET_FILE:restart-undo>)
  # A second ALF whose H5Fopen, H5Dset_extent, H5Dwrite, H5Dclose and H5Fclose can be made to fail (GNU ld: --wrap).
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    include(CheckLanguage)
    check_language(C)
  endif()
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_C_COMPILER)
    enable_language(C)
    file(GLOB h5fault_objs ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/*.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Hamiltonians/*.o)
    list(FILTER h5fault_objs EXCLUDE REGEX ".*/main\\.o$")
    add_executable(alf-h5fault ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/main.F90 h5_fault.c)
    target_compile_options(alf-h5fault PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
    target_include_directories(alf-h5fault PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
    target_link_libraries(alf-h5fault ${h5fault_objs} ${LIB_LIST})
    target_link_options(alf-h5fault PRIVATE -Wl,--wrap=H5Fopen,--wrap=H5Dset_extent,--wrap=H5Dwrite,--wrap=H5Dclose,--wrap=H5Fclose)
    list(APPEND args_266 --h5fault $<TARGET_FILE:alf-h5fault>)
  endif()
  if(PYTHON_EXECUTABLE_266 AND NOT ("${FLAG_LIST}" MATCHES "-DTEMPERING" AND NOT "${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS"))
    add_test(NAME restart-append COMMAND ${PYTHON_EXECUTABLE_266} ${CMAKE_CURRENT_SOURCE_DIR}/restart_append.py
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${args_266})
    set_tests_properties(restart-append PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart append" SKIP_RETURN_CODE 77 TIMEOUT 600
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0;${RESTART_H5TOOL}")
  endif()
endif()

# #417: the same for the text measurement files: the file layer alone, then ALF.out (builds that write text bins).
add_executable(text-bin text_bin.F90 text_file_limit.c)
target_link_libraries(text-bin ${LIB_LIST})
target_compile_options(text-bin PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${FLAG_LIST}>")
target_include_directories(text-bin PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME text-bin COMMAND text-bin)
set_tests_properties(text-bin PROPERTIES PASS_REGULAR_EXPRESSION "PASS: text bin" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)
if(NOT "${FLAG_LIST}" MATCHES "-D(HDF5|ALF_GPU)" AND
   NOT ("${FLAG_LIST}" MATCHES "-DTEMPERING" AND NOT "${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS"))
  set(args_417 "")
  if("${FLAG_LIST}" MATCHES "-D(MPI|PARALLEL_PARAMS)")
    find_program(MPIEXEC_417 NAMES mpiexec mpirun)
    set(flags_417 "-n")
    execute_process(COMMAND ${MPIEXEC_417} --version OUTPUT_VARIABLE mpi_version_417 ERROR_QUIET)
    if("${mpi_version_417}" MATCHES "Open MPI|OpenRTE")
      set(flags_417 "--allow-run-as-root --oversubscribe -n")
    endif()
    set(args_417 --mpiexec ${MPIEXEC_417} "--mpiexec-flags=${flags_417}")
  endif()
  if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
    list(APPEND args_417 --sets)
  endif()
  add_test(NAME restart-text-append COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/restart_text_append.py
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${args_417})
  set_tests_properties(restart-text-append PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart text append" TIMEOUT 600
    ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
endif()

# #373: out_to_in moves only plain checkpoints. Trap even the first attempted move of a set.
find_program(PYTHON_EXECUTABLE_373O NAMES python3)
find_program(BASH_EXECUTABLE_373O NAMES bash)
if(PYTHON_EXECUTABLE_373O AND BASH_EXECUTABLE_373O)
  add_test(NAME restart-scripts COMMAND ${PYTHON_EXECUTABLE_373O} -B ${CMAKE_CURRENT_SOURCE_DIR}/restart_scripts.py
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files)
  set_tests_properties(restart-scripts PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart scripts" TIMEOUT 600)
endif()
