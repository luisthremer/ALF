# Acceleration settings (ticket luisthremer/ALF#15, ADR 0004): seam S4, the start-up decision on the acceleration file.
enable_testing()
find_package(Python3 COMPONENTS Interpreter)

# accel_config_mod alone: experimental variants and allow_experimental (no real slot has an experimental variant yet)
add_executable(accel-config accel-config.F90)
target_compile_options(accel-config PRIVATE ${FLAG_LIST})
target_include_directories(accel-config PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(accel-config ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  find_package(MPI REQUIRED COMPONENTS Fortran)
endif()
# Validate the policy with synthetic inventories only. The executable never reads a checkpoint.
add_executable(rng-selection rng_selection.F90)
target_compile_options(rng-selection PRIVATE ${FLAG_LIST})
target_include_directories(rng-selection PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(rng-selection "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/rng_selection_mod.o" ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME rng-selection COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:rng-selection> ${MPIEXEC_POSTFLAGS} 2)
else()
  add_test(NAME rng-selection COMMAND rng-selection 1)
endif()
set_tests_properties(rng-selection PROPERTIES TIMEOUT 90 ENVIRONMENT "OMP_NUM_THREADS=1")

foreach(case_msg "experimental|test_slot = trial is experimental; set allow_experimental = .true."
    "allow-bad|allow_experimental = yes is not .true. or .false."
    "allowed|test_slot +=  *trial +\\(file\\) experimental.*accel-config allowed: OK"
    "defaults|Acceleration file +: none.*test_n +=  *3 +\\(untuned default\\).*accel-config defaults: OK"
    "free-experimental|test_xnum is experimental; set allow_experimental = .true."
    "free-flag-bad|test_flag = 3 is not .true. or .false."
    "free-range|test_xnum = 65 is out of range 1 \\.\\. +64"
    "free-real-range|test_real = 5.0 is out of range"
    "free-allowed|test_xnum +=  *16 +\\(file\\) experimental.*accel-config free-allowed: OK"
    "default-undeclared|slot typo_slot: default variant nosuch is not declared"
    "free-defaults|test_xflag +=  *\\.false\\. +\\(untuned default\\) experimental.*accel-config free-defaults: OK")
  string(REPLACE "|" ";" case_msg_list "${case_msg}")
  list(GET case_msg_list 0 case_name)
  list(GET case_msg_list 1 case_regex)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME accel-config-${case_name}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:accel-config> ${MPIEXEC_POSTFLAGS} ${case_name})
  else()
    add_test(NAME accel-config-${case_name} COMMAND accel-config ${case_name})
  endif()
  set_tests_properties(accel-config-${case_name} PROPERTIES PASS_REGULAR_EXPRESSION "${case_regex}" TIMEOUT 60)
endforeach()

# linalg_mod's device table and the dispatcher of accelerate_mod (ticket luisthremer/ALF#19)
add_executable(accel-backend accel-backend.F90)
target_compile_options(accel-backend PRIVATE ${FLAG_LIST})
target_include_directories(accel-backend PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(accel-backend ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME accel-backend COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:accel-backend> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME accel-backend COMMAND accel-backend)
endif()
set_tests_properties(accel-backend PROPERTIES PASS_REGULAR_EXPRESSION "accel-backend: OK" TIMEOUT 60)

# A la_* routine without a device variant stops on mapped data instead of using the host copy (M5.07). Only GPU builds install
# the probe; the test needs omp_lib.
if("${FLAG_LIST}" MATCHES "-DALF_GPU")
  add_executable(la-guard la-guard.F90)
  target_compile_options(la-guard PRIVATE ${FLAG_LIST})
  target_include_directories(la-guard PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(la-guard ${LIB_LIST})
  foreach(mode host zgemm zgemm_cr ztrsm zgetrf zgetri zgeqrf zunmqr zqrpp batch
          zgemm_cr-b zgetrf-ipiv zgetri-ipiv zqrpp-ipvt)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME la-guard-${mode} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:la-guard> ${MPIEXEC_POSTFLAGS} ${mode})
    else()
      add_test(NAME la-guard-${mode} COMMAND la-guard ${mode})
    endif()
    string(REGEX REPLACE "-.*" "" routine ${mode})
    set(regex "la_${routine}: an operand is mapped on the device.*issue #453")
    if(mode STREQUAL "host")
      set(regex "la-guard: OK")
    elseif(mode STREQUAL "batch")
      set(regex "la_ztrsm: an operand is mapped on the device.*issue #453")
    endif()
    # ctest: a fail expression outranks the pass expression
    set_tests_properties(la-guard-${mode} PROPERTIES PASS_REGULAR_EXPRESSION "${regex}"
      FAIL_REGULAR_EXPRESSION "NOT STOPPED" TIMEOUT 60 ENVIRONMENT "OMP_NUM_THREADS=1")
  endforeach()
endif()

# The one rule file of the local update (Libraries/common/vertex_rules.inc, #407, ADR 0018) as compiled by Fortran and by
# C++, against each other and against the expressions of Final_decide and Std_ratio. Own strict floating-point flags instead
# of FLAG_LIST: the comparison is bit for bit. vertex-rules-mutant is the control: with ALF_MUTATE_ACCEPT the same program
# must report wrong decisions. vertex-rules-sequence is the control of the shared sequence Rule_visit (#550): another weight in
# the single rules only must show as a difference between the two. Not linked with the ALF libraries.
enable_language(CXX)
set(VERTEX_RULES_STRICT
  "$<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-O2;-fno-fast-math;-ffp-contract=off>"
  "$<$<COMPILE_LANG_AND_ID:Fortran,Intel>:-O2;-fp-model;strict;-no-fma>"
  "$<$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>:-O2;-fp-model=strict;-no-fma>"
  "$<$<COMPILE_LANG_AND_ID:Fortran,PGI,NVHPC>:-O2;-Kieee;-Mnofma>"
  "$<$<COMPILE_LANG_AND_ID:Fortran,LLVMFlang>:-O2;-fno-fast-math;-ffp-contract=off>"
  "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-O2;-fno-fast-math;-ffp-contract=off>"
  "$<$<COMPILE_LANG_AND_ID:CXX,Intel>:-O2;-fp-model;strict;-no-fma>"
  "$<$<COMPILE_LANG_AND_ID:CXX,IntelLLVM>:-O2;-fp-model=strict;-ffp-contract=off>"
  "$<$<COMPILE_LANG_AND_ID:CXX,PGI,NVHPC>:-O2;-Kieee;-Mnofma>")
foreach(vr_target vertex-rules vertex-rules-mutant vertex-rules-sequence)
  add_executable(${vr_target} vertex_rules.F90 vertex_rules_cxx.cpp
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/common/vertex_rules_mod.F90")
  set_target_properties(${vr_target} PROPERTIES LINKER_LANGUAGE Fortran
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${vr_target}_modules")
  target_compile_options(${vr_target} PRIVATE "${VERTEX_RULES_STRICT}")
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_definitions(${vr_target} PRIVATE REFERENCE_BITWISE)
  endif()
  add_test(NAME ${vr_target} COMMAND ${vr_target})
  set_tests_properties(${vr_target} PROPERTIES TIMEOUT 60)
endforeach()
target_compile_definitions(vertex-rules-mutant PRIVATE ALF_MUTATE_ACCEPT ALF_RULE_TEST_BUILD)
set_tests_properties(vertex-rules PROPERTIES PASS_REGULAR_EXPRESSION "vertex-rules: OK")
set_tests_properties(vertex-rules-mutant PROPERTIES PASS_REGULAR_EXPRESSION
  "C\\+\\+ differ: 0.*ratio 0 weight 0 phase 0 decision [1-9][0-9]*.*as for a weight times 1\\.25.*vertex-rules: FAILED")
target_compile_definitions(vertex-rules-sequence PRIVATE PLANT_SEQUENCE)
set_tests_properties(vertex-rules-sequence PROPERTIES PASS_REGULAR_EXPRESSION
  "decision 0\n.*sequences against the single rules differ: [1-9].*vertex-rules: FAILED")
# The new phase for |R| from 1e-300 to 1e300 (#550). vertex-phase: Rule_visit of the ALF library, with the flags of this build, in
# GPU builds in a target region too. Its table of special values holds Inf, NaN and 0/0 on purpose, so it runs without
# floating-point traps. vertex-phase-traps (GNU): the finite ratios and every special row that is no exception by itself, with traps, in every
# build: neither Rule_visit nor Rule_ratio_total may raise an exception. vertex-phase-fused: the rule file under every choice of a fused
# multiply-add, on any CPU. The reference has strict flags in all of them.
add_library(vertex-phase-reference STATIC vertex_phase_reference.F90)
target_compile_options(vertex-phase-reference PRIVATE "${VERTEX_RULES_STRICT}")
add_executable(vertex-phase vertex_phase.F90)
target_compile_options(vertex-phase PRIVATE ${FLAG_LIST})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(vertex-phase PRIVATE -ffpe-trap=none)
  add_executable(vertex-phase-traps vertex_phase.F90
    "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/common/vertex_rules_mod.F90")
  set_target_properties(vertex-phase-traps PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/vertex-phase-traps_modules")
  target_compile_options(vertex-phase-traps PRIVATE -O0 -fno-fast-math -ffpe-trap=invalid,zero,overflow)
  target_include_directories(vertex-phase-traps PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
  target_link_libraries(vertex-phase-traps vertex-phase-reference)
  add_test(NAME vertex-phase-traps COMMAND vertex-phase-traps finite)
  set_tests_properties(vertex-phase-traps PROPERTIES PASS_REGULAR_EXPRESSION "vertex-phase: OK" TIMEOUT 120)
endif()
target_include_directories(vertex-phase PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules" "${CMAKE_CURRENT_BINARY_DIR}")
target_link_libraries(vertex-phase vertex-phase-reference ${LIB_LIST})
if("${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME vertex-phase COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:vertex-phase> ${MPIEXEC_POSTFLAGS})
else()
  add_test(NAME vertex-phase COMMAND vertex-phase)
endif()
set_tests_properties(vertex-phase PROPERTIES PASS_REGULAR_EXPRESSION "vertex-phase: OK" TIMEOUT 120
  ENVIRONMENT "OMP_NUM_THREADS=1")
add_executable(vertex-phase-fused vertex_phase_fused.cpp)
target_compile_options(vertex-phase-fused PRIVATE "${VERTEX_RULES_STRICT}")
add_test(NAME vertex-phase-fused COMMAND vertex-phase-fused)
set_tests_properties(vertex-phase-fused PROPERTIES PASS_REGULAR_EXPRESSION "vertex-phase-fused: OK" TIMEOUT 120)
# Copies of the rules outside the rule file: reported, not yet refused (check_vertex_rules.py without --strict)
if(Python3_FOUND)
  add_test(NAME vertex-rules-copies COMMAND ${Python3_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/../Build.tests/vertex_rules_test.py)
endif()

# ALF.out with bad and good acceleration files (accel_startup.py). Not in tempering builds (parameters in Temp_<g>/).
if(Python3_FOUND AND NOT "${FLAG_LIST}" MATCHES "-DTEMPERING")
  set(ACCEL_MPIEXEC "")
  if("${FLAG_LIST}" MATCHES "-DMPI")
    string(JOIN " " ACCEL_MPIEXEC ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS})
  endif()
  # Validate every owner before the first seed, including owners on another rank.
  set(RNG_OPTIONS "")
  if("${FLAG_LIST}" MATCHES "-DHDF5")
    list(APPEND RNG_OPTIONS --hdf5)
  endif()
  if("${FLAG_LIST}" MATCHES "-DALF_LA_HIP|-DALF_LA_ONEMKL")
    list(APPEND RNG_OPTIONS --one-only)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      list(APPEND RNG_OPTIONS --mpiexec "${ACCEL_MPIEXEC}")
    endif()
  elseif("${FLAG_LIST}" MATCHES "-DMPI")
    string(JOIN " " RNG_LAUNCH ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS})
    list(APPEND RNG_OPTIONS --mpiexec "${RNG_LAUNCH}" --ranks 2)
  endif()
  add_test(NAME rng-startup COMMAND ${Python3_EXECUTABLE} -I -S -B ${CMAKE_CURRENT_SOURCE_DIR}/rng_startup.py
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${RNG_OPTIONS})
  set_tests_properties(rng-startup PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 900)
  set(ACCEL_DEBUG_ARG "")
  if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
    set(ACCEL_DEBUG_ARG --debug-build)
  endif()
  if("${FLAG_LIST}" MATCHES "-DALF_REPLAY_BUILD" AND NOT "${FLAG_LIST}" MATCHES "-DALF_DEBUG")
    set(ACCEL_DEBUG_ARG --replay-build)
  endif()
  set(ACCEL_GPU_ARG "")
  if("${FLAG_LIST}" MATCHES "-DALF_GPU")
    set(ACCEL_GPU_ARG --gpu-build)
  endif()
  if("${FLAG_LIST}" MATCHES "-DALF_LA_HIP" OR
     ("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL" AND "${FLAG_LIST}" MATCHES "-D(MPI|HDF5|STAB)"))
    # limit walkers of the backend (ticket #30), or walkers_builds in this build (#402), also with the device path off
    list(APPEND ACCEL_GPU_ARG --walkers-refused)
  endif()
  set(ACCEL_STAB_ARG "")
  if("${FLAG_LIST}" MATCHES "-DSTAB(LOG|3)")
    set(ACCEL_STAB_ARG --stab-host-qr)
  endif()
  add_test(NAME accel-startup
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/accel_startup.py ${CMAKE_CURRENT_SOURCE_DIR}/../..
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/accel-startup --mpiexec "${ACCEL_MPIEXEC}"
      ${ACCEL_DEBUG_ARG} ${ACCEL_GPU_ARG} ${ACCEL_STAB_ARG})
  set_tests_properties(accel-startup PROPERTIES PASS_REGULAR_EXPRESSION "FAILED: 0" ENVIRONMENT "OMP_NUM_THREADS=1"
    TIMEOUT 900)
  # Backend limits that hold for some builds or updates only (#421, #402). GPU=host: a second ALF executable with a
  # test-only backend, linked ahead of the archive, that declares the limits a case names. A backend that declares such
  # limits itself (GPU=intel) runs the cases of its own limits with ALF.out, on its device.
  if(NOT "${FLAG_LIST}" MATCHES "-D(TEMPERING|PARALLEL_PARAMS)" AND
     ("${FLAG_LIST}" MATCHES "-DALF_OMP_SERIAL_TARGET" OR "${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL"))
    set(LIMIT_SCOPE_ARGS --philox-build open)
    if("${FLAG_LIST}" MATCHES "-D(HDF5|STAB)")
      set(LIMIT_SCOPE_ARGS --philox-build refused)
    endif()
    if("${FLAG_LIST}" MATCHES "-D(MPI|HDF5|STAB)")
      list(APPEND LIMIT_SCOPE_ARGS --walkers-build refused)
    else()
      list(APPEND LIMIT_SCOPE_ARGS --walkers-build open)
    endif()
    if("${FLAG_LIST}" MATCHES "-DMPI")
      string(JOIN " " LIMIT_SCOPE_RANKS ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS})
      list(APPEND LIMIT_SCOPE_ARGS --mpiexec2 "${LIMIT_SCOPE_RANKS}")
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
      set(LIMIT_SCOPE_EXE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out)
      list(APPEND LIMIT_SCOPE_ARGS --backend)
    else()
      add_executable(limits-backend limits_backend.F90)
      set_target_properties(limits-backend PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/limits_mod")
      target_compile_options(limits-backend PRIVATE ${FLAG_LIST})
      target_include_directories(limits-backend PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
      target_link_libraries(limits-backend ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/main.o
        ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
      set(LIMIT_SCOPE_EXE $<TARGET_FILE:limits-backend>)
    endif()
    add_test(NAME backend-limits
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/limit_scope.py ${CMAKE_CURRENT_SOURCE_DIR}/../..
        ${LIMIT_SCOPE_EXE} ${CMAKE_CURRENT_BINARY_DIR}/backend-limits --mpiexec "${ACCEL_MPIEXEC}" ${LIMIT_SCOPE_ARGS})
    set_tests_properties(backend-limits PROPERTIES PASS_REGULAR_EXPRESSION "FAILED: 0" ENVIRONMENT "OMP_NUM_THREADS=1"
      TIMEOUT 600)
  endif()
  # coverage matrix of the seven supported models (ticket #41): the DEVICE COVERAGE box of a short run of each model against
  # coverage_matrix.txt. GPU builds with the default stabilisation (the table is for that build; STABLOG / STAB3 add the
  # host-assisted la_zgeqp3 entries of ADR 0011).
  if("${FLAG_LIST}" MATCHES "-DALF_GPU" AND NOT "${FLAG_LIST}" MATCHES "-DSTAB(LOG|3)")
    set(ACCEL_PIVOT_ARG "")
    if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|HIP|ONEMKL)")
      set(ACCEL_PIVOT_ARG --host-pivot)
    endif()
    add_test(NAME coverage-matrix
      COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/coverage_matrix.py ${CMAKE_CURRENT_SOURCE_DIR}/../..
        ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/coverage-matrix --mpiexec "${ACCEL_MPIEXEC}" ${ACCEL_PIVOT_ARG})
    set_tests_properties(coverage-matrix PROPERTIES PASS_REGULAR_EXPRESSION "FAILED: 0" ENVIRONMENT "OMP_NUM_THREADS=1"
      TIMEOUT 300)
  endif()
endif()

# The variant registry (#507): kinds, a slot list that grows, a name registered twice, the report of a missing default
add_executable(slot-kinds slot_kinds.F90)
target_compile_options(slot-kinds PRIVATE ${FLAG_LIST})
target_include_directories(slot-kinds PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(slot-kinds ${LIB_LIST})
foreach(mode all missing duplicate fixed redeclare)
  set(mode_arg ${mode})
  if(mode STREQUAL "all" OR mode STREQUAL "missing")
    set(mode_arg "")
  endif()
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME slot-kinds-${mode} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
      $<TARGET_FILE:slot-kinds> ${MPIEXEC_POSTFLAGS} ${mode_arg})
  else()
    add_test(NAME slot-kinds-${mode} COMMAND slot-kinds ${mode_arg})
  endif()
  set_tests_properties(slot-kinds-${mode} PROPERTIES FAIL_REGULAR_EXPRESSION "NOT STOPPED;slot-kinds: FAILED" TIMEOUT 60)
endforeach()
set_tests_properties(slot-kinds-all PROPERTIES PASS_REGULAR_EXPRESSION "slot-kinds: OK")
set_tests_properties(slot-kinds-missing PROPERTIES PASS_REGULAR_EXPRESSION
  "slot_direct +kinds: offload +missing default: cpu.*slot_plain +selects a method.*slot_given +kinds: vendor +missing default: cpu offload.*propagate_slice +kinds: cpu vendor +missing default: offload")
set_tests_properties(slot-kinds-redeclare PROPERTIES PASS_REGULAR_EXPRESSION
  "variant a of slot slot_twice is registered twice, differently")
set_tests_properties(slot-kinds-duplicate PROPERTIES PASS_REGULAR_EXPRESSION "variant host of slot dup_slot is registered twice")
set_tests_properties(slot-kinds-fixed PROPERTIES PASS_REGULAR_EXPRESSION
  "too many variants of slot fixed_slot: its procedure table holds 8 \\(issue #507\\)")

# The gaps of the registry of the real program in this build (#507): every slot has a CPU default and, in a GPU build, a
# generic offload default, or slot_gaps.txt lists the gap with its issue; every refusal of a backend names its issue.
if(Python3_FOUND AND NOT "${FLAG_LIST}" MATCHES "-DTEMPERING")
  set(SLOT_GAPS_MPIEXEC "")
  if("${FLAG_LIST}" MATCHES "-DMPI")
    string(JOIN " " SLOT_GAPS_MPIEXEC ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS})
  endif()
  string(JOIN " " SLOT_GAPS_FLAGS ${FLAG_LIST})
  add_test(NAME slot-gaps
    COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/slot_gaps.py ${CMAKE_CURRENT_SOURCE_DIR}/../..
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/slot-gaps "--flags=${SLOT_GAPS_FLAGS}" --mpiexec "${SLOT_GAPS_MPIEXEC}")
  set_tests_properties(slot-gaps PROPERTIES PASS_REGULAR_EXPRESSION "FAILED: 0" ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
endif()
