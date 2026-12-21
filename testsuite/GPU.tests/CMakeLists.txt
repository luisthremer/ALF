# Tests of the GPU code path (P2.4 step 1b, 1c, 1d): gpu_state_mod (device mirror, gpu_supported, env guard, walker pack/unpack),
# gpu_wrap_mod (device hopping and Op_V kernels, self-test), gpu_stab_mod (device stabilisation, self-test, phase test), gpu_measure_mod (53), gpu_tau_mod (54).
# Registered only when the build has -DALF_GPU (configure.sh GPU=host); `make all` must have run before cmake.
# One executable, one ctest per mode (see the header of 50-gpu-state.F90); each test has its own working directory
# because Ham_set and the mirror write ./info. Skipped for TEMPERING builds (Ham_set reads Temp_<n>/ there), like
# 36-Ham-smoke.
enable_testing()
if("${FLAG_LIST}" MATCHES "-DTEMPERING")
  message(STATUS "GPU tests skipped for TEMPERING builds")
else()
  if("${FLAG_LIST}" MATCHES "-DMPI")
    find_package(MPI REQUIRED COMPONENTS Fortran)
  endif()
  set(PROG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
  # object list from Prog/.deps.mk (all Prog objects, gpu_state_mod.o included, except main.o)
  file(READ "${PROG_DIR}/.deps.mk" dependencies)
  string(FIND "${dependencies}" "\n\n" objects_end)
  string(SUBSTRING "${dependencies}" 0 ${objects_end} object_list)
  string(REGEX MATCHALL "[A-Za-z0-9_./+-]+\\.o" objects "${object_list}")
  list(REMOVE_ITEM objects main.o)
  set(prog_objects)
  foreach(object ${objects})
    list(APPEND prog_objects "${PROG_DIR}/${object}")
  endforeach()
  # the module of the test switches is compiled once (parallel make: one .mod file)
  add_library(gpu_test_debug STATIC gpu_test_debug_mod.F90)
  target_compile_options(gpu_test_debug PRIVATE ${FLAG_LIST})
  target_include_directories(gpu_test_debug PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  add_executable(50-gpu-state 50-gpu-state.F90)
  target_compile_options(50-gpu-state PRIVATE ${FLAG_LIST})
  target_include_directories(50-gpu-state PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(50-gpu-state gpu_test_debug ${prog_objects} ${LIB_LIST})

  function(resident_device_test name)
    if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL)")
      set_tests_properties(${name} PROPERTIES FAIL_REGULAR_EXPRESSION "initial device=T")
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
      # Enable the live free-memory query before the runtime selects its device.
      set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT "ZES_ENABLE_SYSMAN=1" "OMP_TARGET_OFFLOAD=MANDATORY")
    endif()
  endfunction()

  add_executable(85-resident 85-resident.F90)
  target_compile_options(85-resident PRIVATE ${FLAG_LIST})
  target_include_directories(85-resident PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(85-resident gpu_test_debug ${prog_objects} ${LIB_LIST})
  set(resident_run $<TARGET_FILE:85-resident>)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    set(resident_run ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${resident_run} ${MPIEXEC_POSTFLAGS})
  endif()
  set(resident_modes overflow nofields-size negative-fields sum short)
  if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_HIP")
    list(APPEND resident_modes one two four minimum capacity setup partial flavour namespace duplicate shrink reuse pending teardown stale mixed crossed)
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
      list(APPEND resident_modes skip)
    endif()
  endif()
  foreach(mode IN LISTS resident_modes)
    if(mode MATCHES "^(one|two|four|minimum)$")
      add_test(NAME gpu-resident-${mode} COMMAND ${resident_run} ${mode})
    else()
      add_test(NAME gpu-resident-${mode} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py ${mode} ${resident_run})
    endif()
    set_tests_properties(gpu-resident-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 100)
    if(mode STREQUAL "skip")
      set_property(TEST gpu-resident-${mode} APPEND PROPERTY ENVIRONMENT "ALF_TEST_DEBUG=sync_skip='resident setup G'")
    endif()
    resident_device_test(gpu-resident-${mode})
  endforeach()

  if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_HIP")
    add_executable(86-batched-linalg 86-batched-linalg.F90)
    target_compile_options(86-batched-linalg PRIVATE ${FLAG_LIST})
    target_include_directories(86-batched-linalg PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
    target_link_libraries(86-batched-linalg ${prog_objects} ${LIB_LIST})
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME gpu-batched-linalg COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:86-batched-linalg> ${MPIEXEC_POSTFLAGS})
    else()
      add_test(NAME gpu-batched-linalg COMMAND 86-batched-linalg)
    endif()
    set_tests_properties(gpu-batched-linalg PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
    resident_device_test(gpu-batched-linalg)
  endif()

  add_executable(51-gpu-wrap 51-gpu-wrap.F90)
  target_compile_options(51-gpu-wrap PRIVATE ${FLAG_LIST})
  target_include_directories(51-gpu-wrap PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(51-gpu-wrap gpu_test_debug ${prog_objects} ${LIB_LIST})

  # seam S3 of the slot propagate_slice (ticket #20): every variant against the host variant through the slot
  add_executable(58-slot-propagate 58-slot-propagate.F90)
  target_compile_options(58-slot-propagate PRIVATE ${FLAG_LIST})
  target_include_directories(58-slot-propagate PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(58-slot-propagate gpu_test_debug ${prog_objects} ${LIB_LIST})

  # Householder QR is shared by the resident stabilisation and the tau solve.
  if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_HIP")
    function(group_stab_test program)
      add_executable(${program} ${program}.F90)
      target_compile_options(${program} PRIVATE ${FLAG_LIST})
      target_include_directories(${program} PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
      target_link_libraries(${program} gpu_test_debug ${prog_objects} ${LIB_LIST})
      set(run $<TARGET_FILE:${program}>)
      if("${FLAG_LIST}" MATCHES "-DMPI")
        set(run ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${run} ${MPIEXEC_POSTFLAGS})
      endif()
      foreach(mode IN LISTS ARGN)
        set(name gpu-${program}-${mode})
        file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${name}")
        if(mode MATCHES "^reject-")
          add_test(NAME ${name} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py ${mode} ${run})
        else()
          add_test(NAME ${name} COMMAND ${run} ${mode})
        endif()
        set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120
          WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${name}")
        resident_device_test(${name})
      endforeach()
    endfunction()
    if("${FLAG_LIST}" MATCHES "-DSTAB(LOG|1|2|3)")
      group_stab_test(89-qr-group reject-layout)
    else()
      set(qr_group_modes normal tau large reject-zero reject-nan reject-qr-size reject-bgs reject-projector)
      if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
        list(APPEND qr_group_modes reject-qr-sync)
      endif()
      group_stab_test(89-qr-group ${qr_group_modes})
      set(stab_group_modes one two four scaled-four two-lu su2-four-tau dense-two-tau single-wrap
        reject-pack reject-step reject-stale reject-tau reject-swap reject-restore
        reject-guard reject-nonfinite reject-lane reject-interval-tau reject-incomplete-tau
        reject-host reject-h2 reject-factor reject-capability)
      if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
        list(APPEND stab_group_modes reject-phase-sync check reject-check)
      endif()
      group_stab_test(89-stab-group ${stab_group_modes})
      set(tau_group_modes one two four su2-four mixed-four dense-two offset-two single-wrap every-wrap
        reject-tau-slot reject-tau-observer reject-tau-busy reject-tau-lu reject-tau-owner
        reject-tau-dropped reject-tau-swap reject-tau-imag reject-tau-schedule reject-tau-inactive reject-tau-scale)
      if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
        list(APPEND tau_group_modes reject-tau-sync reject-tau-fault reject-tau-selftest)
      endif()
      group_stab_test(90-tau-group ${tau_group_modes})
      set_property(TEST gpu-89-stab-group-two-lu gpu-89-stab-group-reject-factor APPEND PROPERTY ENVIRONMENT
        "ALF_TEST_ACCEL=allow_experimental=.true.,cgr_phase=lu")
      set_property(TEST gpu-89-qr-group-reject-bgs APPEND PROPERTY ENVIRONMENT
        "ALF_TEST_ACCEL=allow_experimental=.true.,gpu_stab_bgs=.true.")
      if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
        set_property(TEST gpu-90-tau-group-reject-tau-selftest APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=gpu_selftest='4'")
        set_property(TEST gpu-90-tau-group-reject-tau-fault APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=gpu_fault_tau='prop'")
        set_property(TEST gpu-90-tau-group-reject-tau-sync APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=sync_skip='resident tau precision'")
        set_property(TEST gpu-89-stab-group-check gpu-89-stab-group-reject-check APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=cgr_phase_check=.true.")
        set_property(TEST gpu-89-stab-group-reject-phase-sync APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=sync_skip='resident stabilisation phases'")
        set_property(TEST gpu-89-qr-group-reject-qr-sync APPEND PROPERTY ENVIRONMENT
          "ALF_TEST_DEBUG=sync_skip='resident QR pivot order'")
      endif()
    endif()
  endif()

  # seam S3 of the slot stab_scheme (ticket #25): the device variant of householder_qr against the host variant
  add_executable(63-slot-stab 63-slot-stab.F90)
  target_compile_options(63-slot-stab PRIVATE ${FLAG_LIST})
  target_include_directories(63-slot-stab PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(63-slot-stab gpu_test_debug ${prog_objects} ${LIB_LIST})

  add_executable(52-gpu-stab 52-gpu-stab.F90)
  target_compile_options(52-gpu-stab PRIVATE ${FLAG_LIST})
  target_include_directories(52-gpu-stab PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(52-gpu-stab gpu_test_debug ${prog_objects} ${LIB_LIST})

  add_executable(53-gpu-obs 53-gpu-obs.F90)
  target_compile_options(53-gpu-obs PRIVATE ${FLAG_LIST})
  target_include_directories(53-gpu-obs PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(53-gpu-obs gpu_test_debug ${prog_objects} ${LIB_LIST})

  add_executable(54-gpu-tau 54-gpu-tau.F90)
  target_compile_options(54-gpu-tau PRIVATE ${FLAG_LIST})
  target_include_directories(54-gpu-tau PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(54-gpu-tau gpu_test_debug ${prog_objects} ${LIB_LIST})

  # 57: Fourier transform of the tau-resolved observables (gpu_ft_latt, hook of Print_bin_Latt) against the host transform
  add_executable(57-gpu-ft 57-gpu-ft.F90)
  target_compile_options(57-gpu-ft PRIVATE ${FLAG_LIST})
  target_include_directories(57-gpu-ft PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(57-gpu-ft ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME gpu-ft COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:57-gpu-ft> ${MPIEXEC_POSTFLAGS})
  else()
    add_test(NAME gpu-ft COMMAND 57-gpu-ft)
  endif()

  # Debug switches (ticket #17) live in the debug namelist, which only a debug build reads; the switches of the acceleration file
  # (ticket #18) in the acceleration file. The tests below name them as the old environment variables; the macro turns them into
  # ALF_TEST_DEBUG and ALF_TEST_ACCEL (gpu_test_debug_mod.F90: key=value,key=value) and sets skip_test for a test that needs a debug
  # build when this is none. An item "RAW:NAME=value" stays an environment variable (the test of the refusal of the old names).
  set(alf_debug_build FALSE)
  if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
    set(alf_debug_build TRUE)
  endif()
  macro(gpu_test_env_convert)
    set(skip_test FALSE)
    set(plain_env)
    set(debug_env)
    set(accel_env)
    foreach(item IN LISTS env)
      if(item MATCHES "^ALF_GPU_(SELFTEST|FAULT|FAULT_STAB|FAULT_TAU|NOUPDATE|NOOBS|VXB_DBG|UPROF)=(.*)$")
        string(TOLOWER "${CMAKE_MATCH_1}" debug_key)
        list(APPEND debug_env "gpu_${debug_key}=${CMAKE_MATCH_2}")
      elseif(item STREQUAL "ALF_GPU_CGR_LU=2")
        list(APPEND debug_env "cgr_phase_check=.true.")
      elseif(item MATCHES "^ALF_GPU_(TL|TR|VB|VXB_M|VXB_NT|VXB_NAT)=(.*)$")
        string(TOLOWER "${CMAKE_MATCH_1}" accel_key)
        list(APPEND accel_env "gpu_${accel_key}=${CMAKE_MATCH_2}" "allow_experimental=.true.")
      elseif(item STREQUAL "ALF_GPU_STAB_BGS=1")
        list(APPEND accel_env "gpu_stab_bgs=.true." "allow_experimental=.true.")
      elseif(item STREQUAL "ALF_GPU_STAB_BGS_CGR=1")
        list(APPEND accel_env "gpu_stab_bgs_cgr=.true." "allow_experimental=.true.")
      elseif(item MATCHES "^ALF_GPU_STAB_BGS_NB=(.*)$")
        list(APPEND accel_env "gpu_stab_bgs_nb=${CMAKE_MATCH_1}" "allow_experimental=.true.")
      elseif(item STREQUAL "ALF_GPU_HOPD=1")
        list(APPEND accel_env "gpu_hopd=.true." "allow_experimental=.true.")
      elseif(item STREQUAL "ALF_GPU_MEAS_SYMM_FACT=1")
        list(APPEND accel_env "gpu_meas_symm_fact=.true.")
      elseif(item STREQUAL "ALF_GPU_VXB=0")
        list(APPEND accel_env "gpu_vxb=.false." "allow_experimental=.true.")
      elseif(item STREQUAL "ALF_GPU_DISABLE=1")
        list(APPEND accel_env "gpu_disable=.true.")
      elseif(item MATCHES "^ALF_(GPU_)?CGR_LU=([01])$")
        if("${CMAKE_MATCH_2}" STREQUAL "1")
          list(APPEND accel_env "cgr_phase=lu" "allow_experimental=.true.")
        else()
          list(APPEND accel_env "cgr_phase=tracked")
        endif()
      elseif(item STREQUAL "ALF_HIP_QR=0")
        list(APPEND accel_env "hip_qr=.false.")
      elseif(item STREQUAL "ALF_GPU_DEBUG=1")
        # (no gate any more: the debug switches skip the test themselves in a build that is none)
      elseif(item MATCHES "^RAW:(.*)$")
        list(APPEND plain_env "${CMAKE_MATCH_1}")
      else()
        list(APPEND plain_env "${item}")
      endif()
    endforeach()
    if(accel_env)
      list(REMOVE_DUPLICATES accel_env)
      string(REPLACE ";" "," accel_env_text "${accel_env}")
      list(APPEND plain_env "ALF_TEST_ACCEL=${accel_env_text}")
    endif()
    if(debug_env)
      string(REPLACE ";" "," debug_env_text "${debug_env}")
      list(APPEND plain_env "ALF_TEST_DEBUG=${debug_env_text}")
      if(NOT alf_debug_build)
        set(skip_test TRUE)
      endif()
    endif()
    set(env "${plain_env}")
  endmacro()

  # gpu_state_test(<name> <env list as NAME=value;...> <regex or "" > <mode and arguments...>)
  function(gpu_state_test name env regex)
    gpu_test_env_convert()
    if(skip_test)
      return()
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:50-gpu-state> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 50-gpu-state ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set(test_env "OMP_NUM_THREADS=1")
    if(NOT "${env}" STREQUAL "")
      list(APPEND test_env ${env})
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 300)
    if(NOT "${regex}" STREQUAL "")
      set_tests_properties(${name} PROPERTIES PASS_REGULAR_EXPRESSION "${regex}")
    endif()
  endfunction()

  # A: table self-test (flat tables against Hop_mod_* and Op_*) on Hubbard 4x4, checkerboard and dense hopping
  gpu_state_test(gpu-state-tables "ALF_GPU_SELFTEST=1" "GPU self-test PASSED" tables)
  gpu_state_test(gpu-state-tables-dense "ALF_GPU_SELFTEST=1" "GPU self-test PASSED" tables dense)
  # fault controls: a perturbed or NaN table must make the self-test fail
  foreach(fault fault fault_v nan nan_v)
    gpu_state_test(gpu-state-fault-${fault} "ALF_GPU_SELFTEST=${fault}" "GPU self-test FAILED" tables)
  endforeach()
  # B: bitwise round trip walker -> mirror -> walker (GR, udvst, udvl, udvr; D or L as the build has it)
  gpu_state_test(gpu-state-roundtrip "" "" roundtrip)
  # B2: the same with the projector layout (N_part columns, no V): put followed by get must keep shapes and data (#222, #165)
  gpu_state_test(gpu-state-roundtrip-proj "" "" roundtrip_proj)
  # C: refusals, one per runtime-detectable unsupported option
  gpu_state_test(gpu-state-refusals "" "" refusals)
  # D: gpu_disable, refusal of the old environment variables
  gpu_state_test(gpu-state-disable "ALF_GPU_DISABLE=1" "" inactive "disabled by gpu_disable = .true.")
  gpu_state_test(gpu-state-selftest-inactive "ALF_GPU_DISABLE=1;ALF_GPU_SELFTEST=1"
    "ALF_GPU_SELFTEST is set but the GPU path is inactive" plain)
  # a switch that moved into the acceleration file or the debug namelist stops the run in every build as an environment variable
  # (accel_startup.py, cases env-*)
  gpu_state_test(gpu-state-env-refused "RAW:ALF_GPU_TL=8" "ALF_GPU_TL moved to the acceleration file: set gpu_tl there" plain)
  # an experimental setting needs allow_experimental
  gpu_state_test(gpu-state-experimental "ALF_TEST_ACCEL=gpu_tl=8" "gpu_tl is experimental; set allow_experimental" plain)
  if(NOT alf_debug_build AND "${FLAG_LIST}" MATCHES "-DALF_REPLAY_BUILD")
    # a REPLAY build (the machine gate's device builds, #90) reads the debug namelist for replay only: any other key stops
    gpu_state_test(gpu-state-debug-in-production "ALF_TEST_DEBUG=gpu_fault=upd"
      "gpu_fault is a debug setting: this REPLAY build reads only replay from the debug namelist" plain)
  elseif(NOT alf_debug_build)
    gpu_state_test(gpu-state-debug-in-production "ALF_TEST_DEBUG=gpu_fault=upd" "this is not a debug build" plain)
  endif()
  gpu_state_test(gpu-state-fault-value "ALF_GPU_DEBUG=1;ALF_GPU_FAULT=bogus" "GPU fault value invalid: ALF_GPU_FAULT=bogus" plain)
  # the CGR phase source is the slot cgr_phase of the acceleration file; the old variable is refused, an unknown value is not a variant
  gpu_state_test(gpu-state-cgr-lu-refused "RAW:ALF_GPU_CGR_LU=0" "ALF_GPU_CGR_LU moved to the acceleration file: set cgr_phase there" plain)
  gpu_state_test(gpu-state-cgr-lu-value "ALF_TEST_ACCEL=cgr_phase=3" "cgr_phase = \"3\" is not a variant" plain)

  # F: device wrap kernels (gpu_wrap_mod self-test run by Setup_gpu with ALF_GPU_SELFTEST=2), 51-gpu-wrap
  function(gpu_wrap_test name env regex)
    gpu_test_env_convert()
    if(skip_test)
      return()
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:51-gpu-wrap> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 51-gpu-wrap ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 600
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  gpu_wrap_test(gpu-wrap-selftest "ALF_GPU_SELFTEST=2" "GPU wrap self-test PASSED" selftest)
  gpu_wrap_test(gpu-wrap-selftest-dense "ALF_GPU_SELFTEST=2" "GPU wrap self-test PASSED" selftest dense)
  # the opt-in dense hopping product Hd (ALF_GPU_HOPD=1, KNOWN_ISSUES G2) stays tested
  gpu_wrap_test(gpu-wrap-selftest-hopd "ALF_GPU_SELFTEST=2;ALF_GPU_HOPD=1" "GPU wrap self-test PASSED" selftest)
  # fault controls: a perturbed or NaN device copy must make the wrap self-test fail. (ALF_GPU_FAULT=hopc needs complex
  # hopping elements and =order a non-palindromic element order; the Hubbard checkerboard has neither.)
  foreach(fault hop vexp nan)
    gpu_wrap_test(gpu-wrap-fault-${fault} "ALF_GPU_SELFTEST=2;ALF_GPU_FAULT=${fault}" "GPU self-test FAILED" selftest)
  endforeach()

  # S3 of the slot propagate_slice, 58-slot-propagate (same runner as the wrap tests)
  function(slot_propagate_test name env regex)
    gpu_test_env_convert()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:58-slot-propagate> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 58-slot-propagate ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 300
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  slot_propagate_test(slot-propagate "" "slot-propagate test passed: checkerboard" checkerboard)
  slot_propagate_test(slot-propagate-dense "" "slot-propagate test passed: dense" dense)
  slot_propagate_test(slot-propagate-refuse "ALF_TEST_ACCEL=propagate_slice=host" "propagate_slice = host needs the GPU path off" refuse)

  if(NOT "${FLAG_LIST}" MATCHES "-D(ALF_LA_HIP|STAB[12])")
    foreach(mode group group-su2 group-four group-dense group-dense-su2-four)
      slot_propagate_test(slot-propagate-${mode} "" "" ${mode})
      resident_device_test(slot-propagate-${mode})
    endforeach()
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
      foreach(mode crossed crossed-u crossed-gap)
        set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/slot-propagate-${mode}")
        file(MAKE_DIRECTORY "${run_dir}")
        add_test(NAME slot-propagate-${mode} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py
          ${mode} $<TARGET_FILE:58-slot-propagate> WORKING_DIRECTORY "${run_dir}")
        set_tests_properties(slot-propagate-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 100)
        resident_device_test(slot-propagate-${mode})
      endforeach()
    endif()
  endif()

  # S3 of the slot local_update, device variants (ticket luisthremer/ALF#23): standard / delayed / submatrix against standard_host
  add_executable(62-slot-local-update-device 62-slot-local-update-device.F90)
  target_compile_options(62-slot-local-update-device PRIVATE ${FLAG_LIST})
  target_include_directories(62-slot-local-update-device PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(62-slot-local-update-device gpu_test_debug ${prog_objects} ${LIB_LIST})
  function(slot_local_device_test name env regex)
    gpu_test_env_convert()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:62-slot-local-update-device> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 62-slot-local-update-device ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 300
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  foreach(dir up down)
    slot_local_device_test(slot-local-device-standard-${dir} "" "slot-local-update-device test passed: standard ${dir}" ${dir})
    slot_local_device_test(slot-local-device-delayed-${dir} "ALF_TEST_ACCEL=Sequential_scheme=delayed,N_delay=4"
      "slot-local-update-device test passed: delayed ${dir}" ${dir})
    slot_local_device_test(slot-local-device-submatrix-${dir} "ALF_TEST_ACCEL=Sequential_scheme=submatrix,N_delay=4"
      "slot-local-update-device test passed: submatrix ${dir}" ${dir})
    if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
      # SYCL unfused block path (sycl_blkfuse=0): the host must wait for the async D2H copy of G0(B,B) (issue #224)
      slot_local_device_test(slot-local-device-submatrix-blkfuse0-${dir}
        "ALF_TEST_ACCEL=Sequential_scheme=submatrix,N_delay=4,sycl_asyncblk=.true.,sycl_blkfuse=0"
        "slot-local-update-device test passed: submatrix ${dir}" ${dir})
    endif()
  endforeach()

  if(NOT "${FLAG_LIST}" MATCHES "-D(ALF_LA_HIP|STAB[12])")
    slot_local_device_test(slot-local-device-group-inactive "ALF_TEST_ACCEL=gpu_disable=.true." "" group-inactive)
    foreach(mode group group-su2 group-four group-four-su2)
      slot_local_device_test(slot-local-device-${mode} "" "" ${mode})
      resident_device_test(slot-local-device-${mode})
    endforeach()
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
      if("${FLAG_LIST}" MATCHES "-D(ALF_DEBUG|ALF_REPLAY_BUILD)")
        foreach(flavour "" "-su2")
          set(name slot-local-device-replay${flavour})
          add_test(NAME ${name} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_replay.py
              $<TARGET_FILE:62-slot-local-update-device> ${flavour})
          set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
          resident_device_test(${name})
        endforeach()
      endif()
      set(local_negative_modes group-owner group-pending group-proposal group-draw group-order group-unfinished group-action group-continuous group-delayed)
      if(alf_debug_build)
        list(APPEND local_negative_modes group-skip)
      endif()
      foreach(mode IN LISTS local_negative_modes)
        set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/slot-local-device-${mode}")
        file(MAKE_DIRECTORY "${run_dir}")
        add_test(NAME slot-local-device-${mode} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py
          ${mode} $<TARGET_FILE:62-slot-local-update-device> WORKING_DIRECTORY "${run_dir}")
        set_tests_properties(slot-local-device-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 100)
        resident_device_test(slot-local-device-${mode})
      endforeach()
      if(alf_debug_build)
        set_property(TEST slot-local-device-group-skip APPEND PROPERTY ENVIRONMENT "ALF_TEST_DEBUG=sync_skip='resident local decisions'")
      endif()
      set_property(TEST slot-local-device-group-delayed APPEND PROPERTY ENVIRONMENT "ALF_TEST_ACCEL=Sequential_scheme=delayed")
    endif()
  endif()

  # gpu_supported keeps the device path inactive on STAB1/STAB2. The workspace tests require it.
  set(alf_legacy_stab FALSE)
  if("${FLAG_LIST}" MATCHES "-DSTAB[12]")
    set(alf_legacy_stab TRUE)
  endif()
  if(NOT alf_legacy_stab)
    slot_local_device_test(slot-local-device-wrong-owner "" "wrong local update owner" wrong-owner)
    slot_local_device_test(slot-local-device-stale "" "wrong local update owner" stale)
    slot_local_device_test(slot-local-device-nested-save "" "nested device rollback" nested-save)
    set_tests_properties(slot-local-device-wrong-owner slot-local-device-stale slot-local-device-nested-save
      PROPERTIES FAIL_REGULAR_EXPRESSION "NOT STOPPED")
    foreach(scheme delayed submatrix)
      slot_local_device_test(slot-local-device-${scheme}-pending-fetch "ALF_TEST_ACCEL=Sequential_scheme=${scheme},N_delay=4"
        "G mirror: pending updates" pending-fetch)
      slot_local_device_test(slot-local-device-${scheme}-pending-store "ALF_TEST_ACCEL=Sequential_scheme=${scheme},N_delay=4"
        "gpu_walker_store: pending low-rank update" pending-store)
      set_tests_properties(slot-local-device-${scheme}-pending-fetch slot-local-device-${scheme}-pending-store
        PROPERTIES FAIL_REGULAR_EXPRESSION "NOT STOPPED")
    endforeach()
  endif()

  # 67: the vertex-block gate refuses sequential MALA by itself (ticket #51, KNOWN_ISSUES T39-1)
  add_executable(67-vxb-mala-gate 67-vxb-mala-gate.F90)
  target_compile_options(67-vxb-mala-gate PRIVATE ${FLAG_LIST})
  target_include_directories(67-vxb-mala-gate PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(67-vxb-mala-gate gpu_test_debug ${prog_objects} ${LIB_LIST})
  function(vxb_gate_test mode)
    set(env "ALF_TEST_ACCEL=Sequential_scheme=auto,N_delay=0")     # the vertex blocks need the automatic standard path
    gpu_test_env_convert()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/vxb-gate-${mode}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME vxb-gate-${mode} COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:67-vxb-mala-gate> ${MPIEXEC_POSTFLAGS} ${mode} WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME vxb-gate-${mode} COMMAND 67-vxb-mala-gate ${mode} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(vxb-gate-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 120
      PASS_REGULAR_EXPRESSION "vxb-mala-gate OK: ${mode}")
  endfunction()
  vxb_gate_test(plain)
  vxb_gate_test(mala)
  vxb_gate_test(draws)

  # S3 of the slots langevin_forces and walker_sync (ticket luisthremer/ALF#29): device variant against the host variant
  add_executable(66-slot-forces 66-slot-forces.F90)
  target_compile_options(66-slot-forces PRIVATE ${FLAG_LIST})
  target_include_directories(66-slot-forces PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(66-slot-forces gpu_test_debug ${prog_objects} ${LIB_LIST})
  function(slot_forces_test name env regex)
    gpu_test_env_convert()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:66-slot-forces> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 66-slot-forces ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 300
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  slot_forces_test(slot-forces "" "slot-forces test passed: compare" compare)
  slot_forces_test(slot-forces-refuse "ALF_TEST_ACCEL=langevin_forces=host" "langevin_forces = host needs the GPU path off" refuse)
  slot_forces_test(slot-sync-refuse "ALF_TEST_ACCEL=walker_sync=host" "walker_sync = host needs the GPU path off" refuse)

  # S3 of the slot stab_scheme, 63-slot-stab (ticket #25): one run directory per mode
  function(slot_stab_test name env regex)
    gpu_test_env_convert()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:63-slot-stab> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 63-slot-stab ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 300
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  if(NOT alf_legacy_stab)
    if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|HIP|ONEMKL)")
      slot_stab_test(slot-stab-fetch "" "slot-stab test passed: fetch" fetch)
    endif()
    slot_stab_test(slot-stab-host-layout "" "slot-stab test passed: host-layout" host-layout)
    slot_stab_test(slot-stab-host-sweep "" "slot-stab test passed: host-sweep" host-sweep)
    slot_stab_test(slot-stab-nested-sweep "" "Unbalanced host sweep" nested-sweep)
    slot_stab_test(slot-stab-parked "" "Inactive device stabilisation workspace" parked-stab)
    slot_stab_test(slot-stab-switch "" "slot-stab test passed: switch" switch)
    slot_stab_test(slot-stab-crossed "" "G mirror: wrong saved slot" crossed)
  endif()
  slot_stab_test(slot-stab-su2 "" "slot-stab test passed: su2" su2)
  slot_stab_test(slot-stab-mz "" "slot-stab test passed: mz" mz)
  slot_stab_test(slot-stab-disabled "ALF_GPU_DISABLE=1" "slot-stab test passed: disabled" disabled)
  slot_stab_test(slot-stab-nwrap "" "UDV stack lives on the device" nwrap)

  # owner of the device memory (ticket luisthremer/ALF#21): counters, round trip of an owner array (KNOWN_ISSUES G14), sync_skip
  add_executable(59-device-memory 59-device-memory.F90)
  target_compile_options(59-device-memory PRIVATE ${FLAG_LIST})
  target_include_directories(59-device-memory PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(59-device-memory ${LIB_LIST})
  add_test(NAME device-memory-unit COMMAND 59-device-memory)
  set_tests_properties(device-memory-unit PROPERTIES PASS_REGULAR_EXPRESSION "device-memory test PASSED" TIMEOUT 120)

  function(g_mirror_reject mode reason)
    add_test(NAME device-memory-${mode} COMMAND 59-device-memory ${mode})
    set_tests_properties(device-memory-${mode} PROPERTIES TIMEOUT 120
      PASS_REGULAR_EXPRESSION "G mirror: ${reason}" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  endfunction()
  g_mirror_reject(map-twice "already mapped")
  g_mirror_reject(bad-layout "invalid host layout")
  g_mirror_reject(bad-flavour "invalid flavour")
  g_mirror_reject(wrong-host "different host array")
  g_mirror_reject(unmap "still acquired")
  g_mirror_reject(early-download "incomplete device work")
  g_mirror_reject(early-release "incomplete device work")
  g_mirror_reject(rebind "still acquired")
  g_mirror_reject(pending "pending updates")
  g_mirror_reject(pending-fetch "pending updates")
  g_mirror_reject(stale-host "stale host")
  g_mirror_reject(discard "device-only result")
  g_mirror_reject(stale-device "stale device")
  g_mirror_reject(wrong-owner "wrong walker")
  g_mirror_reject(stale-mirror "stale device")
  g_mirror_reject(old-context "inactive context")
  g_mirror_reject(busy "still acquired")
  g_mirror_reject(parked "inactive context")
  g_mirror_reject(busy-load "still acquired")
  g_mirror_reject(new-stale "stale device")
  g_mirror_reject(wrong-slot "wrong saved slot")
  g_mirror_reject(stale-load "still acquired")
  g_mirror_reject(parked-host "stale host")
  g_mirror_reject(unmap-parked "parked reservation")
  g_mirror_reject(copied-ticket "consumed reservation")
  g_mirror_reject(copied-retire "consumed reservation")
  if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
    g_mirror_reject(skip-upload "skipped G upload")
    g_mirror_reject(skip-download "skipped G download")
    g_mirror_reject(skip-fetch "skipped G download")
  endif()

  # G: device stabilisation (gpu_stab_mod self-test run by the test executable with ALF_GPU_SELFTEST=3), 52-gpu-stab
  function(gpu_stab_test name env regex)
    gpu_test_env_convert()
    if(skip_test)
      return()
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:52-gpu-stab> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 52-gpu-stab ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 900
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  gpu_stab_test(gpu-stab-selftest "ALF_GPU_SELFTEST=3" "GPU stab self-test PASSED" selftest)
  gpu_stab_test(gpu-stab-selftest-nwrap7 "ALF_GPU_SELFTEST=3" "GPU stab self-test PASSED" selftest 7)
  gpu_stab_test(gpu-stab-selftest-su2 "ALF_GPU_SELFTEST=3" "GPU stab self-test PASSED" selftest-su2)
  # host oracle by LU (cgr_phase = lu, ALF_CGR_LU=1 here): independent of the det(U) that dl_state copies from the device
  gpu_stab_test(gpu-stab-selftest-su2-lu "ALF_GPU_SELFTEST=3;ALF_CGR_LU=1" "GPU stab self-test PASSED" selftest-su2)
  gpu_stab_test(gpu-stab-selftest-lu "ALF_GPU_SELFTEST=3;ALF_CGR_LU=1" "GPU stab self-test PASSED" selftest)
  # fault controls: a wrong pivot permutation, a flipped CGR phase, a NaN scale or a flipped tracked det(U) phase must make the
  # self-test fail (the self-test runs in check mode: tracked phase used and compared with the LU phase, whatever the default is)
  foreach(fault perm phase nan det)
    gpu_stab_test(gpu-stab-fault-${fault} "ALF_GPU_SELFTEST=3;ALF_GPU_FAULT_STAB=${fault}" "GPU self-test FAILED" selftest)
  endforeach()
  # an unknown fault value and a non-integer Nwrap end the run (#170, #171)
  gpu_stab_test(gpu-stab-fault-value "ALF_GPU_SELFTEST=3;ALF_GPU_FAULT_STAB=typo" "GPU fault value invalid: ALF_GPU_FAULT_STAB=typo" selftest)
  gpu_stab_test(gpu-stab-nwrap-bad "ALF_GPU_SELFTEST=3" "Nwrap is not an integer: x" selftest x)
  # projector (Projector = .T.): decompose of the Ndim x N_part states and CGRP on the device against the host; wrong pivot sign and
  # flipped CGRP phase must fail
  gpu_stab_test(gpu-stab-selftest-proj "ALF_GPU_SELFTEST=3" "GPU stab self-test PASSED" selftest-proj)
  gpu_stab_test(gpu-stab-selftest-proj-nwrap7 "ALF_GPU_SELFTEST=3" "GPU stab self-test PASSED" selftest-proj 7)
  foreach(fault perm phase)
    gpu_stab_test(gpu-stab-fault-proj-${fault} "ALF_GPU_SELFTEST=3;ALF_GPU_FAULT_STAB=${fault}" "GPU self-test FAILED" selftest-proj)
  endforeach()
  # determinant phase of the LU factors at large N (raw product underflows), selection bitwise vs LU_PHASE_SAFE
  gpu_stab_test(gpu-stab-phase "" "gpu-stab test passed: phase" phase)
  # tracked det(U) (speedup S1): the reflector formula against the LU phase (N = 4 .. 1000), unitary, tau = 0, complex last reflector,
  # negative controls; n = 3200 (raw product underflows); an untracked slot stops CGR in the modes that use the tracked phase.
  # Every test names its mode (ALF_GPU_CGR_LU), so the results do not depend on the default of the build.
  gpu_stab_test(gpu-stab-refdet "" "gpu-stab test passed: refdet" refdet)
  gpu_stab_test(gpu-stab-refdet-3200 "" "gpu-stab test passed: refdet3200" refdet3200)
  # experimental decompose gpu_stab_bgs (BCGS2 + CholeskyQR2, Householder retry; default and LOG-free layouts only): the phase
  # convention against the Householder path on one state (panel widths 4 and 5 of N = 16: several panels, a short last one), and the
  # self-test (decompose chains, CGR, tracked det(U) against the LU phase) with the variant on
  if(NOT "${FLAG_LIST}" MATCHES "-DSTABLOG|-DSTAB3")
    gpu_stab_test(gpu-stab-bgs-nb4 "ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=4" "gpu-stab test passed: bgs" bgs)
    gpu_stab_test(gpu-stab-bgs-nb5 "ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "gpu-stab test passed: bgs" bgs)
    gpu_stab_test(gpu-stab-bgs-nb128 "ALF_GPU_STAB_BGS=1" "gpu-stab test passed: bgs" bgs)
    gpu_stab_test(gpu-stab-selftest-bgs "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "GPU stab self-test PASSED" selftest)
    gpu_stab_test(gpu-stab-selftest-su2-bgs "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "GPU stab self-test PASSED" selftest-su2)
    gpu_stab_test(gpu-stab-selftest-su2-lu-bgs "ALF_GPU_SELFTEST=3;ALF_CGR_LU=1;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "GPU stab self-test PASSED" selftest-su2)
    gpu_stab_test(gpu-stab-selftest-bgs-nwrap7 "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=4" "GPU stab self-test PASSED" selftest 7)
    foreach(fault perm det)
      gpu_stab_test(gpu-stab-fault-${fault}-bgs "ALF_GPU_SELFTEST=3;ALF_GPU_FAULT_STAB=${fault};ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "GPU self-test FAILED" selftest)
    endforeach()
    # gpu_stab_bgs_cgr (QR of the CGR matrix T by BCGS2, Q applied by ZGEMM): the self-test compares the device CGR (G and phase,
    # NVAR 1 and 2) with the host CGR; alone and together with gpu_stab_bgs; negative controls on the CGR path
    gpu_stab_test(gpu-stab-selftest-bgs-cgr "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS_CGR=1;ALF_GPU_STAB_BGS_NB=5" "GPU stab self-test PASSED" selftest)
    gpu_stab_test(gpu-stab-selftest-su2-bgs-cgr "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS_CGR=1;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=5" "GPU stab self-test PASSED" selftest-su2)
    gpu_stab_test(gpu-stab-selftest-su2-lu-bgs-cgr "ALF_GPU_SELFTEST=3;ALF_CGR_LU=1;ALF_GPU_STAB_BGS_CGR=1;ALF_GPU_STAB_BGS_NB=4" "GPU stab self-test PASSED" selftest-su2)
    gpu_stab_test(gpu-stab-selftest-bgs-cgr-nwrap7 "ALF_GPU_SELFTEST=3;ALF_GPU_STAB_BGS_CGR=1;ALF_GPU_STAB_BGS=1;ALF_GPU_STAB_BGS_NB=4" "GPU stab self-test PASSED" selftest 7)
    foreach(fault perm phase det)
      gpu_stab_test(gpu-stab-fault-${fault}-bgs-cgr "ALF_GPU_SELFTEST=3;ALF_GPU_FAULT_STAB=${fault};ALF_GPU_STAB_BGS_CGR=1;ALF_GPU_STAB_BGS_NB=5" "GPU self-test FAILED" selftest)
    endforeach()
  endif()
  gpu_stab_test(gpu-stab-untracked-tracked "ALF_GPU_DEBUG=1;ALF_GPU_CGR_LU=0" "untracked U in CGR" untracked)
  gpu_stab_test(gpu-stab-untracked-check "ALF_GPU_DEBUG=1;ALF_GPU_CGR_LU=2" "untracked U in CGR" untracked)
  gpu_stab_test(gpu-stab-untracked-lu "ALF_GPU_DEBUG=1;ALF_GPU_CGR_LU=1" "gpu-stab test passed: untracked" untracked)

  # H: slot measure, device variant (gpu_measure_mod) against the host variant, 53-gpu-obs (seam S3): random G through both,
  # every observable to 1e-12; Hubbard cases and one case per further opted-in model
  function(gpu_obs_test name env regex)
    gpu_test_env_convert()
    if(skip_test)
      return()
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:53-gpu-obs> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 53-gpu-obs ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 900
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  if(NOT "${FLAG_LIST}" MATCHES "-D(ALF_LA_HIP|STAB[12])")
    foreach(mode groupeq groupeq-fixed groupeq-four groupeq-su2 groupeq-local groupeq-plain groupeq-dense
                 grouptau grouptau-four grouptau-fixed grouptau-plain grouptau-dense grouptau-local grouptau-su2
                 grouptau-with-eq grouptau-recon grouptau-conj)
      gpu_obs_test(gpu-obs-${mode} "" "" ${mode})
      resident_device_test(gpu-obs-${mode})
    endforeach()
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
      set(obs_negative_modes groupeq-cross groupeq-flush groupeq-dest groupeq-unflushed groupeq-layout groupeq-dims groupeq-live
                             grouptau-nt grouptau-cross grouptau-dest grouptau-clock grouptau-origin)
      if(alf_debug_build)
        list(APPEND obs_negative_modes groupeq-skip groupeq-bin)
      endif()
      foreach(mode IN LISTS obs_negative_modes)
        set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/gpu-obs-${mode}")
        file(MAKE_DIRECTORY "${run_dir}")
        add_test(NAME gpu-obs-${mode} COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py
          ${mode} $<TARGET_FILE:53-gpu-obs> WORKING_DIRECTORY "${run_dir}")
        set_tests_properties(gpu-obs-${mode} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 100)
        resident_device_test(gpu-obs-${mode})
      endforeach()
      if(alf_debug_build)
        set_property(TEST gpu-obs-groupeq-skip APPEND PROPERTY ENVIRONMENT "ALF_TEST_DEBUG=sync_skip='resident scalar measurements'")
      endif()
    endif()
  endif()
  if(alf_debug_build AND NOT "${FLAG_LIST}" MATCHES "-DSTAB[12]")
    foreach(fault owntau owndiag)
      gpu_obs_test(gpu-obs-${fault} "ALF_TEST_DEBUG=gpu_fault=${fault}" "" own-tau ${fault})
    endforeach()
  endif()
  foreach(obs_case sq1 sq1s sq2 sq2s sq2h bil1 bil2 kondo kondo4 kondo6 kondo8 tv lrc sp spnan spgarb kondoheap spheap sq2hheap pv pvneg pvnr pvf z2)
    gpu_obs_test(gpu-obs-${obs_case} "" "gpu-obs test passed: eq ${obs_case}" eq ${obs_case})
  endforeach()
  # gpu_meas_symm_fact (ticket #57): the Symm half step of the device measurement by the group kernels; every case with Symm
  # against the host variant with the setting on, and the coverage row of the Symm step (on: group kernels; off: dense products;
  # Symm = .F.: no row). z2 is left out: Z2_Matter does not read Symm from VAR_Model_Generic, so it measures with Symm = .F.
  foreach(obs_case sq1s sq2s sq2h bil2 kondo tv lrc sp pv pvneg)
    gpu_obs_test(gpu-obs-msf-${obs_case} "ALF_GPU_MEAS_SYMM_FACT=1" "gpu-obs test passed: eq ${obs_case}" eq ${obs_case} fact)
  endforeach()
  gpu_obs_test(gpu-obs-msf-off-sq2s "" "gpu-obs test passed: eq sq2s" eq sq2s dense)
  gpu_obs_test(gpu-obs-msf-nosymm-sq2 "ALF_GPU_MEAS_SYMM_FACT=1" "gpu-obs test passed: eq sq2" eq sq2 none)
  # rules of the device plan: a helper call the device variant cannot run must go to the host variant with a reason
  foreach(obs_rule wcorr-tau weights-parity weights-gsign)
    gpu_obs_test(gpu-obs-plan-${obs_rule} "" "gpu-obs test passed: plan ${obs_rule}" plan ${obs_rule})
  endforeach()
  # coverage: every model of Prog/Hamiltonians.list (and Hamiltonians.list.d) with its built-in defaults must measure equal
  # time and time displaced on the device (cover mode of 53-gpu-obs); a newly registered model is checked automatically
  file(STRINGS "${PROG_DIR}/Hamiltonians.list" obs_ham_lines)
  file(GLOB obs_ham_list_d "${PROG_DIR}/Hamiltonians.list.d/*")
  foreach(list_file ${obs_ham_list_d})
    file(STRINGS "${list_file}" more_lines)
    list(APPEND obs_ham_lines ${more_lines})
  endforeach()
  foreach(line ${obs_ham_lines})
    string(STRIP "${line}" line)
    if(line AND NOT line MATCHES "^#")
      string(REGEX MATCH "^[^ \t]+" obs_ham "${line}")
      gpu_obs_test(gpu-obs-cover-${obs_ham} "" "gpu-obs test passed: cover ${obs_ham}" cover ${obs_ham})
    endif()
  endforeach()
  # coverage of the parameter sets beyond the defaults that the parameter checks accept (#44): N_SUN and N_FL of the dimer
  # and cotunneling formulas (<model>:<N_SUN>:<N_FL>). Spin_Peierls accepts only N_SUN 2, N_FL 1 (T44-3): no set beyond the defaults
  foreach(obs_set Kondo:4:1 Kondo:6:1 Kondo:8:1)
    string(REPLACE ":" ";" obs_set_l "${obs_set}")
    list(GET obs_set_l 0 obs_ham)
    list(GET obs_set_l 1 obs_nsun)
    list(GET obs_set_l 2 obs_nfl)
    gpu_obs_test(gpu-obs-cover-${obs_ham}-N${obs_nsun}-F${obs_nfl} "" "gpu-obs test passed: cover ${obs_ham}" cover ${obs_ham}
      ${obs_nsun} ${obs_nfl})
  endforeach()
  # negative controls: device G + 1e-6 (must exceed the tolerance by 1e3), and the fault ALF_GPU_FAULT=obs (device scalars and
  # weights x (1 + 1e-3)) must make the comparison fail
  if(NOT alf_legacy_stab)
    gpu_obs_test(gpu-obs-busy-eq "" "Measurement workspace: reuse before completion" busy-eq)
    gpu_obs_test(gpu-obs-busy-tau "" "Measurement workspace: reuse before completion" busy-tau)
  endif()
  # These cases need an active measurement plan. HIP also refuses STAB3.
  if(NOT alf_legacy_stab AND NOT ("${FLAG_LIST}" MATCHES "-DALF_LA_HIP" AND "${FLAG_LIST}" MATCHES "-DSTAB3"))
    gpu_obs_test(gpu-obs-probe-isolation "" "gpu-obs test passed: probe" probe)
    if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(HIP|ONEMKL)")
      gpu_obs_test(gpu-obs-owners "" "gpu-obs test passed: owners" owners)
    endif()
    gpu_obs_test(gpu-obs-invalid-control "" "gpu-obs invalid comparison: equal time" invalid-control)
  endif()
  gpu_obs_test(gpu-obs-control-g "" "gpu-obs test passed: control 1" control 1)
  gpu_obs_test(gpu-obs-fault-obs "ALF_GPU_DEBUG=1;ALF_GPU_FAULT=obs" "gpu-obs test FAILED" eq sq2s)

  # I: device tau pass (gpu_tau_mod self-test run by the test executable with ALF_GPU_SELFTEST=4), 54-gpu-tau
  function(gpu_tau_test name env regex)
    gpu_test_env_convert()
    if(skip_test)
      return()
    endif()
    set(run_dir "${CMAKE_CURRENT_BINARY_DIR}/${name}")
    file(MAKE_DIRECTORY "${run_dir}")
    if("${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME ${name}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:54-gpu-tau> ${MPIEXEC_POSTFLAGS} ${ARGN}
        WORKING_DIRECTORY "${run_dir}")
    else()
      add_test(NAME ${name} COMMAND 54-gpu-tau ${ARGN} WORKING_DIRECTORY "${run_dir}")
    endif()
    set_tests_properties(${name} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;${env}" TIMEOUT 900
      PASS_REGULAR_EXPRESSION "${regex}")
  endfunction()
  if(NOT alf_legacy_stab)
    gpu_tau_test(gpu-tau-busy-stab "" "Inactive device stabilisation workspace" busy-stab 5 mz)
    set_tests_properties(gpu-tau-busy-stab PROPERTIES FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  endif()
  gpu_tau_test(gpu-tau-selftest-mz "ALF_GPU_SELFTEST=4" "GPU tau self-test PASSED" selftest 5 mz)
  gpu_tau_test(gpu-tau-selftest-su2 "ALF_GPU_SELFTEST=4" "GPU tau self-test PASSED" selftest 5 su2)
  gpu_tau_test(gpu-tau-selftest-nwrap7 "ALF_GPU_SELFTEST=4" "GPU tau self-test PASSED" selftest 7 mz)
  # fault controls: a wrong permutation, propagation, precision reduction or block must make the self-test fail
  foreach(fault perm prop prec blocks)
    gpu_tau_test(gpu-tau-fault-${fault} "ALF_GPU_SELFTEST=4;ALF_GPU_FAULT_TAU=${fault}" "GPU self-test FAILED" selftest 5 mz)
  endforeach()

  # an unknown fault value and a non-integer Nwrap end the run (#170, #171)
  gpu_tau_test(gpu-tau-fault-value "ALF_GPU_SELFTEST=4;ALF_GPU_FAULT_TAU=typo" "GPU fault value invalid: ALF_GPU_FAULT_TAU=typo" selftest 5 mz)
  gpu_tau_test(gpu-tau-nwrap-bad "ALF_GPU_SELFTEST=4" "Nwrap is not an integer: x" selftest x mz)

  # S3: each kernel the backend installs in the kernel table against the generic body, same device data. Built in every GPU
  # build, registered only for the backends that install kernels of this test (oneMKL/SYCL: corr; HIP: 11). The host and CUDA
  # backends install none: there the test would compare the generic body with itself, and it fails on an empty table (#93).
  add_executable(56-kernel-table 56-kernel-table.F90)
  target_compile_options(56-kernel-table PRIVATE ${FLAG_LIST})
  target_include_directories(56-kernel-table PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(56-kernel-table gpu_test_debug ${prog_objects} ${LIB_LIST})
  if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL" OR "${FLAG_LIST}" MATCHES "-DALF_LA_HIP")
    add_test(NAME kernel-table COMMAND 56-kernel-table)
    set_tests_properties(kernel-table PROPERTIES PASS_REGULAR_EXPRESSION "kernel table test PASSED")
  endif()

  # GPU=amd only: device path of linalg_mod against the host path (own HIP QR and hipSOLVER), mixed presence must stop
  if("${FLAG_LIST}" MATCHES "-DALF_LA_HIP")
    add_executable(55-linalg-hip 55-linalg-hip.F90)
    target_compile_options(55-linalg-hip PRIVATE ${FLAG_LIST})
    target_include_directories(55-linalg-hip PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
    target_link_libraries(55-linalg-hip gpu_test_debug ${LIB_LIST})
    add_test(NAME linalg-hip-hipqr COMMAND 55-linalg-hip compare)
    add_test(NAME linalg-hip-hipsolver COMMAND 55-linalg-hip compare)
    set_tests_properties(linalg-hip-hipsolver PROPERTIES ENVIRONMENT "ALF_TEST_ACCEL=hip_qr=.false.")
    set_tests_properties(linalg-hip-hipqr linalg-hip-hipsolver PROPERTIES PASS_REGULAR_EXPRESSION "linalg HIP test PASSED")
    add_test(NAME linalg-hip-mixed COMMAND 55-linalg-hip mixed)
    set_tests_properties(linalg-hip-mixed PROPERTIES WILL_FAIL TRUE)
    add_test(NAME kernel-table-hipsolver COMMAND 56-kernel-table)
    set_tests_properties(kernel-table-hipsolver PROPERTIES ENVIRONMENT "ALF_TEST_ACCEL=hip_qr=.false.")
    set_tests_properties(kernel-table-hipsolver PROPERTIES PASS_REGULAR_EXPRESSION "kernel table test PASSED")
  endif()

  # E: whole ALF.out runs, Hubbard 4x4 (see gpu_e2e.py for the cases): GPU path active against the same binary with
  # ALF_GPU_DISABLE=1 (and, if ALF_GPU_REF_EXE names the ALF.out of a GPU=none build, against that): confout byte-identical,
  # observables equal to the tolerance rule of docs/gpu-tolerance-rule.md (max(1e-11, 100 x PG, 30 x null)); refusal of the timed N_delay; negative control ALF_GPU_FAULT=upd.
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_FOUND)
    if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|HDF5|STAB|ALF_LA_HIP|ALF_LA_ONEMKL)")
      set(resident_target initial)
      if("${FLAG_LIST}" MATCHES "-DALF_LA_CUDA")
        set(resident_target device)
      endif()
      set(resident_debug)
      if(alf_debug_build)
        set(resident_debug --resident-debug)
      endif()
      add_test(NAME gpu-resident-execution COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/walker_gate.py ${CMAKE_CURRENT_SOURCE_DIR}/../..
        ${PROG_DIR}/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/resident_runs --resident ${resident_target} ${resident_debug})
      set_tests_properties(gpu-resident-execution PROPERTIES TIMEOUT 900 RUN_SERIAL TRUE)
      # Use the production driver with only the traversal reversed. Keep every
      # logical ID in place. The witness below must give [2,3], [0,1] each sweep.
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${PROG_DIR}/main.F90")
      file(READ "${PROG_DIR}/main.F90" driver)
      set(forward "DO ig = 1, Walker_group_count()")
      string(FIND "${driver}" "${forward}" group_loop)
      if(group_loop EQUAL -1)
        message(FATAL_ERROR "Update the reverse-order test for the new walker loop")
      endif()
      string(REPLACE "${forward}"
        "DO ig = Walker_group_count(), 1, -1\n           Write(*,'(A,*(1X,I0))') 'Resident order', walkers(Walker_group_first(ig):Walker_group_last(ig))%logical_id"
        reverse_driver "${driver}")
      file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/resident_reverse.F90" CONTENT "${reverse_driver}")
      add_executable(resident-reverse "${CMAKE_CURRENT_BINARY_DIR}/resident_reverse.F90")
      target_compile_options(resident-reverse PRIVATE ${FLAG_LIST})
      target_include_directories(resident-reverse PRIVATE "${PROG_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
      target_link_libraries(resident-reverse ${prog_objects} ${LIB_LIST})
      if(NOT TARGET walkers-seed-layout)
        add_executable(resident-seed-layout ../walkers/seed_layout.F90)
        target_compile_options(resident-seed-layout PRIVATE ${FLAG_LIST})
        target_link_libraries(resident-seed-layout ${LIB_LIST})
        set(seed_probe $<TARGET_FILE:resident-seed-layout>)
      else()
        set(seed_probe $<TARGET_FILE:walkers-seed-layout>)
      endif()
      set(science_args ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/walker_gate.py
        ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${PROG_DIR}/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/resident_runs
        --resident ${resident_target} --seed-probe ${seed_probe})
      add_test(NAME gpu-resident-natural COMMAND ${science_args}
        --resident-check natural --resident-reverse $<TARGET_FILE:resident-reverse>)
      set_tests_properties(gpu-resident-natural PROPERTIES TIMEOUT 1800 RUN_SERIAL TRUE)
      option(ALF_RESIDENT_BENCHMARKS "Run the opt-in A16 matched latency and throughput matrix" OFF)
      if(ALF_RESIDENT_BENCHMARKS)
        foreach(side 4 8 12 16)
          add_test(NAME gpu-resident-benchmark-L${side} COMMAND ${science_args}
            --resident-check benchmark --resident-lattice ${side})
          set_tests_properties(gpu-resident-benchmark-L${side} PROPERTIES TIMEOUT 43200 RUN_SERIAL TRUE)
        endforeach()
      endif()
      add_test(NAME gpu-resident-exact COMMAND ${science_args} --resident-check exact)
      set_tests_properties(gpu-resident-exact PROPERTIES TIMEOUT 900 RUN_SERIAL TRUE)
      if(ALF_EXACT_TESTS)
        add_test(NAME gpu-resident-exact-statistics COMMAND ${science_args} --resident-check statistics)
        set_tests_properties(gpu-resident-exact-statistics PROPERTIES TIMEOUT 3600 RUN_SERIAL TRUE)
      endif()
      if("${FLAG_LIST}" MATCHES "-D(ALF_DEBUG|ALF_REPLAY_BUILD)")
        add_test(NAME gpu-resident-replay COMMAND ${science_args} --resident-check replay)
        set_tests_properties(gpu-resident-replay PROPERTIES TIMEOUT 1800 RUN_SERIAL TRUE)
      endif()
    elseif("${FLAG_LIST}" MATCHES "-D(MPI|STAB)" AND
           NOT "${FLAG_LIST}" MATCHES "-D(TEMPERING|PARALLEL_PARAMS|HDF5|ALF_LA_HIP|ALF_LA_ONEMKL)")
      # The legacy device path is inactive even before the resident MPI gate.
      set(refused_run ${PROG_DIR}/ALF.out)
      set(refused_mode build-storage)
      if("${FLAG_LIST}" MATCHES "-DMPI")
        set(refused_run ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                        ${PROG_DIR}/ALF.out ${MPIEXEC_POSTFLAGS})
        set(refused_mode build-mpi)
      endif()
      if(alf_legacy_stab)
        set(refused_mode build-legacy)
      endif()
      add_test(NAME gpu-resident-build-refusal COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/resident_refusal.py ${refused_mode} ${refused_run})
      set_tests_properties(gpu-resident-build-refusal PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 200)
    endif()
    set(gpu_e2e_args --exe ${PROG_DIR}/ALF.out --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
        --work ${CMAKE_CURRENT_BINARY_DIR}/e2e_runs)
    if(DEFINED ENV{ALF_GPU_REF_EXE})
      list(APPEND gpu_e2e_args --ref-exe $ENV{ALF_GPU_REF_EXE})
    endif()
    if("${FLAG_LIST}" MATCHES "-DMPI")
      string(REPLACE ";" " " mpirun_string "${MPIEXEC_EXECUTABLE};${MPIEXEC_NUMPROC_FLAG};1;${MPIEXEC_PREFLAGS}")
      list(APPEND gpu_e2e_args --mpiexec "${mpirun_string}")
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
      list(APPEND gpu_e2e_args --debug-build)    # debug switches (fault injection, self-tests) need a debug build
    else()
      list(APPEND gpu_e2e_args --no-debug-cases) # not registered here (like the debug-only tests above), not "skipped" and passed
    endif()
    add_test(NAME gpu-state-e2e COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_e2e.py ${gpu_e2e_args})
    set_tests_properties(gpu-state-e2e PROPERTIES TIMEOUT 1200 SKIP_RETURN_CODE 77)   # 77: a case was skipped
    # replay test (seam S2, ticket #16): host run records its accept/reject decisions (replay = record in the debug namelist), the GPU path replays
    # them from the same stored configuration and must agree sweep by sweep within the tolerance rule; negative controls inside
    set(gpu_replay_args --exe ${PROG_DIR}/ALF.out --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
        --work ${CMAKE_CURRENT_BINARY_DIR}/replay_runs)
    if("${FLAG_LIST}" MATCHES "-DMPI")
      list(APPEND gpu_replay_args --mpiexec "${mpirun_string}")
    endif()
    # registered only where the replay switch is read (debug or replay build); elsewhere it would only skip (#93)
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
      list(APPEND gpu_replay_args --debug-build)   # the replay switch is in the debug namelist
    elseif("${FLAG_LIST}" MATCHES "-DALF_REPLAY_BUILD")
      # production build with the replay switch only (ticket #52): the cases with other debug keys are not registered
      list(APPEND gpu_replay_args --replay-build --no-debug-cases)
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG" OR "${FLAG_LIST}" MATCHES "-DALF_REPLAY_BUILD")
      add_test(NAME gpu-replay COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_replay.py ${gpu_replay_args})
      set_tests_properties(gpu-replay PROPERTIES TIMEOUT 1800 SKIP_RETURN_CODE 77)   # 77: a case was skipped
    endif()
    # per-slot timers of the sweep (ticket #42, debug namelist gpu_uprof): off by default, call counts of the slots, outputs unchanged
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG" AND NOT "${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME gpu-slot-timers COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_slot_timers.py ${PROG_DIR}/ALF.out
        ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start)
      set_tests_properties(gpu-slot-timers PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
    endif()
    # CX12. Same executable, device stack and backend across every segment.
    if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|HDF5|STAB[12]|ALF_LA_(CUDA|ONEMKL|HIP))")
      foreach(scenario restart-exact cache-identity)
        add_test(NAME gpu-host-mala-${scenario}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../MALA.tests/integration.py
                         ${PROG_DIR}/ALF.out ${scenario})
        set_tests_properties(gpu-host-mala-${scenario} PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 600)
      endforeach()
    endif()
    # L6: confin_0 with a field value 0 stops with the field check (serial builds)
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
      add_test(NAME gpu-confin-zero COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_confin_zero.py ${PROG_DIR}/ALF.out
        ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start)
      set_tests_properties(gpu-confin-zero PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
    endif()
    # QCF1: GPU=host runs with OMP_NUM_THREADS=2 and unset must end and match the one-thread run (macOS libgomp hang)
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI" AND NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
      add_test(NAME gpu-omp-threads COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_threads.py ${PROG_DIR}/ALF.out
        ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start)
      set_tests_properties(gpu-omp-threads PROPERTIES TIMEOUT 900 PASS_REGULAR_EXPRESSION "PASS:")
    endif()
  endif()
  # CUDA backend of linalg_mod (GPU=nvidia, needs the GPU): device wrappers vs host (55) and the stream-order canary (56)
  if("${FLAG_LIST}" MATCHES "-DALF_LA_CUDA" AND NOT "${FLAG_LIST}" MATCHES "-DMPI")
    foreach(t 55-cuda-linalg 56-cuda-order)
      add_executable(${t} ${t}.F90)
      target_compile_options(${t} PRIVATE ${FLAG_LIST})
      target_include_directories(${t} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
      target_link_libraries(${t} ${LIB_LIST})
      add_test(NAME ${t} COMMAND ${t})
    endforeach()
    add_test(NAME 55-cuda-linalg-mixed COMMAND 55-cuda-linalg mixed)
    set_tests_properties(55-cuda-linalg-mixed PROPERTIES WILL_FAIL TRUE)
  endif()
endif()
