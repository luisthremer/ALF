# Tests of the GPU build (configure.sh GPU=host|offload|intel|nvidia|amd) that are only meaningful there: the device building
# blocks against references (linear algebra, device memory) and whole ALF.out runs. No test here compares the device
# variants of the slots with the host. The device engine (Prog/montecarlo/device/) is exercised by whole-program tests:
# decision-records and its mutants and walker-replay-* (Lowrank.tests), shell-trace-* (Shell.tests), coverage-matrix
# (Accel.tests). The unit tests of Prog.tests and Shell.tests that pick the variant "host" do not run it.
# Registered only when the build has -DALF_GPU; `make all` must have run before cmake. Skipped for TEMPERING builds.
enable_testing()
if("${FLAG_LIST}" MATCHES "-DTEMPERING")
  message(STATUS "GPU tests skipped for TEMPERING builds")
  return()
endif()
if("${FLAG_LIST}" MATCHES "-DMPI")
  find_package(MPI REQUIRED COMPONENTS Fortran)
endif()
set(PROG_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog")
set(START_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start")

function(alf_gpu_program name)
  add_executable(${name} ${name}.F90)
  target_compile_options(${name} PRIVATE ${FLAG_LIST})
  target_include_directories(${name} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
  target_link_libraries(${name} ${LIB_LIST})
endfunction()

# run line of a test program: one MPI rank in an MPI build
function(alf_gpu_run out name)
  set(run $<TARGET_FILE:${name}>)
  if("${FLAG_LIST}" MATCHES "-DMPI")
    set(run ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${run} ${MPIEXEC_POSTFLAGS})
  endif()
  set(${out} ${run} PARENT_SCOPE)
endfunction()

# device memory helpers (device_memory_mod): round trip of an array (KNOWN_ISSUES G14)
alf_gpu_program(59-device-memory)
add_test(NAME device-memory-unit COMMAND 59-device-memory)
set_tests_properties(device-memory-unit PROPERTIES PASS_REGULAR_EXPRESSION "device-memory test PASSED" TIMEOUT 120)

# grouped linear algebra of la_* against per-matrix references
alf_gpu_program(86-batched-linalg)
alf_gpu_run(run 86-batched-linalg)
add_test(NAME gpu-batched-linalg COMMAND ${run})
set_tests_properties(gpu-batched-linalg PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 120)
if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL)")
  set_tests_properties(gpu-batched-linalg PROPERTIES FAIL_REGULAR_EXPRESSION "initial device=T")
endif()
if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
  # Enable the live free-memory query before the runtime selects its device.
  set_property(TEST gpu-batched-linalg APPEND PROPERTY ENVIRONMENT "ZES_ENABLE_SYSMAN=1" "OMP_TARGET_OFFLOAD=MANDATORY")
endif()

# Times of the la_* of any GPU build; ctest only checks that the program still builds and runs
alf_gpu_program(92-linalg-bench)
if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
  add_test(NAME linalg-bench-runs COMMAND 92-linalg-bench 8 3 1)
  set_tests_properties(linalg-bench-runs PROPERTIES PASS_REGULAR_EXPRESSION "linalg bench done"
    FAIL_REGULAR_EXPRESSION "NaN in an output" TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1")
endif()

# la_* of the device code (linalg_offload_mod) against BLAS/LAPACK: on the host (GPU=host) or on the card
add_executable(55-linalg-offload 55-linalg-offload.F90)
target_compile_options(55-linalg-offload PRIVATE ${FLAG_LIST})
target_include_directories(55-linalg-offload PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
target_link_libraries(55-linalg-offload ${LIB_LIST})
set(offload_run $<TARGET_FILE:55-linalg-offload>)
if("${FLAG_LIST}" MATCHES "-DMPI")
  set(offload_run ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${offload_run} ${MPIEXEC_POSTFLAGS})
endif()
add_test(NAME linalg-offload COMMAND ${offload_run})
set_tests_properties(linalg-offload PROPERTIES PASS_REGULAR_EXPRESSION "linalg offload test PASSED" TIMEOUT 600
  ENVIRONMENT "OMP_NUM_THREADS=1")
if(NOT "${FLAG_LIST}" MATCHES "-DALF_OMP_SERIAL_TARGET")
  set_tests_properties(linalg-offload PROPERTIES FAIL_REGULAR_EXPRESSION "initial device=T")
  add_test(NAME linalg-offload-mixed COMMAND ${offload_run} mixed)
  set_tests_properties(linalg-offload-mixed PROPERTIES TIMEOUT 60
    PASS_REGULAR_EXPRESSION "some operands are mapped on the device" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  # without a device: the kernels on the host only when asked for; a grouped call and a whole run stop (#495)
  add_test(NAME linalg-offload-host COMMAND ${offload_run} host)
  set_tests_properties(linalg-offload-host PROPERTIES TIMEOUT 600 PASS_REGULAR_EXPRESSION "linalg offload test PASSED"
    ENVIRONMENT "OMP_NUM_THREADS=1;OMP_TARGET_OFFLOAD=DISABLED")
  add_test(NAME linalg-offload-grouped COMMAND ${offload_run} grouped)
  set_tests_properties(linalg-offload-grouped PROPERTIES TIMEOUT 60 ENVIRONMENT "OMP_TARGET_OFFLOAD=DISABLED"
    PASS_REGULAR_EXPRESSION "no offload device.*issue #495" FAIL_REGULAR_EXPRESSION "NOT STOPPED")
  if(NOT "${FLAG_LIST}" MATCHES "-DMPI")
    add_test(NAME offload-no-device COMMAND python3 -B ${CMAKE_CURRENT_SOURCE_DIR}/offload_no_device.py ${PROG_DIR}/ALF.out
      ${START_DIR})
    set_tests_properties(offload-no-device PROPERTIES TIMEOUT 300)
  endif()
endif()

find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  # the checker of the Philox case manifest (B13, #375); philox-b13-host of Prog.tests uses it
  add_test(NAME gpu-philox-cases-checker COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/philox_cases.py selftest)
  # whole ALF.out runs. The scripts read text files, so they are not registered in HDF5 builds (KNOWN_ISSUES CX23)
  if(NOT "${FLAG_LIST}" MATCHES "-DHDF5")
    # CX12. Same executable, device stack and backend across every segment.
    if(NOT "${FLAG_LIST}" MATCHES "-D(MPI|STAB[12]|ALF_LA_(CUDA|ONEMKL|HIP))")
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
        ${START_DIR})
      set_tests_properties(gpu-confin-zero PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 300)
    endif()
    # QCF1: GPU=host runs with OMP_NUM_THREADS=2 and unset must end and match the one-thread run (macOS libgomp hang)
    if(NOT "${FLAG_LIST}" MATCHES "-DMPI" AND NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
      add_test(NAME gpu-omp-threads COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gpu_threads.py ${PROG_DIR}/ALF.out
        ${START_DIR})
      set_tests_properties(gpu-omp-threads PROPERTIES TIMEOUT 900 PASS_REGULAR_EXPRESSION "PASS:")
    endif()
  endif()
endif()
