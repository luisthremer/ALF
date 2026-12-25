# Tests of the delayed and submatrix sequential updates (lowrank_update_mod). Run `make all` before cmake.

# 36-lowrank-unit: kernel-level harness. It drives the real Upgrade2 / Op_Wrapup / Op_Wrapdo and the
# Lowrank_update_mod kernels against an exactly recomputed Green function, so it links every Prog object
# except main.o (Prog/*.o) plus the Hamiltonian submodules.
add_executable(36-lowrank-unit 36-lowrank-unit.F90)
target_link_libraries(36-lowrank-unit ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
foreach(iflag ${FLAG_LIST})
  target_compile_options(36-lowrank-unit PRIVATE ${iflag})
endforeach(iflag)
target_include_directories(36-lowrank-unit PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/)
target_include_directories(36-lowrank-unit PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
enable_testing()

# MPI builds must be started through the MPI launcher (a bare singleton start needs the daemon of the MPI
# installation, which is missing in some containers). As root Open MPI needs two extra flags.
set(LOWRANK_MPIRUN "")
set(LOWRANK_BUILD serial)
if("${FLAG_LIST}" MATCHES "-D(MPI|TEMPERING|PARALLEL_PARAMS)")
  find_program(LOWRANK_MPIEXEC NAMES mpiexec mpirun REQUIRED)
  set(LOWRANK_MPIRUN ${LOWRANK_MPIEXEC})
  execute_process(COMMAND ${LOWRANK_MPIEXEC} --version OUTPUT_VARIABLE LOWRANK_MPI_VERSION ERROR_QUIET)
  if("${LOWRANK_MPI_VERSION}" MATCHES "Open MPI|OpenRTE")
    list(APPEND LOWRANK_MPIRUN --allow-run-as-root --oversubscribe)
  endif()
  set(LOWRANK_BUILD mpi)
  if("${FLAG_LIST}" MATCHES "-DTEMPERING")
    set(LOWRANK_BUILD tempering)
  endif()
  if("${FLAG_LIST}" MATCHES "-DPARALLEL_PARAMS")
    set(LOWRANK_BUILD parallel_params)
  endif()
endif()
# Schedule-independent comparison with uninterrupted scalar intrinsic draws.
add_executable(walkers-streams ../walkers/walker_streams.F90)
target_link_libraries(walkers-streams ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
target_compile_options(walkers-streams PRIVATE ${FLAG_LIST})
target_include_directories(walkers-streams PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME walkers-streams COMMAND walkers-streams)
set_tests_properties(walkers-streams PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=4" TIMEOUT 60)

# #373: measurement events are counted per walker at the measurement slot.
add_executable(walkers-progress ../walkers/progress_count.F90)
target_link_libraries(walkers-progress ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
target_compile_options(walkers-progress PRIVATE ${FLAG_LIST})
target_include_directories(walkers-progress PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
if(NOT LOWRANK_MPIRUN)
  add_test(NAME walkers-progress COMMAND walkers-progress)
  set_tests_properties(walkers-progress PROPERTIES TIMEOUT 60)
endif()

# In-memory continuation of a walker's stream, independent of file I/O.
add_executable(walkers-rng-state ../walkers/rng_state.F90)
target_link_libraries(walkers-rng-state ${LIB_LIST})
target_compile_options(walkers-rng-state PRIVATE ${FLAG_LIST})
target_include_directories(walkers-rng-state PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
add_test(NAME walkers-rng-state COMMAND walkers-rng-state)
set_tests_properties(walkers-rng-state PROPERTIES TIMEOUT 60)

add_executable(philox-owners philox_owners.F90)
target_link_libraries(philox-owners ${LIB_LIST})
target_compile_options(philox-owners PRIVATE ${FLAG_LIST})
target_include_directories(philox-owners PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")

# The two checkpoint readers must resume the intrinsic state, including word one equal to zero.
add_executable(walker-events ../walkers/walker_events.F90)
target_link_libraries(walker-events ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
target_compile_options(walker-events PRIVATE ${FLAG_LIST})
target_include_directories(walker-events PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
set(replay_args)
if("${FLAG_LIST}" MATCHES "-D(ALF_DEBUG|ALF_REPLAY_BUILD)")
  list(APPEND replay_args enabled)
  if(LOWRANK_BUILD STREQUAL "serial")
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/walker-events-run")
    add_test(NAME walker-events COMMAND walker-events WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/walker-events-run")
    set_tests_properties(walker-events PROPERTIES TIMEOUT 60)
  endif()
endif()
if("${FLAG_LIST}" MATCHES "-DALF_GPU")
  list(APPEND replay_args device)
endif()
if("${FLAG_LIST}" MATCHES "-DALF_LA_HIP|-DALF_LA_ONEMKL")
  # these backends refuse the runs of the replay contract with several walkers (two walkers with global moves, two
  # ranks with two walkers each): one walker is checked, and the second walker must be refused
  list(APPEND replay_args walkers-refused)
endif()

add_executable(walkers-saved-seed ../walkers/saved_seed.F90)
target_link_libraries(walkers-saved-seed ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
target_compile_options(walkers-saved-seed PRIVATE ${FLAG_LIST})
target_include_directories(walkers-saved-seed PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../../Prog"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules")
# Keep text, HDF5 and rank layouts separate when the build directory is reused.
set(SAVED_SEED_DIR "${CMAKE_CURRENT_BINARY_DIR}/saved-seed-${LOWRANK_BUILD}")
if("${FLAG_LIST}" MATCHES "-DHDF5")
  string(APPEND SAVED_SEED_DIR "-hdf5")
else()
  string(APPEND SAVED_SEED_DIR "-text")
endif()
file(MAKE_DIRECTORY "${SAVED_SEED_DIR}/Temp_0")
if(LOWRANK_MPIRUN)
  add_test(NAME walkers-saved-seed COMMAND ${LOWRANK_MPIRUN} -np 1 $<TARGET_FILE:walkers-saved-seed>)
else()
  add_test(NAME walkers-saved-seed COMMAND walkers-saved-seed)
endif()
set_tests_properties(walkers-saved-seed PROPERTIES WORKING_DIRECTORY "${SAVED_SEED_DIR}"
  ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 60)

if(LOWRANK_MPIRUN)
  set(LOWRANK_UNIT_COMMAND ${LOWRANK_MPIRUN} -np 1 $<TARGET_FILE:36-lowrank-unit>)
else()
  set(LOWRANK_UNIT_COMMAND 36-lowrank-unit)
endif()
add_test(NAME 36-lowrank-unit COMMAND ${LOWRANK_UNIT_COMMAND})
# Lowrank_set_N_delay must terminate with pending accepts / above the allocated capacity (timed automatic N_delay).
# They pass only on the specific error message (not on any non-zero exit). Own working directories: Lowrank_init
# appends to ./info, which 36-lowrank-unit checks and removes.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/36-pending ${CMAKE_CURRENT_BINARY_DIR}/36-capacity)
add_test(NAME 36-lowrank-unit-pending COMMAND ${LOWRANK_UNIT_COMMAND} pending WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/36-pending)
set_tests_properties(36-lowrank-unit-pending PROPERTIES
  PASS_REGULAR_EXPRESSION "Lowrank_set_N_delay: 1 accepted vertices pending \\(G must be flushed first\\)")
add_test(NAME 36-lowrank-unit-capacity COMMAND ${LOWRANK_UNIT_COMMAND} capacity WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/36-capacity)
set_tests_properties(36-lowrank-unit-capacity PROPERTIES
  PASS_REGULAR_EXPRESSION "Lowrank_set_N_delay: N_delay = 3 outside 1 \\.\\. 2 \\(allocated capacity\\)")
# Seam S3 of the slot local_update (ticket #22): delayed, submatrix and auto against the variant standard through the
# slot (Local_wrap / Upgrade2 / Local_flush), with a control row that must differ.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/36-slot)
add_test(NAME slot-local-update COMMAND ${LOWRANK_UNIT_COMMAND} slot WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/36-slot)

# Delayed and submatrix against the standard update on fixed seeds, whole runs (compare_schemes.py): the
# final field configuration must be byte-identical, the observables agree to 1e-8, 2 bins per scenario.
# lowrank-compare-schemes: a representative subset (every model and the ALF features, plus the scenarios that
# need MPI ranks in the MPI builds); lowrank-compare-schemes-full: every scenario (about 30 minutes,
# only with -DALF_LOWRANK_FULL_TESTS=ON).
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  set(owner_check ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/philox_owners.py $<TARGET_FILE:philox-owners>)
  add_test(NAME philox-owners COMMAND ${owner_check})
  set_tests_properties(philox-owners PROPERTIES TIMEOUT 90 PROCESSORS 4 ENVIRONMENT "OMP_DYNAMIC=FALSE")
  if(LOWRANK_MPIRUN)
    add_test(NAME philox-owners-mpi COMMAND ${owner_check} ${LOWRANK_MPIRUN})
    set_tests_properties(philox-owners-mpi PROPERTIES TIMEOUT 60 PROCESSORS 2 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  if(LOWRANK_BUILD STREQUAL "serial" AND NOT "${FLAG_LIST}" MATCHES "-DHDF5")
    add_test(NAME walker-replay-contract
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/replay_contract.py
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start ${replay_args})
    set_tests_properties(walker-replay-contract PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 180)
  elseif(LOWRANK_BUILD STREQUAL "mpi" AND NOT "${FLAG_LIST}" MATCHES "-DHDF5" AND "enabled" IN_LIST replay_args)
    add_test(NAME walker-replay-ranks
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/replay_contract.py
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                     ${replay_args} --mpi ${LOWRANK_MPIRUN} -np 2)
    set_tests_properties(walker-replay-ranks PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" PROCESSORS 2 TIMEOUT 180)
  endif()
  set(LOWRANK_COMPARE_MPI "")
  if(LOWRANK_MPIRUN)
    string(REPLACE ";" " " LOWRANK_MPIRUN_STRING "${LOWRANK_MPIRUN}")
    set(LOWRANK_COMPARE_MPI --build ${LOWRANK_BUILD} --mpiexec "${LOWRANK_MPIRUN_STRING}")
  endif()
  # builds that contain the test-only Hamiltonians (add_test_models.sh) also run the scenarios that need them
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/Hamiltonians/Hamiltonian_Hubbard_Mixed_smod.F90)
    list(APPEND LOWRANK_COMPARE_MPI --test-models)
  endif()
  set(LOWRANK_COMPARE_GPU "")
  if("${FLAG_LIST}" MATCHES "-DALF_GPU")
    set(LOWRANK_COMPARE_GPU --gpu-build)   # host low-rank schemes; the device path is compared by gpu_e2e.py (#93)
  endif()
  set(LOWRANK_COMPARE_COMMON ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_schemes.py
      ${LOWRANK_COMPARE_MPI} ${LOWRANK_COMPARE_GPU}
      --exe ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
      --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start)
  # The quick set takes one bin of at most 8 sweeps per run (and, with MPI, only the automatic N_delay): the slow
  # compilers (Intel with run-time checks) need an hour otherwise (ticket #194). The full set below keeps 2 bins and N_delay = 0 and 3.
  set(LOWRANK_QUICK_OPTIONS --quick --max-bins 1 --max-sweeps 8)
  if(LOWRANK_MPIRUN)
    list(APPEND LOWRANK_QUICK_OPTIONS --n-delay 0)
  endif()
  add_test(NAME lowrank-compare-diagnostics
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/compare_schemes_test.py)
  add_test(NAME lowrank-compare-schemes
           COMMAND ${LOWRANK_COMPARE_COMMON} ${LOWRANK_QUICK_OPTIONS} --work ${CMAKE_CURRENT_BINARY_DIR}/compare_schemes_runs)
  # Global_tau_moves with a sequential range that leaves vertices out (KNOWN_ISSUES.md, H5), all three schemes.
  # One parameter set: not in the tempering / PARALLEL_PARAMS builds (they need an even number of replicas).
  if(LOWRANK_BUILD STREQUAL "serial" OR LOWRANK_BUILD STREQUAL "mpi")
    set(GLOBAL_TAU_RANGE_MPI "")
    if(LOWRANK_MPIRUN)
      set(GLOBAL_TAU_RANGE_MPI --mpiexec "${LOWRANK_MPIRUN_STRING}")
    endif()
    add_test(NAME 52-global-tau-range
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/global_tau_range.py ${GLOBAL_TAU_RANGE_MPI}
                     --exe ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                     --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                     --work ${CMAKE_CURRENT_BINARY_DIR}/global_tau_range_runs)
    set_tests_properties(52-global-tau-range PROPERTIES PASS_REGULAR_EXPRESSION "PASS: global tau range" TIMEOUT 600)
    # Rank-r accept of delayed / submatrix in Upgrade2's grouping (KNOWN_ISSUES.md, G11): Spin_Peierls 12x12,
    # Precision Green mean of delayed and submatrix at most 2x that of standard (Woodbury form: ~25x).
    add_test(NAME 62-rank-r-precision
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/rank_r_precision.py ${GLOBAL_TAU_RANGE_MPI}
                     --exe ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                     --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                     --work ${CMAKE_CURRENT_BINARY_DIR}/rank_r_precision_runs)
    set_tests_properties(62-rank-r-precision PROPERTIES PASS_REGULAR_EXPRESSION "PASS: rank-r precision" TIMEOUT 900)
  endif()
  # A3. The executable links the real slot and Hamiltonian hooks. The raw
  # inspection takes place before the model prints and normalises its bin.
  set(a3_dir ${CMAKE_CURRENT_SOURCE_DIR}/../walkers)
  add_executable(walker-observables ${a3_dir}/a3_probe.F90)
  target_compile_options(walker-observables PRIVATE ${FLAG_LIST})
  target_include_directories(walker-observables PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
  target_link_libraries(walker-observables ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
  if((LOWRANK_BUILD STREQUAL "serial" OR LOWRANK_BUILD STREQUAL "mpi") AND
     NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|HIP|ONEMKL)")
    set(a3_args ${GLOBAL_TAU_RANGE_MPI} ${LOWRANK_COMPARE_GPU})
    if("${FLAG_LIST}" MATCHES "-DHDF5")
      list(APPEND a3_args --hdf5)
    endif()
    foreach(check controls ownership order empty-rank global-only no-updates)
      if(check STREQUAL "global-only" OR check STREQUAL "no-updates")
        set(a3_exe ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out)
      else()
        set(a3_exe $<TARGET_FILE:walker-observables>)
      endif()
      add_test(NAME walkers-observables-${check}
               COMMAND ${Python3_EXECUTABLE} ${a3_dir}/a3_probe.py ${a3_exe}
                       ${check} ${a3_args})
      set_tests_properties(walkers-observables-${check} PROPERTIES TIMEOUT 180)
      if(APPLE AND LOWRANK_MPIRUN)
        set_tests_properties(walkers-observables-${check} PROPERTIES ENVIRONMENT "FI_PROVIDER=tcp")
      endif()
    endforeach()
  endif()
  # A6 uses independent test-only walkers. The production restriction stays in place.
  add_executable(continuous-bins ${a3_dir}/continuous_bins.F90)
  target_compile_options(continuous-bins PRIVATE ${FLAG_LIST})
  target_include_directories(continuous-bins PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
  target_link_libraries(continuous-bins ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
  if(LOWRANK_BUILD STREQUAL "serial" AND NOT "${FLAG_LIST}" MATCHES "-D(HDF5|ALF_GPU)")
    add_test(NAME walkers-continuous
             COMMAND ${Python3_EXECUTABLE} ${a3_dir}/continuous_gate.py
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                     ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:continuous-bins>
                     ${CMAKE_CURRENT_BINARY_DIR}/continuous_runs)
    set_tests_properties(walkers-continuous PROPERTIES TIMEOUT 900 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  # #373: the model identity changes with every model and update input, and only with those.
  if(LOWRANK_BUILD STREQUAL "serial" AND NOT "${FLAG_LIST}" MATCHES "-D(HDF5|ALF_GPU|TEMPERING)")
    add_executable(model-identity ${a3_dir}/model_identity.F90)
    target_compile_options(model-identity PRIVATE ${FLAG_LIST})
    target_include_directories(model-identity PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
    target_link_libraries(model-identity ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
    add_test(NAME model-identity COMMAND ${Python3_EXECUTABLE} ${a3_dir}/model_identity.py $<TARGET_FILE:model-identity>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start ${CMAKE_CURRENT_BINARY_DIR}/model_identity_runs)
    set_tests_properties(model-identity PROPERTIES TIMEOUT 600 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  # #373: the same parameters identify differently in a TEMPERING and a PARALLEL_PARAMS build.
  if(LOWRANK_BUILD MATCHES "^(tempering|parallel_params)$" AND NOT "${FLAG_LIST}" MATCHES "-DALF_GPU")
    add_executable(model-identity ${a3_dir}/model_identity.F90)
    target_compile_options(model-identity PRIVATE ${FLAG_LIST})
    target_include_directories(model-identity PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
    target_link_libraries(model-identity ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
    set(identity_kind F)
    if(LOWRANK_BUILD STREQUAL "parallel_params")
      set(identity_kind T)
    endif()
    add_test(NAME model-identity COMMAND ${Python3_EXECUTABLE} ${a3_dir}/model_identity.py $<TARGET_FILE:model-identity>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start ${CMAKE_CURRENT_BINARY_DIR}/model_identity_runs
             --parallel-params ${identity_kind} ${LOWRANK_MPIRUN})
    set_tests_properties(model-identity PROPERTIES TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  # #373: the tests that kill a run leave no process of it behind.
  if(LOWRANK_BUILD MATCHES "^(serial|mpi)$")
    add_test(NAME restart-proc-run COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/proc_run_test.py)
    set_tests_properties(restart-proc-run PROPERTIES TIMEOUT 120)
  endif()
  # #373: ALF.out continues restart sets as it continues legacy checkpoints. The test tool creates the first set.
  if(NOT "${FLAG_LIST}" MATCHES "-DALF_GPU" OR LOWRANK_BUILD MATCHES "^(serial|mpi)$" OR
     "${FLAG_LIST}" MATCHES "-DALF_OMP_SERIAL_TARGET")
    add_executable(restart-seed ${a3_dir}/restart_seed.F90)
    target_compile_options(restart-seed PRIVATE ${FLAG_LIST})
    target_include_directories(restart-seed PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
    target_link_libraries(restart-seed ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
  endif()
  if(LOWRANK_BUILD MATCHES "^(serial|mpi|parallel_params|tempering)$" AND NOT "${FLAG_LIST}" MATCHES "-DALF_GPU")
    set(sets_launcher "")
    set(sets_script Start/out_to_in.sh)
    set(sets_cases "")
    if(LOWRANK_BUILD STREQUAL "parallel_params")
      set(sets_script Start_PP/out_to_in_temper.sh)
      set(sets_cases --sets)
    elseif(LOWRANK_BUILD STREQUAL "tempering")
      set(sets_script Start_Tempering/out_to_in_temper.sh)
      set(sets_cases --sets --only sets_plain_kill)
    endif()
    if(NOT LOWRANK_BUILD STREQUAL "serial")
      string(REPLACE ";" " " sets_mpirun "${LOWRANK_MPIRUN}")
      set(sets_launcher --mpiexec "${sets_mpirun}")
    endif()
    set(sets_h5tool "")
    if("${FLAG_LIST}" MATCHES "-DHDF5")
      set(sets_h5tool --h5tool $<TARGET_FILE:restart-h5tool>)
    endif()
    add_test(NAME restart-sets COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/restart_sets.py
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:restart-seed>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/${sets_script} ${sets_launcher} ${sets_h5tool}
             ${sets_cases})
    set_tests_properties(restart-sets PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart sets" TIMEOUT 900
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
    if(LOWRANK_BUILD MATCHES "^(serial|mpi)$")
      add_test(NAME restart-philox COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/restart_philox.py
               ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:restart-seed>
               ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start/out_to_in.sh ${sets_launcher} ${sets_h5tool})
      set_tests_properties(restart-philox PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart philox" TIMEOUT 900
        ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
    endif()
  endif()
  # #373: Philox with parameter sets, with exchange steps in the TEMPERING build.
  if(LOWRANK_BUILD MATCHES "^(tempering|parallel_params)$" AND TARGET restart-seed)
    set(sets_device "")
    if("${FLAG_LIST}" MATCHES "-DALF_GPU")
      set(sets_device --device --host-target)
    endif()
    string(REPLACE ";" " " philox_mpirun "${LOWRANK_MPIRUN}")
    set(philox_h5tool "")
    if("${FLAG_LIST}" MATCHES "-DHDF5")
      set(philox_h5tool --h5tool $<TARGET_FILE:restart-h5tool>)
    endif()
    add_test(NAME restart-philox-sets COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/restart_philox.py
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:restart-seed>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start_Tempering/out_to_in_temper.sh
             --mpiexec "${philox_mpirun}" --sets ${LOWRANK_BUILD} ${philox_h5tool} ${sets_device})
    set_tests_properties(restart-philox-sets PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart philox" TIMEOUT 900
      ENVIRONMENT "OMP_NUM_THREADS=1;OMPI_MCA_hwloc_base_binding_policy=none;PRTE_MCA_hwloc_default_binding_policy=none;I_MPI_PIN=0")
  endif()
  # Whole runs on the initial device. Other backends keep their own capability limits.
  if("${FLAG_LIST}" MATCHES "-DALF_GPU" AND TARGET restart-seed AND LOWRANK_BUILD MATCHES "^(serial|mpi)$")
    set(device_tests "")
    set(device_only "")
    if("${FLAG_LIST}" MATCHES "-DALF_OMP_SERIAL_TARGET")
      list(APPEND device_tests --host-target)
    elseif("${FLAG_LIST}" MATCHES "-DALF_LA_HIP" OR
           ("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL" AND "${FLAG_LIST}" MATCHES "-D(HDF5|STAB)"))
      list(APPEND device_tests --backend-refusal)   # the backend's limit philox, or philox_builds in this build
    elseif("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
      # #421: single walkers draw on the host. Exactly the cases checked on the device.
      list(APPEND device_tests --individual --expect-backend ONEMKL)
      set(device_only --only individual_delayed individual_submatrix strict_sequential_mala strict_global_tau_mala spare
          split_host_langevin refused_non_sequential refused_global_only)
      foreach(case sequential su2 projector propose_s0 global_tau global_moves continuous_sequential langevin
              langevin_ltau0 hmc hmc_ltau0 hmc_sequential hmc_global mala mala_only hmc_mala projector_hmc
              projector_langevin type_4 sequential_mala global_tau_mala mixed_mala hmc_seq_mala)
        list(APPEND device_only compare_${case})
      endforeach()
      if(LOWRANK_BUILD STREQUAL "serial")
        # #402: several walkers in the serial build, individual and in resident groups, with plain sweeps
        list(APPEND device_only nwrap_sequential split_ltau0_width2)
        foreach(case mz su2)
          foreach(part width1 width2 width4 width_2_to_4 host_to_device device_to_host)
            list(APPEND device_only split_${case}_${part})
          endforeach()
        endforeach()
      endif()
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
      # Link a test-only copy of Random_Wrap ahead of the archive. Keep the module private.
      set(trace_source ${CMAKE_CURRENT_BINARY_DIR}/philox_trace.F90)
      set(instrument ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/philox_trace.py)
      set(stream_source ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/common/random_wrap_mod.F90)
      add_custom_command(OUTPUT ${trace_source}
        COMMAND ${Python3_EXECUTABLE} ${instrument} ${stream_source} ${trace_source}
        DEPENDS ${instrument} ${stream_source} VERBATIM)
      add_executable(philox-trace ${trace_source})
      set_target_properties(philox-trace PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/trace_mod")
      target_compile_options(philox-trace PRIVATE ${FLAG_LIST})
      target_include_directories(philox-trace PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
      target_link_libraries(philox-trace ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/main.o
        ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
      list(APPEND device_tests --trace $<TARGET_FILE:philox-trace>)
    endif()
    set(device_launcher "")
    if(LOWRANK_BUILD STREQUAL "mpi")
      string(REPLACE ";" " " device_mpirun "${LOWRANK_MPIRUN}")
      set(device_launcher --mpiexec "${device_mpirun}")
    endif()
    set(device_h5tool "")
    if("${FLAG_LIST}" MATCHES "-DHDF5")
      set(device_h5tool --h5tool $<TARGET_FILE:restart-h5tool>)
    endif()
    set(device_groups "")
    if("${FLAG_LIST}" MATCHES "-D(STABLOG|STAB3)")
      set(device_groups --no-groups)     # grouped stabilisation needs the default storage
    endif()
    add_test(NAME restart-philox-device COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/restart_philox.py
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out $<TARGET_FILE:restart-seed>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start/out_to_in.sh --device ${device_launcher} ${device_h5tool} ${device_groups} ${device_tests}
             ${device_only})
    set_tests_properties(restart-philox-device PROPERTIES PASS_REGULAR_EXPRESSION "PASS: restart philox" TIMEOUT 900
      ENVIRONMENT "OMP_NUM_THREADS=1")
    if("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL")
      # the split cases with resident groups ask the device for its free memory; about 200 runs on the device
      set_property(TEST restart-philox-device APPEND PROPERTY ENVIRONMENT "ZES_ENABLE_SYSMAN=1")
      set_tests_properties(restart-philox-device PROPERTIES TIMEOUT 3600)
    endif()
  endif()
  # #373: a model that draws in Hamiltonian_set_nsigma gets the fresh run's numbers on a continuation.
  if(LOWRANK_BUILD MATCHES "^(serial|mpi)$" AND NOT "${FLAG_LIST}" MATCHES "-D(HDF5|ALF_GPU)")
    add_executable(hook-stream ${a3_dir}/hook_stream.F90)
    target_compile_options(hook-stream PRIVATE ${FLAG_LIST})
    target_include_directories(hook-stream PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog
      ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules)
    target_link_libraries(hook-stream ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
    add_test(NAME restart-hook-stream COMMAND ${Python3_EXECUTABLE} ${a3_dir}/hook_stream.py $<TARGET_FILE:hook-stream>
             ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out ${CMAKE_CURRENT_BINARY_DIR}/hook_stream_runs ${LOWRANK_MPIRUN})
    set_tests_properties(restart-hook-stream PROPERTIES TIMEOUT 600 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
  # T12: 4 walkers in one process = 4 separate runs, chain by chain (confout byte-identical, also after a restart);
  # in GPU builds this checks the device state per walker (gpu_walker_store / gpu_walker_load). Serial builds only, not
  # HDF5 (the gate compares the plain confout_<c> files).
  if(LOWRANK_BUILD STREQUAL "serial" AND NOT "${FLAG_LIST}" MATCHES "-DHDF5")
    set(WALKER_GATE_GPU "")
    if("${FLAG_LIST}" MATCHES "-DALF_GPU")
      set(WALKER_GATE_GPU --gpu-build)   # walker groups (#31) run with the device path off
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_LA_HIP" OR
       ("${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL" AND "${FLAG_LIST}" MATCHES "-D(MPI|HDF5|STAB)"))
      # the backend refuses N_walkers > 1 (limit walkers, ticket #30; walkers_builds in this build, #402)
      set(WALKER_GATE_GPU --refused-build)
    endif()
    # GPU=intel with the default stabilisation runs several walkers only as the device jobs did (limit walkers_plain):
    # the gate's lattices and schemes are neither refused as a whole nor all accepted there, so it is not registered.
    if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_ONEMKL" OR "${FLAG_LIST}" MATCHES "-DSTAB")
      add_test(NAME walkers-gate
               COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/../walkers/walker_gate.py
                       ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                       ${CMAKE_CURRENT_BINARY_DIR}/walkers_gate_runs --scenarios Hubbard_N_Leg_Ladder,Hubbard_Bilayer
                       ${WALKER_GATE_GPU})
      set_tests_properties(walkers-gate PROPERTIES TIMEOUT 900)
    endif()
    # A1 compares the supported host variants. Device refusals stay in walkers-gate.
    if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|HIP|ONEMKL)")
      set(walkers_dir ${CMAKE_CURRENT_SOURCE_DIR}/../walkers)
      # Measure the compiler's native seed vector and its external record boundaries.
      add_executable(walkers-seed-layout ${walkers_dir}/seed_layout.F90)
      target_compile_options(walkers-seed-layout PRIVATE ${FLAG_LIST})
      set(seed_probe --seed-probe $<TARGET_FILE:walkers-seed-layout>)
      set(prog_dir ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog)
      # Width-one device execution with four live walkers. A real skipped
      # device restore must fail the comparison to independent checkpoints.
      # STAB1/STAB2 never activate the device path needed for the restore.
      if("${FLAG_LIST}" MATCHES "-DALF_GPU" AND "${FLAG_LIST}" MATCHES "-DALF_DEBUG" AND
         NOT "${FLAG_LIST}" MATCHES "-DSTAB[12]")
        add_test(NAME walkers-mixed-restore
                 COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/walker_gate.py
                         ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${prog_dir}/ALF.out
                         ${CMAKE_CURRENT_BINARY_DIR}/walkers_mixed_restore --mixed-restore ${seed_probe})
        set_tests_properties(walkers-mixed-restore PROPERTIES TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1")
      endif()
      add_test(NAME walkers-controls COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/walker_controls.py)
      add_test(NAME walkers-probe-controls COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/probe_controls.py)
      add_test(NAME walkers-references
               COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/walker_gate.py
                       ${CMAKE_CURRENT_SOURCE_DIR}/../.. ${prog_dir}/ALF.out
                       ${CMAKE_CURRENT_BINARY_DIR}/walkers_references --a1 ${WALKER_GATE_GPU} ${seed_probe})
      # Recompile the local update to trace natural decisions without forcing them.
      set(probe_objects ${LOWRANK_UNIT_PROG_OBJS})
      list(FILTER probe_objects EXCLUDE REGEX ".*/upgrade_mod\\.o$")
      add_executable(walker-probe ${walkers_dir}/a1_probe.F90 ${walkers_dir}/overlap_probe.F90
                     ${prog_dir}/montecarlo/update/local/upgrade_mod.F90)
      # Keep the instrumented upgrade_mod.mod out of the other tests' search path.
      add_dependencies(walker-probe walkers-seed-layout)
      set_target_properties(walker-probe PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/probe-mod")
      target_compile_options(walker-probe PRIVATE ${FLAG_LIST})
      target_compile_definitions(walker-probe PRIVATE ALF_TRACE_UPDATES)
      target_include_directories(walker-probe PRIVATE ${prog_dir} ${prog_dir}/../Libraries/Modules)
      target_link_libraries(walker-probe ${probe_objects} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
      add_test(NAME walkers-probe COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/a1_probe.py
               $<TARGET_FILE:walker-probe> ${WALKER_GATE_GPU} ${seed_probe})
      if(NOT "${FLAG_LIST}" MATCHES "-DALF_GPU" AND "${FLAG_LIST}" MATCHES "-fopenmp|-qopenmp|-fiopenmp|-mp($|;)")
        set(overlap_args --production ${prog_dir}/ALF.out)
        if("enabled" IN_LIST replay_args)
          list(APPEND overlap_args --replay)
        endif()
        add_test(NAME walkers-overlap COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/a8_probe.py
                 $<TARGET_FILE:walker-probe> ${seed_probe} ${overlap_args})
        set_tests_properties(walkers-overlap PROPERTIES TIMEOUT 300 RUN_SERIAL TRUE)
      endif()
      if("enabled" IN_LIST replay_args)
        add_test(NAME walker-replay-trace COMMAND ${Python3_EXECUTABLE} ${walkers_dir}/replay_contract.py
                 $<TARGET_FILE:decision-trace> ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                 ${replay_args} --trace)
        set_tests_properties(walker-replay-trace PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1" TIMEOUT 180)
      endif()
      set_tests_properties(walkers-references walkers-probe PROPERTIES TIMEOUT 900)
    endif()
  endif()
  # CGR determinant phase: tracked det(U) against the LU, ALF_CGR_LU = 0/1, the debug-namelist comparison and fault det (cgr_phase_e2e.py).
  # STAB1/STAB2 keep their own LU in CGR: there mode 2 must compare nothing.
  set(CGR_PHASE_OPTIONS "")
  if("${FLAG_LIST}" MATCHES "-DSTAB[12]")
    set(CGR_PHASE_OPTIONS --no-tracked)
  endif()
  if("${FLAG_LIST}" MATCHES "-DALF_DEBUG")
    list(APPEND CGR_PHASE_OPTIONS --debug-build)   # mode 2 and the fault control are debug-namelist switches
  endif()
  add_test(NAME cgr-phase-e2e
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/cgr_phase_e2e.py ${LOWRANK_COMPARE_MPI}
                   --exe ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/ALF.out
                   --start ${CMAKE_CURRENT_SOURCE_DIR}/../../Scripts_and_Parameters_files/Start
                   --work ${CMAKE_CURRENT_BINARY_DIR}/cgr_phase_runs ${CGR_PHASE_OPTIONS})
  set_tests_properties(cgr-phase-e2e PROPERTIES TIMEOUT 1200)
  option(ALF_LOWRANK_FULL_TESTS "Run every delayed/submatrix comparison scenario (about 30 minutes)" OFF)
  if(ALF_LOWRANK_FULL_TESTS)
    add_test(NAME lowrank-compare-schemes-full
             COMMAND ${LOWRANK_COMPARE_COMMON} --max-bins 2 --work ${CMAKE_CURRENT_BINARY_DIR}/compare_schemes_runs_full)
    set_tests_properties(lowrank-compare-schemes-full PROPERTIES TIMEOUT 7200)
  endif()
endif()

# M5.02: the decisions of the unbroken CPU code, stored, against this build. decision-trace is ALF.out with the modules that
# decide compiled with ALF_TRACE_UPDATES; the comparison with ALF.out itself shows that tracing changes no field and no draw.
if(NOT "${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|HIP|ONEMKL)" AND NOT LOWRANK_BUILD STREQUAL "parallel_params")
  set(trace_prog ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog)
  set(trace_objects ${LOWRANK_UNIT_PROG_OBJS})
  list(FILTER trace_objects EXCLUDE REGEX
       ".*/(upgrade_mod|gpu_vxblock_mod|Wrapgr_mod|Langevin_HMC_mod|Global_mod|tempering_mod)\\.o$")
  set(trace_sources ${trace_prog}/main.F90 ${trace_prog}/montecarlo/update/local/upgrade_mod.F90
      ${trace_prog}/montecarlo/propagation/Wrapgr_mod.F90 ${trace_prog}/montecarlo/update/global/Global_mod.F90
      ${trace_prog}/montecarlo/update/continuous/Langevin_HMC_mod.F90 ${trace_prog}/montecarlo/tempering/tempering_mod.F90)
  if("${FLAG_LIST}" MATCHES "-DALF_GPU")
    list(APPEND trace_sources ${trace_prog}/montecarlo/update/local/gpu_vxblock_mod.F90)
  endif()
  add_executable(decision-trace ${trace_sources})
  # Keep the instrumented .mod files out of the other tests' search path.
  set_target_properties(decision-trace PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/trace-mod")
  target_compile_options(decision-trace PRIVATE ${FLAG_LIST})
  target_compile_definitions(decision-trace PRIVATE ALF_TRACE_UPDATES)
  target_include_directories(decision-trace PRIVATE ${trace_prog} ${trace_prog}/../Libraries/Modules)
  target_link_libraries(decision-trace ${trace_objects} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
  if(Python3_FOUND AND NOT "${FLAG_LIST}" MATCHES "-DHDF5")
    set(records_dir ${CMAKE_CURRENT_SOURCE_DIR}/../walkers)
    set(record_args --build ${LOWRANK_BUILD} --production ${trace_prog}/ALF.out)
    if(LOWRANK_MPIRUN)
      string(REPLACE ";" " " record_launcher "${LOWRANK_MPIRUN}")
      list(APPEND record_args --launcher "${record_launcher}")
    endif()
    if("${FLAG_LIST}" MATCHES "-DALF_GPU")
      list(APPEND record_args --gpu-build)
    endif()
    # The intrinsic generator is a property of the compiler: its records are those of gfortran.
    if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
      list(APPEND record_args --rng philox)
    endif()
    add_test(NAME decision-trace-selftest COMMAND ${Python3_EXECUTABLE} ${records_dir}/decision_trace.py --selftest)
    add_test(NAME decision-records COMMAND ${Python3_EXECUTABLE} ${records_dir}/decision_records.py
             $<TARGET_FILE:decision-trace> ${record_args})
    set_tests_properties(decision-records PROPERTIES TIMEOUT 600 ENVIRONMENT "OMP_NUM_THREADS=1")
  endif()
endif()

# Issue #98: Upgrade2 through the slot local_update (standard, delayed, submatrix) against a dense recomputation:
# ratio, decision input, phase and the updated G; "planted": a ratio off by 1e-6 must be caught.
add_executable(upgrade2-dense upgrade2-dense.F90)
target_link_libraries(upgrade2-dense ${LOWRANK_UNIT_PROG_OBJS} ${LOWRANK_UNIT_HAM_OBJS} ${LIB_LIST})
target_compile_options(upgrade2-dense PRIVATE ${FLAG_LIST})
target_include_directories(upgrade2-dense PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Prog/
  ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
if(LOWRANK_MPIRUN)
  set(UPGRADE2_DENSE_COMMAND ${LOWRANK_MPIRUN} -np 1 $<TARGET_FILE:upgrade2-dense>)
else()
  set(UPGRADE2_DENSE_COMMAND upgrade2-dense)
endif()
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-dense ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-dense-planted)
add_test(NAME upgrade2-dense COMMAND ${UPGRADE2_DENSE_COMMAND}
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-dense)
add_test(NAME upgrade2-dense-planted COMMAND ${UPGRADE2_DENSE_COMMAND} planted
  WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-dense-planted)
if(NOT LOWRANK_MPIRUN)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-foreign-stream)
  add_test(NAME upgrade2-foreign-stream COMMAND upgrade2-dense foreign-stream
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run-upgrade2-foreign-stream)
  set_tests_properties(upgrade2-foreign-stream PROPERTIES PASS_REGULAR_EXPRESSION "upgrade_mod\\.F90 \\("
    FAIL_REGULAR_EXPRESSION "upgrade2-dense: PASS" TIMEOUT 60)
endif()
set_tests_properties(upgrade2-dense PROPERTIES PASS_REGULAR_EXPRESSION "upgrade2-dense: PASS" TIMEOUT 120)
set_tests_properties(upgrade2-dense-planted PROPERTIES PASS_REGULAR_EXPRESSION "upgrade2-dense planted: defect detected"
  TIMEOUT 120)
# macOS (Homebrew MPICH, also the CI job test_macos): with the default libfabric provider "sockets" MPI_Finalize of a
# program linked with -fopenmp can hang (a 6-line MPI_Init / MPI_Finalize program does; KNOWN_ISSUES TU98-1).
if(APPLE AND LOWRANK_MPIRUN)
  set_tests_properties(upgrade2-dense upgrade2-dense-planted PROPERTIES ENVIRONMENT "FI_PROVIDER=tcp")
endif()

# B14 runs only deterministic synthetic checks in CI. The integrated science
# sessions need several builds and an external review, so are separate.
if(LOWRANK_BUILD STREQUAL "serial" AND NOT "${FLAG_LIST}" MATCHES "-D(ALF_GPU|HDF5)")
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  set(science_dir "${CMAKE_CURRENT_SOURCE_DIR}/../walkers")
  function(science_check name file)
    add_test(NAME science-${name} COMMAND ${Python3_EXECUTABLE} "${science_dir}/${file}.py" ${ARGN})
    set_tests_properties(science-${name} PROPERTIES TIMEOUT 900 LABELS "B14"
      ENVIRONMENT "OMP_NUM_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
  endfunction()
  set(science_repo "${CMAKE_CURRENT_SOURCE_DIR}/../..")
  science_check(plan science_plan ${science_repo} --selftest)
  science_check(v2-decode science_v2 ${science_repo} --selftest)
  science_check(analysis-selftest science_analysis --selftest ${science_repo})
  science_check(runner science_run selftest ${science_repo})
  science_check(controls science_controls)
endif()
