# A model written from the template (luisthremer/ALF#463): the template builds as its header says, and the test model Bond_Phonon (models/)
# against exact references.  The models are not in Prog/Hamiltonians.list: the tests build them in a private copy of Prog/ below the
# build directory, so an ordinary build of ALF is not changed.  model_tree.py copies the built objects as well, so only the files that
# depend on the list of models are compiled again.
find_package(Python3 REQUIRED COMPONENTS Interpreter)
find_program(ALF_MAKE_MODELS NAMES make)
if("$ENV{ALF_FC}" STREQUAL "" OR NOT ALF_MAKE_MODELS)
  message(STATUS "Model.tests: not registered (needs make and the environment of configure.sh)")
  return()
endif()
enable_testing()
set(ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../..")
set(START_DIR "${ROOT}/Scripts_and_Parameters_files/Start")
# The variables of configure.sh as they are now: ctest may run in another shell
set(configured ${CMAKE_COMMAND} -E env "PYTHONDONTWRITEBYTECODE=1")
foreach(var ALF_FC ALF_FLAGS_PROG ALF_FLAGS_OPERATOR ALF_LIB ALF_GPU)
  list(APPEND configured "${var}=$ENV{${var}}")
endforeach()

add_test(NAME model-template-builds COMMAND ${configured} ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/template_builds.py
  ${ROOT} ${CMAKE_CURRENT_BINARY_DIR}/template)
set_tests_properties(model-template-builds PROPERTIES TIMEOUT 900 PROCESSORS 4)

# The references need numpy; the tests of the program use the stored numbers and do not
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy" RESULT_VARIABLE no_numpy OUTPUT_QUIET ERROR_QUIET)
if(no_numpy)
  message(STATUS "Model.tests: bond-phonon-reference not registered (no numpy)")
else()
  add_test(NAME bond-phonon-reference COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/ref_bond_phonon.py --check)
  set_tests_properties(bond-phonon-reference PROPERTIES TIMEOUT 900 PROCESSORS 4)
endif()

# Device builds (CUDA, oneMKL, HIP): not registered, the model has not been run on a device yet (luisthremer/ALF#463)
if("${FLAG_LIST}" MATCHES "-DALF_LA_(CUDA|ONEMKL|HIP)")
  return()
endif()

add_test(NAME model-build COMMAND ${configured} ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/build_models.py
  ${ROOT} ${CMAKE_CURRENT_BINARY_DIR}/tree)
set_tests_properties(model-build PROPERTIES TIMEOUT 1800 PROCESSORS 4 FIXTURES_SETUP test_models)

# MPI builds run under mpiexec, as in Exact.tests
set(test_env "OMP_NUM_THREADS=1" "PYTHONDONTWRITEBYTECODE=1")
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
  list(APPEND test_env "ALF_TEST_BUILD=${build}" "ALF_TEST_MPIEXEC=${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${MPIEXEC_NUMPROC_FLAG}"
    "OMPI_MCA_hwloc_base_binding_policy=none" "PRTE_MCA_hwloc_default_binding_policy=none" "I_MPI_PIN=0")
  set(launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS})
endif()
foreach(control none field product)
  set(name exact-bond-phonon-config)
  set(args)
  if(NOT control STREQUAL "none")
    string(APPEND name "-control-${control}")
    set(args ${control})
  endif()
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/config-${control}/Temp_0")
  add_test(NAME ${name} COMMAND ${launch} ${CMAKE_CURRENT_BINARY_DIR}/tree/Prog/bond-phonon-config ${args}
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/config-${control}")
  set_tests_properties(${name} PROPERTIES ENVIRONMENT "${test_env}" TIMEOUT 120 FIXTURES_REQUIRED test_models)
endforeach()

# Sampling against the transfer matrix; the test reads the text bin files
if(NOT "${FLAG_LIST}" MATCHES "-DHDF5")
  set(sampling ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/bond_phonon_vs_exact.py
    ${CMAKE_CURRENT_BINARY_DIR}/tree/Prog/ALF.out ${START_DIR})
  add_test(NAME exact-bond-phonon-sampling COMMAND ${sampling})
  add_test(NAME exact-bond-phonon-control-lambda COMMAND ${sampling} --control lambda)
  set_tests_properties(exact-bond-phonon-sampling exact-bond-phonon-control-lambda PROPERTIES
    ENVIRONMENT "${test_env}" TIMEOUT 1800 FIXTURES_REQUIRED test_models)
endif()
