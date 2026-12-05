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
foreach(case_msg "experimental|test_slot = trial is experimental; set allow_experimental = .true."
    "allow-bad|allow_experimental = yes is not .true. or .false."
    "allowed|test_slot +=  *trial +\\(file\\) experimental.*accel-config allowed: OK"
    "defaults|Acceleration file +: none.*test_n +=  *3 +\\(untuned default\\).*accel-config defaults: OK")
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

