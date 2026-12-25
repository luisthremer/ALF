cmake_minimum_required(VERSION 3.5...4.2)
Project(Analysis.tests C Fortran)

add_executable(1-maxent-kernel-overflow 1-maxent-kernel-overflow.F90)

add_executable(2-tau-integral 2-tau-integral.F90)
add_executable(3-skip-rebin-fail 3-skip-rebin-fail.F90)
add_executable(4-tau-suscep-errors 4-tau-suscep-errors.F90)
add_executable(5-eq-ezone-errors 5-eq-ezone-errors.F90)
add_executable(6-jackknife 6-jackknife.F90)
set(ana_objs ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/ana_mod.o ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/errors_mod.o
  ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/Predefined_Latt_mod.o)

set(analysistests 1-maxent-kernel-overflow 2-tau-integral 3-skip-rebin-fail 4-tau-suscep-errors 5-eq-ezone-errors 6-jackknife)

foreach(iter ${analysistests})
  foreach(iflag ${FLAG_LIST})
    target_compile_options(${iter} PRIVATE ${iflag})
  endforeach(iflag)
  if(${iter} STREQUAL "1-maxent-kernel-overflow")
    target_link_libraries(${iter} ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/maxent_wrapper_mod.o)
  else()
    target_link_libraries(${iter} ${ana_objs})
  endif()
  target_link_libraries(${iter} ${LIB_LIST})
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/)
  target_include_directories(${iter} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../../Libraries/Modules/)
endforeach(iter)

enable_testing()
set(EXPECT_EXIT ${CMAKE_CURRENT_SOURCE_DIR}/../Prog.tests/expect_exit.cmake)
add_test(1-maxent-kernel-overflow 1-maxent-kernel-overflow)
add_test(2-tau-integral 2-tau-integral)
set_tests_properties(2-tau-integral PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 2-tau-integral" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)
add_test(NAME 3-skip-rebin-fail COMMAND ${CMAKE_COMMAND} "-DCMD=$<TARGET_FILE:3-skip-rebin-fail>" -DEXPECTED=nonzero
  "-DTEXT=N_skip must be >= 0 and N_rebin >= 1" -P ${EXPECT_EXIT})
set_tests_properties(3-skip-rebin-fail PROPERTIES TIMEOUT 60)
# 4-tau-suscep-errors writes parameters, tsus_tauJK and g_dat folders: own working directory
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/4-tau-suscep-errors.run)
add_test(NAME 4-tau-suscep-errors COMMAND 4-tau-suscep-errors WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/4-tau-suscep-errors.run)
set_tests_properties(4-tau-suscep-errors PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 4-tau-suscep-errors" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)
# 5-eq-ezone-errors writes parameters, tez_eq_eJK and more: own working directory
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/5-eq-ezone-errors.run)
add_test(NAME 5-eq-ezone-errors COMMAND 5-eq-ezone-errors WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/5-eq-ezone-errors.run)
set_tests_properties(5-eq-ezone-errors PROPERTIES PASS_REGULAR_EXPRESSION "PASS: 5-eq-ezone-errors" FAIL_REGULAR_EXPRESSION "FAIL" TIMEOUT 60)
add_test(6-jackknife 6-jackknife)
# cases without a jackknife result: a non-zero status and the reason, not a number
foreach(case zero-sign zero-sign-rounded zero-replica zero-replica-cov)
  add_test(NAME 6-jackknife-${case} COMMAND ${CMAKE_COMMAND} "-DCMD=$<TARGET_FILE:6-jackknife>;${case}" -DEXPECTED=nonzero
    "-DTEXT=average sign of all bins, or of all bins but one, is zero" -P ${EXPECT_EXIT})
endforeach()
foreach(case one-bin no-bin)
  add_test(NAME 6-jackknife-${case} COMMAND ${CMAKE_COMMAND} "-DCMD=$<TARGET_FILE:6-jackknife>;${case}" -DEXPECTED=nonzero
    "-DTEXT=The jackknife needs at least two" -P ${EXPECT_EXIT})
endforeach()
# Max_SAC.out on synthetic data, each case in its own folder
find_package(Python3 REQUIRED COMPONENTS Interpreter)
foreach(case green grid restart covariance)
  add_test(NAME 7-maxent-${case} COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/maxent_checks.py
    ${CMAKE_CURRENT_SOURCE_DIR}/../../Analysis/Max_SAC.out ${case} ${CMAKE_CURRENT_BINARY_DIR}/7-maxent-${case}.run)
  set_tests_properties(7-maxent-${case} PROPERTIES TIMEOUT 600 ENVIRONMENT "OMP_NUM_THREADS=1")
endforeach()
