# Runs CMD (a ;-list) and fails unless its exit status equals EXPECTED ("nonzero": any status but 0) and, if TEXT is
# given, its output matches that regular expression. Do not add PASS_REGULAR_EXPRESSION, WILL_FAIL or
# FAIL_REGULAR_EXPRESSION to such a test: the first replaces the exit status, the second inverts the verdict (#283).
# Usage: cmake -DCMD=<prog;args> -DEXPECTED=<n> [-DTEXT=<regex>] [-DENVVAR=NAME=VALUE] -P expect_exit.cmake
if(DEFINED ENVVAR)
  string(FIND "${ENVVAR}" "=" pos)
  string(SUBSTRING "${ENVVAR}" 0 ${pos} name)
  math(EXPR pos "${pos} + 1")
  string(SUBSTRING "${ENVVAR}" ${pos} -1 value)
  set(ENV{${name}} "${value}")
endif()
execute_process(COMMAND ${CMD} RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
message("${out}${err}")
if("${EXPECTED}" STREQUAL "nonzero")
  if("${rc}" STREQUAL "0")
    message(FATAL_ERROR "exit status 0, expected a failure")
  endif()
elseif(NOT "${rc}" STREQUAL "${EXPECTED}")
  message(FATAL_ERROR "exit status '${rc}', expected '${EXPECTED}'")
endif()
message("exit status ${rc} as expected")
if(DEFINED TEXT AND NOT "${out}${err}" MATCHES "${TEXT}")
  message(FATAL_ERROR "the output does not match '${TEXT}'")
endif()
