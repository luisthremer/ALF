# alf_flag_list(<out> <flags> [LINK]): the space-separated flags of configure.sh (ALF_FLAGS_PROG, ALF_LIB) as a CMake
# list for target_compile_options (default) or target_link_libraries (LINK).
function(alf_flag_list out flags)
  string(REPLACE " " ";" list "${flags}")
  set(${out} "${list}" PARENT_SCOPE)
endfunction()
