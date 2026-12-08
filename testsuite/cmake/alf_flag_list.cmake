# alf_flag_list(<out> <flags> [LINK]): the space-separated flags of configure.sh (ALF_FLAGS_PROG, ALF_LIB) as a CMake
# list for target_compile_options (default) or target_link_libraries (LINK).
#
# CMake drops a repeated compile option and turns a bare word on the link line into -l<word>. Options that take the
# next word as their argument therefore stay together with it: "SHELL:<option> <argument>" for the compile options,
# one item "<option> <argument>" for the link line (CMake passes items starting with "-" to the linker unchanged).
# Without this the Intel ahead-of-time flags (ALF_INTEL_AOT=pvc:
# -Xopenmp-target-backend -device -Xopenmp-target-backend pvc) reached ifx as "-device pvc" (KNOWN_ISSUES T20-1).
set(ALF_FLAGS_WITH_ARGUMENT -Xopenmp-target-backend -Xopenmp-target -Xs -Xsycl-target-backend -Xlinker -Xclang
    -Xoffload-linker)

function(alf_flag_list out flags)
  string(REPLACE " " ";" words "${flags}")
  set(list "")
  set(pending "")
  foreach(w IN LISTS words)
    if(w STREQUAL "")
      continue()
    endif()
    if(pending)
      if("${ARGN}" STREQUAL "LINK")
        list(APPEND list "${pending} ${w}")
      else()
        list(APPEND list "SHELL:${pending} ${w}")
      endif()
      set(pending "")
    elseif(w IN_LIST ALF_FLAGS_WITH_ARGUMENT)
      set(pending "${w}")
    else()
      list(APPEND list "${w}")
    endif()
  endforeach()
  if(pending)
    list(APPEND list "${pending}")
  endif()
  set(${out} "${list}" PARENT_SCOPE)
endfunction()
