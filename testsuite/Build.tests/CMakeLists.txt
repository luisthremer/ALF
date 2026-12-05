# Build tooling: gen_deps.py finds sources in sub-folders (ticket luisthremer/ALF#4)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_test(NAME gen-deps-subfolders COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/gen_deps_subfolders.py)
