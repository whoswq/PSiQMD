add_library(pimd_parallel STATIC core/parallel/runtime.cpp)
target_include_directories(pimd_parallel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(pimd_parallel PUBLIC MPIMod::MPI)

add_executable(psipimd cpprun/psipimd.cpp cpprun/startup.cpp core/input/layout.cpp)
target_include_directories(psipimd PRIVATE "${PROJECT_SOURCE_DIR}/generate" "${PROJECT_SOURCE_DIR}/thirdpart")
target_link_libraries(psipimd PRIVATE pimd_parallel gflags::gflags glog::glog)
set_target_properties(psipimd PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
install(TARGETS psipimd RUNTIME DESTINATION bin COMPONENT pimd)

# Method-independent contracts and local execution require no MPI or startup dependencies.
add_library(pimd_core STATIC
    core/system/system.cpp
    core/evaluation/local.cpp
    core/control/trajectory.cpp
    core/input/run_input.cpp)
target_include_directories(pimd_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")

# The pinned toml11 submodule includes the nlohmann JSON single header.
# Only the typed reader uses it. Keep the startup executable independently buildable.
target_include_directories(pimd_core SYSTEM PRIVATE
    "${PROJECT_SOURCE_DIR}/thirdpart/toml11/tests/extlib/json/single_include")

add_library(pimd_evaluation STATIC core/evaluation/group.cpp)
target_link_libraries(pimd_evaluation PUBLIC pimd_core pimd_parallel)
