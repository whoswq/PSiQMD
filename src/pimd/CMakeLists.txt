add_library(pimd_parallel STATIC core/parallel.cpp)
target_include_directories(pimd_parallel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/core")
target_link_libraries(pimd_parallel PUBLIC MPIMod::MPI)

add_executable(psipimd cpprun/psipimd.cpp core/parameters.cpp core/startup.cpp)
target_include_directories(psipimd PRIVATE "${PROJECT_SOURCE_DIR}/generate" "${PROJECT_SOURCE_DIR}/thirdpart")
target_link_libraries(psipimd PRIVATE pimd_parallel gflags::gflags glog::glog)
set_target_properties(psipimd PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
install(TARGETS psipimd RUNTIME DESTINATION bin COMPONENT pimd)
