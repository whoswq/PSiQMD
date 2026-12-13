# Keep nonfinite checks and the scalar splitting order effective under icpx.
add_compile_options("$<$<COMPILE_LANG_AND_ID:CXX,Intel,IntelLLVM>:-fp-model;precise>")
find_package(HDF5 REQUIRED COMPONENTS C)
add_library(pimd_highfive INTERFACE)
target_include_directories(pimd_highfive SYSTEM INTERFACE "${PROJECT_SOURCE_DIR}/thirdpart/HighFive/include" ${HDF5_INCLUDE_DIRS})
target_link_libraries(pimd_highfive INTERFACE ${HDF5_C_LIBRARIES})
install(FILES "${PROJECT_SOURCE_DIR}/thirdpart/HighFive/LICENSE" DESTINATION share/licenses/${PROJECT_NAME}/HighFive COMPONENT pimd)

add_library(pimd_parallel STATIC core/parallel/runtime.cpp)
target_include_directories(pimd_parallel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(pimd_parallel PUBLIC MPIMod::MPI)

# Method-independent contracts and local execution require no MPI or startup dependencies.
add_library(pimd_core STATIC
    core/math/random.cpp
    solver/md/dynamics.cpp
    solver/thermostat/langevin.cpp
    core/state/system.cpp
    core/evaluation/local.cpp
    core/control/trajectory.cpp
    core/io/input.cpp
    core/io/snapshot.cpp)
target_include_directories(pimd_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
# Vendored nlohmann JSON 3.11.3 is private to the input reader.
target_include_directories(pimd_core SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/include")

add_library(pimd_evaluation STATIC core/evaluation/group.cpp)
target_link_libraries(pimd_evaluation PUBLIC pimd_core pimd_parallel)

add_executable(psipimd cpprun/psipimd.cpp cpprun/startup.cpp)
target_include_directories(psipimd PRIVATE "${PROJECT_SOURCE_DIR}/generate")
target_link_libraries(psipimd PRIVATE pimd_core pimd_parallel gflags::gflags glog::glog)
set_target_properties(psipimd PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
install(TARGETS psipimd RUNTIME DESTINATION bin COMPONENT pimd)
install(FILES "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/LICENSE.MIT"
    DESTINATION share/licenses/${PROJECT_NAME}/nlohmann_json COMPONENT pimd)
add_subdirectory(model/molecular_pes)

add_library(pimd_io STATIC core/io/hdf5.cpp core/io/restart.cpp core/io/trajectory.cpp)
target_link_libraries(pimd_io PUBLIC pimd_core PRIVATE pimd_highfive)
target_compile_definitions(pimd_io PRIVATE H5_USE_110_API)
