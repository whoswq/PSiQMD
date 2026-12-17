# Keep nonfinite checks and the scalar splitting order effective under icpx.
add_compile_options("$<$<COMPILE_LANG_AND_ID:CXX,Intel,IntelLLVM>:-fp-model;precise>")
find_package(HDF5 QUIET COMPONENTS C)
if(NOT HDF5_FOUND)
    # A relocated serial h5cc may refer to a compiler that is no longer installed.
    # Let FindHDF5 search that installation directly before failing configuration.
    if(HDF5_C_COMPILER_EXECUTABLE AND NOT HDF5_ROOT AND NOT DEFINED ENV{HDF5_ROOT})
        get_filename_component(_h5_bin "${HDF5_C_COMPILER_EXECUTABLE}" DIRECTORY)
        get_filename_component(HDF5_ROOT "${_h5_bin}" DIRECTORY)
    endif()
    find_package(HDF5 REQUIRED COMPONENTS C)
endif()
if(HDF5_VERSION VERSION_EQUAL "1.14.3")
    message(WARNING "Repeated checkpoint I/O retained memory with HDF5 1.14.3 in PSiQMD tests. "
                    "For frequent checkpoints or many trajectories, consider HDF5 1.14.4-3. "
                    "See docs/modules/pimd/doc_design/md-files.md.")
endif()
add_library(pimd_highfive INTERFACE)
target_include_directories(pimd_highfive SYSTEM INTERFACE "${PROJECT_SOURCE_DIR}/thirdpart/HighFive/include" ${HDF5_INCLUDE_DIRS})
set(pimd_hdf5_libraries ${HDF5_C_LIBRARIES})
# An explicit libm from h5cc would precede icpx's scalar math runtime.
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM" AND "imf" IN_LIST CMAKE_CXX_IMPLICIT_LINK_LIBRARIES
   AND "m" IN_LIST CMAKE_CXX_IMPLICIT_LINK_LIBRARIES)
    list(REMOVE_ITEM pimd_hdf5_libraries m -lm "${HDF5_C_LIBRARY_m}")
endif()
target_link_libraries(pimd_highfive INTERFACE ${pimd_hdf5_libraries})
install(FILES "${PROJECT_SOURCE_DIR}/thirdpart/HighFive/LICENSE" DESTINATION share/licenses/${PROJECT_NAME}/HighFive COMPONENT pimd)

add_library(pimd_parallel STATIC core/parallel/MpiRuntime.cpp)
target_include_directories(pimd_parallel PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(pimd_parallel PUBLIC MPIMod::MPI)

# Local execution and Cartesian MD require neither MPI nor HDF5.
add_library(pimd_core STATIC
    core/math/Matrix3.cpp
    core/math/PeriodicCell.cpp
    core/math/element.cpp
    core/math/physics.cpp
    core/math/random.cpp
    core/state/System.cpp
    core/evaluation/Evaluation.cpp
    core/control/AbstractSolver.cpp
    core/io/input.cpp
    core/io/snapshot.cpp)
target_include_directories(pimd_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
# All readers use the bundled header, including builds without MBX.
set(pimd_json_include "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/include")
target_include_directories(pimd_core SYSTEM PUBLIC "${pimd_json_include}")

add_library(pimd_evaluation STATIC cpprun/Trajectories.cpp)
target_link_libraries(pimd_evaluation PUBLIC pimd_core pimd_parallel)

add_library(pimd_io STATIC core/io/hdf5_io.cpp)
target_link_libraries(pimd_io PUBLIC pimd_core pimd_highfive)
target_compile_definitions(pimd_io PUBLIC H5_USE_110_API)

add_subdirectory(model)
add_subdirectory(solver)

add_executable(psipimd cpprun/psipimd.cpp cpprun/Simulation.cpp)
target_include_directories(psipimd PRIVATE "${PROJECT_BINARY_DIR}/generate")
target_link_libraries(psipimd PRIVATE pimd_evaluation pimd_solvers pimd_models gflags::gflags glog::glog)
set_target_properties(psipimd PROPERTIES INSTALL_RPATH_USE_LINK_PATH TRUE
    RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
install(TARGETS psipimd RUNTIME DESTINATION bin COMPONENT pimd)
install(FILES "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/LICENSE.MIT"
    "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/LICENSE.Apache-2.0"
    DESTINATION share/licenses/${PROJECT_NAME}/nlohmann_json COMPONENT pimd)
