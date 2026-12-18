pimd_test(mbx pimd_models pimd_mbx_library)
target_sources(test_pimd_mbx PRIVATE native.cpp)
target_compile_definitions(test_pimd_mbx PRIVATE MBX_DATA="${CMAKE_CURRENT_SOURCE_DIR}/")
set_tests_properties(pimd_mbx PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")

# Requires the MBX-gpu installation, runtime plugin and frozen 2048-water inputs.
add_executable(test_pimd_mbx_cuda EXCLUDE_FROM_ALL cuda.cpp)
target_link_libraries(test_pimd_mbx_cuda PRIVATE pimd_mbx pimd_md_dynamics)

# Requires the native water batch plugin and 256-water NPT example.
add_executable(test_pimd_mbx_batch EXCLUDE_FROM_ALL batch.cpp)
target_link_libraries(test_pimd_mbx_batch PRIVATE pimd_mbx)
