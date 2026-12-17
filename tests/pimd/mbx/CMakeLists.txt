pimd_test(mbx pimd_models pimd_mbx_library)
target_sources(test_pimd_mbx PRIVATE native.cpp)
target_compile_definitions(test_pimd_mbx PRIVATE MBX_DATA="${CMAKE_CURRENT_SOURCE_DIR}/")
set_tests_properties(pimd_mbx PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1")
