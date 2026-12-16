pimd_test(pace pimd_models)
target_compile_definitions(test_pimd_pace PRIVATE PACE_DATA="${CMAKE_CURRENT_SOURCE_DIR}/")
set_tests_properties(pimd_pace PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" PROCESSORS 2)
foreach(system IN ITEMS water cu)
    add_test(NAME pimd_pace_${system} COMMAND test_pimd_pace ${system})
    set_tests_properties(pimd_pace_${system} PROPERTIES SKIP_RETURN_CODE 77
        ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" PROCESSORS 2)
endforeach()
