foreach(test IN ITEMS cyclic_reference ppi_source double_well analysis)
    add_test(NAME pimd_free_energy_${test}
        COMMAND "${PYTHON_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/${test}.py")
    set_tests_properties(pimd_free_energy_${test} PROPERTIES
        WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1"
        TIMEOUT 120)
endforeach()
