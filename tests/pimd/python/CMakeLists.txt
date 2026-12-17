set(python_environment "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1;OPENMM_CPU_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
if(PSIPIMD_ENABLE_PYTHON)
    add_executable(test_pimd_python python.cpp)
    target_link_libraries(test_pimd_python PRIVATE pimd_models pybind11::embed)
    target_compile_definitions(test_pimd_python PRIVATE
        CALLBACKS_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
        EXAMPLE_DIR="${PROJECT_SOURCE_DIR}/docs/modules/pimd/doc_guide/examples/python")
    add_dependencies(pimd_tests test_pimd_python)
    foreach(scenario IN ITEMS scalar batch periodic periodic_batch invalid legacy external torch torch_cuda)
        add_test(NAME pimd_python_${scenario} COMMAND test_pimd_python ${scenario})
        set_tests_properties(pimd_python_${scenario} PROPERTIES ENVIRONMENT "${python_environment}" TIMEOUT 90)
    endforeach()
    set_tests_properties(pimd_python_torch pimd_python_torch_cuda PROPERTIES SKIP_RETURN_CODE 77)
endif()
if(PSIPIMD_ENABLE_PYOPENMM)
    add_test(NAME pimd_pyopenmm_cli COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/pyopenmm_cli.py"
        "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}")
    set_tests_properties(pimd_pyopenmm_cli PROPERTIES ENVIRONMENT "${python_environment}" TIMEOUT 120 SKIP_RETURN_CODE 77)
endif()
