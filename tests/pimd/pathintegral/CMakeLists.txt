pimd_test(representation pimd_pathintegral_dynamics)
add_executable(test_pimd_path_npt npt_reference.cpp)
target_link_libraries(test_pimd_path_npt PRIVATE pimd_pathintegral_dynamics pimd_md_dynamics)
add_test(NAME pimd_path_npt COMMAND test_pimd_path_npt)
add_dependencies(pimd_tests test_pimd_path_npt)
pimd_test(nvt_reference pimd_pathintegral_dynamics)
pimd_test(estimators pimd_pathintegral_dynamics)
pimd_test(high_order pimd_pathintegral_dynamics)
target_include_directories(test_pimd_high_order SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/Eigen")

set(path_test "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/dynamics.py"
    "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
add_test(NAME pimd_path_cli COMMAND ${path_test})
set_tests_properties(pimd_path_cli PROPERTIES TIMEOUT 180)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_path_mpi COMMAND ${path_test} "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_path_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()
