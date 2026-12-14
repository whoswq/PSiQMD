add_executable(test_pimd_generalff periodic.cpp)
target_link_libraries(test_pimd_generalff PRIVATE pimd_models)
target_compile_definitions(test_pimd_generalff PRIVATE PSIPIMD_ENABLE_HELPME=$<BOOL:${PSIPIMD_ENABLE_HELPME}>)
add_dependencies(pimd_tests test_pimd_generalff)
add_test(NAME pimd_generalff COMMAND test_pimd_generalff "${CMAKE_CURRENT_SOURCE_DIR}/data")

add_executable(test_pimd_generalff_triclinic triclinic.cpp)
target_link_libraries(test_pimd_generalff_triclinic PRIVATE pimd_periodic)
add_dependencies(pimd_tests test_pimd_generalff_triclinic)
add_test(NAME pimd_generalff_triclinic COMMAND test_pimd_generalff_triclinic)

set(generalff_md "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/periodic.py"
    "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
add_test(NAME pimd_generalff_md COMMAND ${generalff_md})
set_tests_properties(pimd_generalff_md PROPERTIES TIMEOUT 120)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_generalff_mpi COMMAND ${generalff_md}
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_generalff_mpi PROPERTIES TIMEOUT 120 PROCESSORS 4)
endif()

add_executable(test_pimd_single_point single_point.cpp)
target_link_libraries(test_pimd_single_point PRIVATE pimd_models)
add_dependencies(pimd_tests test_pimd_single_point)
add_test(NAME pimd_generalff_points COMMAND "${PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/compare.py" "$<TARGET_FILE:test_pimd_single_point>")
add_test(NAME pimd_generalff_triclinic_reference COMMAND "${PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/triclinic_reference.py" "$<TARGET_FILE:test_pimd_single_point>"
    "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
if(PSIPIMD_ENABLE_HELPME)
    set_tests_properties(pimd_generalff_triclinic_reference PROPERTIES
        PROCESSORS 4 ENVIRONMENT "OMP_DYNAMIC=FALSE;OMP_THREAD_LIMIT=4")
endif()
