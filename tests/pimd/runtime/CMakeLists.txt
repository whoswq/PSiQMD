pimd_test(registry pimd_solvers pimd_models pimd_md)

set(startup "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/startup.py" "$<TARGET_FILE:psipimd>")
add_test(NAME pimd_startup COMMAND ${startup})
set_tests_properties(pimd_startup PROPERTIES TIMEOUT 120)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_mpi_startup COMMAND ${startup}
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_mpi_startup PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()

if(PSIPIMD_ENABLE_PACE)
    add_test(NAME pimd_pace_cli COMMAND "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/external.py"
        "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
    set_tests_properties(pimd_pace_cli PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
        TIMEOUT 120)
endif()
