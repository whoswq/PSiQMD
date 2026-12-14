pimd_test(registry pimd_solvers pimd_models pimd_md)

set(startup "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/startup.py" "$<TARGET_FILE:psipimd>")
add_test(NAME pimd_startup COMMAND ${startup})
set_tests_properties(pimd_startup PROPERTIES TIMEOUT 120)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_mpi_startup COMMAND ${startup}
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_mpi_startup PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()
