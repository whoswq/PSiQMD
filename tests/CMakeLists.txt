add_subdirectory(unittest)

add_test(NAME documentation COMMAND "${PYTHON_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/docs/check_docs.py")

if(TARGET psinad_mpi AND MPIEXEC_EXECUTABLE)
    add_test(NAME mpi_trajectories COMMAND "${PYTHON_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/mpi_trajectories.py" "$<TARGET_FILE:psinad>" "$<TARGET_FILE:psisamp>"
        "$<TARGET_FILE:psinad_mpi>" "$<TARGET_FILE:psisamp_mpi>"
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 2 ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(mpi_trajectories PROPERTIES PROCESSORS 2 TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
endif()
