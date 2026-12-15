pimd_test(umbrella pimd_pathintegral_dynamics)
set(umbrella_test "${PYTHON_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/dynamics.py"
    "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
add_test(NAME pimd_umbrella_cli COMMAND ${umbrella_test})
set_tests_properties(pimd_umbrella_cli PROPERTIES TIMEOUT 180)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_umbrella_mpi COMMAND ${umbrella_test} "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_umbrella_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()
add_test(NAME pimd_umbrella_workflow COMMAND "${PYTHON_EXECUTABLE}" -B "${CMAKE_CURRENT_SOURCE_DIR}/workflow.py"
    "$<TARGET_FILE:psipimd>")
set_tests_properties(pimd_umbrella_workflow PROPERTIES WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1" TIMEOUT 240)
