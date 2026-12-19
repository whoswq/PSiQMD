pimd_test(registry pimd_solvers pimd_models pimd_md)
pimd_test(recovery pimd_evaluation pimd_solvers pimd_io)
set_tests_properties(pimd_recovery PROPERTIES TIMEOUT 30)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_recovery_mpi COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" 3
        ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:test_pimd_recovery>" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_recovery_mpi PROPERTIES TIMEOUT 45 PROCESSORS 3)
endif()

set(startup "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/startup.py" "$<TARGET_FILE:psipimd>")
add_test(NAME pimd_startup COMMAND ${startup})
set_tests_properties(pimd_startup PROPERTIES TIMEOUT 120)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_mpi_startup COMMAND ${startup}
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_mpi_startup PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()

# External adapters must also work through the executable and published file formats.
foreach(name IN ITEMS python qm mbx pace)
    string(TOUPPER "${name}" backend)
    if(PSIPIMD_ENABLE_${backend})
        set(driver "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/external.py" "${name}"
            "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
        set(threads "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1")
        add_test(NAME pimd_${name}_cli COMMAND ${driver})
        set_tests_properties(pimd_${name}_cli PROPERTIES ENVIRONMENT "${threads}" TIMEOUT 120)
        if(MPIEXEC_EXECUTABLE AND (name STREQUAL "python" OR name STREQUAL "qm"))
            add_test(NAME pimd_${name}_mpi COMMAND ${driver} "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
                ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
            set_tests_properties(pimd_${name}_mpi PROPERTIES ENVIRONMENT "${threads}" TIMEOUT 180 PROCESSORS 4)
        endif()
    endif()
endforeach()
