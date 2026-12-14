pimd_test(md_state pimd_md_dynamics)
pimd_test(md_nve pimd_core pimd_md_dynamics)
pimd_test(md_nvt pimd_core pimd_md_dynamics)
pimd_test(npt_math pimd_md_dynamics)
pimd_test(npt_reference pimd_md_dynamics)
pimd_test(npt_ensemble pimd_md_dynamics)
# Select the configured MPI headers before any bundled with HDF5.
pimd_test(npt_restart pimd_evaluation pimd_md pimd_io)
pimd_test(hdf5 pimd_md_io pimd_io pimd_models)

set(md_test "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/md.py" "$<TARGET_FILE:psipimd>"
    "${PROJECT_SOURCE_DIR}/docs/modules/pimd/doc_guide/examples/water-md.json")
set(npt_test "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/npt.py"
    "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
add_test(NAME pimd_npt_cli COMMAND ${npt_test})
set_tests_properties(pimd_npt_cli PROPERTIES TIMEOUT 180)
foreach(case IN ITEMS cli restart)
    add_test(NAME pimd_md_${case} COMMAND ${md_test} ${case})
    set_tests_properties(pimd_md_${case} PROPERTIES TIMEOUT 180)
endforeach()
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_npt_mpi COMMAND ${npt_test} "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_npt_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
    add_test(NAME pimd_md_mpi COMMAND ${md_test} mpi "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_md_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()
