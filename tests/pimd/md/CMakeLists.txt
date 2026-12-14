pimd_test(md_nve pimd_core pimd_md_dynamics)
pimd_test(md_nvt pimd_core pimd_md_dynamics)
pimd_test(hdf5 pimd_md_io pimd_models)

set(md_test "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/md.py" "$<TARGET_FILE:psipimd>"
    "${PROJECT_SOURCE_DIR}/docs/modules/pimd/doc_guide/examples/water-md.json")
foreach(case IN ITEMS cli restart)
    add_test(NAME pimd_md_${case} COMMAND ${md_test} ${case})
    set_tests_properties(pimd_md_${case} PROPERTIES TIMEOUT 180)
endforeach()
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_md_mpi COMMAND ${md_test} mpi "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_md_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()
