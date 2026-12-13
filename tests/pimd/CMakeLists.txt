add_executable(test_pimd_partition partition.cpp)
target_link_libraries(test_pimd_partition PRIVATE pimd_parallel)
add_test(NAME pimd_partition COMMAND test_pimd_partition)

set(startup "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/startup.py" "$<TARGET_FILE:psipimd>")
add_test(NAME pimd_startup COMMAND ${startup})
set_tests_properties(pimd_startup PROPERTIES TIMEOUT 120)

add_executable(test_pimd_parallel parallel.cpp group_evaluation.cpp)
target_link_libraries(test_pimd_parallel PRIVATE pimd_evaluation)
add_test(NAME pimd_no_para COMMAND test_pimd_parallel no_para)
set_tests_properties(pimd_no_para PROPERTIES TIMEOUT 30)

if(MPIEXEC_EXECUTABLE)
    function(pimd_mpi_case name ranks)
        add_test(NAME pimd_${name} COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${ranks}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:test_pimd_parallel>" ${MPIEXEC_POSTFLAGS} "${name}")
        set_tests_properties(pimd_${name} PROPERTIES TIMEOUT 45 PROCESSORS ${ranks})
    endfunction()
    pimd_mpi_case(traj_para 4)
    pimd_mpi_case(calc_para 3)
    pimd_mpi_case(calc_empty 4)
    pimd_mpi_case(hybrid_empty 4)
    pimd_mpi_case(hybrid_para 8)

    add_test(NAME pimd_mpi_startup COMMAND ${startup}
        "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_mpi_startup PROPERTIES TIMEOUT 180 PROCESSORS 4)
else()
    message(WARNING "MPI launcher missing. Multi-process PIMD tests cannot run.")
endif()

add_custom_target(pimd_tests DEPENDS psipimd test_pimd_partition test_pimd_parallel)
foreach(case IN ITEMS evaluation data control restart math md_nve md_nvt)
    add_executable(test_pimd_${case} ${case}.cpp)
    target_link_libraries(test_pimd_${case} PRIVATE pimd_core)
    add_test(NAME pimd_${case} COMMAND test_pimd_${case})
    add_dependencies(pimd_tests test_pimd_${case})
endforeach()
add_subdirectory(pes)

add_executable(test_pimd_h5o2_stability pes/stability.cpp)
target_include_directories(test_pimd_h5o2_stability SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/Eigen")
target_link_libraries(test_pimd_h5o2_stability PRIVATE pimd_pes)
add_test(NAME pimd_h5o2_stability COMMAND test_pimd_h5o2_stability)
add_dependencies(pimd_tests test_pimd_h5o2_stability)

add_executable(test_pimd_hdf5 hdf5.cpp)
target_link_libraries(test_pimd_hdf5 PRIVATE pimd_io)
add_test(NAME pimd_hdf5 COMMAND test_pimd_hdf5)
add_dependencies(pimd_tests test_pimd_hdf5)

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
