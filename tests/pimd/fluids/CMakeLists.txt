add_executable(test_pimd_fluid_points points.cpp)
target_link_libraries(test_pimd_fluid_points PRIVATE pimd_models)
add_dependencies(pimd_tests test_pimd_fluid_points)
add_test(NAME pimd_fluids COMMAND "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/reference.py"
    "$<TARGET_FILE:test_pimd_fluid_points>" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
set_tests_properties(pimd_fluids PROPERTIES ENVIRONMENT "OPENBLAS_NUM_THREADS=1;OMP_NUM_THREADS=1")

set(fluid_md "${PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/dynamics.py"
    "$<TARGET_FILE:psipimd>" "${PROJECT_SOURCE_DIR}" "$<BOOL:${PSIPIMD_ENABLE_HELPME}>")
add_test(NAME pimd_fluids_md COMMAND ${fluid_md})
set_tests_properties(pimd_fluids_md PROPERTIES TIMEOUT 180)
if(MPIEXEC_EXECUTABLE)
    add_test(NAME pimd_fluids_mpi COMMAND ${fluid_md} "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
        ${MPIEXEC_PREFLAGS} -- ${MPIEXEC_POSTFLAGS})
    set_tests_properties(pimd_fluids_mpi PROPERTIES TIMEOUT 180 PROCESSORS 4)
endif()

pimd_test(gemd pimd_pair)
target_compile_definitions(test_pimd_gemd PRIVATE FLUID_DATA="${CMAKE_CURRENT_SOURCE_DIR}")
pimd_test(reuse pimd_periodic)
pimd_test(electrostatics pimd_electrostatics)
pimd_test(water_modes pimd_electrostatics)
set_tests_properties(pimd_water_modes PROPERTIES ENVIRONMENT "OMP_NUM_THREADS=2;OMP_DYNAMIC=FALSE" PROCESSORS 2)
