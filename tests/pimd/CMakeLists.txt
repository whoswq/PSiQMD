add_custom_target(pimd_tests DEPENDS psipimd)

# Single-source tests use the same executable and CTest names across directories.
function(pimd_test name)
    add_executable(test_pimd_${name} ${name}.cpp)
    target_link_libraries(test_pimd_${name} PRIVATE ${ARGN})
    add_test(NAME pimd_${name} COMMAND test_pimd_${name})
    add_dependencies(pimd_tests test_pimd_${name})
endfunction()

add_subdirectory(core)
add_subdirectory(parallel)
add_subdirectory(runtime)
add_subdirectory(md)
add_subdirectory(pes)
add_subdirectory(generalff)
add_subdirectory(fluids)
add_subdirectory(analytic)
add_subdirectory(pathintegral)
