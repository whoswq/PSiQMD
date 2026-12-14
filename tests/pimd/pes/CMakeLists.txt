foreach(case IN ITEMS smallmol_derivatives nh3 h5o2)
    pimd_test(${case} pimd_pes)
endforeach()

add_executable(test_pimd_smallmol smallmol.cpp)
target_link_libraries(test_pimd_smallmol PRIVATE pimd_pes)
target_include_directories(test_pimd_smallmol SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/include")
add_test(NAME pimd_smallmol COMMAND test_pimd_smallmol
    "${CMAKE_CURRENT_SOURCE_DIR}/historical.json" "${CMAKE_CURRENT_SOURCE_DIR}/opendf.json")
add_dependencies(pimd_tests test_pimd_smallmol)

add_executable(test_pimd_h5o2_stability stability.cpp)
target_include_directories(test_pimd_h5o2_stability SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/Eigen")
target_link_libraries(test_pimd_h5o2_stability PRIVATE pimd_pes pimd_md_dynamics)
add_test(NAME pimd_h5o2_stability COMMAND test_pimd_h5o2_stability)
add_dependencies(pimd_tests test_pimd_h5o2_stability)
