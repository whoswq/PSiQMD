foreach(case IN ITEMS smallmol_derivatives nh3 h5o2)
    add_executable(test_pimd_${case} ${case}.cpp)
    target_link_libraries(test_pimd_${case} PRIVATE pimd_pes)
    add_test(NAME pimd_${case} COMMAND test_pimd_${case})
    add_dependencies(pimd_tests test_pimd_${case})
endforeach()

add_executable(test_pimd_smallmol smallmol.cpp)
target_link_libraries(test_pimd_smallmol PRIVATE pimd_pes)
target_include_directories(test_pimd_smallmol SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/nlohmann_json/include")
add_test(NAME pimd_smallmol COMMAND test_pimd_smallmol
    "${CMAKE_CURRENT_SOURCE_DIR}/historical.json" "${CMAKE_CURRENT_SOURCE_DIR}/opendf.json")
add_dependencies(pimd_tests test_pimd_smallmol)
