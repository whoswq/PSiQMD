add_library(pimd_thermostat STATIC thermostat/langevin.cpp thermostat/input.cpp)
target_link_libraries(pimd_thermostat PUBLIC pimd_core)
add_library(pimd_initialization STATIC initialization.cpp)
target_link_libraries(pimd_initialization PUBLIC pimd_core)

add_library(pimd_ring_input STATIC ring_polymer/input.cpp)
target_link_libraries(pimd_ring_input PUBLIC pimd_initialization pimd_thermostat pimd_models)
add_subdirectory(md)

add_library(pimd_solvers STATIC registry.cpp)
target_link_libraries(pimd_solvers PUBLIC pimd_evaluation PRIVATE pimd_md)
