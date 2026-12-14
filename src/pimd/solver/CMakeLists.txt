add_library(pimd_thermostat STATIC thermostat/Langevin.cpp)
target_link_libraries(pimd_thermostat PUBLIC pimd_core)
add_library(pimd_barostat STATIC
    barostat/Barostat.cpp barostat/Isotropic.cpp barostat/Flexible.cpp barostat/Pressure.cpp)
target_link_libraries(pimd_barostat PUBLIC pimd_thermostat)
add_library(pimd_initialization STATIC Initialization.cpp)
target_link_libraries(pimd_initialization PUBLIC pimd_core)

add_library(pimd_ring_input STATIC ring_polymer/RingPolymerInput.cpp)
target_link_libraries(pimd_ring_input PUBLIC pimd_initialization pimd_thermostat pimd_models)
add_subdirectory(md)

add_library(pimd_solvers STATIC SolverFactory.cpp)
target_link_libraries(pimd_solvers PUBLIC pimd_evaluation PRIVATE pimd_md)
