add_library(pimd_thermostat STATIC thermostat/Langevin.cpp)
target_link_libraries(pimd_thermostat PUBLIC pimd_core)
add_library(pimd_barostat STATIC
    barostat/Barostat.cpp barostat/CellUpdate.cpp barostat/Pressure.cpp)
target_link_libraries(pimd_barostat PUBLIC pimd_thermostat)
add_library(pimd_initialization STATIC Initialization.cpp)
target_link_libraries(pimd_initialization PUBLIC pimd_core)

add_subdirectory(cv)
add_subdirectory(bias)
add_subdirectory(pathintegral)
add_subdirectory(md)

add_library(pimd_solvers STATIC SolverFactory.cpp)
target_link_libraries(pimd_solvers PUBLIC pimd_core PRIVATE pimd_md pimd_pathintegral)
