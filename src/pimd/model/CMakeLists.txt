add_library(pimd_periodic STATIC support/PeriodicCell.cpp support/neighbor_list.cpp)
target_link_libraries(pimd_periodic PUBLIC pimd_core)

add_subdirectory(electrostatics)
add_subdirectory(generalff)
add_subdirectory(molecular_pes)
add_library(pimd_models STATIC ModelFactory.cpp)
target_link_libraries(pimd_models PUBLIC pimd_core PRIVATE pimd_pes pimd_generalff)
