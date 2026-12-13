add_library(pimd_md_dynamics STATIC dynamics.cpp)
target_link_libraries(pimd_md_dynamics PUBLIC pimd_thermostat)

add_library(pimd_md_io STATIC input.cpp io/format.cpp io/trajectory.cpp io/checkpoint.cpp)
target_link_libraries(pimd_md_io PUBLIC pimd_md_dynamics pimd_initialization pimd_io PRIVATE pimd_models)

add_library(pimd_md STATIC run.cpp)
target_link_libraries(pimd_md PUBLIC pimd_evaluation pimd_md_io)
