add_subdirectory(molecular_pes)
add_library(pimd_models STATIC ModelFactory.cpp)
target_link_libraries(pimd_models PUBLIC pimd_core PRIVATE pimd_pes)
