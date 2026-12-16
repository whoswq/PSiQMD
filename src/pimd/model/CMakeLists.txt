add_library(pimd_periodic STATIC support/neighbor_list.cpp)
target_link_libraries(pimd_periodic PUBLIC pimd_core)

# Let Intel vectorize reductions and elementary functions in hot kernels.
# Keep NaN/Inf semantics, geometry bounds and time integration precise.
option(PSIPIMD_VECTOR_MATH "Use Intel vector math in Release force kernels" ON)
function(pimd_vector_math)
    if(PSIPIMD_VECTOR_MATH AND CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
        set_property(SOURCE ${ARGN} APPEND PROPERTY COMPILE_OPTIONS
            "$<$<CONFIG:Release,RelWithDebInfo>:-fp-model;fast=1;-fno-finite-math-only>")
    endif()
endfunction()

add_subdirectory(electrostatics)
add_subdirectory(pair)
add_subdirectory(analytic)
add_subdirectory(water)
add_subdirectory(generalff)
add_subdirectory(molecular_pes)
add_library(pimd_models STATIC ModelFactory.cpp)
target_link_libraries(pimd_models PUBLIC pimd_core PRIVATE pimd_pes pimd_generalff pimd_pair pimd_water pimd_analytic)

target_compile_definitions(pimd_models PUBLIC PSIPIMD_ENABLE_PACE=$<BOOL:${PSIPIMD_ENABLE_PACE}>)
if(PSIPIMD_ENABLE_PACE)
    add_subdirectory(pace)
    target_link_libraries(pimd_models PRIVATE pimd_pace)
endif()
