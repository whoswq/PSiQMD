add_library(pimd_generalff STATIC
    GeneralFFModel.cpp
    topology_builder.cpp
    readers/amber_reader.cpp
    readers/gromacs_reader.cpp)
target_link_libraries(pimd_generalff PUBLIC pimd_core PRIVATE pimd_periodic pimd_electrostatics)
target_compile_options(pimd_generalff PRIVATE
    "$<$<CXX_COMPILER_ID:GNU,Clang,IntelLLVM>:-fopenmp-simd>")
