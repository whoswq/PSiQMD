add_library(pimd_pair STATIC
    LatticeInitialization.cpp
    PairEvaluation.cpp
    LiquidNeModel.cpp
    LennardJonesGemd.cpp
    LennardJonesModel.cpp
    SilveraGoldmanModel.cpp)
target_link_libraries(pimd_pair PUBLIC pimd_core PRIVATE pimd_periodic)
target_compile_options(pimd_pair PRIVATE
    "$<$<CXX_COMPILER_ID:GNU,Clang,IntelLLVM>:-fopenmp-simd>")
pimd_vector_math(PairEvaluation.cpp)
