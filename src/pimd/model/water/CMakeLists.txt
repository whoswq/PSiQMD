add_library(pimd_water STATIC
    FlexibleWaterModel.cpp
    WaterGeometry.cpp
    WaterInput.cpp
    WaterElectrostatics.cpp)
target_link_libraries(pimd_water PUBLIC pimd_core PRIVATE pimd_periodic pimd_electrostatics)
target_compile_options(pimd_water PRIVATE
    "$<$<CXX_COMPILER_ID:GNU,Clang,IntelLLVM>:-fopenmp-simd>")
pimd_vector_math(WaterElectrostatics.cpp)
