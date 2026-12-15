add_library(pimd_analytic STATIC AnalyticModel.cpp)
target_link_libraries(pimd_analytic PUBLIC pimd_core)
