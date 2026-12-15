add_library(pimd_cv STATIC ScalarCollectiveVariable.cpp CvRegistry.cpp)
target_link_libraries(pimd_cv PUBLIC pimd_core)
