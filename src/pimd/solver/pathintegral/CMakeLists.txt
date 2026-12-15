add_library(pimd_pathintegral_dynamics STATIC
    Representation.cpp PimdSolverState.cpp Action.cpp Estimator.cpp
    PimdNvtIntegrator.cpp PimdNptIntegrator.cpp)
target_include_directories(pimd_pathintegral_dynamics SYSTEM PRIVATE "${PROJECT_SOURCE_DIR}/thirdpart/Eigen")
target_link_libraries(pimd_pathintegral_dynamics PUBLIC pimd_barostat pimd_bias)
add_library(pimd_pathintegral_io STATIC io/PimdInput.cpp io/PimdIO.cpp io/UmbrellaWriter.cpp)
target_link_libraries(pimd_pathintegral_io PUBLIC pimd_pathintegral_dynamics pimd_initialization PRIVATE pimd_io)
add_library(pimd_pathintegral STATIC PimdSolver.cpp)
target_link_libraries(pimd_pathintegral PUBLIC pimd_pathintegral_io)
