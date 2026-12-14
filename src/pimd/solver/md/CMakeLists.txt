add_library(pimd_md_dynamics STATIC MdSolverState.cpp NvtIntegrator.cpp NptIntegrator.cpp)
target_link_libraries(pimd_md_dynamics PUBLIC pimd_barostat)

add_library(pimd_md_io STATIC io/MdInput.cpp io/MdIO.cpp io/NptIO.cpp)
target_link_libraries(pimd_md_io PUBLIC pimd_md_dynamics pimd_initialization pimd_io)

add_library(pimd_md STATIC MdSolver.cpp)
target_link_libraries(pimd_md PUBLIC pimd_evaluation pimd_md_io)
