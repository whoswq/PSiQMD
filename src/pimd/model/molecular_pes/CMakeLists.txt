# The 12- and 21-direction Tapenade drivers share a serial byte stack.
foreach(directions IN ITEMS 12 21)
    configure_file(support/diffsizes.f90.in diffsizes_${directions}.f90 @ONLY)
endforeach()
add_library(pimd_molecular_kernels STATIC
    support/adBuffer.f support/adStack.c support/status.f90
    "${CMAKE_CURRENT_BINARY_DIR}/diffsizes_12.f90"
    "${CMAKE_CURRENT_BINARY_DIR}/diffsizes_21.f90"
    h2o/h2opot.f90 h2o2/pes_h2o2_ad.f90 ch2o/pes_h2co_ad.f90
    ch4/ch4constants.f90 ch4/ch4pes.f90
    nh3/NH3-potential.f90
    h5o2/h5o2coef.f90 h5o2/h5o2pes_b_dv.f90
    h5o2/h5o2pes_ad.f90 h5o2/h5o2pes_value_b_dag.f90)
# Preserve the reduction order in the long H5O2 fit and its reverse DAG.
target_compile_options(pimd_molecular_kernels PRIVATE
    "$<$<COMPILE_LANG_AND_ID:Fortran,Intel,IntelLLVM>:-fp-model;precise>")
# GNU vectorization of the distance reductions perturbs the fitted gradient
# enough to violate the original finite-difference translation check.
set_property(SOURCE h5o2/h5o2pes_b_dv.f90 APPEND PROPERTY COMPILE_OPTIONS
    "$<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fno-tree-vectorize>")
set_target_properties(pimd_molecular_kernels PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/modules")
target_include_directories(pimd_molecular_kernels PRIVATE nh3 "${CMAKE_CURRENT_BINARY_DIR}/modules")
set_property(SOURCE nh3/NH3-potential.f90 APPEND PROPERTY
    OBJECT_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/nh3/NH3-potential-dag.inc")

add_library(pimd_pes STATIC PeroxideReference.cpp SmallMoleculeModel.cpp MolecularSpecies.cpp)
target_link_libraries(pimd_pes PUBLIC pimd_core PRIVATE pimd_molecular_kernels)
