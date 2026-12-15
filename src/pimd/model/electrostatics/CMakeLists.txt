option(PSIPIMD_ENABLE_HELPME "Build the compressed PME backend with double precision FFTW" OFF)
add_library(pimd_electrostatics STATIC ewald.cpp pme.cpp)
target_link_libraries(pimd_electrostatics PUBLIC pimd_core PRIVATE pimd_periodic)
target_compile_definitions(pimd_electrostatics PUBLIC PSIPIMD_ENABLE_HELPME=$<BOOL:${PSIPIMD_ENABLE_HELPME}>)
if(PSIPIMD_ENABLE_HELPME)
    find_package(OpenMP REQUIRED COMPONENTS CXX)
else()
    find_package(OpenMP QUIET COMPONENTS CXX)
endif()
if(OpenMP_CXX_FOUND)
    target_link_libraries(pimd_electrostatics PRIVATE OpenMP::OpenMP_CXX)
endif()
if(PSIPIMD_ENABLE_HELPME)
    find_package(FFTWMod REQUIRED)
    set(helpme "${PROJECT_SOURCE_DIR}/thirdpart/helpme")
    set(generated "${CMAKE_CURRENT_BINARY_DIR}/generated")
    # Keep the upstream header intact. Patch only the build-tree copy.
    add_custom_command(OUTPUT "${generated}/psiqmd_native_helpme.h"
        COMMAND "${PYTHON_EXECUTABLE}" "${helpme}/prepare_helpme.py"
            --input "${helpme}/helpme_standalone.h" --output "${generated}/psiqmd_native_helpme.h"
        DEPENDS "${helpme}/prepare_helpme.py" "${helpme}/helpme_standalone.h" "${helpme}/helpme_compressed_efv.inc"
        VERBATIM)
    target_sources(pimd_electrostatics PRIVATE "${generated}/psiqmd_native_helpme.h")
    target_include_directories(pimd_electrostatics SYSTEM PRIVATE "${generated}")
    target_compile_definitions(pimd_electrostatics PRIVATE
        HAVE_BLAS=0 HAVE_MKL=0 HAVE_MPI=0 HAVE_FFTWF=0 HAVE_FFTWD=1 HAVE_FFTWL=0)
    target_link_libraries(pimd_electrostatics PRIVATE FFTWMod::FFTW)
    install(FILES "${helpme}/LICENSE" DESTINATION share/licenses/${PROJECT_NAME}/helpme COMPONENT pimd)
endif()
pimd_vector_math(ewald.cpp pme.cpp)
