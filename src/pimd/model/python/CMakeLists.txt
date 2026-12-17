add_library(pimd_python STATIC PythonModel.cpp)
target_link_libraries(pimd_python PUBLIC pimd_core PRIVATE pybind11::embed Python3::Python Python3::NumPy)
target_include_directories(pimd_python PRIVATE "${CMAKE_CURRENT_BINARY_DIR}")
target_compile_definitions(pimd_python PRIVATE
    PSIPIMD_PYTHON_EXECUTABLE="${Python3_EXECUTABLE}"
    PSIPIMD_ENABLE_PYTHON=$<BOOL:${PSIPIMD_ENABLE_PYTHON}>
    PSIPIMD_ENABLE_PYOPENMM=$<BOOL:${PSIPIMD_ENABLE_PYOPENMM}>)

# Embed the enabled bridges so an installed executable never imports from the source tree.
foreach(bridge IN ITEMS Python PyOpenMM)
    string(TOUPPER "${bridge}" option)
    if(PSIPIMD_ENABLE_${option})
        set(source "${CMAKE_CURRENT_SOURCE_DIR}/${bridge}.py")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${source}")
        file(READ "${source}" ${bridge}_SOURCE)
    endif()
endforeach()
configure_file(PythonSources.h.in PythonSources.h @ONLY)
install(FILES "${PROJECT_SOURCE_DIR}/thirdpart/pybind11/LICENSE"
    DESTINATION share/licenses/${PROJECT_NAME}/pybind11 COMPONENT pimd)
