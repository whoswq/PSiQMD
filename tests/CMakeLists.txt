add_test(NAME documentation COMMAND "${PYTHON_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/docs/check_docs.py")

if(TARGET ${SHARED_TARGET})
    add_subdirectory(nad/unittest)
endif()
if(TARGET psipimd)
    add_subdirectory(pimd)
endif()
