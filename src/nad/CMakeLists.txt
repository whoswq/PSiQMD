# Only the NAD module needs the generated variable declarations.
execute_process(
    COMMAND "${PYTHON_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/generate_helper/generate_varlist_header.py"
        "${CMAKE_CURRENT_SOURCE_DIR}/core/src/vars_list.cpp" "${PROJECT_SOURCE_DIR}/generate/vars_list.h"
    RESULT_VARIABLE result
)
if(NOT result EQUAL 0)
    message(FATAL_ERROR "Failed to generate NAD variable declarations")
endif()

set(PSINAD_SOURCE_SUBDIRS core kernels models solvers)
set(NAD_INCLUDE_DIRS
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}/generate
    ${PROJECT_SOURCE_DIR}/thirdpart
    ${PROJECT_SOURCE_DIR}/thirdpart/Eigen
    ${PROJECT_SOURCE_DIR}/thirdpart/filesystem/include
)
file(GLOB SOURCE_FILES "${PROJECT_SOURCE_DIR}/thirdpart/fparser/*.cpp")
foreach(subdir IN LISTS PSINAD_SOURCE_SUBDIRS)
    file(GLOB_RECURSE sources "${subdir}/src/*.cpp" "${subdir}/src/*.h" "${subdir}/include/*.h")
    list(APPEND SOURCE_FILES ${sources})
    list(APPEND NAD_INCLUDE_DIRS "${CMAKE_CURRENT_SOURCE_DIR}/${subdir}/include")
endforeach()

set_source_files_properties(core/src/linalg.cpp core/src/linalg_1.cpp PROPERTIES COMPILE_FLAGS "-DHAVE_SSE2=1")

if(PSINAD_BUILD_SHARED_LIB)
    add_library(${SHARED_TARGET} SHARED ${SOURCE_FILES})
    set_target_properties(${SHARED_TARGET} PROPERTIES
        LINK_FLAGS "${EXTRA_LINK_FLAGS}"
        COMPILE_FLAGS "${EXTRA_COMPILE_FLAGS} -DPSINAD_BUILDING_SHARED_LIBRARY -DPTHREAD_BUILDING_SHARED_LIBRARY"
        SOVERSION "${PSINAD_MAJOR_VERSION}.${PSINAD_MINOR_VERSION}")
endif()

if(PSINAD_BUILD_STATIC_LIB)
    add_library(${STATIC_TARGET} STATIC ${SOURCE_FILES})
    set_target_properties(${STATIC_TARGET} PROPERTIES
        LINK_FLAGS "${EXTRA_LINK_FLAGS}"
        COMPILE_FLAGS "${EXTRA_COMPILE_FLAGS} -DPSINAD_BUILDING_STATIC_LIBRARY -DPTHREAD_BUILDING_STATIC_LIBRARY")
endif()

if(NOT APPLE AND NOT MSVC)
    find_library(DL_LIBRARY dl)
    if(DL_LIBRARY)
        if(PSINAD_BUILD_SHARED_LIB)
            target_link_libraries(${SHARED_TARGET} PRIVATE ${DL_LIBRARY} ${PTHREADS_LIB})
        endif()
        if(PSINAD_BUILD_STATIC_LIB)
            target_link_libraries(${STATIC_TARGET} PRIVATE ${DL_LIBRARY} ${PTHREADS_LIB})
        endif()
        mark_as_advanced(DL_LIBRARY)
    else()
        if (ANDROID AND PSINAD_BUILD_SHARED_LIB)
            target_link_libraries(${SHARED_TARGET} PRIVATE ${PTHREADS_LIB} cpufeatures)
        endif()
    endif()
endif()

if(PSINAD_BUILD_SHARED_LIB)
    install(TARGETS ${SHARED_TARGET} LIBRARY DESTINATION lib RUNTIME DESTINATION lib)
endif()
if(PSINAD_BUILD_STATIC_LIB)
    install(TARGETS ${STATIC_TARGET} ARCHIVE DESTINATION lib)
endif()

foreach(library IN ITEMS ${SHARED_TARGET} ${STATIC_TARGET})
    if(TARGET ${library})
        target_include_directories(${library} PUBLIC ${NAD_INCLUDE_DIRS})
        target_compile_definitions(${library} PUBLIC
            PSINAD_LIBRARY_NAME=${PSINAD_LIBRARY_NAME}
            PSINAD_MAJOR_VERSION=${PSINAD_MAJOR_VERSION}
            PSINAD_MINOR_VERSION=${PSINAD_MINOR_VERSION}
            PSINAD_BUILD_VERSION=${PSINAD_BUILD_VERSION})
    endif()
endforeach()

if(PSINAD_BUILD_CXX_BACKENDS)
    # Resolve the installed NAD library relative to bin/ even with cmake --install --prefix.
    if(NOT CMAKE_INSTALL_RPATH)
        if(APPLE)
            set(CMAKE_INSTALL_RPATH "@loader_path/../lib")
        elseif(UNIX)
            set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib")
        endif()
    endif()
    foreach(program IN ITEMS psinad psidyn psisamp)
        add_executable(${program} cpprun/${program}.cpp cpprun/simple_guard.cpp cpprun/defined_gflags.cpp)
        target_link_libraries(${program} PRIVATE ${SHARED_TARGET} gflags::gflags glog::glog)

        add_executable(${program}_mpi cpprun/${program}_mpi.cpp cpprun/mpi_guard.cpp cpprun/defined_gflags.cpp)
        target_link_libraries(${program}_mpi PRIVATE ${SHARED_TARGET} gflags::gflags glog::glog MPIMod::MPI)

        set_target_properties(${program} ${program}_mpi PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${PROJECT_BINARY_DIR}")
        install(TARGETS ${program} ${program}_mpi RUNTIME DESTINATION bin)
    endforeach()
endif()
