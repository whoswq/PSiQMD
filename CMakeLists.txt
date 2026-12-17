cmake_minimum_required(VERSION 3.17)

cmake_policy(SET CMP0003 NEW)  # Libraries linked via full path no longer produce linker search paths.
cmake_policy(SET CMP0005 NEW)  # Preprocessor definition values are now escaped automatically.
cmake_policy(SET CMP0011 NEW)  # Included scripts do automatic cmake_policy PUSH and POP.

# Prevent in-source builds
if("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_BINARY_DIR}")
    message(FATAL_ERROR "In-source builds are not allowed. Please use a separate build directory.")
endif()

########################################################################################################################
## Program Information

project(PSiQMD VERSION 0.1.1 LANGUAGES C CXX)
message(STATUS "Configuring ${PROJECT_NAME} ${PROJECT_VERSION}")

# Keep the NAD library targets and wrapper version variables compatible.
set(PSINAD_LIBRARY_NAME PSiNaD)
set(PSINAD_MAJOR_VERSION ${PROJECT_VERSION_MAJOR})
set(PSINAD_MINOR_VERSION ${PROJECT_VERSION_MINOR})
set(PSINAD_BUILD_VERSION ${PROJECT_VERSION_PATCH})
set(PSINAD_VERSION "${PROJECT_VERSION}" CACHE STRING "Version of the NAD library" FORCE)
mark_as_advanced(PSINAD_VERSION)

########################################################################################################################
## Configure C++ & Python

# Set the C++ standard to 17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    message(STATUS "Current C++ compiler g++")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    message(STATUS "Current C++ compiler clang++")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC")
    message(STATUS "Current C++ compiler MSVC")
elseif(CMAKE_CXX_COMPILER_ID STREQUAL "Intel")
    message(STATUS "Current C++ compiler Intel C++")
else()
    message(STATUS "Other C++ compiler type (without test!): ${CMAKE_CXX_COMPILER_ID}")
endif()

# Find/set Python interpreter
find_package(PythonInterp REQUIRED)
mark_as_advanced(CLEAR PYTHON_EXECUTABLE)


########################################################################################################################
## Configure Platform: compiler flags & install dir

# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -fopenmp -march=native")
if(APPLE) # disable some warnings
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:-Wno-switch;-Wno-braced-scalar-init;-Wno-\#pragma-messages;-Wno-enum-compare-switch;-Wno-uninitialized>")
elseif(LINUX)
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:-Wno-unused-result>")
else()
    add_compile_options("$<$<COMPILE_LANGUAGE:C,CXX>:-Wno-switch;-Wno-braced-scalar-init;-Wno-\#pragma-messages;-Wno-enum-compare-switch;-Wno-uninitialized>")
endif()
# Set default build type to Release for UNIX systems if not specified
if(UNIX AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build: Debug or Release" FORCE)
endif()
# Set C++ compiler flags for Debug build type if not already set
if(NOT CMAKE_CXX_FLAGS_DEBUG)
    set(CMAKE_CXX_FLAGS_DEBUG "-g" CACHE STRING "Flags for Debug build" FORCE)
endif()
# Set C++ compiler flags for Release build type if not already set
if(NOT CMAKE_CXX_FLAGS_RELEASE)
    set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG" CACHE STRING "Flags for Release build" FORCE)
endif()

# Respect an explicit CMAKE_INSTALL_PREFIX and the legacy NAD override.
if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    if(DEFINED PSINAD_INSTALL_PREFIX)
        set(_default_prefix "${PSINAD_INSTALL_PREFIX}")
    elseif(WIN32)
        set(_default_prefix "$ENV{ProgramFiles}/PSiQMD")
    else()
        set(_default_prefix "/usr/local/psiqmd")
    endif()
    set(CMAKE_INSTALL_PREFIX "${_default_prefix}" CACHE PATH "Where to install PSiQMD" FORCE)
    unset(_default_prefix)
endif()

########################################################################################################################
## Configure cmake modules & some compile-time packages

# Option to enable verbose
option(ENABLE_VERBOSE_MAKEFILE "Enable verbose output during build" OFF)
if(ENABLE_VERBOSE_MAKEFILE)
    set(CMAKE_VERBOSE_MAKEFILE ON)
endif()
# Append additional module paths & include some customized modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/thirdpart/catch2/contrib")
include(printings)
include(TargetArch)
## include(module)
## module_config()
# Option to enable ccache
option(CCACHE_ENABLE "Enable ccache for faster compilation" OFF)
find_program(CCACHE_PROGRAM ccache)
if(CCACHE_ENABLE AND CCACHE_PROGRAM)
    message(STATUS "ccache is enabled and found at: ${CCACHE_PROGRAM}. Setting up ccache for compilation and linking...")
    set_property(GLOBAL PROPERTY RULE_LAUNCH_COMPILE ${CCACHE_PROGRAM})
    set_property(GLOBAL PROPERTY RULE_LAUNCH_LINK ${CCACHE_PROGRAM})
elseif(CCACHE_ENABLE)
    message(WARNING "ccache is enabled but not found. Skipping ccache setup.")
else()
    message(STATUS "ccache is disabled. Skipping ccache setup.")
endif()
# Find and enable compile-time-perf if available
find_package(compile-time-perf QUIET)
if(compile-time-perf_FOUND)
    message(STATUS "compile-time-perf found. Enabling compile-time performance measurements...")
    enable_compile_time_perf(psnd-ctp)
else()
    message(STATUS "compile-time-perf not found. Skipping compile-time performance measurements.")
endif()

########################################################################################################################
## Configure git metadata information
# Embed the PSiQMD revision in the executables.
include(repo)
get_repo_info(GIT_BRANCH GIT_DATE GIT_HASH GIT_STATUS)
set(PSINAD_GIT_VERSION ${GIT_HASH})

# If no custom executable output path is specified, set it to the binary directory
if(NOT EXECUTABLE_OUTPUT_PATH)
    set(EXECUTABLE_OUTPUT_PATH ${PROJECT_BINARY_DIR}
        CACHE INTERNAL "Single output directory for building all executables.")
endif()

# If no custom library output path is specified, set it to the binary directory
if(NOT LIBRARY_OUTPUT_PATH)
    set(LIBRARY_OUTPUT_PATH ${PROJECT_BINARY_DIR}
        CACHE INTERNAL "Single output directory for building all libraries.")
endif()

# Define variables for executable and library directories
set(${PROJECT_NAME}_EXECUTABLE_DIR ${EXECUTABLE_OUTPUT_PATH}/${CMAKE_CFG_INTDIR})
set(${PROJECT_NAME}_LIBRARY_DIR    ${LIBRARY_OUTPUT_PATH}/${CMAKE_CFG_INTDIR})

set(EXTRA_LINK_FLAGS ${EXTRA_COMPILE_FLAGS})
if (NOT MSVC)
    if (CMAKE_SYSTEM_NAME MATCHES "Linux" AND NOT ANDROID)
        set(EXTRA_LINK_FLAGS "${EXTRA_LINK_FLAGS} -Wl,--no-as-needed -lrt")
    endif()
endif()

option(PSINAD_BUILD_SHARED_LIB "Build shared PSiNaD libraries" ON)
option(PSINAD_BUILD_STATIC_LIB "Build static PSiNaD libraries" OFF)
option(PSINAD_BUILD_CXX_BACKENDS "Build the NAD executables" ON)
option(PSIPIMD_BUILD "Build psipimd" ON)
option(PSIPIMD_ENABLE_MBX "Enable the external MBX potential" OFF)
option(PSIPIMD_ENABLE_PACE "Enable periodic ACE potentials with libpace" OFF)
option(PSIPIMD_USE_EXTERNAL_PACE "Use an installed pace::pace instead of the bundled sources" OFF)
option(PSIPIMD_ENABLE_PYTHON "Enable embedded Python force-field callbacks" OFF)
option(PSIPIMD_ENABLE_PYOPENMM "Enable the Python OpenMM potential" OFF)
option(PSIPIMD_ENABLE_QM "Enable the external QM.py single-point driver" OFF)
option(BUILD_PYTHONLIB "Build wrappers for Python" OFF)
option(PSND_ENABLE_SHARC "Embed CPython to drive SHARC interfaces" OFF)
option(BUILD_TESTS "Build tests" OFF)
set(SHARED_TARGET ${PSINAD_LIBRARY_NAME}_shared)
set(STATIC_TARGET ${PSINAD_LIBRARY_NAME}_static)

# The two modules only share external dependencies and repository metadata.
if(PSINAD_BUILD_CXX_BACKENDS OR PSIPIMD_BUILD)
    find_package(MPIMod REQUIRED)
    set(BUILD_TESTING OFF CACHE INTERNAL "Disable third-party tests")
    set(WITH_GFLAGS OFF CACHE INTERNAL "Use glog without its optional gflags integration")
    set(WITH_GTEST OFF CACHE INTERNAL "Disable gtest")
    set(BUILD_SHARED_LIBS OFF CACHE INTERNAL "Link the bundled runtime dependencies statically")
    add_compile_definitions(_GLIBCXX_USE_CXX11_ABI=1)
    add_subdirectory(thirdpart/gflags)
    add_subdirectory(thirdpart/glog)
    set(BUILD_TESTING ON CACHE INTERNAL "Restore unit testing")
endif()

if(PSINAD_BUILD_CXX_BACKENDS)
    add_subdirectory(thirdpart/fparser)
endif()

# The embedded callbacks and the NAD bindings must use one Python installation.
if(PSIPIMD_BUILD AND (PSIPIMD_ENABLE_PYTHON OR PSIPIMD_ENABLE_PYOPENMM))
    set(pimd_embed_python ON)
    if(NOT Python3_EXECUTABLE)
        set(Python3_EXECUTABLE "${PYTHON_EXECUTABLE}")
    endif()
    find_package(Python3 REQUIRED COMPONENTS Interpreter Development NumPy)
    set(PYBIND11_FINDPYTHON ON)
endif()
if(BUILD_PYTHONLIB OR PSND_ENABLE_SHARC OR pimd_embed_python)
    add_subdirectory(thirdpart/pybind11)
endif()
if(PSINAD_BUILD_SHARED_LIB OR PSINAD_BUILD_STATIC_LIB OR PSINAD_BUILD_CXX_BACKENDS)
    configure_file(version/version.h.in "${CMAKE_SOURCE_DIR}/generate/version.h" @ONLY)
    add_subdirectory(src/nad)
endif()
if(PSIPIMD_BUILD)
    # Independent toolchains must not overwrite one another's generated header.
    configure_file(version/version.h.in "${PROJECT_BINARY_DIR}/generate/version.h" @ONLY)
    enable_language(Fortran)
    add_subdirectory(src/pimd)
endif()
install(FILES LICENSE DESTINATION share/licenses/${PROJECT_NAME})

## Build python wrapper

if(BUILD_PYTHONLIB)
    add_subdirectory(wrappers/python)
endif()
if(PSND_ENABLE_SHARC)
    find_package(Python3 COMPONENTS Interpreter Development NumPy REQUIRED)
    if(PSINAD_BUILD_SHARED_LIB)
        target_compile_definitions(${SHARED_TARGET} PRIVATE PSND_WITH_SHARC)
        target_link_libraries(${SHARED_TARGET} PRIVATE
            Python3::Python Python3::NumPy pybind11::embed)
    endif()
    if(PSINAD_BUILD_STATIC_LIB)
        target_compile_definitions(${STATIC_TARGET} PRIVATE PSND_WITH_SHARC)
        target_link_libraries(${STATIC_TARGET} PRIVATE
            Python3::Python Python3::NumPy pybind11::embed)
    endif()
    message(STATUS "PSND_ENABLE_SHARC=ON: linking against Python3 ${Python3_VERSION}")
endif()

########################################################################################################################
## Perform Unit tests

# Tests
if(BUILD_TESTS)
    if(TARGET ${SHARED_TARGET})
        set(CATCH_BUILD_TESTING OFF CACHE INTERNAL "")
        set(CATCH_BUILD_EXAMPLES OFF CACHE INTERNAL "")
        set(CATCH_BUILD_EXTRA_TESTS OFF CACHE INTERNAL "")
        add_subdirectory(thirdpart/catch2)
    endif()
    enable_testing()
    add_subdirectory(tests)
endif()

########################################################################################################################
## Run some example tests

# Examples
option(BUILD_EXAMPLES "Build example executables" OFF)
if(BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()
