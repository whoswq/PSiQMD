# Installation {#install}

[TOC]

## Basic Installation

Build the nonadiabatic dynamics (NAD) module from the PSiQMD repository root. CMake reports the project name `PSiQMD` and keeps the existing NAD targets, including `PSiNaD_shared` and `psinad`.

Start with a fresh build directory when moving from PSiNaD. The default configuration builds both NAD and `psipimd`. For NAD alone, add `-DPSIPIMD_BUILD=OFF` to the CMake configuration command. Keep `PSINAD_BUILD_SHARED_LIB=ON` for the six NAD programs. See the [PIMD startup guide](../../pimd/doc_guide/startup.md#build-and-install) to build and install `psipimd` separately.

### 1. Prerequisites

Before proceeding, ensure that the following are installed on your system:

- **Unix-like OS**. (Win platform is not supported now)
- **CMake**: Version **3.22** or higher for the bundled glog.
- **C++ Compiler** with C++17 support.
    - **GCC** (Linux/macOS)
    - **Clang** (Linux/mOS)
    - **MSVC** (Windows, TODO)
    - **Intel C++ Compiler** (optional)
- **Python interpreter** for generating headers at configure time.
- **Additional Dependencies**: 
    - **MPI** for the default C++ backend build.
    - **gflags** and **glog** (for logging and command-line flag parsing)
    - **pybind11** (for Python bindings)
    - **Catch2** (for unit testing, if enabled)
    - **ccache** (optional, for faster compilation)
    - **compile-time-perf** (optional, for performance measurements)

### 2. Build Configuration Options

The `CMakeLists.txt` file offers several options to customize the build process. Below are the key options and their descriptions:

- **Build Type**: 
    - **Release**: Optimized build with no debugging information (`-O3 -DNDEBUG`). 
        - **Default for UNIX systems** if not specified.
    - **Debug**: Includes debugging information and disables optimizations (`-g`).
        - **Set manually** if needed.
    - **Custom Flags**: You can override the default flags by setting `CMAKE_CXX_FLAGS_DEBUG` or `CMAKE_CXX_FLAGS_RELEASE`.

- **Library Type**: 
    - **Shared Library**: Enabled by default (`PSINAD_BUILD_SHARED_LIB=ON`). 
        - Generates a shared library (`libPSiNaD_shared.so` or `PSiNaD_shared.dll`).
    - **Static Library**: Disabled by default (`PSINAD_BUILD_STATIC_LIB=OFF`).
        - Generates a static library (`libPSiNaD_static.a` or `PSiNaD_static.lib`).

- **Backend Builds**: 
    - **C++ Backend**: Enabled by default (`PSINAD_BUILD_CXX_BACKENDS=ON`). 
        - Builds C++ executables (`psinad`, `psidyn`, `psisamp`) and their MPI-enabled counterparts (`psinad_mpi`, `psidyn_mpi`, `psisamp_mpi`).
    - **Python Wrappers**: Disabled by default (`BUILD_PYTHONLIB=OFF`).
        - Builds Python bindings using `pybind11`.

- **Additional Features**: 
    - **Verbose Output**: Disabled by default (`ENABLE_VERBOSE_MAKEFILE=OFF`). 
        - Enabling it sets `CMAKE_VERBOSE_MAKEFILE` to `ON`, providing detailed build output.
    - **ccache**: Disabled by default (`CCACHE_ENABLE=OFF`). 
        - When enabled, `ccache` is used to speed up compilation by caching object files.
    - **compile-time-perf**: CMake enables compilation measurements when it finds the package.

- **Unit Testing**: Disabled by default (`BUILD_TESTS=OFF`).
    - CTest registers the documentation check, [NAD Catch2 tests](../doc_develop/runbooks/validation.md) when the shared library is built and [PIMD checks](../../pimd/doc_design/runtime.md#failure-handling-and-checks) when `psipimd` is built.

The [example inputs](../../../../tests/nad/example_parm/) run with the C++ executables.


### 3. Compilation Instructions

1. Initialize the dependencies from the repository root.

```bash
git submodule update --init --recursive
```

2. Create a build directory: 
```bash
mkdir build
cd build
```

3. Configure the build: 
- Default configuration:
```bash
cmake ..
```
- Custom Configuration: 
   Enable/disable options using `-DOPTION_NAME=VALUE`.
   Example: 
    ```bash
    cmake -DPSINAD_BUILD_SHARED_LIB=ON -DPSINAD_BUILD_STATIC_LIB=OFF -DCCACHE_ENABLE=ON ..
    ```
- **Common Options**:
    - `CMAKE_BUILD_TYPE`: `Debug` or `Release`.
    - `ENABLE_VERBOSE_MAKEFILE`: `ON` or `OFF`.
    - `CCACHE_ENABLE`: `ON` or `OFF`.
    - `BUILD_TESTS`: `ON` or `OFF`.
    - `BUILD_PYTHONLIB`: `ON` or `OFF`.

4. **Build the Project**: 
```bash
make -j$(nproc) # for c++ executables
make install 
```
The `-j$(nproc)` flag utilizes all available CPU cores for faster compilation.
```bash
make PythonInstall  # optional, after configuring with -DBUILD_PYTHONLIB=ON
```
The optional Python bindings retain the `pyPSiNaD` package name.

5. **Run Tests (Optional)**: If unit tests are enabled:
```bash
ctest
```

> **Problem Reports:**
>
> - [x] **internal compiler error**: If you encounter the `internal compiler error: Segmentation fault` message, consider enlarging the swap file and trying again using the following commands:
> ```bash
> sudo dd if=/dev/zero of=/swapfile bs=1M count=1024
> sudo mkswap /swapfile
> sudo swapon /swapfile
> # try compile again
> sudo swapoff /swapfile # don't forget to close swap file
> ```

CMake locates MPI through its MPI compiler wrappers. If you use Intel oneAPI, load the oneAPI environment before configuring the build.

### 4. Installation Instructions

1. **Install the Library and Executables**:
    ```bash
    make install
    ```
    - **Default Installation Path**:
        - **Linux/macOS**: `/usr/local/psiqmd`
    - **Custom Installation Path**: 
        - Set the `CMAKE_INSTALL_PREFIX` option during configuration.
            ```bash
            cmake -DCMAKE_INSTALL_PREFIX=/path/to/install ..
            ```
        - For compatibility, a fresh configuration also accepts `PSINAD_INSTALL_PREFIX`. An explicit `CMAKE_INSTALL_PREFIX` takes precedence.

2. **Verify Installation**:
    - The library files (`libPSiNaD_shared.so` or `PSiNaD_shared.dll` / `libPSiNaD_static.a` or `PSiNaD_static.lib`) will be located in the `lib` directory.
    - The [NAD install rules](../../../../src/nad/CMakeLists.txt) install libraries and executables only. The NAD headers remain in the source tree and its generated header directory.
    - Executables (`psinad`, `psidyn`, `psisamp`, etc.) will be located in the `bin` directory.

### 5. Post-Installation

- **Environment Variables**: 
    - You may need to update your `PATH` (Windows) or `LD_LIBRARY_PATH` (Linux) environment variables to include the installation directory.
    - For Python wrappers, ensure that the Python `site-packages` directory is in your `PYTHONPATH`.

- **Documentation**: 
    - See the [PSiQMD documentation](../../../README.md) for the module guides and development standards.

### 6. Additional Notes

- **In-Source Builds**: The `CMakeLists.txt` enforces out-of-source builds by checking if the source and build directories are the same.  If they are, the build will fail with an error message.

- **Compiler Compatibility**: The build system detects the compiler type and adjusts settings accordingly.  Ensure that your compiler is compatible with the C++17 standard.

- **Dependencies**:  The build system uses `find_package` to locate dependencies.  If dependencies are not found, ensure they are installed and accessible to CMake.

- **Customization**:  Advanced users can modify the `CMakeLists.txt` file to customize the build process further, such as adding new source directories, enabling additional features, or integrating with other tools.

<div class="section_buttons">

| Previous          |                              Next |
|:------------------|----------------------------------:|
| [Home](../README.md) | [Manual](manual.md)               |
</div>