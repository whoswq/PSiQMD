# Use the yaml-cpp and cnpy sources shipped with libpace.
set(CMAKE_DISABLE_FIND_PACKAGE_yaml-cpp TRUE)
set(CMAKE_DISABLE_FIND_PACKAGE_cnpy TRUE)

# Intel's default fast mode can optimize away yaml-cpp's NaN and Inf checks.
add_compile_options($<$<CXX_COMPILER_ID:IntelLLVM>:-fp-model=precise>)

add_subdirectory(upstream)
