cmake_minimum_required(VERSION 3.20)
cmake_policy(SET CMP0167 NEW)
cmake_policy(SET CMP0144 NEW)

# Set vcpkg toolchain
if(DEFINED ENV{VCPKG_ROOT})
    set(CMAKE_TOOLCHAIN_FILE "$ENV{VCPKG_ROOT}/scripts/buildsystems/vcpkg.cmake" CACHE STRING "")
elseif(EXISTS "C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake")
    set(CMAKE_TOOLCHAIN_FILE "C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake" CACHE STRING "")
endif()

project(ComparingCppMathLibs VERSION 1.0)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Set Boost root directory (extracted source)
set(BOOST_ROOT "C:/Dev/boost/boost_1_89_0")
set(Boost_NO_SYSTEM_PATHS ON)
set(Boost_NO_BOOST_CMAKE ON)

# Set Eigen3 root directory
set(EIGEN3_INCLUDE_DIR "C:/Dev/eigen")

# Set GSL root directory
set(GSL_ROOT_DIR "C:/Dev/gsl-2.8")

# Add demo applications
add_subdirectory(src/app_mml)
add_subdirectory(src/app_boost)
add_subdirectory(src/app_eigen)
add_subdirectory(src/app_gsl)
add_subdirectory(src/app_armadillo)
add_subdirectory(src/app_blaze)
add_subdirectory(src/app_mkl)
add_subdirectory(src/app_speed_comparison)
