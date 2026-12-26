cmake_minimum_required(VERSION 3.20)
cmake_policy(SET CMP0167 NEW)
cmake_policy(SET CMP0144 NEW)

# ==========================================================================
# Platform Detection and vcpkg Setup
# ==========================================================================
if(WIN32)
    # Windows: Use vcpkg for package management
    if(DEFINED ENV{VCPKG_ROOT})
        set(CMAKE_TOOLCHAIN_FILE "$ENV{VCPKG_ROOT}/scripts/buildsystems/vcpkg.cmake" CACHE STRING "")
    elseif(EXISTS "C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake")
        set(CMAKE_TOOLCHAIN_FILE "C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake" CACHE STRING "")
    endif()
endif()

project(ComparingCppMathLibs VERSION 1.0)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ==========================================================================
# Platform-Specific Library Paths
# ==========================================================================
if(WIN32)
    # Windows: Eigen, GSL, OpenBLAS and LAPACK are pinned in vcpkg.json and
    # vcpkg-configuration.json; vcpkg installs them into the build directory.
    # Boost is header-only here and comes from an extracted source release.
    set(BOOST_ROOT "C:/Dev/boost/boost_1_93_0" CACHE PATH "Extracted Boost source release")
    if(NOT EXISTS "${BOOST_ROOT}/boost/version.hpp")
        message(FATAL_ERROR "Boost headers not found in ${BOOST_ROOT}. Set BOOST_ROOT.")
    endif()
    add_library(Boost::boost INTERFACE IMPORTED GLOBAL)
    target_include_directories(Boost::boost INTERFACE "${BOOST_ROOT}")
else()
    # Linux: Use system packages (installed via apt)
    # Libraries are found automatically via find_package()
    message(STATUS "Linux build: Using system-installed libraries")
endif()

# ==========================================================================
# Add Demo Applications
# ==========================================================================
add_subdirectory(src/app_mml)
add_subdirectory(src/app_boost)
add_subdirectory(src/app_eigen)
add_subdirectory(src/app_gsl)
add_subdirectory(src/app_armadillo)
add_subdirectory(src/app_blaze)
add_subdirectory(src/app_mkl)
add_subdirectory(src/app_mfem)
add_subdirectory(src/app_speed_comparison)
