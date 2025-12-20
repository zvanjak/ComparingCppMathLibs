# Speed Comparison App - Links ALL math libraries
cmake_minimum_required(VERSION 3.15)

project(SpeedComparison)

# ==========================================================================
# Executable
# ==========================================================================

add_executable(SpeedComparison
    main_speed_comparison.cpp
    bench_mml.cpp
    bench_eigen.cpp
    bench_gsl.cpp
    bench_boost.cpp
    bench_armadillo.cpp
    bench_blaze.cpp
)

# C++17 standard
target_compile_features(SpeedComparison PRIVATE cxx_std_17)

# MSVC big objects flag
if(MSVC)
    target_compile_options(SpeedComparison PRIVATE /bigobj)
endif()

# Windows-specific defines
if(WIN32)
    target_compile_definitions(SpeedComparison PRIVATE 
        _USE_MATH_DEFINES
        NOMINMAX
    )
endif()

# ==========================================================================
# MML - Header-only custom library
# ==========================================================================
target_include_directories(SpeedComparison PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/libs/MML
)

# ==========================================================================
# Eigen3 - Header-only library
# ==========================================================================
find_package(Eigen3 QUIET)
if(TARGET Eigen3::Eigen)
    target_link_libraries(SpeedComparison PRIVATE Eigen3::Eigen)
else()
    if(DEFINED EIGEN3_INCLUDE_DIR)
        target_include_directories(SpeedComparison PRIVATE ${EIGEN3_INCLUDE_DIR})
    else()
        message(FATAL_ERROR "Eigen3 not found. Please set EIGEN3_INCLUDE_DIR.")
    endif()
endif()

# ==========================================================================
# GSL - GNU Scientific Library
# ==========================================================================
find_package(GSL REQUIRED)
target_link_libraries(SpeedComparison PRIVATE GSL::gsl GSL::gslcblas)

# ==========================================================================
# Boost - uBLAS (header-only)
# ==========================================================================
find_package(Boost REQUIRED)
target_link_libraries(SpeedComparison PRIVATE Boost::boost)

# ==========================================================================
# Armadillo - From local libs/ + OpenBLAS + LAPACK
# ==========================================================================
target_include_directories(SpeedComparison PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/armadillo-code/include
)
find_package(OpenBLAS CONFIG REQUIRED)
find_package(LAPACK REQUIRED)
target_link_libraries(SpeedComparison PRIVATE 
    OpenBLAS::OpenBLAS 
    LAPACK::LAPACK
)
target_compile_definitions(SpeedComparison PRIVATE 
    ARMA_USE_LAPACK
    ARMA_USE_BLAS
    ARMA_DONT_USE_WRAPPER
    ARMA_BLAS_UNDERSCORE
)

# ==========================================================================
# Blaze - Header-only with BLAS backend
# ==========================================================================
target_include_directories(SpeedComparison PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/blaze
)
target_compile_definitions(SpeedComparison PRIVATE BLAZE_BLAS_MODE=1)
