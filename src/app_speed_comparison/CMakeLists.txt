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
    bench_mkl.cpp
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
    ${CMAKE_SOURCE_DIR}/libs/MML/mml
)

# ==========================================================================
# Eigen3 - Header-only library with BLAS/LAPACK backend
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

# Enable Eigen to use BLAS/LAPACK for better performance
target_compile_definitions(SpeedComparison PRIVATE
    EIGEN_USE_BLAS
    EIGEN_USE_LAPACK
)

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
# Armadillo + BLAS/LAPACK - Platform specific
# ==========================================================================
if(WIN32)
    # Windows: Use local headers + vcpkg OpenBLAS/LAPACK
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
else()
    # Linux: Use system-installed Armadillo with its wrapper library
    find_package(Armadillo REQUIRED)
    target_include_directories(SpeedComparison PRIVATE ${ARMADILLO_INCLUDE_DIRS})
    target_link_libraries(SpeedComparison PRIVATE ${ARMADILLO_LIBRARIES})
    find_package(LAPACK REQUIRED)
    find_package(BLAS REQUIRED)
    target_link_libraries(SpeedComparison PRIVATE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
    target_compile_definitions(SpeedComparison PRIVATE 
        ARMA_USE_LAPACK
        ARMA_USE_BLAS
    )
endif()

# ==========================================================================
# Blaze - Header-only with BLAS backend
# ==========================================================================
target_include_directories(SpeedComparison PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/blaze
)
target_compile_definitions(SpeedComparison PRIVATE BLAZE_BLAS_MODE=1)

# ==========================================================================
# Intel MKL - Platform specific
# ==========================================================================
if(WIN32)
    set(MKL_ROOT "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
    set(MKL_INCLUDE_DIR "${MKL_ROOT}/include")
    set(MKL_LIB_DIR "${MKL_ROOT}/lib")
    
    target_include_directories(SpeedComparison PRIVATE ${MKL_INCLUDE_DIR})
    target_link_libraries(SpeedComparison PRIVATE 
        "${MKL_LIB_DIR}/mkl_intel_lp64.lib"
        "${MKL_LIB_DIR}/mkl_sequential.lib"
        "${MKL_LIB_DIR}/mkl_core.lib"
    )
    
    # Copy MKL DLLs to output directory
    set(MKL_BIN_DIR "C:/Program Files (x86)/Intel/oneAPI/mkl/latest/bin")
    add_custom_command(TARGET SpeedComparison POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${MKL_BIN_DIR}/mkl_intel_thread.2.dll"
            "${MKL_BIN_DIR}/mkl_core.2.dll"
            "${MKL_BIN_DIR}/mkl_sequential.2.dll"
            $<TARGET_FILE_DIR:SpeedComparison>
        COMMAND_EXPAND_LISTS
    )
else()
    # Linux: Intel oneAPI installed to /opt/intel
    set(MKL_ROOT "/opt/intel/oneapi/mkl/latest")
    set(MKL_INCLUDE_DIR "${MKL_ROOT}/include")
    set(MKL_LIB_DIR "${MKL_ROOT}/lib/intel64")
    
    target_include_directories(SpeedComparison PRIVATE ${MKL_INCLUDE_DIR})
    target_link_libraries(SpeedComparison PRIVATE 
        "${MKL_LIB_DIR}/libmkl_intel_lp64.so"
        "${MKL_LIB_DIR}/libmkl_sequential.so"
        "${MKL_LIB_DIR}/libmkl_core.so"
        pthread
        m
        dl
    )
    
    # Set rpath for runtime library discovery
    set_target_properties(SpeedComparison PROPERTIES
        BUILD_RPATH "${MKL_LIB_DIR}"
        INSTALL_RPATH "${MKL_LIB_DIR}"
    )
endif()
