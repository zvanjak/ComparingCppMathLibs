project(Blaze_DemoApp VERSION 1.0)

set(BLAZE_APP_SOURCES 
    main_blaze.cpp
    blaze_lin_alg_solvers.cpp
    blaze_eigen_solvers.cpp
    blaze_vector_operations.cpp
    blaze_matrix_operations.cpp
)

add_executable(Blaze_DemoApp ${BLAZE_APP_SOURCES})

# Blaze include path (header-only, included in libs/)
target_include_directories(Blaze_DemoApp PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/blaze
)

# ==========================================================================
# Platform-specific BLAS/LAPACK configuration
# ==========================================================================
if(WIN32)
    # Windows: Use vcpkg OpenBLAS/LAPACK
    find_package(LAPACK REQUIRED)
    find_package(OpenBLAS CONFIG REQUIRED)
    target_link_libraries(Blaze_DemoApp PRIVATE LAPACK::LAPACK OpenBLAS::OpenBLAS)
else()
    # Linux: Use system LAPACK/BLAS
    find_package(LAPACK REQUIRED)
    find_package(BLAS REQUIRED)
    target_link_libraries(Blaze_DemoApp PRIVATE ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
endif()

# Enable BLAS mode for Blaze
target_compile_definitions(Blaze_DemoApp PRIVATE BLAZE_BLAS_MODE=1)

if(MSVC)
    target_compile_options(Blaze_DemoApp PRIVATE /bigobj)
endif()
