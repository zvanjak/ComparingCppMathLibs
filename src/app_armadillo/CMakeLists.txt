project(Armadillo_DemoApp VERSION 1.0)

set(ARMADILLO_APP_SOURCES 
    main_armadillo.cpp
    armadillo_lin_alg_solvers.cpp
    armadillo_eigen_solvers.cpp
    armadillo_vector_operations.cpp
    armadillo_matrix_operations.cpp
)

add_executable(Armadillo_DemoApp ${ARMADILLO_APP_SOURCES})

# ==========================================================================
# Platform-specific Armadillo configuration
# ==========================================================================
if(WIN32)
    # Windows: Use local headers + vcpkg OpenBLAS/LAPACK
    target_include_directories(Armadillo_DemoApp PRIVATE 
        ${CMAKE_SOURCE_DIR}/libs/armadillo-code/include
    )
    find_package(LAPACK REQUIRED)
    find_package(OpenBLAS CONFIG REQUIRED)
    target_link_libraries(Armadillo_DemoApp PRIVATE LAPACK::LAPACK OpenBLAS::OpenBLAS)
    
    # Windows: Direct BLAS/LAPACK linking without wrapper
    target_compile_definitions(Armadillo_DemoApp PRIVATE 
        ARMA_USE_LAPACK
        ARMA_USE_BLAS
        ARMA_DONT_USE_WRAPPER
        ARMA_BLAS_UNDERSCORE
    )
else()
    # Linux: Use system-installed Armadillo with its wrapper library
    find_package(Armadillo REQUIRED)
    target_include_directories(Armadillo_DemoApp PRIVATE ${ARMADILLO_INCLUDE_DIRS})
    target_link_libraries(Armadillo_DemoApp PRIVATE ${ARMADILLO_LIBRARIES})
    
    # Linux: Let Armadillo use its wrapper (default behavior)
    target_compile_definitions(Armadillo_DemoApp PRIVATE 
        ARMA_USE_LAPACK
        ARMA_USE_BLAS
    )
endif()
