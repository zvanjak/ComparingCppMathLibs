project(Armadillo_DemoApp VERSION 1.0)

set(ARMADILLO_APP_SOURCES 
    main_armadillo.cpp
    armadillo_lin_alg_solvers.cpp
    armadillo_eigen_solvers.cpp
    armadillo_vector_operations.cpp
    armadillo_matrix_operations.cpp
)

add_executable(Armadillo_DemoApp ${ARMADILLO_APP_SOURCES})

# Armadillo include path
target_include_directories(Armadillo_DemoApp PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/armadillo-code/include
)

# Find LAPACK (reference implementation with Fortran naming convention)
find_package(LAPACK REQUIRED)
find_package(OpenBLAS CONFIG REQUIRED)

# Link both LAPACK and OpenBLAS
target_link_libraries(Armadillo_DemoApp PRIVATE LAPACK::LAPACK OpenBLAS::OpenBLAS)

# Tell Armadillo to use LAPACK and BLAS without the wrapper (direct linking)
# ARMA_BLAS_UNDERSCORE: LAPACK functions have trailing underscore (Fortran convention)
target_compile_definitions(Armadillo_DemoApp PRIVATE 
    ARMA_USE_LAPACK
    ARMA_USE_BLAS
    ARMA_DONT_USE_WRAPPER
    ARMA_BLAS_UNDERSCORE
)
