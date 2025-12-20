project(GSL_DemoApp VERSION 1.0)

set(GSL_APP_SOURCES 
    main_gsl.cpp
    gsl_van_der_pol.cpp
    gsl_lin_alg_solvers.cpp
    gsl_eigen_solvers.cpp
    gsl_vector_operations.cpp
    gsl_matrix_operations.cpp
)

add_executable(GSL_DemoApp ${GSL_APP_SOURCES})

# Use vcpkg-installed GSL
find_package(GSL REQUIRED)
target_link_libraries(GSL_DemoApp PRIVATE GSL::gsl GSL::gslcblas)
