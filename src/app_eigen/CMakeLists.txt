project(Eigen_DemoApp VERSION 1.0)

set(EIGEN_APP_SOURCES 
    main_eigen.cpp
    eigen_lin_alg_solvers.cpp
    eigen_eigen_solvers.cpp
    eigen_vector_operations.cpp
    eigen_matrix_operations.cpp
)

add_executable(Eigen_DemoApp ${EIGEN_APP_SOURCES})

if(MSVC)
    target_compile_options(Eigen_DemoApp PRIVATE /bigobj)
endif()

# Try to find Eigen3 package first
find_package(Eigen3 QUIET)

if(TARGET Eigen3::Eigen)
    target_link_libraries(Eigen_DemoApp PRIVATE Eigen3::Eigen)
else()
    # Fallback: use EIGEN3_INCLUDE_DIR directly for header-only Eigen
    if(DEFINED EIGEN3_INCLUDE_DIR)
        target_include_directories(Eigen_DemoApp PRIVATE ${EIGEN3_INCLUDE_DIR})
        message(STATUS "Using Eigen3 headers from: ${EIGEN3_INCLUDE_DIR}")
    else()
        message(FATAL_ERROR "Eigen3 not found. Please set EIGEN3_INCLUDE_DIR.")
    endif()
endif()
