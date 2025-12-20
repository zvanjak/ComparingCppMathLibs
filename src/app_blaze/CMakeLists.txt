project(Blaze_DemoApp VERSION 1.0)

set(BLAZE_APP_SOURCES 
    main_blaze.cpp
    blaze_lin_alg_solvers.cpp
    blaze_eigen_solvers.cpp
    blaze_vector_operations.cpp
    blaze_matrix_operations.cpp
)

add_executable(Blaze_DemoApp ${BLAZE_APP_SOURCES})

# Blaze include path
target_include_directories(Blaze_DemoApp PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/blaze
)

# Find LAPACK and OpenBLAS via vcpkg
find_package(LAPACK REQUIRED)
find_package(OpenBLAS CONFIG REQUIRED)
target_link_libraries(Blaze_DemoApp PRIVATE LAPACK::LAPACK OpenBLAS::OpenBLAS)

# Enable BLAS mode for Blaze
target_compile_definitions(Blaze_DemoApp PRIVATE BLAZE_BLAS_MODE=1)

if(MSVC)
    target_compile_options(Blaze_DemoApp PRIVATE /bigobj)
endif()
