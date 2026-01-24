project(MML_DemoApp VERSION 1.0)

set(MML_APP_SOURCES 
    main_mml.cpp
    mml_derivation.cpp
    mml_eigen_solvers.cpp
    mml_integration.cpp
    mml_lin_alg_solvers.cpp 
    mml_matrix_operations.cpp
    mml_ode_solvers.cpp 
    mml_root_finding.cpp 
    mml_vector_operations.cpp
)

add_executable(MML_DemoApp ${MML_APP_SOURCES})
target_include_directories(MML_DemoApp PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/MML
    ${CMAKE_SOURCE_DIR}/libs/MML/mml
)
