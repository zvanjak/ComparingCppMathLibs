cmake_minimum_required(VERSION 3.20)

set (CMAKE_CXX_STANDARD 20)

project(ComparingMathLibs VERSION 0.1.0)

set(MML_APP_SOURCES src/app_mml/main_mml.cpp
                    src/app_mml/mml_derivation.cpp
                    src/app_mml/mml_eigen_solvers.cpp
                    src/app_mml/mml_integration.cpp
                    src/app_mml/mml_lin_alg_solvers.cpp 
                    src/app_mml/mml_ode_solvers.cpp 
                    src/app_mml/mml_root_finding.cpp 
                    src/app_mml/mml_vec_mat_operations.cpp 
) 

add_executable(MML_DemoApp ${MML_APP_SOURCES})
target_include_directories(MML_DemoApp PRIVATE libs/MML)

set(ARMADILLO_APP_SOURCES src/app_armadillo/main_armadillo.cpp
) 

add_executable(Armadillo_DemoApp ${ARMADILLO_APP_SOURCES})

set(BOOST_APP_SOURCES src/app_boost/main_boost.cpp
) 

add_executable(Boost_DemoApp ${BOOST_APP_SOURCES})

set(EIGEN_APP_SOURCES src/app_aigen0/main_eigen.cpp
) 

add_executable(Eigen_DemoApp ${EIGEN_APP_SOURCES})
