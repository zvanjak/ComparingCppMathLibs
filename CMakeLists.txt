cmake_minimum_required(VERSION 3.20)
cmake_policy(SET CMP0167 NEW)

set (CMAKE_CXX_STANDARD 20)


project(MML_DemoApp VERSION 1.0)
set(MML_APP_SOURCES src/app_mml/main_mml.cpp
                    src/app_mml/mml_derivation.cpp
                    src/app_mml/mml_eigen_solvers.cpp
                    src/app_mml/mml_integration.cpp
                    src/app_mml/mml_lin_alg_solvers.cpp 
                    src/app_mml/mml_ode_solvers.cpp 
                    src/app_mml/mml_root_finding.cpp 
                    src/app_mml/mml_vec_mat_operations.cpp 
) 
add_executable(MML_DemoApp ${MML_APP_SOURCES} )
target_include_directories(MML_DemoApp PRIVATE libs/MML)

project(Boost_DemoApp VERSION 1.0)
set(BOOST_APP_SOURCES src/app_boost/main_boost.cpp
                      src/app_boost/boost_ode_int.cpp
                      src/app_boost/boost_van_der_pol_stiff.cpp
) 
add_executable(Boost_DemoApp ${BOOST_APP_SOURCES} )
find_package(Boost REQUIRED)
target_include_directories(Boost_DemoApp PRIVATE ${Boost_INCLUDE_DIRS})

project(Eigen_DemoApp VERSION 1.0)
set(EIGEN_APP_SOURCES src/app_eigen/main_eigen.cpp
) 
add_executable(Eigen_DemoApp ${EIGEN_APP_SOURCES} )
if(MSVC)
    target_compile_options(Eigen_DemoApp PRIVATE /bigobj)
endif()
find_package(Eigen3 REQUIRED)
target_link_libraries(Eigen_DemoApp PRIVATE Eigen3::Eigen)


#set(GSL_APP_SOURCES src/app_gsl/main_gsl.cpp
#                    src/app_gsl/gsl_van_der_pol.cpp
#                    src/app_gsl/gsl_integration.cpp
#) 
#add_executable(GSL_DemoApp ${GSL_APP_SOURCES})
#target_include_directories(GSL_DemoApp PRIVATE C:/Dev/gsl-2.8/include)
#target_link_directories(GSL_DemoApp PRIVATE C:/Dev/gsl-2.8/bin)
#target_link_libraries(GSL_DemoApp PRIVATE gsl)
#target_link_libraries(GSL_DemoApp PRIVATE gsl) # Use .lib, not .dll