project(Eigen_DemoApp VERSION 1.0)

set(EIGEN_APP_SOURCES 
    main_eigen.cpp
)

add_executable(Eigen_DemoApp ${EIGEN_APP_SOURCES})

if(MSVC)
    target_compile_options(Eigen_DemoApp PRIVATE /bigobj)
endif()

find_package(Eigen3 REQUIRED)
target_link_libraries(Eigen_DemoApp PRIVATE Eigen3::Eigen)
