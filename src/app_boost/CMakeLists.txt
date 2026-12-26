project(Boost_DemoApp VERSION 1.0)

set(BOOST_APP_SOURCES 
    main_boost.cpp
    boost_ode_int.cpp
    boost_van_der_pol_stiff.cpp
    boost_lin_alg_solvers.cpp
    boost_eigen_solvers.cpp
    boost_vector_operations.cpp
    boost_matrix_operations.cpp
)

add_executable(Boost_DemoApp ${BOOST_APP_SOURCES})

# Header-only use (uBLAS, Odeint, Math). The root CMakeLists defines Boost::boost on Windows.
if(NOT TARGET Boost::boost)
    find_package(Boost REQUIRED)
endif()
target_link_libraries(Boost_DemoApp PRIVATE Boost::boost)
