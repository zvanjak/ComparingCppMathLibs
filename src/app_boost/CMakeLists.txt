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

# For header-only Boost libraries (like Odeint), we just need the include path
find_package(Boost QUIET)

if(Boost_FOUND)
    target_include_directories(Boost_DemoApp PRIVATE ${Boost_INCLUDE_DIRS})
else()
    # Fallback: use BOOST_ROOT directly if find_package fails
    if(DEFINED BOOST_ROOT)
        target_include_directories(Boost_DemoApp PRIVATE ${BOOST_ROOT})
        message(STATUS "Using Boost headers from: ${BOOST_ROOT}")
    else()
        message(FATAL_ERROR "Boost not found. Please set BOOST_ROOT.")
    endif()
endif()
