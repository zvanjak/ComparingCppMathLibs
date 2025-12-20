project(Boost_DemoApp VERSION 1.0)

set(BOOST_APP_SOURCES 
    main_boost.cpp
    boost_ode_int.cpp
    boost_van_der_pol_stiff.cpp
)

add_executable(Boost_DemoApp ${BOOST_APP_SOURCES})

find_package(Boost REQUIRED)
target_include_directories(Boost_DemoApp PRIVATE ${Boost_INCLUDE_DIRS})
