cmake_minimum_required(VERSION 3.0.0)

project(SimpleApp VERSION 0.1.0)

set(SIMPLEAPP_SOURCES src/calc.cpp src/simple_app.cpp )
add_executable(SimpleApp ${SIMPLEAPP_SOURCES})

target_include_directories(SimpleApp PRIVATE include)

