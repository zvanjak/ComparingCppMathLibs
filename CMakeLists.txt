cmake_minimum_required(VERSION 3.20)

set (CMAKE_CXX_STANDARD 20)

project(ComparingMathLibs VERSION 0.1.0)

set(MML_APP_SOURCES src/app_mml/main_mml.cpp
                    src/app_mml/mml_derivation.cpp
) 

add_executable(MML_DemoApp ${MML_APP_SOURCES})
target_include_directories(MML_DemoApp PRIVATE libs/MML)
