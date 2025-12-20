cmake_minimum_required(VERSION 3.20)
cmake_policy(SET CMP0167 NEW)

project(ComparingCppMathLibs VERSION 1.0)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Add demo applications
add_subdirectory(src/app_mml)
add_subdirectory(src/app_boost)
add_subdirectory(src/app_eigen)
add_subdirectory(src/app_gsl)
