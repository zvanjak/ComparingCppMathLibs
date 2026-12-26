# Speed comparison: one benchmark program per library, plus SpeedComparison, which runs
# them all and merges their results.
#
# Never link two of GSL, OpenBLAS, LAPACK and MKL providers into one program. They export the
# same BLAS and LAPACK names, so the linker would silently give several libraries the same code.
project(SpeedComparison)

function(add_benchmark library source)
    add_executable(Bench_${library} bench_main.cpp ${source})
    if(MSVC)
        target_compile_options(Bench_${library} PRIVATE /bigobj)
    endif()
    if(WIN32)
        target_compile_definitions(Bench_${library} PRIVATE _USE_MATH_DEFINES NOMINMAX)
    endif()
    add_dependencies(SpeedComparison Bench_${library})
endfunction()

# Runner. Uses no math library; expects the Bench_ programs in its own folder.
add_executable(SpeedComparison main_speed_comparison.cpp)

# OpenBLAS (Eigen, Armadillo, Blaze) and reference LAPACK on top of it (Armadillo, Blaze)
find_package(LAPACK REQUIRED)
if(WIN32)
    find_package(OpenBLAS CONFIG REQUIRED)
    set(BENCH_BLAS OpenBLAS::OpenBLAS)
    set(BENCH_LAPACK LAPACK::LAPACK OpenBLAS::OpenBLAS)
else()
    set(BLA_VENDOR OpenBLAS)
    find_package(BLAS REQUIRED)
    set(BENCH_BLAS ${BLAS_LIBRARIES})
    set(BENCH_LAPACK ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
endif()

# MML and Boost use no BLAS
add_benchmark(MML bench_mml.cpp)
target_include_directories(Bench_MML PRIVATE ${CMAKE_SOURCE_DIR}/libs/MML)

add_benchmark(Boost bench_boost.cpp)
if(NOT TARGET Boost::boost)
    find_package(Boost REQUIRED)
endif()
target_link_libraries(Bench_Boost PRIVATE Boost::boost)

# Eigen, with large products delegated to OpenBLAS
add_benchmark(Eigen bench_eigen.cpp)
find_package(Eigen3 CONFIG REQUIRED)
target_link_libraries(Bench_Eigen PRIVATE Eigen3::Eigen ${BENCH_BLAS})
target_compile_definitions(Bench_Eigen PRIVATE EIGEN_USE_BLAS)

# GSL, with its own CBLAS
add_benchmark(GSL bench_gsl.cpp)
find_package(GSL REQUIRED)
target_link_libraries(Bench_GSL PRIVATE GSL::gsl GSL::gslcblas)

# Armadillo
add_benchmark(Armadillo bench_armadillo.cpp)
target_compile_definitions(Bench_Armadillo PRIVATE ARMA_USE_LAPACK ARMA_USE_BLAS)
if(WIN32)
    target_include_directories(Bench_Armadillo PRIVATE ${CMAKE_SOURCE_DIR}/libs/armadillo-code/include)
    target_compile_definitions(Bench_Armadillo PRIVATE ARMA_DONT_USE_WRAPPER ARMA_BLAS_UNDERSCORE)
else()
    find_package(Armadillo REQUIRED)
    target_include_directories(Bench_Armadillo PRIVATE ${ARMADILLO_INCLUDE_DIRS})
    target_link_libraries(Bench_Armadillo PRIVATE ${ARMADILLO_LIBRARIES})
endif()
target_link_libraries(Bench_Armadillo PRIVATE ${BENCH_LAPACK})

# Blaze
add_benchmark(Blaze bench_blaze.cpp)
target_include_directories(Bench_Blaze PRIVATE ${CMAKE_SOURCE_DIR}/libs/blaze)
target_compile_definitions(Bench_Blaze PRIVATE BLAZE_BLAS_MODE=1)
target_link_libraries(Bench_Blaze PRIVATE ${BENCH_LAPACK})

# Intel MKL (LP64, sequential)
add_benchmark(MKL bench_mkl.cpp)
if(WIN32)
    set(MKL_ROOT "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
    target_link_libraries(Bench_MKL PRIVATE
        "${MKL_ROOT}/lib/mkl_intel_lp64.lib"
        "${MKL_ROOT}/lib/mkl_sequential.lib"
        "${MKL_ROOT}/lib/mkl_core.lib"
    )
else()
    set(MKL_ROOT "/opt/intel/oneapi/mkl/latest")
    set(MKL_LIB_DIR "${MKL_ROOT}/lib/intel64")
    target_link_libraries(Bench_MKL PRIVATE
        "${MKL_LIB_DIR}/libmkl_intel_lp64.so"
        "${MKL_LIB_DIR}/libmkl_sequential.so"
        "${MKL_LIB_DIR}/libmkl_core.so"
        pthread
        m
        dl
    )
    set_target_properties(Bench_MKL PROPERTIES BUILD_RPATH "${MKL_LIB_DIR}" INSTALL_RPATH "${MKL_LIB_DIR}")
endif()
target_include_directories(Bench_MKL PRIVATE "${MKL_ROOT}/include")
