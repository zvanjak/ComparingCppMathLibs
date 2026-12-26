project(MKL_DemoApp VERSION 1.0)

set(MKL_APP_SOURCES 
    main_mkl.cpp
    mkl_vector_operations.cpp
    mkl_matrix_operations.cpp
    mkl_lin_alg_solvers.cpp
    mkl_eigen_solvers.cpp
)

add_executable(MKL_DemoApp ${MKL_APP_SOURCES})

# ==========================================================================
# Intel MKL Configuration - Platform Specific
# ==========================================================================
if(WIN32)
    # Windows: Intel oneAPI installed to Program Files
    set(MKL_ROOT "C:/Program Files (x86)/Intel/oneAPI/mkl/latest")
    set(MKL_INCLUDE_DIR "${MKL_ROOT}/include")
    set(MKL_LIB_DIR "${MKL_ROOT}/lib")
    
    target_include_directories(MKL_DemoApp PRIVATE ${MKL_INCLUDE_DIR})
    
    # Link MKL libraries (using LP64 interface with sequential threading)
    target_link_libraries(MKL_DemoApp PRIVATE 
        "${MKL_LIB_DIR}/mkl_intel_lp64.lib"
        "${MKL_LIB_DIR}/mkl_sequential.lib"
        "${MKL_LIB_DIR}/mkl_core.lib"
    )
else()
    # Linux: Intel oneAPI installed to /opt/intel
    set(MKL_ROOT "/opt/intel/oneapi/mkl/latest")
    set(MKL_INCLUDE_DIR "${MKL_ROOT}/include")
    set(MKL_LIB_DIR "${MKL_ROOT}/lib/intel64")
    
    target_include_directories(MKL_DemoApp PRIVATE ${MKL_INCLUDE_DIR})
    
    # Link MKL libraries (using LP64 interface with sequential threading)
    target_link_libraries(MKL_DemoApp PRIVATE 
        "${MKL_LIB_DIR}/libmkl_intel_lp64.so"
        "${MKL_LIB_DIR}/libmkl_sequential.so"
        "${MKL_LIB_DIR}/libmkl_core.so"
        pthread
        m
        dl
    )
    
    # Set rpath for runtime library discovery
    set_target_properties(MKL_DemoApp PROPERTIES
        BUILD_RPATH "${MKL_LIB_DIR}"
        INSTALL_RPATH "${MKL_LIB_DIR}"
    )
endif()
