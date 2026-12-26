project(MFEM_DemoApp VERSION 1.0)

# ==========================================================================
# MFEM Configuration
# ==========================================================================
# Build MFEM as a static library (serial mode, no external dependencies)
set(MFEM_USE_MPI OFF CACHE BOOL "Disable MPI" FORCE)
set(MFEM_USE_METIS OFF CACHE BOOL "Disable METIS" FORCE)
set(MFEM_USE_OPENMP OFF CACHE BOOL "Disable OpenMP" FORCE)
set(MFEM_USE_CUDA OFF CACHE BOOL "Disable CUDA" FORCE)
set(MFEM_USE_HIP OFF CACHE BOOL "Disable HIP" FORCE)
set(MFEM_USE_OCCA OFF CACHE BOOL "Disable OCCA" FORCE)
set(MFEM_USE_RAJA OFF CACHE BOOL "Disable RAJA" FORCE)
set(MFEM_USE_SUITESPARSE OFF CACHE BOOL "Disable SuiteSparse" FORCE)
set(MFEM_USE_SUPERLU OFF CACHE BOOL "Disable SuperLU" FORCE)
set(MFEM_USE_STRUMPACK OFF CACHE BOOL "Disable STRUMPACK" FORCE)
set(MFEM_USE_GNUTLS OFF CACHE BOOL "Disable GnuTLS" FORCE)
set(MFEM_USE_NETCDF OFF CACHE BOOL "Disable NetCDF" FORCE)
set(MFEM_USE_ZLIB OFF CACHE BOOL "Disable ZLIB" FORCE)
set(MFEM_USE_LIBUNWIND OFF CACHE BOOL "Disable libunwind" FORCE)
set(MFEM_USE_LAPACK OFF CACHE BOOL "Disable LAPACK" FORCE)
set(MFEM_USE_SUNDIALS OFF CACHE BOOL "Disable SUNDIALS" FORCE)
set(MFEM_USE_PETSC OFF CACHE BOOL "Disable PETSc" FORCE)
set(MFEM_USE_SLEPC OFF CACHE BOOL "Disable SLEPc" FORCE)
set(MFEM_USE_PUMI OFF CACHE BOOL "Disable PUMI" FORCE)
set(MFEM_USE_HIOP OFF CACHE BOOL "Disable HiOp" FORCE)
set(MFEM_USE_GSLIB OFF CACHE BOOL "Disable GSLIB" FORCE)
set(MFEM_USE_CEED OFF CACHE BOOL "Disable libCEED" FORCE)
set(MFEM_USE_CONDUIT OFF CACHE BOOL "Disable Conduit" FORCE)
set(MFEM_USE_SIDRE OFF CACHE BOOL "Disable Sidre" FORCE)
set(MFEM_USE_FMS OFF CACHE BOOL "Disable FMS" FORCE)
set(MFEM_USE_GINKGO OFF CACHE BOOL "Disable Ginkgo" FORCE)
set(MFEM_USE_AMGX OFF CACHE BOOL "Disable AMGX" FORCE)
set(MFEM_USE_MUMPS OFF CACHE BOOL "Disable MUMPS" FORCE)
set(MFEM_USE_ADIOS2 OFF CACHE BOOL "Disable ADIOS2" FORCE)
set(MFEM_USE_CALIPER OFF CACHE BOOL "Disable Caliper" FORCE)
set(MFEM_USE_ALGOIM OFF CACHE BOOL "Disable Algoim" FORCE)
set(MFEM_USE_BENCHMARK OFF CACHE BOOL "Disable Benchmark" FORCE)
set(MFEM_USE_UMPIRE OFF CACHE BOOL "Disable Umpire" FORCE)
set(MFEM_USE_TRIBOL OFF CACHE BOOL "Disable Tribol" FORCE)
set(MFEM_USE_MOONOLITH OFF CACHE BOOL "Disable Moonolith" FORCE)
set(MFEM_ENABLE_EXAMPLES OFF CACHE BOOL "Disable examples" FORCE)
set(MFEM_ENABLE_MINIAPPS OFF CACHE BOOL "Disable miniapps" FORCE)
set(MFEM_ENABLE_TESTING OFF CACHE BOOL "Disable testing" FORCE)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "Build static library" FORCE)

# Add MFEM as subdirectory
add_subdirectory(${CMAKE_SOURCE_DIR}/libs/mfem ${CMAKE_BINARY_DIR}/mfem_build)

if(MSVC)
    target_compile_options(mfem PRIVATE /MP)  # one very large target, so compile files in parallel
endif()

# ==========================================================================
# Demo Application
# ==========================================================================
set(MFEM_APP_SOURCES 
    main_mfem.cpp
    mfem_poisson_1d.cpp
    mfem_poisson_2d.cpp
    mfem_heat_equation.cpp
    mfem_mesh_operations.cpp
)

add_executable(MFEM_DemoApp ${MFEM_APP_SOURCES})

target_link_libraries(MFEM_DemoApp PRIVATE mfem)

# Include both source and generated config directories
target_include_directories(MFEM_DemoApp PRIVATE 
    ${CMAKE_SOURCE_DIR}/libs/mfem
    ${CMAKE_BINARY_DIR}/mfem_build         # For mfem.hpp wrapper
    ${CMAKE_BINARY_DIR}/mfem_build/config  # For generated _config.hpp
)

# Copy mesh files to output directory
set(MFEM_DATA_DIR "${CMAKE_SOURCE_DIR}/libs/mfem/data")
add_custom_command(TARGET MFEM_DemoApp POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${MFEM_DATA_DIR}/star.mesh"
        "${MFEM_DATA_DIR}/inline-segment.mesh"
        "${MFEM_DATA_DIR}/inline-quad.mesh"
        "${MFEM_DATA_DIR}/inline-tri.mesh"
        "${MFEM_DATA_DIR}/square-disc.mesh"
        $<TARGET_FILE_DIR:MFEM_DemoApp>
    COMMAND_EXPAND_LISTS
)
