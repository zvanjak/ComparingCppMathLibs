# Copy of the vcpkg port for OpenBLAS 0.3.34 with two changes for this project:
# - cmake-gemmtr.diff: the CMake build compiles gemm.c under the name gemmtr, so every *gemmtr
#   call fails its argument check and returns without computing. LAPACK 3.12 uses dgemmtr in
#   dsytrf, which made Armadillo's inverse of symmetric matrices wrong.
# - Windows x64 is built with clang-cl and run-time CPU detection. MSVC cannot compile the
#   assembly kernels, so its build has only the slow generic C ones. AVX-512 stays off because
#   those kernels crash (dpotrf) when built with clang-cl 19.

vcpkg_from_github(
    OUT_SOURCE_PATH SOURCE_PATH
    REPO OpenMathLib/OpenBLAS
    REF "v${VERSION}"
    SHA512 b40b5a3b5062ea196b3e48363db584ef91aef21c61becf4f4d6616ba5e413d770c22445c357d06dcf0992dd4666c18cced44cd5d09d8cb884c0d8f62e6940422
    HEAD_REF develop
    PATCHES
        disable-testing.diff
        getarch.diff
        system-check-msvc.diff
        win32-uwp.diff
        android-exclude-sme.diff
        cmake-gemmtr.diff
        arm64-generic-omatcopy.diff # https://github.com/OpenMathLib/OpenBLAS/pull/5977
)

vcpkg_check_features(OUT_FEATURE_OPTIONS OPTIONS
    FEATURES
        threads        USE_THREAD
        simplethread   USE_SIMPLE_THREADED_LEVEL3
        dynamic-arch   DYNAMIC_ARCH
)

# If not explicitly configured for a cross build, OpenBLAS wants to run
# getarch executables in order to optimize for the target.
# Adapting this to vcpkg triplets:
# - install-getarch.diff introduces and uses GETARCH_BINARY_DIR,
# - architecture and system name are required to match for GETARCH_BINARY_DIR, but
# - uwp (aka WindowsStore) may run windows getarch.
string(REPLACE "WindowsStore_" "_" SYSTEM_KEY "${VCPKG_CMAKE_SYSTEM_NAME}_${VCPKG_TARGET_ARCHITECTURE}")
set(GETARCH_BINARY_DIR "${CURRENT_HOST_INSTALLED_DIR}/manual-tools/${PORT}/${SYSTEM_KEY}")
if(EXISTS "${GETARCH_BINARY_DIR}")
    message(STATUS "OpenBLAS cross build, but may use ${PORT}:${HOST_TRIPLET} getarch")
    list(APPEND OPTIONS "-DGETARCH_BINARY_DIR=${GETARCH_BINARY_DIR}")
elseif(VCPKG_CROSSCOMPILING)
    message(STATUS "OpenBLAS cross build, may not be able to use getarch")
else()
    message(STATUS "OpenBLAS native build")
endif()

if(VCPKG_TARGET_IS_EMSCRIPTEN)
    # Only the riscv64 kernel with riscv64_generic target is supported.
    # Cf. https://github.com/OpenMathLib/OpenBLAS/issues/3640#issuecomment-1144029630 et al.
    list(APPEND OPTIONS
        -DEMSCRIPTEN_SYSTEM_PROCESSOR=riscv64
        -DTARGET=RISCV64_GENERIC
    )
endif()

if(VCPKG_TARGET_IS_WINDOWS AND NOT VCPKG_TARGET_IS_MINGW AND VCPKG_TARGET_ARCHITECTURE STREQUAL "x64")
    file(GLOB CLANG_CL_HINTS "$ENV{ProgramFiles}/Microsoft Visual Studio/*/*/VC/Tools/Llvm/x64/bin")
    find_program(CLANG_CL clang-cl HINTS "$ENV{VCINSTALLDIR}/Tools/Llvm/x64/bin" ${CLANG_CL_HINTS} "$ENV{ProgramFiles}/LLVM/bin")
    if(NOT CLANG_CL)
        message(FATAL_ERROR "OpenBLAS needs clang-cl for its optimised kernels. Add 'C++ Clang Compiler for Windows' in the Visual Studio Installer.")
    endif()
    string(APPEND VCPKG_C_FLAGS " -w")
    string(APPEND VCPKG_CXX_FLAGS " -w")
    list(APPEND OPTIONS
        "-DCMAKE_C_COMPILER=${CLANG_CL}"
        "-DCMAKE_CXX_COMPILER=${CLANG_CL}"
        "-DCMAKE_ASM_COMPILER=${CLANG_CL}"
        -DDYNAMIC_ARCH=ON
        -DNO_AVX512=ON
    )
endif()

vcpkg_cmake_configure(
    SOURCE_PATH "${SOURCE_PATH}"
    OPTIONS
        ${OPTIONS}
        "-DCMAKE_PROJECT_INCLUDE=${CURRENT_PORT_DIR}/cmake-project-include.cmake"
        -DBUILD_TESTING=OFF
        -DBUILD_WITHOUT_LAPACK=ON
        -DNOFORTRAN=ON
    MAYBE_UNUSED_VARIABLES
        GETARCH_BINARY_DIR
)

vcpkg_cmake_install()
vcpkg_copy_pdbs()
vcpkg_cmake_config_fixup(CONFIG_PATH lib/cmake/OpenBLAS)

#fix for libm linking on non-windows platforms
if(NOT VCPKG_TARGET_IS_WINDOWS)
    foreach(PCFILE IN ITEMS
        "${CURRENT_PACKAGES_DIR}/lib/pkgconfig/openblas.pc"
        "${CURRENT_PACKAGES_DIR}/debug/lib/pkgconfig/openblas.pc")
        if(EXISTS "${PCFILE}")
            file(APPEND "${PCFILE}" "Libs.private: -lm\n")
        endif()
    endforeach()
endif()

vcpkg_fixup_pkgconfig()

# Required from native builds, optional from cross builds.
if(NOT VCPKG_CROSSCOMPILING OR EXISTS "${CURRENT_PACKAGES_DIR}/bin/getarch${VCPKG_TARGET_EXECUTABLE_SUFFIX}")
    vcpkg_copy_tools(
        TOOL_NAMES getarch getarch_2nd
        DESTINATION "${CURRENT_PACKAGES_DIR}/manual-tools/${PORT}/${SYSTEM_KEY}"
        AUTO_CLEAN
    )
endif()

file(REMOVE_RECURSE "${CURRENT_PACKAGES_DIR}/debug/include" "${CURRENT_PACKAGES_DIR}/debug/share")

vcpkg_install_copyright(FILE_LIST "${SOURCE_PATH}/LICENSE")
