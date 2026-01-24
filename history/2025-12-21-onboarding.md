## 2025-12-21 — Onboarding: AGENTS.md + README.md

Summary
- Read project agent instructions in AGENTS.md and followed onboarding guidance.
- Read README.md to extract Windows setup steps for Boost.uBLAS, Eigen, and LAPACK/OpenBLAS (vcpkg).

Actions taken
- Verified `bd` is required for issue tracking (AGENTS.md).
- Created this history note to record the session as requested.

Key setup steps for this Windows laptop
1. Install vcpkg (if not present):

```
git clone https://github.com/microsoft/vcpkg.git C:\Dev\vcpkg
cd C:\Dev\vcpkg
.\bootstrap-vcpkg.bat
```

2. Install GSL, OpenBLAS and LAPACK reference via vcpkg:

```
.\vcpkg install gsl:x64-windows
.\vcpkg install openblas:x64-windows
.\vcpkg install lapack-reference:x64-windows
```

Note: Armadillo requires a LAPACK build that provides Fortran-compatible symbols (e.g. `lapack-reference` on Windows).

3. Install Boost and Eigen (header-only): download and extract to `C:\Dev\boost` and `C:\Dev\eigen`, or update `CMakeLists.txt` paths.

4. Build the project using the vcpkg toolchain:

```
mkdir build
cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake"
cmake --build . --config Release
```

Next steps
- Run `bd ready --json` to check for ready work per AGENTS.md (if `bd` is available).
- If you want, I can bootstrap vcpkg and install the listed packages now.
