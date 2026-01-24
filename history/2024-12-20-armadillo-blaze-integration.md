# Session: December 20, 2025 - Armadillo & Blaze Integration

## Summary

Added two new math libraries (Armadillo and Blaze) to the C++ library comparison project, expanding from 4 to 6 demo applications.

## Work Completed

### 1. Library Analysis
- Verified Armadillo version 14.2.2 (latest, Dec 2024) in `libs/armadillo-code`
- Verified Blaze version 3.9.0 (development branch) in `libs/blaze`

### 2. LAPACK/BLAS Setup (Windows via vcpkg)
- Installed OpenBLAS 0.3.29 via vcpkg
- Installed lapack-reference 3.12.1 via vcpkg (required for Fortran naming conventions)
- **Key insight**: Armadillo requires LAPACK with trailing underscores (`dgetrf_`), which `lapack-reference` provides but plain `openblas` does not on Windows

### 3. Armadillo Demo App (`src/app_armadillo/`)
Created files:
- `CMakeLists.txt` - Links LAPACK and OpenBLAS with proper defines
- `main_armadillo.cpp` - Entry point
- `armadillo_lin_alg_solvers.cpp` - Demonstrates:
  - `solve()` (general and fast modes)
  - LU decomposition
  - QR decomposition
  - Cholesky decomposition
  - Direct matrix inversion
- `armadillo_eigen_solvers.cpp` - Demonstrates:
  - `eig_gen()` for general eigenvalue problems
  - `eig_sym()` for symmetric matrices

### 4. Blaze Demo App (`src/app_blaze/`)
Created files:
- `CMakeLists.txt` - Links LAPACK and OpenBLAS
- `main_blaze.cpp` - Entry point
- `blaze_lin_alg_solvers.cpp` - Custom implementations:
  - LU decomposition with partial pivoting
  - Direct matrix inversion via determinant
  - Cholesky decomposition
- `blaze_eigen_solvers.cpp` - Custom implementations:
  - Power iteration for dominant eigenvalue
  - QR algorithm for all eigenvalues

### 5. Converter Headers (`converters/`)
- `convert_armadillo.h` - Converts test data to `arma::mat`, `arma::vec`, `arma::cx_vec`
- `convert_blaze.h` - Converts test data to `blaze::DynamicMatrix`, `blaze::DynamicVector`

### 6. Documentation
- Updated README.md with:
  - New demo apps listed
  - LAPACK/OpenBLAS installation instructions for Windows
  - Library notes section with maintenance status

## Key Decisions

1. **Used lapack-reference instead of just openblas**: OpenBLAS alone doesn't provide LAPACK symbols with Fortran naming on Windows
2. **Blaze uses custom implementations**: Blaze's native `eigen()` requires additional LAPACK configuration, so we used Power Iteration and QR Algorithm
3. **Both libraries are header-only**: Source included in `libs/` folder

## Technical Details

CMake defines for Armadillo:
```cmake
ARMA_USE_LAPACK
ARMA_USE_BLAS
ARMA_DONT_USE_WRAPPER
ARMA_BLAS_UNDERSCORE
```

## Verification

All 6 demo apps build and run successfully:
- MML_DemoApp ✅
- Boost_DemoApp ✅
- Eigen_DemoApp ✅
- GSL_DemoApp ✅
- Armadillo_DemoApp ✅ (NEW)
- Blaze_DemoApp ✅ (NEW)

## Commits

1. `c7b8a25d` - Add Armadillo and Blaze demo apps with LAPACK support
2. `589a0c61` - Update README with Armadillo/Blaze setup and library notes
