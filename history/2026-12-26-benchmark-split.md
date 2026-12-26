# 2026-12-26: One benchmark program per library

Fixes the benchmark rows that measured the wrong library (bd ComparingCppMathLibs-bj5).

## What was wrong
- GSL, OpenBLAS and MKL export the same BLAS/LAPACK names. In the single program the linker
  gave MKL's `cblas_*` calls to GSL, and Armadillo's and Blaze's LAPACK calls to MKL.
- vcpkg's OpenBLAS built with MSVC has only generic C kernels, about 18x slower on `dgemm`.
- OpenBLAS 0.3.34's CMake build compiles `gemm.c` as `gemmtr`. LAPACK 3.12.1 calls `dgemmtr`
  from `dsytrf`, so Armadillo's inverse of a symmetric matrix was wrong (residual 16 instead of 1e-4).
  MKL's LAPACK had hidden this.

## What changed
- `Bench_<Library>` programs plus the `SpeedComparison` runner, which merges their CSV output.
  MKL is now in the summary tables. Each program prints its BLAS/LAPACK.
- `cmake/vcpkg-overlay-ports/openblas`: gemmtr fix, clang-cl, run-time CPU detection, AVX-512 off
  (those kernels crash in `dpotrf` with clang-cl 19).

## Results (ms; Ryzen AI 9 HX 370, one thread; old = combined program, new = median of three runs)

| Row | Library | Old | New |
|-----|---------|----:|----:|
| MatChain | Eigen | 134 | 7.5 |
| MatChain | Armadillo | 135 | 7.4 |
| MatChain | Blaze | 56 | 7.4 |
| MatChain | MKL | 55 | 7.6 |
| LinSolve | Eigen | 19.6 | 2.0 |
| QR | Eigen | 47 | 4.9 |
| Cholesky | Eigen | 10.7 | 1.2 |
| Gram | MKL | 4.2 | 0.60 |
| Gram | Armadillo | 5.4 | 0.35 |

Armadillo's and Blaze's solver times barely move: MKL's LAPACK before, their own now.

## Limits
- Runs vary by up to 2x per program, possibly because the CPU mixes fast and compact cores.
- MKL is still 2025.3. The Linux branch of the CMake file is untested.
- Backends differ (MKL on its own LAPACK, Armadillo/Blaze on reference LAPACK, Eigen on its own
  decompositions over OpenBLAS). Whether to equalise them is a question for the comparison design.
