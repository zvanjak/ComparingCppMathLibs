# Speed Comparison

**Date:** 2026-12-26
**Machine:** AMD Ryzen AI 9 HX 370 laptop, Windows 11, Visual Studio 2022, x64 Release
**Raw output:** `results/2026-12-26_typical_setup/`

Each library runs the way it is typically used:

| Library | Linear algebra comes from |
|---|---|
| MML 2.1 pre-release, Boost 1.93 | their own C++ code |
| GSL 2.9 | its own C code and its bundled CBLAS |
| Eigen 5.0.1 | OpenBLAS 0.3.34 where it has a routine, own code otherwise |
| Armadillo 15.8.1, Blaze 3.9 snapshot | reference LAPACK 3.12.1 on OpenBLAS 0.3.34 |
| Intel oneMKL 2025.3 | itself |

All libraries run on one thread.

## Findings

**Linear algebra.** Eigen, Armadillo, Blaze and MKL are close to each other, and which one leads
changes from test to test. MML, Boost and GSL are 3 to 110 times
slower in matrix products, solvers and eigenvalues, mainly because they do not use an optimised BLAS.

**MML, Boost and GSL on linear algebra.** GSL is faster than MML at solving, inverting, Cholesky,
least squares and general eigenvalues (1.7 to 6 times). MML is faster than GSL at QR, SVD and
symmetric eigenvalues (2 to 4 times). Boost has only LU, at about MML's speed.

**MML, Boost and GSL on numerical methods.** Boost is fastest or level with the fastest in 21 of 26 tests.

| Area | MML compared with the fastest | MML compared with GSL |
|---|---|---|
| Root finding | up to 3.2 times slower | faster in all 5 |
| Derivatives | level to 6 times slower | faster in all 5 |
| Integration | 6 to 27 times slower | 1.6 to 15 times slower |
| ODE solvers | 7 to 11 times slower | 1.5 to 2.6 times slower |
| Interpolation | 1.8 to 23 times slower | 1.8 to 23 times slower |

MML's integration and ODE times are mostly overhead around the function evaluations. The causes, and a
patch that makes the ODE solver level with Boost, are in
[MML_Integration_ODE_Profiling.md](MML_Integration_ODE_Profiling.md).

## How to read the tables

- Times are in milliseconds, for a fixed number of repetitions that is the same for every library.
- Each value is the median of five runs. Half of the values varied by more than 1.35x between runs, and
  the smallest ones by up to 2.6x, so ignore small differences.
- **Bold** marks the fastest and everything within 10% of it. Empty means the library has no such feature
  or the test does not apply.
- Numerical tests have known answers. A result outside the tolerance is reported and dropped; none was.
- NBody, KMeans and RayTri mostly time element access and small loops. MKL has nothing to test there.
- QR includes forming Q and R explicitly, which is expensive in GSL and MML.
- ODE: every library takes the same 1000 RK4 steps, but GSL's stepper also estimates its error, which costs extra work.
- Polynomial interpolation: MML uses Neville's algorithm at every point, GSL precomputes coefficients.

## Results

### VecMatBasic

| Test | MML | Boost | GSL | Eigen | Armadillo | Blaze | MKL |
|---|---:|---:|---:|---:|---:|---:|---:|
| Add | 0.69 | 0.70 | 0.25 | **0.079** | 0.087 | **0.081** | **0.079** |
| DotProd | 1.08 | 0.94 | 0.93 | **0.30** | **0.30** | 0.35 | 0.34 |
| Transpose | 0.81 | 0.56 | **0.12** | 0.63 | **0.11** | 0.30 | 0.18 |
| VecNorm | 5.03 | 0.92 | 1.27 | 0.26 | 0.62 | **0.19** | 1.27 |

### VecMatAdvanced

| Test | MML | Boost | GSL | Eigen | Armadillo | Blaze | MKL |
|---|---:|---:|---:|---:|---:|---:|---:|
| MatChain | 222 | 222 | 89.8 | **11.8** | **11.5** | **11.5** | **11.8** |
| MatExp | 14.9 | 15.1 | 6.51 | 1.41 | **0.84** | 1.53 | 1.15 |
| NBody | 26.1 | 427 | 113 | **20.3** | 74.6 | 33.7 |  |
| KMeans | 7.22 | 143 | 66.8 | **5.45** | 25.7 | 12.7 |  |
| RayTri | **423** | 4825 | 2107 | **452** | 1130 | 796 |  |

### Solvers

| Test | MML | Boost | GSL | Eigen | Armadillo | Blaze | MKL |
|---|---:|---:|---:|---:|---:|---:|---:|
| LinSolve | 104 | 87.9 | 17.7 | **3.40** | 4.07 | **3.51** | 4.33 |
| Gram | 17.3 | 24.9 | 7.11 | 0.91 | **0.55** | 4.29 | 0.96 |
| Inverse | 41.0 | 34.7 | 13.4 | 3.04 | **2.03** | **1.97** | 3.21 |
| Cholesky | 21.8 |  | 12.6 | 1.95 | **1.32** | 1.55 | 3.12 |
| QR | 236 |  | 508 | 17.1 | **10.9** | 13.5 | 15.3 |
| SVD | 710 |  | 2526 | 105 | **52.2** |  | 68.0 |
| LstSq | 28.9 |  | 9.94 | **2.98** | 3.37 |  | **2.90** |

### EigenSolvers

| Test | MML | GSL | Eigen | Armadillo | MKL |
|---|---:|---:|---:|---:|---:|
| EigenGen | 1939 | 460 | 40.7 | **18.7** | **17.5** |
| EigenSym | 24.0 | 78.1 | 7.01 | **3.25** | 5.32 |

### RootFinding

| Test | MML | Boost | GSL |
|---|---:|---:|---:|
| PolyRoot | 0.22 | **0.14** | 0.39 |
| TransRoot | 0.23 | **0.15** | 0.41 |
| ExpRoot | 0.31 | **0.24** | 0.55 |
| MultRoot | **0.23** | **0.21** | 0.47 |
| NewtonRoot | 0.22 | **0.069** | 0.25 |

### Integration

| Test | MML | Boost | GSL |
|---|---:|---:|---:|
| SimplePoly | 0.88 | **0.033** | 0.058 |
| TrigFunc | 0.95 | **0.12** | 0.29 |
| Gaussian | 6.59 | **0.35** | 0.60 |
| Oscillatory | 45.1 | 8.51 | **7.00** |
| Singular | 2.79 | **0.30** | 1.76 |

### Derivation

| Test | MML | Boost | GSL |
|---|---:|---:|---:|
| FirstDeriv | 1.30 | **0.21** | 2.06 |
| SecondDeriv | 1.21 | **0.22** | 1.88 |
| PartialDeriv | **0.54** | **0.51** | 1.75 |
| Gradient | **0.81** | **0.86** | 6.42 |
| Jacobian | 2.31 | **1.03** | 8.88 |

### ODE

| Test | MML | Boost | GSL |
|---|---:|---:|---:|
| HarmonicOsc | 46.4 | **4.78** | 20.6 |
| VanDerPol | 46.6 | **4.88** | 22.6 |
| Lorenz | 57.9 | **5.29** | 21.9 |
| SIR | 55.8 | **5.02** | 21.6 |
| Pendulum | 53.6 | **8.10** | 36.8 |

### Interpolation

| Test | MML | Boost | GSL |
|---|---:|---:|---:|
| Linear | 0.20 |  | **0.087** |
| Polynomial | 4.75 |  | **0.21** |
| CubicSpline | 0.21 | 0.23 | **0.12** |
| Barycentric | 3.12 | **0.70** |  |
| Akima | 0.22 | **0.072** | 0.11 |
| Runge | 0.24 | 0.15 | **0.12** |
