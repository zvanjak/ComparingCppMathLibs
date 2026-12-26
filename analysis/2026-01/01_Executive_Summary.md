# C++ Math Library Performance Analysis - Executive Summary

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Date:** January 25, 2026  
**Benchmark Version:** v4 (with Numerical Analysis categories)  
**Libraries Tested:** 7 (MML, Eigen, GSL, Boost, Armadillo, Blaze, Intel MKL)

---

## Overall Performance Rankings

### By Category Winners

| Category | 🥇 1st Place | 🥈 2nd Place | 🥉 3rd Place |
|----------|--------------|--------------|--------------|
| **VecMatBasic** | Blaze (2.3 avg rank) | Eigen/Armadillo (2.8) | MKL (3.0) |
| **VecMatAdvanced** | Eigen (2.2 avg rank) | MKL (2.4) | MML (2.8) |
| **Solvers** | Armadillo (1.6 avg rank) | MKL (2.1) | Blaze (2.4) |
| **EigenSolvers** | MKL (1.5 avg rank) | Armadillo (2.0) | Eigen (3.0) |
| **Derivation** | **Boost** (1.0 - all tests) | MML (2.0) | GSL (3.0) |
| **Integration** | **Boost** (1.0 - all tests) | MML (2.0) | GSL (3.0) |
| **ODE Solvers** | **Boost** (1.0 - all tests) | MML (2.0) | GSL (3.0) |
| **Interpolation** | **GSL** (1.0 - 4/4 tests) | MML (2.0) | - |
| **Root Finding** | **Boost** (1.0 - all tests) | MML (2.0) | GSL (3.0) |

---

## Numerical Analysis Performance Summary

### Category Champions

| Category | Winner | Speedup vs Baseline | Key Finding |
|----------|--------|---------------------|-------------|
| **Derivation** | Boost | 3.5-32x | Boost.Math finite_difference dominates |
| **Integration** | Boost | 2-4x | Boost tanh-sinh quadrature excels |
| **ODE Solvers** | Boost | 3.5-4.5x | Boost.odeint header-only wins |
| **Interpolation** | GSL | 2.6-19x | GSL O(n) algorithms vs O(n²) |
| **Root Finding** | Boost | 1.9-44x | Boost bisect + Newton fastest |

### Numerical Analysis Matrix

| Library | Derivation | Integration | ODE | Interpolation | Root Finding |
|---------|:----------:|:-----------:|:---:|:-------------:|:------------:|
| **Boost** | 🥇 **All** | 🥇 **All** | 🥇 **All** | ❌ N/A | 🥇 **All** |
| **MML** | 🥈 | 🥈 | 🥈 | 🥈 | 🥈 |
| **GSL** | 🥉 | 🥉 | 🥉 | 🥇 **All** | 🥉 |

**Key Finding: Boost Math dominates numerical analysis** (wins 4/5 categories)
- Exception: **GSL wins Interpolation** (better algorithmic complexity)

---

## Key Findings

### 🚀 Eigen BLAS Backend Impact

Enabling Eigen's BLAS/LAPACK backend resulted in **dramatic performance improvements**:
- **EigenGen**: 5926ms → 27ms (**218x faster!**)
- **EigenSym**: 403ms → 5ms (**80x faster**)
- Eigen jumped from 4th to 3rd place in EigenSolvers

### � Numerical Analysis Highlights

**Boost Math Library** emerges as the clear leader for numerical analysis:
- **Derivation**: 28-32x faster than GSL (finite_difference library)
- **ODE Solvers**: 3.5-4.5x faster than competitors (Boost.odeint)
- **Root Finding**: Up to 44x faster (Newton-Raphson with analytical derivatives)
- **Integration**: 2-4x faster (tanh-sinh quadrature)

**GSL Exception**: Dominates **Interpolation** with 3-19x speedups
- Polynomial: 19x faster (O(n) vs MML's O(n²) Neville)
- Linear/Spline: 2.6-3.2x faster (gsl_interp_accel accelerator)

### �💪 Strengths by Library

**Armadillo** - Best overall for linear algebra solvers
- Dominates: LinSolve (30.8x speedup), Inverse (19.3x), SVD (40x), LstSq (63.6x)
- Average rank: 1.6 across all solver benchmarks

**Intel MKL** - Industry standard performance
- Consistent top-3 finishes across all categories
- Best for: NBody simulation (20.5x), QR decomposition (13.8x)

**Blaze** - Fastest basic operations
- Wins: Add (10.2x), VecNorm (10.7x), Gram matrix (6.2x)
- Excellent SIMD optimizations for element-wise operations

**Eigen** - Best versatility with BLAS backend
- #1 in VecMatAdvanced (2.2 avg rank)
- Wins: KMeans clustering (24x speedup)
- Strong performance across all categories

**GSL** - Reliable workhorse
- Good balance of speed and functionality
- Competitive in most benchmarks
- Excellent for: MatChain (2.6x), MatExp (2.5x)

**MML** - Educational focus, competitive in select areas
- Best for: RayTri intersection tests (9.1x)
- Good for: KMeans (18.9x), NBody (15.3x)
- Weaker on decompositions and eigensolvers

**Boost uBLAS** - Lagging behind modern alternatives (but Boost.Math shines!)
- uBLAS: Consistently slowest in most linear algebra categories
- **Boost.Math**: Dominates all numerical analysis categories!
- Consider alternatives for linear algebra, but **use Boost for numerical methods**

---

## Performance Insights

### Memory-Bound Operations (Add, Transpose)
Top performers hit memory bandwidth limits (~0.04ms for Add across Blaze, MKL, Armadillo, Eigen)

### Compute-Intensive Operations
- **Eigensolvers**: Armadillo/MKL dominate (10-27ms vs MML's 6.6 seconds!)
- **SVD**: Armadillo exceptional (33ms vs GSL's 1.3s)
- **Matrix Chain**: GSL/Blaze excel with optimization (54ms)

### Algorithm-Heavy Operations
- **KMeans**: Eigen wins (3.2ms) with excellent cache utilization
- **NBody**: MKL/Eigen excel (11ms) with vectorization
- **RayTri**: MML optimized geometry code (263ms)

### Numerical Analysis Operations
- **ODE Solvers**: Boost.odeint 3.5-4.5x faster (header-only templates)
- **Root Finding**: Boost 1.9-44x faster (Newton with analytical derivatives)
- **Interpolation**: GSL 3-19x faster (optimized C, accelerators)
- **Derivation**: Boost 28-32x faster (finite_difference templates)

---

## Recommendations

### For Production Applications
1. **General Linear Algebra**: Armadillo + BLAS/LAPACK
2. **High-Performance Computing**: Intel MKL
3. **Header-Only + Performance**: Eigen with BLAS backend
4. **SIMD-Optimized Ops**: Blaze
5. **Numerical Analysis**: Boost.Math (derivation, integration, ODE, roots)
6. **Interpolation**: GSL

### For Research/Education
- **MML**: Good for learning, competitive in specific domains
- **GSL**: Reliable, well-documented scientific library

### Numerical Analysis Library Selection

| Task | Best Choice | Alternative |
|------|-------------|-------------|
| **Differentiation** | Boost.Math | MML |
| **Integration** | Boost.Math | GSL |
| **ODE Solving** | Boost.odeint | GSL |
| **Interpolation** | GSL | MML (barycentric) |
| **Root Finding** | Boost.Math | MML |

### Critical Configuration
⚠️ **Always enable BLAS/LAPACK backends** for Eigen and Armadillo
- Eigen: Add `EIGEN_USE_BLAS` and `EIGEN_USE_LAPACK` defines
- Armadillo: Link against OpenBLAS or Intel MKL
- Performance difference: **10-200x faster** for decompositions!

---

## Benchmark Configuration

- Matrix sizes: 500×500 (chain/solve), 300×300 (inverse), 200×200 (eigen)
- Vector size: 1,000,000 elements
- N-Body: 300 particles, 50 steps
- K-Means: 10,000 points, 15 clusters
- Ray-Triangle: 5,000 rays × 5,000 triangles
- ODE: t=[0,10], 1000 steps, RK4 method
- Interpolation: 50 data points, 10,000 queries
- Root Finding: 1000 iterations, tol=1e-10
- Warmup runs: 2, Timed runs: 5

---

**Analysis Documents:**

### Linear Algebra
- [02_VecMatBasic.md](02_VecMatBasic.md) - Vector/matrix basic operations
- [03_VecMatAdvanced.md](03_VecMatAdvanced.md) - Advanced matrix operations
- [04_Solvers.md](04_Solvers.md) - Linear system solvers
- [05_EigenSolvers.md](05_EigenSolvers.md) - Eigenvalue/eigenvector solvers

### Numerical Analysis
- [08_Derivation.md](08_Derivation.md) - Numerical differentiation
- [09_Integration.md](09_Integration.md) - Numerical integration
- [10_ODE_Solvers.md](10_ODE_Solvers.md) - ODE solver performance
- [11_Interpolation.md](11_Interpolation.md) - Interpolation methods
- [12_RootFinding.md](12_RootFinding.md) - Root finding algorithms

### Reference
- [06_Methodology.md](06_Methodology.md) - Benchmark methodology
- [07_Selection_Guide.md](07_Selection_Guide.md) - Library selection guide
