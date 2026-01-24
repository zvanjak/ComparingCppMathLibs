# C++ Math Library Performance Analysis - Executive Summary

**Date:** January 24, 2026  
**Benchmark Version:** v3 (with Eigen BLAS/LAPACK backend enabled)  
**Libraries Tested:** 7 (MML, Eigen, GSL, Boost uBLAS, Armadillo, Blaze, Intel MKL)

---

## Overall Performance Rankings

### By Category Winners

| Category | 🥇 1st Place | 🥈 2nd Place | 🥉 3rd Place |
|----------|--------------|--------------|--------------|
| **VecMatBasic** | Blaze (2.3 avg rank) | Eigen/Armadillo (2.8) | MKL (3.0) |
| **VecMatAdvanced** | Eigen (2.2 avg rank) | MKL (2.4) | MML (2.8) |
| **Solvers** | Armadillo (1.6 avg rank) | MKL (2.1) | Blaze (2.4) |
| **EigenSolvers** | MKL (1.5 avg rank) | Armadillo (2.0) | Eigen (3.0) |

---

## Key Findings

### 🚀 Eigen BLAS Backend Impact

Enabling Eigen's BLAS/LAPACK backend resulted in **dramatic performance improvements**:
- **EigenGen**: 5926ms → 27ms (**218x faster!**)
- **EigenSym**: 403ms → 5ms (**80x faster**)
- Eigen jumped from 4th to 3rd place in EigenSolvers

### 💪 Strengths by Library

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

**Boost uBLAS** - Lagging behind modern alternatives
- Consistently slowest in most categories
- Consider alternatives for performance-critical applications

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

---

## Recommendations

### For Production Applications
1. **General Linear Algebra**: Armadillo + BLAS/LAPACK
2. **High-Performance Computing**: Intel MKL
3. **Header-Only + Performance**: Eigen with BLAS backend
4. **SIMD-Optimized Ops**: Blaze

### For Research/Education
- **MML**: Good for learning, competitive in specific domains
- **GSL**: Reliable, well-documented scientific library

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
- Warmup runs: 2, Timed runs: 5

---

**Next Steps:**
- See detailed category analyses: `02_VecMatBasic.md`, `03_VecMatAdvanced.md`, `04_Solvers.md`, `05_EigenSolvers.md`
- Review methodology: `06_Methodology.md`
- Check recommendations: `07_Library_Selection_Guide.md`
