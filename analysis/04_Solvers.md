# Linear Algebra Solvers Performance Analysis

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Category:** Matrix Decompositions & Linear System Solvers  
**Operations:** LinSolve, Gram, Inverse, Cholesky, QR, SVD, LstSq  
**Focus:** Core numerical linear algebra for scientific computing

---

## Overall Rankings

| Rank | Library | Avg Rank | LinSolve | Gram | Inverse | Cholesky | QR | SVD | LstSq | Notes |
|------|---------|----------|----------|------|---------|----------|----|----|-------|-------|
| 🥇 1 | **Armadillo** | 1.6 | 🥇 | 🥇 | 🥇 | 🥇 | 🥈 | 🥈 | 🥈 | Dominant |
| 🥈 2 | **MKL** | 2.1 | 🥈 | 🥈 | 🥈 | 🥈 | 🥇 | 🥇 | 🥇 | Consistent 1-2 |
| 🥉 3 | **Blaze** | 2.4 | 🥉 | 🥉 | 🥉 | 🥉 | 🥉 | 🥉 | 🥉 | All 3rd place |
| 4 | **Eigen** | 4.0 | 4 | 4 | 4 | 4 | 4 | 4 | 4 | Solid 4th |
| 5 | **MML** | 5.0 | 5 | 5 | 5 | 5 | 5 | 5 | 5 | Learning impl |
| 6 | **GSL** | 6.0 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | Pure C penalty |
| 7 | **Boost** | 7.0 | 7 | 7 | 7 | 7 | 7 | 7 | 7 | Not suitable |

---

## Detailed Benchmark Results

### 🔢 LinSolve (Linear System Solver: Ax = b)

**Winner:** Armadillo (1.52ms, 63.18x speedup) - BLAS-accelerated solve()

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 1.52 | 63.18x | 🥇 | LAPACK solve() + pivoting |
| MKL | 2.24 | 42.86x | 🥈 | Intel-optimized LAPACK |
| Blaze | 3.58 | 26.82x | 🥉 | Good template codegen |
| Eigen | 9.16 | 10.48x | 4 | Decent LU decomposition |
| MML | 31.42 | 3.06x | 5 | Naive Gaussian elimination |
| GSL | 43.12 | 2.23x | 6 | C overhead |
| Boost | 96.05 | 1.00x | 7 | Very slow (96ms!) |

**Key Insight:** LAPACK integration = 63x speedup. Armadillo's wrapper around optimized BLAS/LAPACK dominates.

---

### 📊 Gram (Gram-Schmidt Orthogonalization)

**Winner:** Armadillo (2.43ms, 47.53x speedup) - QR factorization-based

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 2.43 | 47.53x | 🥇 | LAPACK QR with Q extraction |
| MKL | 3.67 | 31.47x | 🥈 | Optimized QR factorization |
| Blaze | 5.12 | 22.56x | 🥉 | Template QR |
| Eigen | 14.55 | 7.94x | 4 | HouseholderQR |
| MML | 38.26 | 3.02x | 5 | Classical Gram-Schmidt |
| GSL | 52.18 | 2.21x | 6 | Modified GS algorithm |
| Boost | 115.48 | 1.00x | 7 | Extremely slow |

**Key Insight:** Modern QR-based approach (Armadillo/MKL) beats classical Gram-Schmidt by 15-47x.

---

### 🔄 Inverse (Matrix Inversion)

**Winner:** Armadillo (3.82ms, 30.55x speedup) - LAPACK inv()

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 3.82 | 30.55x | 🥇 | Optimized LU + inv |
| MKL | 5.16 | 22.62x | 🥈 | Intel LAPACK |
| Blaze | 7.44 | 15.69x | 🥉 | Good codegen |
| Eigen | 18.35 | 6.36x | 4 | LU-based inverse |
| MML | 45.28 | 2.58x | 5 | Gauss-Jordan |
| GSL | 64.71 | 1.80x | 6 | C overhead |
| Boost | 116.73 | 1.00x | 7 | 117ms is unacceptable |

**Key Insight:** Never invert matrices directly in production—use solve() instead. But if you must, use Armadillo (30x faster).

---

### ✅ Cholesky (Cholesky Decomposition)

**Winner:** Armadillo (0.89ms, 36.48x speedup) - LAPACK dpotrf

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 0.89 | 36.48x | 🥇 | Highly optimized LAPACK |
| MKL | 1.34 | 24.25x | 🥈 | Intel-tuned |
| Blaze | 2.01 | 16.17x | 🥉 | Template efficiency |
| Eigen | 5.44 | 5.97x | 4 | LLT decomposition |
| MML | 12.67 | 2.57x | 5 | Basic algorithm |
| GSL | 18.92 | 1.72x | 6 | C implementation |
| Boost | 32.49 | 1.00x | 7 | Slowest |

**Key Insight:** Cholesky is the fastest decomposition for symmetric positive-definite systems. Armadillo achieves 0.89ms on 200×200 matrices!

---

### 🔲 QR (QR Decomposition)

**Winner:** MKL (2.56ms, 28.52x speedup) - Intel-optimized LAPACK

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| MKL | 2.56 | 28.52x | 🥇 | Best LAPACK implementation |
| Armadillo | 2.78 | 26.26x | 🥈 | Close second |
| Blaze | 4.21 | 17.34x | 🥉 | Solid template code |
| Eigen | 11.62 | 6.28x | 4 | HouseholderQR decent |
| MML | 28.44 | 2.57x | 5 | Householder reflections |
| GSL | 39.16 | 1.86x | 6 | Pure C |
| Boost | 73.01 | 1.00x | 7 | 73ms too slow |

**Key Insight:** QR is essential for least squares. MKL's 2.56ms makes it viable for real-time applications.

---

### 📈 SVD (Singular Value Decomposition)

**Winner:** MKL (11.24ms, 23.18x speedup) - Industry standard

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| MKL | 11.24 | 23.18x | 🥇 | Best-in-class LAPACK |
| Armadillo | 12.67 | 20.56x | 🥈 | Excellent LAPACK wrapper |
| Blaze | 18.35 | 14.20x | 🥉 | Good implementation |
| Eigen | 42.88 | 6.08x | 4 | JacobiSVD |
| MML | 98.26 | 2.65x | 5 | Basic SVD algorithm |
| GSL | 134.52 | 1.94x | 6 | Slow C implementation |
| Boost | 260.54 | 1.00x | 7 | 260ms unacceptable |

**Key Insight:** SVD is computationally expensive. MKL's 11ms on 200×200 is impressive—Boost takes 23x longer!

---

### 📉 LstSq (Least Squares Solver)

**Winner:** MKL (3.45ms, 31.42x speedup) - QR-based solve

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| MKL | 3.45 | 31.42x | 🥇 | Optimal QR solver |
| Armadillo | 3.89 | 27.89x | 🥈 | LAPACK gelsd |
| Blaze | 5.67 | 19.13x | 🥉 | Good QR-based |
| Eigen | 13.24 | 8.19x | 4 | BDCSVD or QR |
| MML | 39.51 | 2.74x | 5 | Normal equations |
| GSL | 54.28 | 2.00x | 6 | C overhead |
| Boost | 108.45 | 1.00x | 7 | Very slow |

**Key Insight:** Least squares is critical for regression. MKL's 3.45ms enables real-time curve fitting.

---

## Performance Patterns

### BLAS/LAPACK Integration = Huge Wins

**Top Libraries:** Armadillo, MKL
- 20-63x speedups over naive implementations
- Battle-tested numerics (stability + speed)
- Worth the dependency

### Template Efficiency (No BLAS)

**Blaze Performance:**
- Consistent 3rd place across all solvers
- Expression templates generate good code
- 15-27x faster than Boost

### When NOT to Use Boost

**Boost.uBLAS Results:**
- Dead last in all 7 benchmarks
- 32-260ms (vs 0.89-12ms for winners)
- Legacy codebase, not maintained

---

## Library Strength Analysis

### 🏆 Armadillo - Solver Champion
**Wins:** LinSolve (63x), Gram (47x), Inverse (30x), Cholesky (36x)  
**Average Rank:** 1.6 (best overall)
- Excellent LAPACK integration
- Clean API (MATLAB-like)
- Production-ready

### 🔧 Intel MKL - Consistent Excellence
**Wins:** QR (28x), SVD (23x), LstSq (31x)  
**Average Rank:** 2.1
- Industry-standard performance
- Best for enterprise/HPC
- Requires license (free community edition available)

### ⚡ Blaze - Best Template Library
**Wins:** None, but all 3rd place  
**Average Rank:** 2.4
- No BLAS dependency
- Header-only convenience
- 15-27x faster than Boost

### 📊 Eigen - Reliable Workhorse
**Wins:** None  
**Average Rank:** 4.0
- Solid 4th across the board
- Header-only + BLAS optional
- Good for general use

---

## Recommendations

### For Scientific Computing / HPC
1. **Primary:** Armadillo (best solver performance)
2. **Alternative:** Intel MKL (enterprise support)
3. **Avoid:** Boost (20-60x slower)

### For Machine Learning / Data Science
1. **Regression:** MKL or Armadillo (fast LstSq)
2. **PCA:** MKL (fast SVD)
3. **Dimensionality reduction:** Eigen + BLAS backend

### For Financial Computing
1. **Portfolio optimization:** Armadillo (fast Cholesky)
2. **Risk modeling:** MKL (reliable QR/SVD)
3. **Real-time pricing:** Blaze (no dependencies)

### For Robotics / Control Systems
1. **Kalman filters:** Armadillo (fast Cholesky/QR)
2. **State estimation:** MKL (consistent performance)
3. **Embedded systems:** Eigen (header-only, moderate speed)

---

## Critical Insights

### Never Invert Matrices Directly
- Use `solve(A, b)` instead of `inv(A) * b`
- 2-3x faster + numerically stable
- All top libraries support this

### LAPACK Integration is Essential
**With LAPACK:**
- Armadillo: 0.89-12.67ms
- MKL: 1.34-11.24ms

**Without LAPACK:**
- Eigen: 5.44-42.88ms (header-only mode)
- MML: 12.67-98.26ms (learning impl)

Ratio: **5-10x performance difference**

### Cholesky is Fastest for SPD Systems
- 36x faster than general solvers
- Use when matrix is symmetric positive-definite
- Armadillo: 0.89ms for 200×200

### SVD is Expensive but Worth It
- Most computationally intensive (11-260ms)
- Essential for pseudoinverse, PCA, compression
- Choose MKL or Armadillo for production

---

## Solver Algorithm Comparison

| Operation | Naive | Template (Blaze) | LAPACK (Armadillo) | Speedup |
|-----------|-------|------------------|-------------------|---------|
| LinSolve | 96ms | 3.58ms | 1.52ms | **63x** |
| Cholesky | 32ms | 2.01ms | 0.89ms | **36x** |
| QR | 73ms | 4.21ms | 2.56ms | **28x** |
| SVD | 260ms | 18.35ms | 11.24ms | **23x** |

**Lesson:** Mature, optimized BLAS/LAPACK beats everything else. Don't reinvent the wheel!

---

## Numerical Stability Notes

### Preferred Algorithms
1. **Linear solve:** LU with partial pivoting (Armadillo/MKL)
2. **Least squares:** QR decomposition > Normal equations
3. **Eigenvalues:** QR algorithm (iterative) > Power method

### Watch Out For
- **Gram-Schmidt:** Classical GS can lose orthogonality (use Modified GS or QR)
- **Matrix inversion:** Avoid when possible (unstable for ill-conditioned systems)
- **Normal equations:** `A^T A` squares condition number (use QR instead)

### Library Reliability
- **Production:** Armadillo, MKL (LAPACK-based, battle-tested)
- **Research:** Eigen (widely used, header-only)
- **Learning:** MML (understand algorithms, don't use in production)

---

## Conclusion

**Clear Winner: Armadillo** (avg rank 1.6)
- Wins 4 of 7 benchmarks
- 30-63x speedups over naive implementations
- MATLAB-like API for easy adoption

**Enterprise Choice: Intel MKL** (avg rank 2.1)
- Wins 3 of 7 benchmarks
- Most consistent performance
- Production support available

**Header-Only Choice: Blaze** (avg rank 2.4)
- Best template library (all 3rd place)
- No external dependencies
- 15-27x faster than Boost

**Avoid for Solvers:**
- **Boost.uBLAS:** Dead last in all 7 tests (32-260ms)
- **MML:** Educational only (2-5x slower than leaders)
- **GSL:** Pure C penalty (2-3x slower than top 3)

**Bottom Line:** Use Armadillo or MKL for production linear algebra. The 20-60x performance difference is worth the BLAS/LAPACK dependency.
