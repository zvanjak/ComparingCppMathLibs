# VecMatBasic Performance Analysis

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Category:** Basic Vector and Matrix Operations  
**Operations:** Add, DotProd, Transpose, VecNorm  
**Test Size:** 1,000,000 element vectors, 500×500 matrices

---

## Overall Rankings

| Rank | Library | Avg Rank | Add | DotProd | Transpose | VecNorm | Notes |
|------|---------|----------|-----|---------|-----------|---------|-------|
| 🥇 1 | **Blaze** | 2.25 | 🥇 1st | 🥈 2nd | 🥉 3rd | 🥇 1st | SIMD champion |
| 🥈 2 | **Eigen** | 2.75 | 🥇 1st | 🥇 1st | 6th | 🥈 2nd | With BLAS backend |
| 🥈 2 | **Armadillo** | 2.75 | 🥇 1st | 🥉 3rd | 🥇 1st | 6th | Excellent transpose |
| 4 | **MKL** | 3.00 | 🥇 1st | 5th | 🥉 3rd | 5th | Consistent |
| 5 | **GSL** | 4.25 | 5th | 6th | 🥈 2nd | 6th | Good transpose |
| 6 | **Boost** | 4.75 | 6th | 4th | 5th | 4th | Aging library |
| 7 | **MML** | 6.00 | 7th | 6th | 7th | 4th | Educational focus |

---

## Detailed Benchmark Results

### ⚡ Add (Vector Addition)

**Winner:** Blaze, Armadillo, MKL, Eigen (all tied at 0.04ms - memory bandwidth limited)

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Blaze | 0.04 | 10.24x | 🥇 | Optimal SIMD code |
| MKL | 0.04 | 10.22x | 🥇 | Intel optimizations |
| Armadillo | 0.04 | 10.24x | 🥇 | BLAS backend |
| Eigen | 0.04 | 9.84x | 🥇 | With BLAS enabled |
| GSL | 0.14 | 2.83x | 5 | Pure C overhead |
| Boost | 0.35 | 1.13x | 6 | Expression templates lag |
| MML | 0.40 | 1.00x | 7 | Reference baseline |

**Key Insight:** Top 4 libraries hit memory bandwidth ceiling. Further optimization requires hardware changes, not code improvements.

---

### 🎯 DotProd (Dot Product)

**Winner:** Eigen (0.18ms, 3.34x speedup)

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Eigen | 0.18 | 3.34x | 🥇 | Excellent vectorization |
| Blaze | 0.20 | 3.00x | 🥈 | Close second with SIMD |
| Armadillo | 0.59 | 1.03x | 🥉 | BLAS call overhead? |
| Boost | 0.59 | 1.02x | 4 | Competitive here |
| MKL | 0.60 | 1.01x | 5 | Surprisingly average |
| GSL | 0.60 | 1.00x | 6 | Reference performance |
| MML | 0.60 | 1.00x | 6 | Tied with GSL |

**Key Insight:** Eigen's template optimizations shine on reduction operations. BLAS overhead visible for Armadillo/MKL on small vectors.

---

### 🔄 Transpose (Matrix Transpose)

**Winner:** Armadillo (0.06ms, 10.52x speedup)

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 0.06 | 10.52x | 🥇 | Cache-aware blocking |
| GSL | 0.07 | 8.26x | 🥈 | Efficient C implementation |
| Blaze | 0.12 | 5.11x | 🥉 | Good but not best |
| MKL | 0.12 | 5.10x | 🥉 | Tied with Blaze |
| Boost | 0.30 | 1.96x | 5 | Slower expression handling |
| Eigen | 0.37 | 1.61x | 6 | Lazy evaluation overhead? |
| MML | 0.60 | 1.00x | 7 | Simple naive implementation |

**Key Insight:** Cache-oblivious algorithms (Armadillo) and hand-tuned code (GSL) dominate. Eigen's lazy evaluation may hurt here.

---

### 📏 VecNorm (Vector Norm / Magnitude)

**Winner:** Blaze (0.08ms, 10.72x speedup)

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Blaze | 0.08 | 10.72x | 🥇 | Superb SIMD utilization |
| Eigen | 0.15 | 5.24x | 🥈 | Good vectorization |
| Boost | 0.59 | 1.38x | 🥉 | Decent performance |
| MML | 0.61 | 1.34x | 4 | Close to Boost |
| MKL | 0.80 | 1.01x | 5 | Unexpected slowness |
| Armadillo | 0.81 | 1.00x | 6 | BLAS call overhead |
| GSL | 0.81 | 1.00x | 6 | Baseline |

**Key Insight:** Template libraries (Blaze, Eigen) excel with inline SIMD. BLAS libraries slower due to function call overhead on small operations.

---

## Performance Patterns

### Memory-Bound vs Compute-Bound

**Memory-Bound (Add):**
- Top performers cluster at 0.04ms (hardware limit)
- Little room for software optimization
- Memory bandwidth is the bottleneck

**Compute-Bound (DotProd, VecNorm):**
- More variation in results (2-10x differences)
- SIMD and vectorization matter significantly
- Template metaprogramming wins

### Library Strengths

| Library | Sweet Spot | Why |
|---------|------------|-----|
| **Blaze** | Element-wise ops | Aggressive SIMD, zero-overhead abstractions |
| **Eigen** | Reduction ops | Excellent template optimizations, BLAS backend |
| **Armadillo** | Transpose, BLAS ops | Cache-aware, mature BLAS integration |
| **MKL** | Production workloads | Consistent, well-tested, Intel-optimized |
| **GSL** | Scientific computing | Reliable, well-documented, battle-tested |

---

## Recommendations

### For Performance-Critical Basic Operations

1. **Element-wise operations (Add, Scale):** Blaze or Eigen
2. **Dot products / Reductions:** Eigen (with BLAS)
3. **Matrix transpose:** Armadillo
4. **General purpose:** Intel MKL (consistent performance)

### Configuration Matters

⚠️ **Critical:** Ensure BLAS/LAPACK backends are enabled:
```cmake
# Eigen
target_compile_definitions(YourTarget PRIVATE 
    EIGEN_USE_BLAS 
    EIGEN_USE_LAPACK
)

# Armadillo
target_compile_definitions(YourTarget PRIVATE 
    ARMA_USE_LAPACK 
    ARMA_USE_BLAS
)
```

### When to Use Each Library

- **Blaze**: Maximum SIMD performance for element-wise ops
- **Eigen**: Header-only, excellent all-rounder with BLAS
- **Armadillo**: MATLAB-like syntax, best BLAS integration
- **MKL**: Production systems requiring consistency
- **GSL**: Scientific applications, C compatibility
- **MML**: Educational purposes, learning implementations

---

## Conclusion

For basic vector/matrix operations:
- **Winner: Blaze** for raw SIMD performance
- **Runner-up: Eigen** for versatility with BLAS backend
- **Honorable mention: Armadillo** for mature BLAS integration

All modern libraries (Blaze, Eigen, Armadillo, MKL) are competitive for basic operations. Choose based on:
1. Ecosystem compatibility
2. API preference (MATLAB-like vs C++)
3. Licensing requirements
4. Build system constraints (header-only vs linked)
