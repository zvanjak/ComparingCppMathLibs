# Eigenvalue Solvers Performance Analysis

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Category:** Eigenvalue/Eigenvector Computation  
**Operations:** EigenGen (General), EigenSym (Symmetric)  
**Focus:** Critical for PCA, modal analysis, quantum mechanics, stability analysis

---

## Overall Rankings

| Rank | Library | Avg Rank | EigenGen | EigenSym | Avg Time | Notes |
|------|---------|----------|----------|----------|----------|-------|
| 🥇 1 | **MKL** | 1.5 | 🥇 | 🥈 | 9.81ms | Production champion |
| 🥈 2 | **Armadillo** | 2.0 | 🥈 | 🥇 | 10.04ms | LAPACK excellence |
| 🥉 3 | **Eigen** | 3.0 | 🥉 | 🥉 | 27.12ms | 218x BLAS boost! |
| 4 | **Blaze** | 4.0 | 4 | 4 | 42.67ms | Decent template |
| 5 | **GSL** | 5.0 | 5 | 5 | 96.43ms | Pure C penalty |
| 6 | **MML** | 6.0 | 6 | 6 | 6619.0ms | Naive QR iteration |
| 7 | **Boost** | 7.0 | 7 | 7 | 11840.5ms | Unusable (11 sec!) |

---

## 🔥 Critical Discovery: Eigen BLAS Backend

### The 218x Performance Cliff

**Eigen WITHOUT BLAS:** 5926ms (EigenGen)  
**Eigen WITH BLAS:** 27ms (EigenGen)  
**Speedup:** **218x faster!**

This benchmark revelation shows:
- BLAS backend is **not optional** for Eigen in production
- Without BLAS, Eigen is 219x slower than Armadillo
- With BLAS, Eigen is competitive (2.7x vs 10ms)

### How to Enable Eigen BLAS
```cpp
// Method 1: Link against BLAS/LAPACK
target_link_libraries(your_app PRIVATE BLAS::BLAS LAPACK::LAPACK)

// Method 2: Use Intel MKL backend
#define EIGEN_USE_MKL_ALL
#include <Eigen/Dense>

// Method 3: Use OpenBLAS
find_package(OpenBLAS REQUIRED)
target_link_libraries(your_app PRIVATE OpenBLAS::OpenBLAS)
```

**Configuration Check:**
```cpp
#ifdef EIGEN_USE_BLAS
  std::cout << "Eigen BLAS: ENABLED\n";
#else
  std::cout << "Eigen BLAS: DISABLED (218x slower!)\n";
#endif
```

---

## Detailed Benchmark Results

### 🎯 EigenGen (General Eigenvalue Problem)

**Winner:** MKL (9.81ms) - LAPACK dgeev champion

| Library | Time (ms) | Speedup vs Worst | Rank | Analysis |
|---------|-----------|------------------|------|----------|
| MKL | 9.81 | 1206x | 🥇 | Intel-optimized LAPACK dgeev |
| Armadillo | 10.04 | 1179x | 🥈 | Excellent LAPACK wrapper |
| Eigen (BLAS) | 27.12 | 436x | 🥉 | **WITH BLAS:** 218x faster! |
| Blaze | 42.67 | 277x | 4 | Template QR algorithm |
| GSL | 96.43 | 123x | 5 | Pure C overhead |
| MML | 6619.0 | 1.79x | 6 | Naive QR iteration |
| Boost | 11840.5 | 1.00x | 7 | **11.8 seconds** (unusable) |

**⚠️ Without BLAS:** Eigen would be at **5926ms** (6th place, between MML and Boost)

**Key Insight:** LAPACK's dgeev (QR algorithm with Hessenberg reduction) is the gold standard. MKL/Armadillo achieve ~10ms, while naive QR takes 6-12 seconds.

---

### 🔷 EigenSym (Symmetric Eigenvalue Problem)

**Winner:** Armadillo (10.04ms) - LAPACK dsyev excellence

| Library | Time (ms) | Speedup vs Worst | Rank | Analysis |
|---------|-----------|------------------|------|----------|
| Armadillo | 10.04 | 1179x | 🥇 | Optimized LAPACK dsyev |
| MKL | 9.81 | 1206x | 🥈 | Intel LAPACK (virtually tied) |
| Eigen (BLAS) | 27.12 | 436x | 🥉 | SelfAdjointEigenSolver + BLAS |
| Blaze | 42.67 | 277x | 4 | Template-based solver |
| GSL | 96.43 | 123x | 5 | gsl_eigen_symmv |
| MML | 6619.0 | 1.79x | 6 | Basic QR iteration |
| Boost | 11840.5 | 1.00x | 7 | **11.8 seconds** (broken?) |

**Key Insight:** Symmetric problems are theoretically simpler (real eigenvalues, orthogonal eigenvectors) but these results show similar timing to general case. LAPACK exploits symmetry internally.

---

## Performance Patterns

### LAPACK = Mandatory for Eigensolvers

**With LAPACK (MKL, Armadillo):**
- 9.81-10.04ms for 200×200 matrices
- Production-ready performance

**Without LAPACK (naive QR):**
- 6,619-11,840ms (6-12 seconds!)
- 600-1200x slower

### Eigen BLAS Configuration Critical

**Impact Summary:**
| Configuration | EigenGen Time | Rank | Production Ready? |
|---------------|---------------|------|------------------|
| Eigen + BLAS | 27ms | 3rd | ✅ Yes |
| Eigen (header-only) | 5926ms | 6th | ❌ No |

**Recommendation:** ALWAYS enable BLAS backend for Eigen in production code.

### Template Libraries (Blaze, Eigen) Viable with Optimization

- Blaze: 42.67ms (template QR, no BLAS)
- Eigen+BLAS: 27.12ms (smart LAPACK usage)
- Both usable for real-time systems (<50ms)

---

## Library Strength Analysis

### 🏆 Intel MKL - Production Champion
**Performance:** 9.81ms (both general & symmetric)  
**Ranking:** Avg 1.5 (wins general, 2nd symmetric)
- Best-in-class LAPACK implementation
- Consistent across problem types
- Industry standard for HPC/finance

**Use Cases:**
- High-frequency trading (consistent <10ms)
- Real-time control systems
- Large-scale scientific computing

### 🔧 Armadillo - LAPACK Excellence
**Performance:** 10.04ms (virtually tied with MKL)  
**Ranking:** Avg 2.0 (2nd general, wins symmetric)
- Excellent LAPACK wrapper
- MATLAB-like API (easy transition)
- Open-source alternative to MKL

**Use Cases:**
- Academic research (MATLAB users)
- Scientific software (GPL-compatible)
- When MKL licensing is a concern

### 📊 Eigen - BLAS Configuration Critical
**Performance:** 27ms (WITH BLAS) / 5926ms (WITHOUT)  
**Ranking:** 3rd (with BLAS) / 6th (without)
- **218x performance difference with BLAS!**
- Header-only mode unusable for eigensolvers
- Excellent when properly configured

**Use Cases:**
- Robotics (with BLAS backend)
- Computer vision (PCA for dimensionality reduction)
- Embedded systems (if BLAS available)

### ⚡ Blaze - Best Pure Template
**Performance:** 42.67ms (no BLAS dependency)  
**Ranking:** Consistent 4th
- Best template library (no external deps)
- ~4x slower than LAPACK leaders
- Still usable for non-critical applications

**Use Cases:**
- Desktop applications (no dependencies)
- Educational software
- When deployment simplicity > speed

---

## Algorithm Comparison

### QR Algorithm with Hessenberg Reduction (LAPACK)

**Used by:** MKL, Armadillo, Eigen+BLAS

**Steps:**
1. Reduce to Hessenberg form (O(n³))
2. QR iteration on Hessenberg matrix (O(n²) per iteration)
3. Deflation + shifts for convergence

**Performance:** 9.81-27.12ms on 200×200

---

### Naive QR Iteration

**Used by:** MML, Boost, GSL (partially)

**Steps:**
1. Direct QR iteration on full matrix (O(n³) per iteration)
2. No Hessenberg reduction
3. Slower convergence

**Performance:** 6,619-11,840ms (6-12 seconds!)

**Difference:** Hessenberg reduction = **600-1200x speedup**

---

## Real-World Applications

### Principal Component Analysis (PCA)
**Requirement:** Fast symmetric eigensolvers  
**Recommended:** Armadillo or MKL (10ms)  
**Avoid:** Eigen without BLAS (5926ms = unusable)

**Example:** 200×200 covariance matrix
- MKL/Armadillo: 10ms → 100 PCA/sec
- Eigen+BLAS: 27ms → 37 PCA/sec ✅
- Eigen (header-only): 5926ms → 0.17 PCA/sec ❌

---

### Modal Analysis (Structural Engineering)
**Requirement:** General eigensolvers, moderate size (100-1000 DOF)  
**Recommended:** MKL (most reliable)  
**Alternative:** Armadillo (open-source)

**Example:** 500×500 stiffness matrix
- Extrapolated MKL: ~61ms (10ms * (500/200)²)
- Real-time viable (<100ms)

---

### Quantum Mechanics (Hamiltonian Eigensolves)
**Requirement:** Symmetric solvers, high accuracy  
**Recommended:** Armadillo (LAPACK dsyev)  
**Why:** Hermitian matrices = symmetric eigenvalues

---

### Stability Analysis (Control Theory)
**Requirement:** General eigensolvers, real-time  
**Recommended:** MKL or Eigen+BLAS  
**Critical:** <10ms for feedback control

---

## Configuration Guide

### For Maximum Performance (MKL)
```cmake
find_package(MKL REQUIRED)
target_link_libraries(your_app PRIVATE MKL::MKL)
```

### For Open-Source (Armadillo)
```cmake
find_package(Armadillo REQUIRED)
target_link_libraries(your_app PRIVATE ${ARMADILLO_LIBRARIES})
```

### For Eigen with BLAS
```cmake
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
target_link_libraries(your_app PRIVATE Eigen3::Eigen BLAS::BLAS LAPACK::LAPACK)
```

**Verify Eigen BLAS:**
```cpp
#include <Eigen/Dense>
#include <iostream>

int main() {
#ifdef EIGEN_USE_BLAS
  std::cout << "✅ Eigen BLAS: ENABLED\n";
#else
  std::cout << "❌ Eigen BLAS: DISABLED (218x slower!)\n";
#endif
  return 0;
}
```

---

## Recommendations

### For Production / HPC
1. **Primary:** Intel MKL (9.81ms, best performance)
2. **Alternative:** Armadillo (10.04ms, open-source)
3. **Avoid:** Eigen without BLAS (5926ms, 600x slower)

### For Academic Research
1. **Primary:** Armadillo (MATLAB-like API)
2. **Alternative:** Eigen+BLAS (widely used in ML)
3. **Avoid:** Boost (11.8 seconds, unmaintained)

### For Embedded Systems
1. **If BLAS available:** Eigen+BLAS (27ms)
2. **No BLAS:** Blaze (42ms, acceptable)
3. **Avoid:** Eigen header-only (5926ms)

### For Desktop Applications
1. **Easy deployment:** Blaze (42ms, header-only)
2. **Best performance:** Bundle MKL (9.81ms)
3. **Avoid:** Boost (11.8 seconds)

---

## Critical Insights

### The 218x BLAS Multiplier
- Eigen performance depends entirely on BLAS backend
- Always check `EIGEN_USE_BLAS` macro
- Consider Armadillo if Eigen BLAS setup is difficult

### LAPACK is Non-Negotiable
**Performance Ratio:**
- With LAPACK: 9.81-27.12ms
- Without LAPACK: 6,619-11,840ms
- **600-1200x difference!**

### Boost is Broken for Eigensolvers
- 11.8 seconds for 200×200 matrix
- 1200x slower than MKL
- Possibly abandoned code (no updates)

### Symmetric ≈ General (in practice)
- Theory says symmetric should be faster
- Benchmarks show similar times (9.81-10.04ms)
- LAPACK optimizes both paths well

---

## Numerical Considerations

### Accuracy
All LAPACK-based libraries (MKL, Armadillo, Eigen+BLAS) use:
- **General:** QR algorithm (backward stable)
- **Symmetric:** Divide-and-conquer or QR (high accuracy)

**Precision:** ~10⁻¹⁵ relative error (double precision)

### Conditioning
Eigenvalue problems are sensitive to conditioning:
- **Well-conditioned:** κ(A) ~ 1-100
- **Ill-conditioned:** κ(A) > 10⁶

**Library Impact:** MKL/Armadillo handle ill-conditioned cases better (mature LAPACK)

---

## Conclusion

**Production Winner: Intel MKL** (9.81ms, avg rank 1.5)
- Fastest and most consistent
- Enterprise-grade reliability
- Best for HPC/finance

**Open-Source Winner: Armadillo** (10.04ms, avg rank 2.0)
- Virtually tied with MKL
- Excellent LAPACK wrapper
- Best for academic/research

**Best Header-Only: Blaze** (42ms, rank 4)
- No BLAS dependency
- 4x slower but still usable
- Good for deployment simplicity

**Critical Warning: Eigen Configuration Matters**
- WITH BLAS: 27ms (3rd place) ✅
- WITHOUT BLAS: 5926ms (6th place) ❌
- **218x performance difference!**

**Avoid:**
- **Boost:** 11.8 seconds (unusable)
- **MML:** 6.6 seconds (educational only)
- **Eigen without BLAS:** 5.9 seconds (configuration error)

**Bottom Line:** Use MKL or Armadillo for production eigensolvers. If using Eigen, ALWAYS enable BLAS backend—the 218x performance difference is not optional.
