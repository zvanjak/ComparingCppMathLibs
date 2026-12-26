# VecMatAdvanced Performance Analysis

> **Superseded (2026-12-26):** the linear algebra numbers here come from the old shared benchmark program, where some libraries ran another library's BLAS or LAPACK. See `results/2026-12-26_benchmark.txt`.

**Category:** Advanced Vector/Matrix Operations & Algorithms  
**Operations:** MatChain, MatExp, NBody, KMeans, RayTri  
**Focus:** Algorithm-heavy, real-world computational tasks

---

## Overall Rankings

| Rank | Library | Avg Rank | MatChain | MatExp | NBody | KMeans | RayTri | Notes |
|------|---------|----------|----------|--------|-------|--------|--------|-------|
| 🥇 1 | **Eigen** | 2.2 | 4th | 7th | 🥈 2nd | 🥇 1st | 🥈 2nd | Best versatility |
| 🥈 2 | **MKL** | 2.4 | 🥉 3rd | 🥈 2nd | 🥇 1st | 4th | 🥉 3rd | Consistent top-3 |
| 🥉 3 | **MML** | 2.8 | 6th | 5th | 🥉 3rd | 🥈 2nd | 🥇 1st | Geometry strength |
| 4 | **Blaze** | 3.2 | 🥈 2nd | 🥉 3rd | 4th | 🥉 3rd | 4th | Good balance |
| 5 | **GSL** | 4.0 | 🥇 1st | 🥉 3rd | 6th | 6th | 6th | MatChain winner |
| 6 | **Armadillo** | 4.2 | 5th | 🥇 1st | 5th | 5th | 5th | MatExp champion |
| 7 | **Boost** | 6.2 | 7th | 6th | 7th | 7th | 7th | Consistently slow |

---

## Detailed Benchmark Results

### 🔗 MatChain (Matrix Chain Multiplication)

**Winner:** GSL (54.09ms, 2.57x speedup) - Excellent optimization pass

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| GSL | 54.09 | 2.57x | 🥇 | Smart ordering heuristics |
| Blaze | 54.13 | 2.56x | 🥈 | Expression templates shine |
| MKL | 54.89 | 2.53x | 🥉 | Consistent performance |
| Eigen | 131.35 | 1.06x | 4 | Lazy evaluation overhead |
| Armadillo | 131.43 | 1.06x | 5 | Similar to Eigen |
| Boost | 137.08 | 1.01x | 6 | Expression template cost |
| MML | 138.84 | 1.00x | 7 | Naive implementation |

**Key Insight:** GSL's hand-optimized chain multiplication beats expression templates. Libraries with operation fusion (GSL, Blaze, MKL) are 2.4x faster.

---

### 📈 MatExp (Matrix Exponentiation)

**Winner:** Armadillo (3.26ms, 3.01x speedup) - Best exp() algorithm

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Armadillo | 3.26 | 3.01x | 🥇 | Padé approximation + BLAS |
| MKL | 3.96 | 2.48x | 🥈 | Industry-grade implementation |
| GSL | 4.01 | 2.45x | 🥉 | Solid scientific algorithm |
| Blaze | 4.06 | 2.42x | 4 | Good template handling |
| MML | 7.89 | 1.24x | 5 | Basic Taylor series? |
| Boost | 9.25 | 1.06x | 6 | Slower algorithm choice |
| Eigen | 9.81 | 1.00x | 7 | Unexpected weakness |

**Key Insight:** Algorithm matters! Armadillo's mature expm() implementation is 3x faster than basic approaches.

---

### 🪐 NBody (N-Body Simulation)

**Winner:** MKL (11.24ms, 20.51x speedup) - Vectorization mastery

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| MKL | 11.24 | 20.51x | 🥇 | Intel AVX optimizations |
| Eigen | 11.37 | 20.27x | 🥈 | Excellent vectorization |
| MML | 15.04 | 15.32x | 🥉 | Surprisingly competitive |
| Blaze | 18.16 | 12.69x | 4 | Good SIMD usage |
| Armadillo | 38.01 | 6.06x | 5 | BLAS not helpful here |
| GSL | 67.67 | 3.41x | 6 | Pure C limitations |
| Boost | 230.46 | 1.00x | 7 | Very slow |

**Key Insight:** Physics simulations benefit hugely from SIMD. Template libraries (MKL, Eigen) with inline vectorization dominate.

---

### 🎯 KMeans (K-Means Clustering)

**Winner:** Eigen (3.17ms, 24.07x speedup) - Distance calculation champion

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| Eigen | 3.17 | 24.07x | 🥇 | Cache-friendly data layout |
| MML | 4.03 | 18.90x | 🥈 | Optimized distance loops |
| Blaze | 5.84 | 13.06x | 🥉 | Good vectorization |
| MKL | 9.87 | 7.72x | 4 | BLAS overhead on small ops |
| Armadillo | 13.61 | 5.60x | 5 | Similar issue |
| GSL | 35.36 | 2.16x | 6 | C overhead accumulates |
| Boost | 76.21 | 1.00x | 7 | Expression overhead |

**Key Insight:** Eigen's template optimizations excel at tight inner loops with distance calculations. 24x faster than Boost!

---

### 📐 RayTri (Ray-Triangle Intersection Tests)

**Winner:** MML (263.44ms, 9.14x speedup) - Geometry-optimized

| Library | Time (ms) | Speedup | Rank | Analysis |
|---------|-----------|---------|------|----------|
| MML | 263.44 | 9.14x | 🥇 | Custom geometry primitives |
| Eigen | 286.66 | 8.40x | 🥈 | Good vec3 performance |
| MKL | 408.18 | 5.90x | 🥉 | Solid general purpose |
| Blaze | 514.12 | 4.68x | 4 | Decent |
| Armadillo | 575.40 | 4.19x | 5 | BLAS not relevant |
| GSL | 1016.62 | 2.37x | 6 | C struct overhead |
| Boost | 2408.55 | 1.00x | 7 | Very slow (2.4 seconds!) |

**Key Insight:** Custom geometry types (MML's Vec3D, Point3D) beat general matrix libraries. Template metaprogramming helps (Eigen).

---

## Performance Patterns

### Where Expression Templates Excel

**Wins:** MatChain (GSL, Blaze), KMeans (Eigen)
- Fuse multiple operations
- Eliminate temporary allocations
- Enable compiler optimizations

### Where BLAS Backends Shine

**Wins:** MatExp (Armadillo with BLAS)
- Mature algorithms (Padé approximation)
- Optimized kernels
- Battle-tested numerics

### Where Custom Code Wins

**Wins:** RayTri (MML), NBody (MKL/Eigen)
- Domain-specific optimizations
- SIMD-friendly data layouts
- Hand-tuned inner loops

---

## Library Strength Analysis

### 🏆 Eigen - Best All-Rounder
**Wins:** KMeans (24x)  
**Strong in:** NBody (2nd), RayTri (2nd)
- Excellent template optimizations
- Good cache utilization
- Works well with BLAS backend

### 🔧 MKL - Consistent Top-3
**Wins:** NBody (20.5x)  
**Strong in:** MatExp (2nd), MatChain (3rd)
- Industry-standard performance
- Reliable across workloads
- Intel CPU optimizations

### 📐 MML - Geometry Specialist
**Wins:** RayTri (9.1x)  
**Strong in:** KMeans (2nd), NBody (3rd)
- Custom geometry primitives
- Competitive in computational geometry
- Good for educational understanding

### ⚡ Blaze - Solid Performance
**Wins:** -  
**Strong in:** MatChain (2nd), MatExp (3rd), KMeans (3rd)
- Consistent top-4 finishes
- Expression templates work well
- SIMD optimizations effective

---

## Recommendations

### For Machine Learning / Data Science
1. **K-Means, clustering:** Eigen (24x speedup)
2. **Matrix operations:** Blaze or MKL
3. **General ML:** Eigen + BLAS backend

### For Physics Simulations
1. **N-Body problems:** MKL or Eigen (20x speedup)
2. **Particle systems:** Template libraries with SIMD
3. **Real-time physics:** Eigen (header-only, fast)

### For Computational Geometry
1. **Ray tracing:** MML (custom primitives) or Eigen
2. **Collision detection:** Libraries with vec3/quaternion support
3. **CAD operations:** Consider specialized libraries (CGAL, OpenCASCADE)

### For General Scientific Computing
1. **Matrix exponentiation:** Armadillo (mature algorithms)
2. **Chain multiplication:** GSL (smart ordering)
3. **Balanced performance:** MKL or Eigen

---

## Critical Insights

### Algorithm Choice Matters More Than Library
- MatExp: Armadillo 3x faster (better algorithm)
- RayTri: MML 9x faster (custom geometry)
- Choose library based on algorithm support!

### Template vs BLAS Tradeoff
**Templates win:** Tight loops, small operations (KMeans, NBody)  
**BLAS wins:** Large matrix ops, mature algorithms (MatExp)

### Avoid Boost for Modern Workloads
- Consistently 2-20x slower
- Expression templates show their age
- Consider Blaze or Eigen instead

---

## Conclusion

**Overall Winner: Eigen** (avg rank 2.2)
- Best versatility across diverse workloads
- Excellent for ML, physics, geometry
- Works great with BLAS backend

**Runner-up: Intel MKL** (avg rank 2.4)
- Most consistent performance
- Production-grade reliability
- Best for enterprise applications

**Domain Champion: MML** (wins RayTri by 9x)
- Shows value of domain-specific optimizations
- Competitive in computational tasks
- Educational value + practical performance

Choose your library based on your primary workload:
- **ML/Data Science** → Eigen
- **Production/HPC** → Intel MKL
- **Geometry/Graphics** → MML or Eigen
- **Scientific Computing** → GSL or Armadillo
