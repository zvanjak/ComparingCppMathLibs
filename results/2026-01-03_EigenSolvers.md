# Benchmark Results - January 3, 2026

## EigenSolvers Benchmarks

Eigenvalue and eigenvector computation for general and symmetric matrices.

- **Note**: Eigen compiled with BLAS/LAPACK backend for optimal performance

---

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | EigenGen           | EigenSym          | **Avg Rank** |
|-----------|--------------------|-------------------|--------------|
| MKL       | 9.81 ms 🥇         | 3.10 ms 🥈        | **1.5** 🥇   |
| Armadillo | 10.04 ms 🥈        | 1.93 ms 🥇        | **1.5** 🥇   |
| Eigen     | 27.12 ms 🥉        | 4.98 ms 🥉        | **3.0** 🥉   |
| GSL       | 251.34 ms          | 37.04 ms          | **4.0**      |
| MML       | 6619.77 ms         | 73.23 ms          | **5.0**      |

*Note: Boost and Blaze did not participate in eigenvalue benchmarks.*

---

### Individual Benchmarks

#### General Eigenvalue Problem
Computing all eigenvalues and eigenvectors of a general (non-symmetric) matrix.

| Rank | Library   | Time (ms)   | Speedup vs Slowest |
|:----:|-----------|------------:|-------------------:|
| 🥇 1 | MKL       |        9.81 |            674.55x |
| 🥈 2 | Armadillo |       10.04 |            659.41x |
| 🥉 3 | Eigen     |       27.12 |            244.13x |
|    4 | GSL       |      251.34 |             26.34x |
|    5 | MML       |     6619.77 |              1.00x |

```
MKL       ▓ 9.8ms
Armadillo ▓ 10.0ms
Eigen     ▓ 27.1ms
GSL       ▓▓▓▓ 251ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 6620ms
```

---

#### Symmetric Eigenvalue Problem
Computing eigenvalues and eigenvectors of a symmetric matrix (can use optimized algorithms).

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |      1.93 |             38.03x |
| 🥈 2 | MKL       |      3.10 |             23.65x |
| 🥉 3 | Eigen     |      4.98 |             14.70x |
|    4 | GSL       |     37.04 |              1.98x |
|    5 | MML       |     73.23 |              1.00x |

```
Armadillo ▓▓▓ 1.9ms
MKL       ▓▓▓▓ 3.1ms
Eigen     ▓▓▓▓▓▓▓ 5.0ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 37.0ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 73.2ms
```

---

### Performance Comparison: General vs Symmetric

| Library   | EigenGen    | EigenSym   | Sym Speedup |
|-----------|------------:|-----------:|------------:|
| MKL       |     9.81 ms |    3.10 ms |       3.2x  |
| Armadillo |    10.04 ms |    1.93 ms |       5.2x  |
| Eigen     |    27.12 ms |    4.98 ms |       5.4x  |
| GSL       |   251.34 ms |   37.04 ms |       6.8x  |
| MML       |  6619.77 ms |   73.23 ms |      90.4x  |

*Symmetric matrices allow much faster algorithms - all libraries show significant speedups.*

---

### Key Takeaways - EigenSolvers

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winners** | **MKL** and **Armadillo** tied at 1.5 avg rank - both leverage optimized LAPACK |
| 🌟 **Eigen Improved** | With BLAS backend: **27ms** (was 5926ms without!) - 218x faster! |
| ⚡ **LAPACK Dominance** | MKL/Armadillo are 675x faster than MML on general eigenvalue |
| 📊 **Symmetric Speedup** | MML benefits most from symmetry (90x speedup) - others 3-7x |
| 💡 **Eigen Now 3rd** | BLAS backend makes Eigen competitive (2.7x slower than MKL vs 300x before) |
| ⚠️ **MML Challenge** | Pure C++ implementation needs optimization - 675x slower than leaders |

---

### Key Takeaways - EigenSolvers

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winners** | **MKL** and **Armadillo** tied at 1.5 avg rank - both use LAPACK routines |
| 🚀 **Staggering Gap** | MKL/Armadillo are **900x faster** than MML on general eigenvalue! |
| 📊 **Symmetric Advantage** | All libraries benefit from symmetric structure (3.5x to 35x faster) |
| ⚠️ **Eigen Library Irony** | Despite the name, Eigen library ranks 4th in eigenvalue benchmarks |
| 💡 **MML Weakness** | Eigensolvers are MML's weakest area - needs optimization |
| 🔧 **Recommendation** | For eigenvalue problems, LAPACK-backed libraries are essential |
| 📈 **Scalability** | The gap grows with matrix size - LAPACK algorithms are O(n³) optimized |
