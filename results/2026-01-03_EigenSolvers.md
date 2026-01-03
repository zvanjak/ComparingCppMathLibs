# Benchmark Results - January 3, 2026

## EigenSolvers Benchmarks

Eigenvalue and eigenvector computation for general and symmetric matrices.

---

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | EigenGen           | EigenSym          | **Avg Rank** |
|-----------|--------------------|-------------------|--------------|
| MKL       | 17.18 ms 🥇        | 4.96 ms 🥈        | **1.5** 🥇   |
| Armadillo | 20.56 ms 🥈        | 3.21 ms 🥇        | **1.5** 🥇   |
| GSL       | 727.82 ms 🥉       | 124.42 ms 🥉      | **3.0** 🥉   |
| Eigen     | 5925.81 ms         | 403.26 ms         | **4.0**      |
| MML       | 15611.10 ms        | 442.20 ms         | **4.5**      |

*Note: Boost and Blaze did not participate in eigenvalue benchmarks.*

---

### Individual Benchmarks

#### General Eigenvalue Problem
Computing all eigenvalues and eigenvectors of a general (non-symmetric) matrix.

| Rank | Library   | Time (ms)   | Speedup vs Slowest |
|:----:|-----------|------------:|-------------------:|
| 🥇 1 | MKL       |       17.18 |            908.76x |
| 🥈 2 | Armadillo |       20.56 |            759.22x |
| 🥉 3 | GSL       |      727.82 |             21.45x |
|    4 | Eigen     |     5925.81 |              2.63x |
|    5 | MML       |    15611.10 |              1.00x |

```
MKL       ▓ 17ms
Armadillo ▓ 21ms
GSL       ▓▓▓▓▓ 728ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 5926ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 15611ms
```

---

#### Symmetric Eigenvalue Problem
Computing eigenvalues and eigenvectors of a symmetric matrix (can use optimized algorithms).

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |      3.21 |            137.82x |
| 🥈 2 | MKL       |      4.96 |             89.18x |
| 🥉 3 | GSL       |    124.42 |              3.55x |
|    4 | Eigen     |    403.26 |              1.10x |
|    5 | MML       |    442.20 |              1.00x |

```
Armadillo ▓ 3.2ms
MKL       ▓ 5.0ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 124ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 403ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 442ms
```

---

### Performance Comparison: General vs Symmetric

| Library   | EigenGen    | EigenSym   | Sym Speedup |
|-----------|------------:|-----------:|------------:|
| MKL       |    17.18 ms |    4.96 ms |       3.5x  |
| Armadillo |    20.56 ms |    3.21 ms |       6.4x  |
| GSL       |   727.82 ms |  124.42 ms |       5.8x  |
| Eigen     |  5925.81 ms |  403.26 ms |      14.7x  |
| MML       | 15611.10 ms |  442.20 ms |      35.3x  |

*Symmetric matrices allow much faster algorithms - all libraries show significant speedups.*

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
