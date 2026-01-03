# Benchmark Results - January 3, 2026

## System Configuration
- **Date**: January 3, 2026
- **Libraries Tested**: MML, Eigen, GSL, Boost uBLAS, Armadillo, Blaze, Intel MKL
- **Note**: Eigen compiled with BLAS/LAPACK backend for optimal performance

---

## VecMatBasic Benchmarks

Basic vector and matrix operations on standard-sized data.

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | Add             | DotProd         | Transpose       | VecNorm         | **Avg Rank** |
|-----------|-----------------|-----------------|-----------------|-----------------|--------------|
| Blaze     | 0.04 ms 🥉      | 0.20 ms 🥈      | 0.12 ms 🥉      | 0.08 ms 🥇      | **2.3** 🥇   |
| Armadillo | 0.04 ms 🥇      | 0.59 ms         | 0.06 ms 🥇      | 0.81 ms         | **2.8** 🥈   |
| Eigen     | 0.04 ms         | 0.18 ms 🥇      | 0.37 ms         | 0.15 ms 🥈      | **2.8** 🥈   |
| MKL       | 0.04 ms 🥈      | 0.60 ms         | 0.12 ms 🥈      | 0.80 ms         | **3.3** 🥉   |
| GSL       | 0.14 ms         | 0.60 ms 🥉      | 0.07 ms         | 0.81 ms         | **4.0**      |
| Boost     | 0.35 ms         | 0.59 ms         | 0.30 ms         | 0.59 ms 🥉      | **5.0**      |
| MML       | 0.40 ms         | 0.60 ms         | 0.60 ms         | 0.61 ms         | **6.0**      |

### Individual Benchmarks

#### Vector Addition
Adding two large vectors element-wise.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |      0.04 |             10.24x |
| 🥈 2 | MKL       |      0.04 |             10.22x |
| 🥉 3 | Blaze     |      0.04 |              9.91x |
|    4 | Eigen     |      0.04 |              9.84x |
|    5 | GSL       |      0.14 |              2.83x |
|    6 | Boost     |      0.35 |              1.13x |
|    7 | MML       |      0.40 |              1.00x |

```
Armadillo ▓▓▓▓▓▓▓▓▓▓ 0.04ms
MKL       ▓▓▓▓▓▓▓▓▓▓ 0.04ms
Blaze     ▓▓▓▓▓▓▓▓▓▓ 0.04ms
Eigen     ▓▓▓▓▓▓▓▓▓▓ 0.04ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.14ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.35ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.40ms
```

---

#### Dot Product
Computing dot product of two large vectors.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Eigen     |      0.18 |              3.34x |
| 🥈 2 | Blaze     |      0.20 |              3.00x |
| 🥉 3 | GSL       |      0.60 |              1.00x |
|    4 | Armadillo |      0.59 |              1.03x |
|    5 | Boost     |      0.59 |              1.02x |
|    6 | MKL       |      0.60 |              1.01x |
|    7 | MML       |      0.60 |              1.00x |

```
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.18ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.20ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.59ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.59ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.60ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.60ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.60ms
```

---

#### Matrix Transpose
Transposing a large matrix.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |      0.06 |             10.52x |
| 🥈 2 | GSL       |      0.07 |              8.26x |
| 🥉 3 | Blaze     |      0.12 |              5.11x |
|    4 | MKL       |      0.12 |              5.10x |
|    5 | Boost     |      0.30 |              1.96x |
|    6 | Eigen     |      0.37 |              1.61x |
|    7 | MML       |      0.60 |              1.00x |

```
Armadillo ▓▓▓▓▓▓▓▓▓▓ 0.06ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓ 0.07ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.12ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.12ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.30ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.37ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.60ms
```

---

#### Vector Norm
Computing L2 norm of a large vector.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Blaze     |      0.08 |             10.72x |
| 🥈 2 | Eigen     |      0.15 |              5.24x |
| 🥉 3 | Boost     |      0.59 |              1.38x |
|    4 | MML       |      0.61 |              1.34x |
|    5 | MKL       |      0.80 |              1.01x |
|    6 | Armadillo |      0.81 |              1.00x |
|    7 | GSL       |      0.81 |              1.00x |

```
Blaze     ▓▓▓▓▓▓▓▓▓▓ 0.08ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.15ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.59ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.61ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.80ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.81ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 0.81ms
```

---

### Key Takeaways - VecMatBasic

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winner** | **Blaze** edges out competition with best VecNorm and strong DotProd performance |
| 🥈 **Close Second** | **Armadillo** and **Eigen** tied at 2.8 avg rank - excellent all-around |
| ⚡ **Fastest Add** | Top 4 libraries (Armadillo, MKL, Blaze, Eigen) all at 0.04ms - hitting memory bandwidth limits |
| 📊 **Eigen Shines** | With BLAS backend, Eigen wins DotProd and takes 2nd in VecNorm |
| 💡 **MML Performance** | Needs optimization for basic operations - consistently last place |
| 🐌 **Slowest** | **MML** needs work on basic vector/matrix operations |

