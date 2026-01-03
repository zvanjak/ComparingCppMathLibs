# Benchmark Results - January 3, 2026

## System Configuration
- **Date**: January 3, 2026
- **Libraries Tested**: MML, Eigen, GSL, Boost uBLAS, Armadillo, Blaze, Intel MKL

---

## VecMatBasic Benchmarks

Basic vector and matrix operations on standard-sized data.

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | Add             | DotProd         | Transpose       | VecNorm         | **Avg Rank** |
|-----------|-----------------|-----------------|-----------------|-----------------|--------------|
| MKL       | 0.05 ms 🥇      | 3.67 ms 🥇      | 0.20 ms 🥇      | 3.73 ms 🥇      | **1.0** 🥇   |
| GSL       | 0.96 ms 🥉      | 3.76 ms 🥈      | 0.56 ms 🥈      | 3.83 ms 🥈      | **2.3** 🥈   |
| MML       | 0.85 ms 🥈      | 6.71 ms         | 1.15 ms         | 6.74 ms         | **3.5**      |
| Armadillo | 9.31 ms         | 3.82 ms 🥉      | 0.60 ms 🥉      | 8.80 ms         | **3.8** 🥉   |
| Eigen     | 1.93 ms         | 7.90 ms         | 6.64 ms         | 4.66 ms 🥉      | **4.5**      |
| Blaze     | 5.05 ms         | 41.68 ms        | 2.32 ms         | 40.23 ms        | **5.3**      |
| Boost     | 11.85 ms        | 20.01 ms        | 8.53 ms         | 17.72 ms        | **6.5**      |

### Individual Benchmarks

#### Vector Addition
Adding two large vectors element-wise.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | MKL       |      0.05 |            261.61x |
| 🥈 2 | MML       |      0.85 |             13.98x |
| 🥉 3 | GSL       |      0.96 |             12.34x |
|    4 | Eigen     |      1.93 |              6.13x |
|    5 | Blaze     |      5.05 |              2.35x |
|    6 | Armadillo |      9.31 |              1.27x |
|    7 | Boost     |     11.85 |              1.00x |

```
MKL       ▓ 0.05ms
MML       ▓▓▓▓▓▓▓ 0.85ms
GSL       ▓▓▓▓▓▓▓▓ 0.96ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1.93ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 5.05ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 9.31ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 11.85ms
```

---

#### Dot Product
Computing dot product of two large vectors.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | MKL       |      3.67 |             11.35x |
| 🥈 2 | GSL       |      3.76 |             11.09x |
| 🥉 3 | Armadillo |      3.82 |             10.91x |
|    4 | MML       |      6.71 |              6.21x |
|    5 | Eigen     |      7.90 |              5.27x |
|    6 | Boost     |     20.01 |              2.08x |
|    7 | Blaze     |     41.68 |              1.00x |

```
MKL       ▓▓▓▓▓▓▓▓▓ 3.67ms
GSL       ▓▓▓▓▓▓▓▓▓ 3.76ms
Armadillo ▓▓▓▓▓▓▓▓▓ 3.82ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 6.71ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 7.90ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 20.01ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 41.68ms
```

---

#### Matrix Transpose
Transposing a large matrix.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | MKL       |      0.20 |             41.87x |
| 🥈 2 | GSL       |      0.56 |             15.30x |
| 🥉 3 | Armadillo |      0.60 |             14.22x |
|    4 | MML       |      1.15 |              7.45x |
|    5 | Blaze     |      2.32 |              3.67x |
|    6 | Eigen     |      6.64 |              1.29x |
|    7 | Boost     |      8.53 |              1.00x |

```
MKL       ▓▓ 0.20ms
GSL       ▓▓▓▓▓▓▓ 0.56ms
Armadillo ▓▓▓▓▓▓▓ 0.60ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1.15ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 2.32ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 6.64ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 8.53ms
```

---

#### Vector Norm
Computing L2 norm of a large vector.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | MKL       |      3.73 |             10.80x |
| 🥈 2 | GSL       |      3.83 |             10.51x |
| 🥉 3 | Eigen     |      4.66 |              8.63x |
|    4 | MML       |      6.74 |              5.97x |
|    5 | Armadillo |      8.80 |              4.57x |
|    6 | Boost     |     17.72 |              2.27x |
|    7 | Blaze     |     40.23 |              1.00x |

```
MKL       ▓▓▓▓▓▓▓▓▓ 3.73ms
GSL       ▓▓▓▓▓▓▓▓▓▓ 3.83ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓ 4.66ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 6.74ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 8.80ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 17.72ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 40.23ms
```

---

### Key Takeaways - VecMatBasic

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winner** | **Intel MKL** dominates all basic operations with massive speedups (10-260x faster than slowest) |
| 🥈 **Best Pure C++** | **GSL** consistently ranks 2nd-3rd across all tests |
| 📊 **Most Consistent** | **GSL** and **MKL** show stable performance across all operations |
| ⚠️ **Surprising** | **Blaze** unexpectedly slow on DotProd and VecNorm (expression templates overhead?) |
| 💡 **MML Performance** | Solid mid-tier performance, 3rd-4th place typical |
| 🐌 **Slowest** | **Boost uBLAS** consistently last or near-last |

