# Benchmark Results - January 3, 2026

## VecMatAdvanced Benchmarks

Complex operations including matrix chains, exponentials, N-body simulation, K-means clustering, and ray-triangle intersection.

- **Note**: Eigen compiled with BLAS/LAPACK backend for optimal performance

---

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | MatChain          | MatExp          | NBody           | KMeans          | RayTri            | **Avg Rank** |
|-----------|-------------------|-----------------|-----------------|-----------------|-------------------|--------------|
| Eigen     | 131.35 ms 🥈      | 9.81 ms         | 11.37 ms 🥈     | 3.17 ms 🥇      | 286.66 ms 🥈      | **2.2** 🥇   |
| MKL       | 54.89 ms 🥉       | 3.96 ms 🥈      | 11.24 ms 🥇     | 9.87 ms         | 408.18 ms 🥉      | **2.6** 🥈   |
| MML       | 138.84 ms         | 7.89 ms         | 15.04 ms 🥉     | 4.03 ms 🥈      | 263.44 ms 🥇      | **2.8** 🥉   |
| Blaze     | 54.13 ms 🥈       | 4.06 ms 🥉      | 18.16 ms        | 5.84 ms 🥉      | 514.12 ms         | **3.4**      |
| GSL       | 54.09 ms 🥇       | 4.01 ms         | 67.67 ms        | 35.36 ms        | 1016.62 ms        | **3.8**      |
| Armadillo | 131.43 ms         | 3.26 ms 🥇      | 38.01 ms        | 13.61 ms        | 575.40 ms         | **4.0**      |
| Boost     | 137.08 ms         | 9.25 ms         | 230.46 ms       | 76.21 ms        | 2408.55 ms        | **7.0**      |

---

### Individual Benchmarks

#### Matrix Chain Multiplication
Multiplying a chain of matrices (A × B × C × D).

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | GSL       |      54.09 |              2.57x |
| 🥈 2 | Blaze     |      54.13 |              2.56x |
| 🥉 3 | MKL       |      54.89 |              2.53x |
|    4 | Eigen     |     131.35 |              1.06x |
|    5 | Armadillo |     131.43 |              1.06x |
|    6 | Boost     |     137.08 |              1.01x |
|    7 | MML       |     138.84 |              1.00x |

```
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 54.1ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 54.1ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 54.9ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 131.4ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 131.4ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 137.1ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 138.8ms
```

---

#### Matrix Exponential
Computing e^A for a matrix.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |      3.26 |              3.01x |
| 🥈 2 | MKL       |      3.96 |              2.48x |
| 🥉 3 | GSL       |      4.01 |              2.45x |
|    4 | Blaze     |      4.06 |              2.42x |
|    5 | MML       |      7.89 |              1.24x |
|    6 | Boost     |      9.25 |              1.06x |
|    7 | Eigen     |      9.81 |              1.00x |

```
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 3.26ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 3.96ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 4.01ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 4.06ms
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 7.89ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 9.25ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 9.81ms
```

---

#### N-Body Simulation
Gravitational N-body physics simulation.

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | MKL       |      11.24 |             20.51x |
| 🥈 2 | Eigen     |      11.37 |             20.27x |
| 🥉 3 | MML       |      15.04 |             15.32x |
|    4 | Blaze     |      18.16 |             12.69x |
|    5 | Armadillo |      38.01 |              6.06x |
|    6 | GSL       |      67.67 |              3.41x |
|    7 | Boost     |     230.46 |              1.00x |

```
MKL       ▓▓▓▓▓ 11.2ms
Eigen     ▓▓▓▓▓ 11.4ms
MML       ▓▓▓▓▓▓▓ 15.0ms
Blaze     ▓▓▓▓▓▓▓▓ 18.2ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 38.0ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 67.7ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 230.5ms
```

---

#### K-Means Clustering
K-means clustering algorithm on a dataset.

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | Eigen     |       3.17 |             24.07x |
| 🥈 2 | MML       |       4.03 |             18.90x |
| 🥉 3 | Blaze     |       5.84 |             13.06x |
|    4 | MKL       |       9.87 |              7.72x |
|    5 | Armadillo |      13.61 |              5.60x |
|    6 | GSL       |      35.36 |              2.16x |
|    7 | Boost     |      76.21 |              1.00x |

```
Eigen     ▓▓▓▓ 3.2ms
MML       ▓▓▓▓▓ 4.0ms
Blaze     ▓▓▓▓▓▓▓▓ 5.8ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓ 9.9ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 13.6ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 35.4ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 76.2ms
```

---

#### Ray-Triangle Intersection
Ray-triangle intersection tests (common in ray tracing).

| Rank | Library   | Time (ms)   | Speedup vs Slowest |
|:----:|-----------|------------:|-------------------:|
| 🥇 1 | MML       |      263.44 |              9.14x |
| 🥈 2 | Eigen     |      286.66 |              8.40x |
| 🥉 3 | MKL       |      408.18 |              5.90x |
|    4 | Blaze     |      514.12 |              4.68x |
|    5 | Armadillo |      575.40 |              4.19x |
|    6 | GSL       |     1016.62 |              2.37x |
|    7 | Boost     |     2408.55 |              1.00x |

```
MML       ▓▓▓▓▓▓▓▓▓▓▓ 263ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓ 287ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 408ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 514ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 575ms
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1017ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 2409ms
```

---

### Key Takeaways - VecMatAdvanced

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winner** | **Eigen** (with BLAS) takes the crown with 2.2 avg rank - wins KMeans, 2nd in NBody & RayTri |
| 🥈 **Close Second** | **MKL** (2.6) and **MML** (2.8) - both very competitive |
| 🌟 **MML Shines** | Wins RayTri (263ms), 2nd in KMeans - great for algorithmic/geometric tasks |
| ⚡ **N-Body Speed** | MKL and Eigen nearly tied at ~11ms - 20x faster than Boost! |
| 📊 **MatChain** | GSL/Blaze/MKL all ~54ms - but Eigen/Armadillo 2.4x slower at ~131ms |
| 💡 **Armadillo** | Only wins MatExp (3.26ms) but struggles elsewhere |
| 🐌 **Boost** | Consistently slowest (7th place in all tests) |
