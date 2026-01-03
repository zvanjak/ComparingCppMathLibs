# Benchmark Results - January 3, 2026

## VecMatAdvanced Benchmarks

Complex operations including matrix chains, exponentials, N-body simulation, K-means clustering, and ray-triangle intersection.

---

### Summary Table

> 🥇 = 1st place | 🥈 = 2nd place | 🥉 = 3rd place (per column)

| Library   | MatChain          | MatExp          | NBody           | KMeans          | RayTri            | **Avg Rank** |
|-----------|-------------------|-----------------|-----------------|-----------------|-------------------|--------------|
| MKL       | 492.56 ms 🥉      | 35.53 ms 🥈     | 519.75 ms 🥉    | 94.51 ms 🥇     | 1540.46 ms 🥇     | **2.2** 🥇   |
| GSL       | 491.78 ms 🥈      | 37.70 ms 🥉     | 284.23 ms 🥇    | 149.54 ms 🥉    | 4319.96 ms 🥉     | **2.4** 🥈   |
| Armadillo | 299.37 ms 🥇      | 10.79 ms 🥇     | 1253.87 ms      | 572.59 ms       | 15584.23 ms       | **3.0** 🥉   |
| MML       | 602.33 ms         | 46.52 ms        | 425.93 ms 🥈    | 124.10 ms 🥈    | 3708.58 ms 🥈     | **3.0**      |
| Blaze     | 523.99 ms         | 42.89 ms        | 2654.59 ms      | 1234.40 ms      | 25852.14 ms       | **4.8**      |
| Eigen     | 1518.97 ms        | 119.88 ms       | 1775.97 ms      | 383.24 ms       | 17876.31 ms       | **5.4**      |
| Boost     | 8739.48 ms        | 802.87 ms       | 4925.25 ms      | 1938.13 ms      | 24910.64 ms       | **7.0**      |

---

### Individual Benchmarks

#### Matrix Chain Multiplication
Multiplying a chain of matrices (A × B × C × D).

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | Armadillo |     299.37 |             29.19x |
| 🥈 2 | GSL       |     491.78 |             17.77x |
| 🥉 3 | MKL       |     492.56 |             17.74x |
|    4 | Blaze     |     523.99 |             16.68x |
|    5 | MML       |     602.33 |             14.51x |
|    6 | Eigen     |    1518.97 |              5.75x |
|    7 | Boost     |    8739.48 |              1.00x |

```
Armadillo ▓▓▓ 299ms
GSL       ▓▓▓▓▓▓ 492ms
MKL       ▓▓▓▓▓▓ 493ms
Blaze     ▓▓▓▓▓▓ 524ms
MML       ▓▓▓▓▓▓▓ 602ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1519ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 8739ms
```

---

#### Matrix Exponential
Computing e^A for a matrix.

| Rank | Library   | Time (ms) | Speedup vs Slowest |
|:----:|-----------|----------:|-------------------:|
| 🥇 1 | Armadillo |     10.79 |             74.44x |
| 🥈 2 | MKL       |     35.53 |             22.60x |
| 🥉 3 | GSL       |     37.70 |             21.30x |
|    4 | Blaze     |     42.89 |             18.72x |
|    5 | MML       |     46.52 |             17.26x |
|    6 | Eigen     |    119.88 |              6.70x |
|    7 | Boost     |    802.87 |              1.00x |

```
Armadillo ▓ 10.8ms
MKL       ▓▓▓▓ 35.5ms
GSL       ▓▓▓▓▓ 37.7ms
Blaze     ▓▓▓▓▓ 42.9ms
MML       ▓▓▓▓▓▓ 46.5ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 119.9ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 802.9ms
```

---

#### N-Body Simulation
Gravitational N-body physics simulation.

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | GSL       |     284.23 |             17.33x |
| 🥈 2 | MML       |     425.93 |             11.56x |
| 🥉 3 | MKL       |     519.75 |              9.48x |
|    4 | Armadillo |    1253.87 |              3.93x |
|    5 | Eigen     |    1775.97 |              2.77x |
|    6 | Blaze     |    2654.59 |              1.86x |
|    7 | Boost     |    4925.25 |              1.00x |

```
GSL       ▓▓▓▓▓▓ 284ms
MML       ▓▓▓▓▓▓▓▓▓ 426ms
MKL       ▓▓▓▓▓▓▓▓▓▓▓ 520ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1254ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1776ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 2655ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 4925ms
```

---

#### K-Means Clustering
K-means clustering algorithm on a dataset.

| Rank | Library   | Time (ms)  | Speedup vs Slowest |
|:----:|-----------|-----------:|-------------------:|
| 🥇 1 | MKL       |      94.51 |             20.51x |
| 🥈 2 | MML       |     124.10 |             15.62x |
| 🥉 3 | GSL       |     149.54 |             12.96x |
|    4 | Eigen     |     383.24 |              5.06x |
|    5 | Armadillo |     572.59 |              3.38x |
|    6 | Blaze     |    1234.40 |              1.57x |
|    7 | Boost     |    1938.13 |              1.00x |

```
MKL       ▓▓▓▓▓ 94.5ms
MML       ▓▓▓▓▓▓ 124ms
GSL       ▓▓▓▓▓▓▓▓ 150ms
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 383ms
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 573ms
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1234ms
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 1938ms
```

---

#### Ray-Triangle Intersection
Ray-triangle intersection tests (common in ray tracing).

| Rank | Library   | Time (ms)   | Speedup vs Slowest |
|:----:|-----------|------------:|-------------------:|
| 🥇 1 | MKL       |     1540.46 |             16.78x |
| 🥈 2 | MML       |     3708.58 |              6.97x |
| 🥉 3 | GSL       |     4319.96 |              5.98x |
|    4 | Armadillo |    15584.23 |              1.66x |
|    5 | Eigen     |    17876.31 |              1.45x |
|    6 | Boost     |    24910.64 |              1.04x |
|    7 | Blaze     |    25852.14 |              1.00x |

```
MKL       ▓▓▓▓▓▓ 1.5s
MML       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 3.7s
GSL       ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 4.3s
Armadillo ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 15.6s
Eigen     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 17.9s
Boost     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 24.9s
Blaze     ▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓ 25.9s
```

---

### Key Takeaways - VecMatAdvanced

| Observation | Details |
|-------------|---------|
| 🏆 **Overall Winner** | **MKL** edges out with best average rank (2.2), though not always #1 |
| 🌟 **Standout** | **Armadillo** dominates MatChain (29x) and MatExp (74x) - excellent LAPACK integration |
| 🎯 **N-Body Champion** | **GSL** wins N-Body convincingly (17x faster than Boost) |
| 💡 **MML Strength** | Strong on algorithmic tasks: 2nd in N-Body, 2nd in KMeans, 2nd in RayTri |
| ⚠️ **Eigen Surprise** | Underperforms in advanced ops despite good basic performance |
| 🐌 **Boost** | Consistently slowest (7th place in all tests) |
| 📊 **Ray Tracing** | Huge spread: MKL 1.5s vs Blaze 25.9s (17x difference) |
