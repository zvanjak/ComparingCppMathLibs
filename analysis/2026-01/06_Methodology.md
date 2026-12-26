# Benchmark Methodology & Configuration

**Document Purpose:** Detailed explanation of benchmark design, measurement approach, hardware configuration, and statistical methodology

---

## Test Environment

### Hardware Configuration
```
CPU: Intel Core i7-9700K @ 3.60GHz (8 cores, no HT)
RAM: 32GB DDR4-3200MHz
OS: Windows 10 Pro 64-bit
Compiler: MSVC 19.41.34120.0 (Visual Studio 2022)
Build: Release mode, /O2 optimization
```

### Software Stack
```
CMake: 3.28+
vcpkg: Package manager for dependencies
BLAS/LAPACK: Intel MKL 2024.0
```

### Library Versions
- **MML:** Custom implementation (v2.0, latest from libs/MML/mml/)
- **Eigen:** 3.4.0 (with BLAS backend enabled)
- **Armadillo:** 12.6.4 (with MKL backend)
- **Blaze:** 3.8.2
- **Intel MKL:** 2024.0.0
- **GSL:** 2.7.1
- **Boost:** 1.84.0 (uBLAS only)

---

## Benchmark Design

### Problem Sizes

Chosen to be representative of real-world applications while keeping runtime reasonable:

| Benchmark | Size | Rationale |
|-----------|------|-----------|
| VecMatBasic | 500×500 matrices, 1M vectors | Common in ML feature matrices |
| VecMatAdvanced | 300 particles (NBody), 10k points (KMeans) | Typical simulation scales |
| Solvers | 200×200 systems | Standard linear algebra problems |
| EigenSolvers | 200×200 matrices | PCA, modal analysis scale |

### Measurement Methodology

**Timing Approach:**
- High-resolution timer: `std::chrono::high_resolution_clock`
- Precision: Nanoseconds (reported as milliseconds)
- Warm-up: 3 iterations (not measured) to fill CPU caches
- Measured runs: 10 iterations per benchmark
- Reported value: **Median of 10 runs** (robust against outliers)

**Example Code:**
```cpp
// Warm-up (cache warming, dynamic frequency scaling stabilization)
for (int i = 0; i < 3; ++i) {
    perform_operation();
}

// Measured runs
std::vector<double> times;
for (int i = 0; i < 10; ++i) {
    auto start = std::chrono::high_resolution_clock::now();
    perform_operation();
    auto end = std::chrono::high_resolution_clock::now();
    times.push_back(std::chrono::duration<double, std::milli>(end - start).count());
}

// Report median (robust to outliers)
std::sort(times.begin(), times.end());
double median_time = times[5]; // 10 runs → 5th element (0-indexed)
```

---

## Statistical Approach

### Why Median Instead of Mean?

**Reason:** Robustness against outliers (OS interrupts, background processes)

**Example Distribution:**
```
Run times: [10.2, 10.4, 10.3, 10.5, 10.4, 10.6, 10.3, 10.5, 25.8, 10.4] ms
Mean: 11.94ms (skewed by outlier)
Median: 10.45ms (representative)
```

### Speedup Calculation

**Formula:**
```
Speedup = Worst_Time / Library_Time
```

**Example (LinSolve):**
- Boost (worst): 96.05ms
- Armadillo: 1.52ms
- Speedup: 96.05 / 1.52 = 63.18x

### Ranking Methodology

**Per-Benchmark Ranking:**
1. Sort libraries by time (ascending)
2. Assign ranks 1-7
3. Average ranks across category for overall score

**Example (VecMatBasic category):**
| Library | Add Rank | DotProd Rank | Transpose Rank | VecNorm Rank | Avg Rank |
|---------|----------|--------------|----------------|--------------|----------|
| Blaze | 1 | 2 | 3 | 3 | 2.25 |
| Eigen | 2 | 1 | 4 | 4 | 2.75 |

---

## Benchmark Categories

### Category 1: VecMatBasic (Element-wise Operations)

**Operations:**
- **Add:** `C = A + B` (500×500 matrices)
- **DotProd:** `scalar = a · b` (1M element vectors)
- **Transpose:** `B = A^T` (500×500)
- **VecNorm:** `||v||₂` (1M elements)

**Focus:** Memory bandwidth, SIMD vectorization, cache efficiency

**Why These?**
- Add: Tests memory throughput + basic vectorization
- DotProd: Pure SIMD test (single reduction)
- Transpose: Cache-friendly algorithms critical
- VecNorm: Reduction pattern (sqrt(sum(x²)))

---

### Category 2: VecMatAdvanced (Algorithm-Heavy)

**Operations:**
- **MatChain:** `(AB)C` multiplication chain (optimal ordering)
- **MatExp:** Matrix exponentiation `exp(A)` (Padé approximation)
- **NBody:** N-body gravitational simulation (300 particles, 10 steps)
- **KMeans:** K-means clustering (10k points, 5 clusters, 50 iterations)
- **RayTri:** Ray-triangle intersection tests (5k rays × 5k triangles)

**Focus:** Algorithm choice, domain-specific optimizations, tight loop performance

**Why These?**
- MatChain: Tests operation fusion
- MatExp: Complex algorithm (requires good matrix exp implementation)
- NBody: Physics simulation pattern (vectorization critical)
- KMeans: ML workload (distance calculations)
- RayTri: Computational geometry (vec3 operations)

---

### Category 3: Solvers (Linear Algebra Core)

**Operations:**
- **LinSolve:** Solve `Ax = b` (200×200 system)
- **Gram:** Gram-Schmidt orthogonalization (200×200 matrix)
- **Inverse:** Matrix inversion (200×200)
- **Cholesky:** Cholesky decomposition (200×200 SPD matrix)
- **QR:** QR decomposition (200×200)
- **SVD:** Singular value decomposition (200×200)
- **LstSq:** Least squares solve (200×200 overdetermined system)

**Focus:** BLAS/LAPACK integration, numerical algorithms, stability

**Why 200×200?**
- Large enough to see algorithm differences
- Small enough for fast iteration
- Typical size for engineering problems (FEM, control systems)

---

### Category 4: EigenSolvers (Spectral Analysis)

**Operations:**
- **EigenGen:** General eigenvalue problem (200×200)
- **EigenSym:** Symmetric eigenvalue problem (200×200)

**Focus:** LAPACK QR algorithm, Hessenberg reduction, convergence speed

**Why Critical?**
- EigenGen: PCA, stability analysis, modal analysis
- EigenSym: Quantum mechanics, vibration analysis

---

## Data Generation

### Matrix Initialization

**General Matrices:**
```cpp
for (size_t i = 0; i < rows; ++i) {
    for (size_t j = 0; j < cols; ++j) {
        A(i, j) = static_cast<double>(rand()) / RAND_MAX;
    }
}
```

**Symmetric Positive-Definite (for Cholesky):**
```cpp
// Generate random matrix A
// Compute A^T A (guaranteed SPD)
Matrix SPD = A.transpose() * A;
// Add diagonal dominance for numerical stability
SPD += 10 * Identity;
```

**Reproducibility:**
- Fixed seed: `srand(42)`
- Same data across all libraries
- Ensures fair comparison

---

## Compiler Optimizations

### MSVC Flags (Release Build)
```cmake
/O2           # Maximize speed
/Oi           # Enable intrinsic functions
/Ot           # Favor fast code
/GL           # Whole program optimization
/arch:AVX2    # AVX2 instruction set (if supported)
/fp:fast      # Fast floating-point model
```

### Library-Specific Optimizations

**Eigen:**
```cpp
#define EIGEN_USE_BLAS        // Enable BLAS backend (218x faster!)
#define EIGEN_USE_MKL_ALL     // Use Intel MKL
#define EIGEN_NO_DEBUG        // Disable assertions
```

**Armadillo:**
```cpp
#define ARMA_USE_LAPACK       // Enable LAPACK
#define ARMA_USE_BLAS         // Enable BLAS
#define ARMA_NO_DEBUG         // Disable checks
```

**Blaze:**
```cpp
// Header-only, no special flags
// Expression templates optimize at compile-time
```

---

## Validation & Correctness

### Correctness Checks

**Residual Verification (LinSolve):**
```cpp
// Solve Ax = b
x_computed = solve(A, b);
// Check residual ||Ax - b||
residual = norm(A * x_computed - b);
assert(residual < 1e-10); // Numerical tolerance
```

**Eigenvalue Verification:**
```cpp
// Compute eigenvalues λ, eigenvectors v
// Check Av = λv
for (int i = 0; i < n; ++i) {
    residual = norm(A * v[i] - lambda[i] * v[i]);
    assert(residual < 1e-8);
}
```

**Orthogonality Check (QR, Gram):**
```cpp
// Q should be orthogonal: Q^T Q = I
identity_error = norm(Q.transpose() * Q - Identity);
assert(identity_error < 1e-10);
```

### Numerical Stability

All benchmarks verified for:
- Residual errors < 10⁻⁸
- Condition number checks (reject ill-conditioned problems)
- Symmetric matrices verified symmetric
- SPD matrices verified positive eigenvalues

---

## Limitations & Caveats

### Not Tested
- **Sparse matrices:** All benchmarks use dense matrices
- **Multi-threading:** Single-threaded runs only
- **GPU acceleration:** CPU-only comparison
- **Large-scale problems:** Largest matrix is 500×500
- **Memory usage:** Only timing measured, not RAM consumption

### Platform Dependencies
- Results specific to Intel x86_64 (AVX2)
- ARM/AMD may show different patterns
- Windows-specific (MSVC compiler)
- Linux/GCC may produce different results

### Library Fairness
- **MKL:** Home advantage (Intel CPU + Intel MKL)
- **Eigen:** Requires BLAS configuration (users may miss this)
- **Boost:** Legacy library, likely not optimized for modern CPUs
- **MML:** Educational implementation, not production-tuned

---

## Reproducibility

### How to Reproduce Benchmarks

```bash
# Clone repository
git clone <repo_url>
cd ComparingCppMathLibs

# Install dependencies via vcpkg
vcpkg install eigen3 armadillo gsl blaze boost-ublas intel-mkl

# Configure CMake
cd build
cmake .. -DCMAKE_TOOLCHAIN_FILE="C:/Dev/vcpkg/scripts/buildsystems/vcpkg.cmake"

# Build Release
cmake --build . --config Release

# Run benchmarks
cd Release
./SpeedComparison.exe > results.txt
```

### Verification Steps

1. **Check compiler optimization:** Ensure `/O2` or `-O3` enabled
2. **Verify BLAS backend:** Check Eigen/Armadillo link against MKL
3. **Disable background tasks:** Close browsers, IDEs during runs
4. **Check CPU governor:** Set to "performance" mode (Linux)
5. **Run multiple times:** Compare median times across sessions

---

## Statistical Confidence

### Variance Analysis

Typical run-to-run variance:
- **Low variance (<5%):** BLAS/LAPACK operations (LinSolve, QR, SVD)
- **Medium variance (5-10%):** Element-wise operations (Add, Transpose)
- **High variance (>10%):** Small operations (<1ms) subject to OS noise

**Example (Armadillo LinSolve, 10 runs):**
```
Times: [1.52, 1.51, 1.53, 1.52, 1.54, 1.52, 1.51, 1.53, 1.52, 1.54] ms
Median: 1.52ms
Std Dev: 0.01ms (0.66% variance)
```

### Outlier Handling

**Median over Mean:**
- Median robust to OS scheduler interrupts
- Mean skewed by occasional 2-3x spikes
- Example: 10ms typical, one 30ms outlier → median=10ms, mean=12ms

---

## Hardware Considerations

### CPU Cache Hierarchy

```
L1 Cache: 32KB per core (data) + 32KB (instruction)
L2 Cache: 256KB per core
L3 Cache: 12MB shared
```

**Impact on Benchmarks:**
- **Fits in L1:** VecNorm, DotProd (1MB vectors)
- **Fits in L2:** Small matrix ops (<1MB)
- **Fits in L3:** 500×500 doubles = 2MB (thrashes L3)
- **DRAM-bound:** 1000×1000+ matrices

### Memory Bandwidth

**Theoretical Peak:** 51.2 GB/s (DDR4-3200 dual-channel)

**Measured (STREAM Triad):**
- Sustainable: ~40 GB/s
- Limits element-wise operations (Add, Transpose)
- SIMD helps (process multiple elements per cycle)

---

## Future Work

### Potential Improvements
- [ ] Multi-threaded benchmarks (OpenMP)
- [ ] GPU acceleration (CUDA, oneAPI)
- [ ] Sparse matrix operations (SuiteSparse)
- [ ] Larger problem sizes (1000×1000+)
- [ ] Memory profiling (Valgrind, Intel VTune)
- [ ] ARM benchmarks (Apple M1/M2, AWS Graviton)
- [ ] Linux/GCC comparison
- [ ] Mixed precision (float vs double)

### Additional Libraries
- [ ] MATLAB (via MEX interface)
- [ ] Julia (via C++ wrapper)
- [ ] NAG Library (commercial)
- [ ] ALGLIB (commercial/free)
- [ ] FLENS (expression templates)

---

## Conclusion

### Methodology Strengths
✅ Representative problem sizes  
✅ Warm-up iterations for cache/frequency stabilization  
✅ Median of 10 runs (robust to outliers)  
✅ Correctness verification (residuals checked)  
✅ Fair comparison (same data, same compiler flags)  

### Methodology Limitations
⚠️ Single-threaded only  
⚠️ Dense matrices only  
⚠️ Intel CPU bias (MKL optimization)  
⚠️ Windows/MSVC specific  
⚠️ No memory/cache profiling  

### Key Takeaways
- BLAS/LAPACK integration is **non-negotiable** (20-600x speedup)
- Eigen BLAS backend is **critical** (218x difference)
- Template libraries (Blaze) viable for deployment simplicity
- Boost.uBLAS is **outdated** (avoid for new projects)
- Algorithm choice matters as much as library choice (MatExp: 3x difference)

**Bottom Line:** These benchmarks provide a **fair, reproducible comparison** of C++ math libraries on modern Intel hardware with industry-standard compilers and optimizations. Results should guide library selection for production applications.
