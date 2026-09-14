# MML Performance Improvement Roadmap

**Purpose:** Comprehensive analysis of performance bottlenecks in MML (My Math Library) and actionable recommendations to achieve competitive performance with production libraries.

**Current State:** MML ranks 5th-6th in most benchmarks, with performance gaps ranging from 2x (acceptable) to 600x (critical).

---

## Executive Summary

### Performance Gap Analysis

| Category | Current Rank | Gap vs Leader | Priority | Difficulty |
|----------|-------------|---------------|----------|------------|
| **EigenSolvers** | 6th | **600-1200x** | 🔴 Critical | Hard |
| **Linear Solvers** | 5th | 20-60x | 🔴 Critical | Medium |
| **SVD/LstSq** | 5th | 10-30x | 🟠 High | Medium |
| **Interpolation** | 2nd | 3-19x | 🟠 High | Easy |
| **ODE Solvers** | 2nd | 3.5x | 🟡 Medium | Medium |
| **Root Finding** | 2nd | 2-3x | 🟡 Medium | Easy |
| **Derivation** | 2nd | 4-28x | 🟡 Medium | Medium |
| **VecMat Basic** | 5th | 8-10x | 🟢 Low | Easy |

### Top 5 Improvements (Impact/Effort Ratio)

1. **BLAS/LAPACK Integration** → 20-600x improvement (Critical)
2. **Polynomial Interpolation Algorithm** → 19x improvement (Easy)
3. **Interpolation Accelerator** → 3x improvement (Easy)
4. **Expression Templates** → 5-10x improvement (Medium)
5. **ODE Stepper Optimization** → 3x improvement (Medium)

---

## Part 1: Critical Improvements (600x Potential)

### 1.1 BLAS/LAPACK Integration for Linear Algebra

**Current Problem:**
- MML uses naive O(n³) algorithms for all matrix operations
- EigenSolvers: 6619ms vs Armadillo's 10ms (**660x slower**)
- LinSolve: 21ms vs Armadillo's 1.5ms (**14x slower**)
- SVD: 370ms vs MKL's 35ms (**10x slower**)

**Root Cause:**
MML implements textbook algorithms without hardware acceleration:
- Gauss-Jordan elimination (not blocked, no pivoting optimization)
- Jacobi iteration for eigenvalues (O(n³) per sweep, 5-10 sweeps)
- Basic Householder QR (no BLAS-3 blocking)

**Solution: BLAS/LAPACK Backend**

```cpp
// Current MML (slow)
Matrix LinSolve(const Matrix& A, const Vector& b) {
    Matrix augmented = A.augment(b);
    GaussJordanElimination(augmented);  // Naive O(n³)
    return augmented.column(A.cols());
}

// Improved MML with BLAS/LAPACK
Matrix LinSolve(const Matrix& A, const Vector& b) {
#ifdef MML_USE_LAPACK
    // LAPACK dgesv: LU factorization + solve
    int n = A.rows(), nrhs = 1, lda = n, ldb = n, info;
    std::vector<int> ipiv(n);
    Matrix Acopy = A;
    Vector x = b;
    dgesv_(&n, &nrhs, Acopy.data(), &lda, ipiv.data(), 
           x.data(), &ldb, &info);
    return x;
#else
    // Fallback to current implementation
    return GaussJordanSolve(A, b);
#endif
}
```

**Implementation Strategy:**

1. **Create abstraction layer:**
```cpp
namespace MML::Backend {
    enum class Type { NATIVE, OPENBLAS, MKL, APPLE_ACCELERATE };
    
    void gemm(const Matrix& A, const Matrix& B, Matrix& C);
    void gesv(Matrix& A, Vector& b);  // LU solve
    void geev(Matrix& A, Vector& eigenvalues, Matrix& eigenvectors);
    void potrf(Matrix& A);  // Cholesky
    void geqrf(Matrix& A, Vector& tau);  // QR
    void gesvd(Matrix& A, Vector& S, Matrix& U, Matrix& VT);
}
```

2. **Conditional compilation:**
```cpp
#if defined(MML_USE_MKL)
    #include <mkl.h>
    #define MML_BLAS_PREFIX(name) name
#elif defined(MML_USE_OPENBLAS)
    #include <cblas.h>
    #define MML_BLAS_PREFIX(name) cblas_##name
#else
    // Native fallback
#endif
```

3. **CMake configuration:**
```cmake
option(MML_USE_BLAS "Enable BLAS acceleration" ON)
option(MML_USE_LAPACK "Enable LAPACK for decompositions" ON)

if(MML_USE_BLAS)
    find_package(BLAS REQUIRED)
    target_link_libraries(mml PRIVATE BLAS::BLAS)
    target_compile_definitions(mml PRIVATE MML_USE_BLAS)
endif()
```

**Expected Improvement:**

| Operation | Current | With LAPACK | Speedup |
|-----------|---------|-------------|---------|
| EigenGen (200×200) | 6619ms | ~15ms | **440x** |
| LinSolve (500×500) | 21ms | ~2ms | **10x** |
| SVD (200×200) | 370ms | ~15ms | **25x** |
| Cholesky (200×200) | 9.5ms | ~1ms | **10x** |
| QR (500×500) | 52ms | ~5ms | **10x** |

**Priority:** 🔴 **CRITICAL** - This single change provides 10-600x improvements

---

### 1.2 Eigenvalue Solver: QR with Hessenberg Reduction

**Current Problem:**
- MML uses Jacobi iteration: O(n³) per sweep × 5-10 sweeps = O(5-10 n³)
- LAPACK uses QR with Hessenberg: O(n³) total
- Result: 6619ms vs 10ms (**660x slower**)

**Why Jacobi is Slow:**
```cpp
// Current MML Jacobi (simplified)
while (off_diagonal_norm > tolerance) {
    for (int p = 0; p < n; p++) {
        for (int q = p+1; q < n; q++) {
            // Apply Givens rotation - O(n) per element
            ApplyRotation(A, p, q);  // Modifies entire row/column
        }
    }
    // One sweep = O(n³), need 5-10 sweeps
}
```

**Solution: Implement QR Algorithm with Hessenberg Reduction**

```cpp
// Step 1: Reduce to Hessenberg form O(n³)
Matrix H = HessenbergReduction(A);  // Upper Hessenberg

// Step 2: QR iteration on Hessenberg O(n²) per iteration
while (!converged) {
    // Wilkinson shift for fast convergence
    Real shift = WilkinsonShift(H);
    
    // QR decomposition of (H - shift*I) is O(n²) for Hessenberg!
    auto [Q, R] = QRDecomposition(H - shift * I);
    
    // H = R*Q + shift*I
    H = R * Q + shift * I;
    
    // Deflation when subdiagonal element is small
    if (abs(H(k, k-1)) < tol) {
        // Eigenvalue found, deflate matrix
        Deflate(H, k);
    }
}
```

**Key Insight:** QR on Hessenberg is O(n²), not O(n³)!

**Algorithm Comparison:**

| Algorithm | Per-Iteration | Iterations | Total | MML Current |
|-----------|---------------|------------|-------|-------------|
| Jacobi | O(n³) | 5-10 | O(5-10 n³) | ✓ Used |
| QR (Hessenberg) | O(n²) | ~2n | O(n³) | ❌ Not used |
| Divide & Conquer | O(n²) | log(n) | O(n² log n) | ❌ Not used |

**Implementation Steps:**

1. **Hessenberg Reduction** (already have Householder, adapt it)
2. **Francis QR Step** (implicit double-shift for real matrices)
3. **Deflation Strategy** (split when subdiagonal ≈ 0)
4. **Eigenvector Recovery** (accumulate transformations)

**Expected Improvement:** 100-200x for pure native implementation

---

## Part 2: High-Priority Improvements (10-20x Potential)

### 2.1 Polynomial Interpolation: O(n) Barycentric Form

**Current Problem:**
- MML uses Neville's algorithm: O(n²) per evaluation
- GSL uses barycentric Lagrange: O(n) per evaluation
- Result: 1.83ms vs 0.10ms (**19x slower**)

**Why Neville is Slow:**
```cpp
// Current MML Neville's algorithm - O(n²) per query
Real PolynomInterpRealFunc::operator()(Real x) const {
    // Build triangular tableau for EACH query
    for (int m = 1; m <= n; m++) {
        for (int i = 0; i < n - m; i++) {
            // Compute interpolation - O(n²) work per query!
            tableau[i] = ((x - x[i+m]) * tableau[i] + 
                          (x[i] - x) * tableau[i+1]) / (x[i] - x[i+m]);
        }
    }
    return tableau[0];
}
```

**Solution: Barycentric Lagrange Interpolation**

```cpp
class BarycentricPolynomInterp {
    std::vector<Real> x_, y_, w_;  // Precomputed weights
    
public:
    BarycentricPolynomInterp(const std::vector<Real>& x, 
                              const std::vector<Real>& y) 
        : x_(x), y_(y), w_(x.size()) 
    {
        // O(n²) precomputation - done ONCE
        for (int j = 0; j < n; j++) {
            w_[j] = 1.0;
            for (int k = 0; k < n; k++) {
                if (k != j) w_[j] /= (x_[j] - x_[k]);
            }
        }
    }
    
    Real operator()(Real x) const {
        // O(n) per query - 19x faster!
        Real num = 0, den = 0;
        for (int j = 0; j < n; j++) {
            Real diff = x - x_[j];
            if (std::abs(diff) < 1e-15) return y_[j];  // Exact point
            Real term = w_[j] / diff;
            num += term * y_[j];
            den += term;
        }
        return num / den;
    }
};
```

**Complexity Comparison:**

| Algorithm | Setup | Per Query | 10,000 Queries |
|-----------|-------|-----------|----------------|
| Neville | O(1) | O(n²) | O(10,000 × n²) |
| Barycentric | O(n²) | O(n) | O(n² + 10,000 × n) |

For n=15, 10,000 queries:
- Neville: 2,250,000 operations
- Barycentric: 225 + 150,000 = 150,225 operations (**15x fewer**)

**Expected Improvement:** 15-20x

---

### 2.2 Interpolation Lookup Accelerator

**Current Problem:**
- MML's `locate()` uses binary search: O(log n) per query
- GSL uses `gsl_interp_accel`: O(1) for sequential queries
- Result: 3x slower for linear/spline interpolation

**Why Binary Search is Slow for Sequential Access:**
```cpp
// Current MML - O(log n) every time
int locate(Real x) const {
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if (x > x_[mid]) lo = mid;
        else hi = mid;
    }
    return lo;
}
```

**Solution: Hunt and Bisect with Caching**

```cpp
class InterpAccelerator {
    mutable int cache_ = 0;  // Last found interval
    const std::vector<Real>& x_;
    
public:
    int locate(Real x) const {
        // 1. Check cache first (O(1) for sequential)
        if (cache_ < n-1 && x >= x_[cache_] && x < x_[cache_+1])
            return cache_;
        
        // 2. Hunt phase - exponential search from cache
        int inc = 1, lo = cache_, hi;
        if (x >= x_[lo]) {
            // Hunt upward
            hi = lo + inc;
            while (hi < n && x >= x_[hi]) {
                lo = hi;
                inc *= 2;
                hi = lo + inc;
            }
            if (hi >= n) hi = n - 1;
        } else {
            // Hunt downward
            hi = lo;
            lo = hi - inc;
            while (lo >= 0 && x < x_[lo]) {
                hi = lo;
                inc *= 2;
                lo = hi - inc;
            }
            if (lo < 0) lo = 0;
        }
        
        // 3. Bisect phase in [lo, hi]
        while (hi - lo > 1) {
            int mid = (lo + hi) / 2;
            if (x >= x_[mid]) lo = mid;
            else hi = mid;
        }
        
        cache_ = lo;
        return lo;
    }
};
```

**Performance Characteristics:**

| Access Pattern | Binary Search | Hunt+Bisect |
|----------------|---------------|-------------|
| Sequential | O(log n) | O(1) amortized |
| Random | O(log n) | O(log n) |
| Nearby | O(log n) | O(log k) where k = distance |

**Expected Improvement:** 2-3x for typical use cases

---

### 2.3 SIMD-Optimized Vector Operations

**Current Problem:**
- MML VecAdd: 0.41ms vs Blaze's 0.04ms (**10x slower**)
- MML DotProd: 0.63ms vs Blaze's 0.18ms (**3.5x slower**)
- No SIMD intrinsics, compiler auto-vectorization limited

**Solution: Explicit SIMD with Portable Intrinsics**

```cpp
#include <immintrin.h>

// Current MML (scalar)
Vector operator+(const Vector& a, const Vector& b) {
    Vector c(a.size());
    for (int i = 0; i < a.size(); i++)
        c[i] = a[i] + b[i];
    return c;
}

// Improved with AVX2 (4 doubles per instruction)
Vector operator+(const Vector& a, const Vector& b) {
    Vector c(a.size());
    int n = a.size();
    int simd_end = n - (n % 4);
    
    // SIMD loop - 4 doubles at a time
    for (int i = 0; i < simd_end; i += 4) {
        __m256d va = _mm256_loadu_pd(&a[i]);
        __m256d vb = _mm256_loadu_pd(&b[i]);
        __m256d vc = _mm256_add_pd(va, vb);
        _mm256_storeu_pd(&c[i], vc);
    }
    
    // Scalar cleanup
    for (int i = simd_end; i < n; i++)
        c[i] = a[i] + b[i];
    
    return c;
}
```

**Better: Use Highway Library (Portable SIMD)**

```cpp
#include <hwy/highway.h>
namespace hn = hwy::HWY_NAMESPACE;

void VectorAdd(const double* a, const double* b, double* c, size_t n) {
    const hn::ScalableTag<double> d;
    const size_t lanes = hn::Lanes(d);
    
    size_t i = 0;
    for (; i + lanes <= n; i += lanes) {
        auto va = hn::Load(d, a + i);
        auto vb = hn::Load(d, b + i);
        hn::Store(hn::Add(va, vb), d, c + i);
    }
    
    // Scalar remainder
    for (; i < n; i++) c[i] = a[i] + b[i];
}
```

**Benefits of Highway:**
- Portable: Works on x86 (SSE/AVX), ARM (NEON), WebAssembly (SIMD)
- Auto-detects best instruction set at runtime
- Clean, readable code

**Expected Improvement:** 4-8x for vector operations

---

## Part 3: Medium-Priority Improvements (2-5x Potential)

### 3.1 ODE Solvers: Expression Template State Vectors

**Current Problem:**
- MML ODE: 10.8ms vs Boost.odeint's 3.0ms (**3.6x slower**)
- Virtual function calls for system evaluation
- Temporary allocations for intermediate k-values

**Root Cause Analysis:**
```cpp
// Current MML RK4
void RK4Step(ODESystem& sys, Vector& y, Real t, Real h) {
    Vector k1 = sys(t, y);               // Allocation + virtual call
    Vector k2 = sys(t + h/2, y + k1*h/2); // Another allocation
    Vector k3 = sys(t + h/2, y + k2*h/2); // Another allocation
    Vector k4 = sys(t + h, y + k3*h);     // Another allocation
    y = y + (k1 + 2*k2 + 2*k3 + k4) * (h/6);  // More temporaries
}
```

**Solution: Arena Allocation + Expression Templates**

```cpp
// Memory arena for ODE temporaries
template<int N>
class ODEArena {
    alignas(32) std::array<double, N * 6> buffer_;  // k1,k2,k3,k4,tmp1,tmp2
    
public:
    double* k1() { return &buffer_[0]; }
    double* k2() { return &buffer_[N]; }
    double* k3() { return &buffer_[2*N]; }
    double* k4() { return &buffer_[3*N]; }
    // ...
};

// Zero-allocation RK4 step
template<typename System, int N>
void RK4Step(System&& sys, std::array<double,N>& y, double t, double h, 
             ODEArena<N>& arena) 
{
    auto* k1 = arena.k1();
    auto* k2 = arena.k2();
    auto* k3 = arena.k3();
    auto* k4 = arena.k4();
    
    // Evaluate system directly into arena
    sys(t, y.data(), k1);
    
    // Fused multiply-add for k2 computation
    for (int i = 0; i < N; i++) 
        arena.tmp1()[i] = y[i] + k1[i] * (h/2);
    sys(t + h/2, arena.tmp1(), k2);
    
    // ... similar for k3, k4
    
    // Final update with fused operations
    for (int i = 0; i < N; i++)
        y[i] += (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) * (h/6);
}
```

**Additional Optimizations:**

1. **Template-based system definition:**
```cpp
// Current (virtual call overhead)
class ODESystem {
    virtual Vector operator()(Real t, const Vector& y) = 0;
};

// Improved (compile-time polymorphism)
template<typename Derived>
class ODESystemCRTP {
    void operator()(Real t, const double* y, double* dydt) {
        static_cast<Derived*>(this)->compute(t, y, dydt);
    }
};
```

2. **Compile-time dimension:**
```cpp
template<int N>
class RK4Integrator {
    static_assert(N > 0 && N <= 20, "Dimension must be 1-20");
    // All loops can be unrolled by compiler
};
```

**Expected Improvement:** 2-3x

---

### 3.2 Root Finding: Analytical Derivative Support

**Current Problem:**
- MML Newton uses numerical derivatives
- Boost Newton uses analytical derivatives (via lambda)
- Result: 1.9-3.7x slower on Newton tests

**Current MML Newton:**
```cpp
Real NewtonRaphson(RealFunction f, Real x0, Real tol) {
    for (int i = 0; i < max_iter; i++) {
        Real fx = f(x0);
        Real fpx = NDer2(f, x0);  // Numerical derivative - 2 extra f evals!
        x0 = x0 - fx / fpx;
        if (std::abs(fx) < tol) return x0;
    }
    return x0;
}
```

**Solution: Analytical Derivative Interface**

```cpp
// New interface supporting both
template<typename F>
Real NewtonRaphson(F&& f, Real x0, Real tol) {
    for (int i = 0; i < max_iter; i++) {
        if constexpr (has_derivative_v<F>) {
            // User provided derivative
            auto [fx, fpx] = f(x0);  // Returns pair<f, f'>
            x0 = x0 - fx / fpx;
            if (std::abs(fx) < tol) return x0;
        } else {
            // Fallback to numerical
            Real fx = f(x0);
            Real fpx = NDer2(f, x0);
            x0 = x0 - fx / fpx;
            if (std::abs(fx) < tol) return x0;
        }
    }
    return x0;
}

// Usage with analytical derivative
auto f_with_deriv = [](double x) {
    return std::pair{std::sin(x), std::cos(x)};  // f and f'
};
Real root = NewtonRaphson(f_with_deriv, 3.0, 1e-10);
```

**Expected Improvement:** 2-3x for Newton-based methods

---

### 3.3 Derivation: Compile-Time Differentiation Order

**Current Problem:**
- MML derivation: 4-28x slower than Boost
- Boost uses templates for differentiation order
- Runtime conditionals add overhead

**Solution: Template-Based Differentiation**

```cpp
// Current MML (runtime order selection)
Real NDer(RealFunction f, Real x, int order = 2) {
    switch (order) {
        case 2: return (f(x+h) - f(x-h)) / (2*h);
        case 4: return (-f(x+2h) + 8*f(x+h) - 8*f(x-h) + f(x-2h)) / (12*h);
        // ...
    }
}

// Improved: compile-time order
template<int Order = 2>
Real NDer(auto&& f, Real x) {
    constexpr Real h = optimal_step<Order>();
    
    if constexpr (Order == 2) {
        return (f(x+h) - f(x-h)) / (2*h);
    } else if constexpr (Order == 4) {
        return (-f(x+2*h) + 8*f(x+h) - 8*f(x-h) + f(x-2*h)) / (12*h);
    } else if constexpr (Order == 6) {
        // ...
    }
}

// Compile-time optimal step size
template<int Order>
constexpr Real optimal_step() {
    constexpr Real eps = std::numeric_limits<Real>::epsilon();
    if constexpr (Order == 2) return std::cbrt(eps);
    else if constexpr (Order == 4) return std::pow(eps, 0.2);
    // ...
}
```

**Expected Improvement:** 3-5x

---

## Part 4: Expression Templates (Fundamental Redesign)

### 4.1 The Temporary Problem

**Current Issue:**
```cpp
Vector z = a + b + c + d;  // Creates 3 temporary vectors!
```

Each `+` creates a temporary:
1. `a + b` → temp1
2. `temp1 + c` → temp2
3. `temp2 + d` → z

**Memory Traffic:** 4n reads + 3n writes + n final = 8n memory operations

**With Expression Templates:** 
```cpp
Vector z = a + b + c + d;  // Single pass, no temporaries!
```

Memory Traffic: 4n reads + n writes = 5n operations (**1.6x less**)

### 4.2 Implementation

```cpp
// Expression node for addition
template<typename L, typename R>
class VectorAddExpr {
    const L& left_;
    const R& right_;
public:
    VectorAddExpr(const L& l, const R& r) : left_(l), right_(r) {}
    
    auto operator[](size_t i) const { 
        return left_[i] + right_[i]; 
    }
    
    size_t size() const { return left_.size(); }
};

// Operator that returns expression, not vector
template<typename L, typename R>
auto operator+(const L& l, const R& r) {
    return VectorAddExpr<L, R>(l, r);
}

// Vector constructor evaluates expression
template<typename Expr>
Vector::Vector(const Expr& expr) : data_(expr.size()) {
    for (size_t i = 0; i < size_; i++)
        data_[i] = expr[i];  // Single loop for entire expression!
}
```

### 4.3 Lazy Matrix Operations

```cpp
// Matrix multiplication expression
template<typename L, typename R>
class MatMulExpr {
    const L& left_;
    const R& right_;
public:
    auto operator()(size_t i, size_t j) const {
        // Compute (i,j) element on demand
        double sum = 0;
        for (size_t k = 0; k < left_.cols(); k++)
            sum += left_(i, k) * right_(k, j);
        return sum;
    }
};

// Enable: Matrix C = A * B * D;  // Optimal order, no temps
```

**Expected Improvement:** 2-5x for chained operations

---

## Part 5: Memory Layout Optimizations

### 5.1 Row-Major vs Column-Major Consistency

**Current Issue:** MML uses row-major, but BLAS expects column-major

**Solution:** 
```cpp
enum class Layout { RowMajor, ColMajor };

template<Layout L = Layout::RowMajor>
class Matrix {
    // Storage matches layout
    double& operator()(size_t i, size_t j) {
        if constexpr (L == Layout::RowMajor)
            return data_[i * cols_ + j];
        else
            return data_[j * rows_ + i];
    }
};

// Alias for BLAS-friendly matrices
using BLASMatrix = Matrix<Layout::ColMajor>;
```

### 5.2 Cache-Friendly Matrix Multiplication

**Current:** Naive triple loop (cache-unfriendly)

```cpp
// Cache-unfriendly (column access in inner loop)
for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
        for (int k = 0; k < n; k++)
            C(i,j) += A(i,k) * B(k,j);  // B column access = cache miss
```

**Solution: Loop Reordering + Blocking**

```cpp
// Cache-friendly (row access in inner loop)
for (int i = 0; i < n; i++)
    for (int k = 0; k < n; k++)
        for (int j = 0; j < n; j++)
            C(i,j) += A(i,k) * B(k,j);  // Sequential access!

// Even better: Tiling for L1 cache
constexpr int BLOCK = 64;  // Fits in L1 cache
for (int ii = 0; ii < n; ii += BLOCK)
    for (int kk = 0; kk < n; kk += BLOCK)
        for (int jj = 0; jj < n; jj += BLOCK)
            // Multiply block
            for (int i = ii; i < min(ii+BLOCK, n); i++)
                for (int k = kk; k < min(kk+BLOCK, n); k++)
                    for (int j = jj; j < min(jj+BLOCK, n); j++)
                        C(i,j) += A(i,k) * B(k,j);
```

**Expected Improvement:** 3-5x for large matrices

---

## Part 6: Implementation Roadmap

### Phase 1: Quick Wins (Week 1-2)
| Task | Impact | Effort | Priority |
|------|--------|--------|----------|
| Barycentric polynomial interpolation | 19x | 1 day | P1 |
| Interpolation accelerator (hunt/bisect) | 3x | 2 days | P1 |
| Cache-friendly matrix multiply | 3x | 2 days | P1 |
| Loop reordering in hot paths | 2x | 1 day | P2 |

### Phase 2: BLAS/LAPACK Integration (Week 3-6)
| Task | Impact | Effort | Priority |
|------|--------|--------|----------|
| BLAS abstraction layer | - | 1 week | P0 |
| GEMM integration (matrix multiply) | 10x | 3 days | P0 |
| GESV integration (linear solve) | 20x | 3 days | P0 |
| GEEV integration (eigensolvers) | 600x | 1 week | P0 |
| GESVD integration (SVD) | 25x | 3 days | P1 |
| CMake configuration | - | 2 days | P1 |

### Phase 3: Expression Templates (Week 7-10)
| Task | Impact | Effort | Priority |
|------|--------|--------|----------|
| Expression template infrastructure | - | 1 week | P1 |
| Vector expression templates | 2x | 1 week | P1 |
| Matrix expression templates | 3x | 1 week | P1 |
| Lazy evaluation for chains | 2x | 1 week | P2 |

### Phase 4: SIMD & ODE (Week 11-14)
| Task | Impact | Effort | Priority |
|------|--------|--------|----------|
| Highway SIMD integration | 4x | 1 week | P2 |
| ODE arena allocator | 2x | 3 days | P2 |
| Template-based ODE steppers | 2x | 1 week | P2 |
| Analytical derivative support | 2x | 3 days | P2 |

---

## Part 7: Testing Strategy

### Performance Regression Tests

```cpp
TEST(Performance, MatrixMultiplyRegression) {
    Matrix A = Matrix::Random(500, 500);
    Matrix B = Matrix::Random(500, 500);
    
    auto start = high_resolution_clock::now();
    Matrix C = A * B;
    auto elapsed = duration_cast<milliseconds>(now() - start);
    
    // After BLAS: should be < 60ms
    EXPECT_LT(elapsed.count(), 100);  // Regression threshold
}
```

### Benchmarking Framework

```cpp
class MMLBenchmark : public ::benchmark::Fixture {
public:
    void BM_EigenSolve(benchmark::State& state) {
        int n = state.range(0);
        Matrix A = Matrix::RandomSymmetric(n, n);
        
        for (auto _ : state) {
            auto result = EigenSolver::Solve(A);
            benchmark::DoNotOptimize(result);
        }
        
        state.SetComplexityN(n);
    }
};

BENCHMARK_REGISTER_F(MMLBenchmark, BM_EigenSolve)
    ->RangeMultiplier(2)
    ->Range(64, 512)
    ->Complexity(benchmark::oNCubed);
```

---

## Part 8: Compatibility Considerations

### 1. Preserve Educational Value
- Keep naive implementations available as reference
- Document algorithmic choices with complexity analysis
- Provide `MML_REFERENCE_ONLY` compile flag for textbook mode

### 2. Gradual Migration Path
```cpp
namespace MML {
    // Original interface preserved
    Matrix LinSolve(const Matrix& A, const Vector& b);
    
    // New optimized interface
    namespace fast {
        Matrix LinSolve(const Matrix& A, const Vector& b);
    }
}
```

### 3. Optional Dependencies
```cpp
#ifdef MML_USE_BLAS
    // Fast path
#else
    // Reference implementation
#endif
```

---

## Summary: Expected Performance After Improvements

| Category | Current | After Phase 1 | After Phase 2 | After All |
|----------|---------|---------------|---------------|-----------|
| **EigenSolvers** | 6619ms | 6619ms | ~15ms | ~15ms |
| **LinSolve** | 21ms | 15ms | ~2ms | ~2ms |
| **SVD** | 370ms | 350ms | ~15ms | ~15ms |
| **Interpolation** | 1.83ms | 0.10ms | 0.10ms | 0.10ms |
| **VecAdd** | 0.41ms | 0.15ms | 0.15ms | 0.04ms |
| **ODE Solvers** | 10.8ms | 10.8ms | 10.8ms | ~4ms |

**Total Competitive Position:**
- Current: 5th-6th place in most categories
- After improvements: 2nd-3rd place, competitive with Armadillo/Eigen

---

## Conclusion

MML's performance gaps are primarily due to:

1. **Algorithmic choices** (Jacobi vs QR, Neville vs Barycentric) - 19-600x impact
2. **Missing hardware acceleration** (no BLAS/LAPACK) - 10-600x impact
3. **Memory inefficiency** (temporaries, cache misses) - 2-5x impact
4. **Lack of SIMD** - 4-8x impact

The **single most impactful change** is BLAS/LAPACK integration, which would immediately provide:
- 600x improvement for eigensolvers
- 10-30x improvement for linear solvers
- 25x improvement for SVD

Combined with algorithmic improvements (barycentric interpolation, expression templates), MML could achieve performance competitive with production libraries while maintaining its educational clarity.

**Recommended Focus:**
1. BLAS/LAPACK integration (critical, 600x potential)
2. Barycentric interpolation (easy, 19x potential)
3. Expression templates (medium, 5x potential)
4. SIMD vectorization (medium, 4x potential)

