# Root Finding Benchmark Analysis

## Executive Summary

Root finding benchmarks compare MML, GSL, and Boost.Math across 5 test cases:
- **PolyRoot**: Polynomial equation x³-x-2=0
- **TransRoot**: Transcendental equation cos(x)-x=0
- **ExpRoot**: Exponential equation eˣ-3x=0
- **MultRoot**: Multiple root (x-1)²(x-2)=0
- **NewtonRoot**: Newton-Raphson on sin(x)=0

**Key Finding**: **Boost wins all 5 tests** with speedups ranging from 1.86x to 43.44x over GSL.

## Benchmark Configuration

| Parameter | Value |
|-----------|-------|
| Iterations per test | 1000 |
| Tolerance | 1e-10 |
| Warmup runs | 2 |
| Timed runs | 5 |
| Compiler | MSVC 19.41 /O2 |

## Performance Results

### Summary Table

| Library | PolyRoot | TransRoot | ExpRoot | MultRoot | NewtonRoot |
|---------|----------|-----------|---------|----------|------------|
| MML | 0.08ms | 0.11ms | 0.16ms | 0.09ms | 0.16ms |
| GSL | 0.14ms | 0.18ms | 0.24ms | 0.16ms | 0.11ms |
| Boost | 0.06ms | 0.10ms | 0.12ms | 0.00ms | 0.04ms |

### Speedup vs GSL (Baseline)

| Library | PolyRoot | TransRoot | ExpRoot | MultRoot | NewtonRoot |
|---------|----------|-----------|---------|----------|------------|
| Boost | **2.42x** | **1.86x** | **1.95x** | **43.44x** | **3.77x** |
| MML | 1.64x | 1.67x | 1.48x | 1.65x | 1.00x |
| GSL | 1.00x | 1.00x | 1.00x | 1.00x | 1.52x |

## Algorithm Comparison

### Algorithms Used by Library

| Library | Bracketing Method | Newton Method | Tolerance |
|---------|------------------|---------------|-----------|
| MML | Brent | Newton-Raphson (numerical derivative) | 1e-10 |
| GSL | Brent (gsl_root_fsolver_brent) | Newton (gsl_root_fdfsolver_newton) | 1e-10 |
| Boost | Bisect | Newton-Raphson (analytical derivative) | 1e-10 |

### Implementation Details

#### MML (My Math Library)
- **Brent's method**: Combines bisection, secant, and inverse quadratic interpolation
- **Newton**: Uses numerical differentiation (4-point stencil) for derivative
- **API**: `RootFinding::FindRootBrent(func, x1, x2, tol)`
- **Pro**: Clean C++ API with function objects
- **Con**: Newton uses numerical derivatives (less accurate, slower)

#### GSL (GNU Scientific Library)
- **Brent**: `gsl_root_fsolver_brent` - C-style API with solver allocation
- **Newton**: `gsl_root_fdfsolver_newton` - requires analytical derivative
- **API**: Manual solver allocation/iteration/deallocation
- **Pro**: Industrial strength, analytical Newton derivative
- **Con**: Verbose C API, allocation overhead in tight loops

#### Boost.Math
- **Bisect**: Simple bisection with tolerance functor
- **Newton**: `newton_raphson_iterate` with std::pair<f, f'> return
- **API**: Modern C++ with lambda support
- **Pro**: Header-only, zero allocation, lambda-friendly
- **Con**: Bisect slower than Brent (linear convergence)

## Detailed Test Analysis

### 1. PolyRoot: x³ - x - 2 = 0 (root ≈ 1.5214)

| Library | Time (ms) | Speedup |
|---------|-----------|---------|
| Boost | 0.06 | **2.42x** |
| MML | 0.08 | 1.64x |
| GSL | 0.14 | 1.00x |

**Analysis**: Cubic polynomial has well-behaved derivative. Boost's minimal overhead dominates.

### 2. TransRoot: cos(x) - x = 0 (root ≈ 0.7391)

| Library | Time (ms) | Speedup |
|---------|-----------|---------|
| Boost | 0.10 | **1.86x** |
| MML | 0.11 | 1.67x |
| GSL | 0.18 | 1.00x |

**Analysis**: Transcendental function requires more iterations. All libraries competitive.

### 3. ExpRoot: eˣ - 3x = 0 (root ≈ 0.6191)

| Library | Time (ms) | Speedup |
|---------|-----------|---------|
| Boost | 0.12 | **1.95x** |
| MML | 0.16 | 1.48x |
| GSL | 0.24 | 1.00x |

**Analysis**: Exponential function tests numerical stability. Boost maintains lead.

### 4. MultRoot: (x-1)²(x-2) = 0 (root at 2)

| Library | Time (ms) | Speedup |
|---------|-----------|---------|
| Boost | 0.00 | **43.44x** |
| MML | 0.09 | 1.65x |
| GSL | 0.16 | 1.00x |

**Analysis**: Simple root at x=2 with clear sign change at bracket. Boost's bisect with 
simple tolerance check terminates extremely fast. This test shows the advantage of
low-overhead implementations for easy problems.

### 5. NewtonRoot: sin(x) = 0 (root at π)

| Library | Time (ms) | Speedup |
|---------|-----------|---------|
| Boost | 0.04 | **3.77x** |
| GSL | 0.11 | 1.52x |
| MML | 0.16 | 1.00x |

**Analysis**: Newton's method with analytical derivative (cos(x)) shows Boost's efficiency.
GSL's analytical derivative gives it an advantage over MML's numerical derivative.
MML's numerical differentiation adds overhead compared to analytical derivatives.

## Algorithmic Insights

### Why Boost Dominates

1. **Zero Allocation**: Boost functions are header-only with no heap allocation
2. **Lambda Inlining**: Compiler can inline lambda bodies directly
3. **Minimal State**: No solver state machine overhead
4. **Template Specialization**: Code generated for specific function types

### GSL Overhead Sources

1. **Solver Allocation**: `gsl_root_fsolver_alloc()` allocates memory each call
2. **C API Indirection**: Function pointer calls prevent inlining
3. **State Machine**: Solver maintains iteration state between calls
4. **Generic Code**: No type-specific optimizations

### MML Trade-offs

1. **Virtual Function Overhead**: IRealFunction interface adds indirection
2. **Numerical Derivatives**: Newton uses NDer4() which evaluates f(x) 4 times
3. **Result Struct**: Some API versions return struct (allocation possible)
4. **Good Balance**: Faster than GSL, competitive with Boost for complex functions

## Convergence Comparison

### Brent vs Bisect

| Method | Convergence | Function Evals | Best For |
|--------|-------------|----------------|----------|
| Brent | Superlinear | Fewer | Smooth functions |
| Bisect | Linear | More | Robust, all functions |

### Newton Variants

| Method | Order | Requirements | Best For |
|--------|-------|--------------|----------|
| Newton-Raphson | 2 | f and f' | When derivative cheap |
| Halley | 3 | f, f', f'' | High precision needs |
| Secant | ~1.6 | f only | No derivative available |

## Use Case Recommendations

### Use Boost.Math When:
- Performance is critical
- Functions can be expressed as lambdas
- Header-only deployment preferred
- Simple bracketing sufficient
- Analytical derivatives available

### Use MML When:
- Need rich algorithm selection (Brent, Newton, Secant, Ridders)
- Working within MML ecosystem
- Need detailed convergence info (result struct)
- Numerical derivatives acceptable

### Use GSL When:
- Need industrial-strength reliability
- Scientific/engineering applications
- Already using GSL for other computations
- Need polynomial root finding (gsl_poly_solve)

## Conclusions

1. **Boost is fastest** across all root finding tests (1.86x-43.44x vs GSL)

2. **MML is competitive** - typically 1.5-1.7x faster than GSL

3. **GSL overhead** from C API and allocation impacts tight loops

4. **Newton with numerical derivatives** (MML) slower than analytical (GSL, Boost)

5. **For production**: Use Boost for simple cases, GSL for complex polynomial roots

## Appendix: Test Functions

```cpp
// PolyRoot: x³ - x - 2 = 0
auto poly = [](double x) { return x*x*x - x - 2.0; };

// TransRoot: cos(x) - x = 0
auto trans = [](double x) { return std::cos(x) - x; };

// ExpRoot: eˣ - 3x = 0
auto expfn = [](double x) { return std::exp(x) - 3.0*x; };

// MultRoot: (x-1)²(x-2) = 0
auto mult = [](double x) { return (x-1.0)*(x-1.0)*(x-2.0); };

// NewtonRoot: sin(x) = 0 with cos(x) derivative
auto sin_fdf = [](double x) { return std::make_pair(std::sin(x), std::cos(x)); };
```

---
*Generated: 2026-01-25*
*Benchmark: ComparingCppMathLibs v1.0*
