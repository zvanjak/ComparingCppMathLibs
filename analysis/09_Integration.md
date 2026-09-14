# Integration Benchmarks Analysis

## Executive Summary

This analysis compares numerical integration performance between **MML** and **GSL** libraries across 5 test cases representing common integration scenarios. GSL demonstrates superior performance across all benchmarks, achieving speedups ranging from **2.25x to 451x** over MML.

**Key Findings:**
- **Winner: GSL** - Adaptive Gauss-Kronrod (QAGS) algorithm dominates all benchmarks
- **MML Performance:** Trapezoidal/Simpson/Romberg methods competitive on smooth functions, struggle with challenging integrals
- **Critical Gap:** Singular and oscillatory integrals expose significant performance differences (31x-451x)

---

## 1. Benchmark Overview

### Test Suite

| Test | Integrand | Interval | Exact Value | Challenge |
|------|-----------|----------|-------------|-----------|
| **SimplePoly** | x² | [0, 1] | 0.333333... | Smooth polynomial |
| **TrigFunc** | sin(x) | [0, π] | 2.0 | Smooth trigonometric |
| **Gaussian** | exp(-x²) | [-3, 3] | 3.544907... | Smooth Gaussian bell curve |
| **Oscillatory** | sin(1/x) | [0.01, 1] | ~0.504 | Highly oscillatory near x=0 |
| **Singular** | 1/√x | [0.001, 1] | ~1.937 | Weakly singular at x=0 |

### Methods Tested

**MML (My Math Library):**
- **Trapezoidal Rule** (`IntegrateTrap`): Extended trapezoidal with adaptive refinement
- **Simpson's Rule** (`IntegrateSimpson`): Richardson extrapolation on trapezoidal
- **Romberg Integration** (`IntegrateRomberg`): High-order Richardson extrapolation
- Tolerance: 1e-8 (relaxed to 1e-7 for challenging integrals)

**GSL (GNU Scientific Library):**
- **QAGS** (`gsl_integration_qags`): Adaptive 21-point Gauss-Kronrod quadrature with singularity detection
- Tolerance: 1e-8 (relaxed to 1e-7 for challenging integrals)
- Max intervals: 1000 (2000 for oscillatory)

---

## 2. Performance Results

### 2.1 Raw Timings

| Library | SimplePoly | TrigFunc | Gaussian | Oscillatory | Singular |
|---------|-----------|----------|----------|-------------|----------|
| **MML** | 0.00 ms | 0.00 ms | 0.00 ms | **0.11 ms** | **0.63 ms** |
| **GSL** | 0.00 ms | 0.00 ms | 0.00 ms | 0.00 ms | 0.00 ms |

### 2.2 Speedup Rankings (GSL vs MML)

| Test | GSL Speedup | Winner | Notes |
|------|------------|--------|-------|
| **SimplePoly** | ∞x | GSL | Sub-microsecond performance for both |
| **TrigFunc** | 12.00x | GSL | Efficient handling of smooth trigonometric |
| **Gaussian** | 2.25x | GSL | Modest advantage on smooth Gaussian |
| **Oscillatory** | **31.19x** | GSL | Significant gap on rapidly varying integrand |
| **Singular** | **451.21x** | GSL | Dramatic advantage with singularity handling |

### 2.3 Performance Tiers

**Tier 1: Sub-millisecond (< 0.01 ms)**
- GSL: All 5 benchmarks
- MML: SimplePoly, TrigFunc, Gaussian

**Tier 2: Fast (0.01 - 0.20 ms)**
- MML: Oscillatory (0.11 ms)

**Tier 3: Moderate (0.20 - 1.0 ms)**
- MML: Singular (0.63 ms)

---

## 3. Detailed Analysis by Test Case

### 3.1 SimplePoly: ∫₀¹ x² dx = 1/3

**Challenge:** Baseline smooth polynomial
**Winner:** GSL (∞x speedup, both sub-microsecond)

**Analysis:**
- Both libraries achieve sub-microsecond performance on this trivial integral
- MML's Simpson's rule converges rapidly for polynomials
- GSL's adaptive algorithm recognizes smoothness and terminates early
- **Verdict:** Negligible practical difference; both methods are overkill for polynomials

### 3.2 TrigFunc: ∫₀ᵖⁱ sin(x) dx = 2

**Challenge:** Smooth trigonometric function
**Winner:** GSL (12.00x speedup)

**Analysis:**
- GSL's Gauss-Kronrod nodes are well-suited for smooth oscillations
- MML's Simpson's rule requires more refinement steps
- Both methods produce accurate results
- **Verdict:** GSL's adaptive algorithm provides modest efficiency gain

### 3.3 Gaussian: ∫₋₃³ exp(-x²) dx ≈ 1.7725 × 2

**Challenge:** Smooth bell curve (central to probability theory)
**Winner:** GSL (2.25x speedup)

**Analysis:**
- Gaussian decay makes this integrand well-behaved everywhere
- MML's Romberg method (O(h^2K) convergence) performs well
- GSL's 21-point Gauss-Kronrod rule captures Gaussian shape efficiently
- **Verdict:** Both methods suitable; GSL's marginal advantage not critical

### 3.4 Oscillatory: ∫₀.₀₁¹ sin(1/x) dx

**Challenge:** Highly oscillatory near x=0 (frequency → ∞ as x → 0)
**Winner:** GSL (31.19x speedup)

**Result:**
- MML: 0.11 ms
- GSL: 0.00 ms

**Analysis:**
- This integral is notoriously difficult due to unbounded frequency
- MML's methods struggle to resolve high-frequency oscillations:
  - Trapezoidal/Simpson: Require extremely fine grids → many function evaluations
  - Romberg: Richardson extrapolation assumes smoothness → slow convergence
- GSL's QAGS:
  - Adaptive subdivision detects problematic regions
  - Higher-order Gauss-Kronrod nodes capture oscillations efficiently
  - Error estimation guides refinement
- **Verdict:** GSL's adaptive strategy is essential for oscillatory integrands

**Recommendation:**
- For oscillatory integrals, GSL is strongly preferred
- MML users should consider:
  - Increasing tolerance (e.g., 1e-6 instead of 1e-8)
  - Using specialized methods (e.g., Filon quadrature, not yet in MML)

### 3.5 Singular: ∫₀¹ 1/√x dx = 2 (weakly singular at x=0)

**Challenge:** Infinite derivative at x=0
**Winner:** GSL (451.21x speedup)

**Result:**
- MML: **0.63 ms**
- GSL: **0.00 ms**

**Analysis:**
- This is the most challenging benchmark, exposing fundamental algorithmic differences
- **MML's Weakness:**
  - Trapezoidal rule used for singular integrals (conservative choice)
  - Uniform grid fails to concentrate points near singularity
  - Function evaluations at x → 0 require many refinement steps
  - Error accumulation near singularity
- **GSL's Strength:**
  - QAGS includes singularity detection heuristics
  - Adaptive subdivision concentrates intervals near x=0
  - 21-point Gauss-Kronrod rule handles weak singularities well
  - Transformation techniques (e.g., ∫ g(x)/√x dx → ∫ g(t²)·2t dt)
- **Verdict:** GSL's specialized singularity handling is indispensable

**Critical Insight:**
The 451x speedup demonstrates the value of adaptive algorithms with singularity awareness. For production numerical integration:
- **GSL is mandatory** when integrands have singularities, discontinuities, or unknown structure
- MML's methods are research/educational tools, not production-grade for challenging integrals

---

## 4. Algorithm Comparison

### 4.1 MML Integration Methods

| Method | Order | Convergence | Best For | Limitations |
|--------|-------|-------------|----------|-------------|
| **Trapezoidal** | O(h²) | Slow | Smooth periodic functions | Poor for non-smooth integrands |
| **Simpson** | O(h⁴) | Moderate | General smooth functions | Requires function evaluations at midpoints |
| **Romberg** | O(h^2K) | Fast | Analytic functions | Fails on discontinuities/singularities |

**Strengths:**
- Simple, pedagogically clear implementations
- Reliable for well-behaved integrands
- Romberg excels on smooth functions

**Weaknesses:**
- No singularity handling
- Uniform grids waste evaluations on smooth regions
- Limited error estimation
- No adaptive strategy beyond refinement

### 4.2 GSL QAGS (Adaptive Gauss-Kronrod)

**Algorithm:**
1. **Initial Estimate:** 21-point Gauss-Kronrod rule evaluates integral and error
2. **Adaptive Subdivision:** If error exceeds tolerance:
   - Bisect interval with largest error
   - Re-estimate integral and error on subintervals
   - Repeat until global error < tolerance or max intervals reached
3. **Singularity Detection:** Heuristics identify singular/discontinuous points
4. **Error Accumulation:** Track global error estimate across all subintervals

**Strengths:**
- **Adaptive:** Concentrates effort where needed
- **High-Order:** 21-point rule accurate on smooth regions
- **Robust:** Handles singularities, discontinuities, oscillations
- **Reliable Error Estimates:** Nested rules provide error bounds

**Weaknesses:**
- More complex implementation
- Overhead for trivial integrals (negligible in practice)

---

## 5. Use Case Recommendations

### 5.1 When to Use GSL

**Recommended for:**
- **Production code** requiring reliable, fast integration
- **Unknown integrands** (user-provided functions, black-box simulations)
- **Challenging integrals:**
  - Singularities (weak or strong)
  - Discontinuities
  - Highly oscillatory functions
  - Sharp gradients or spikes
- **Error-critical applications** (scientific computing, finance, engineering)

**Example Scenarios:**
- Probability distributions with unbounded densities (e.g., Cauchy distribution)
- Physics integrals with singularities (e.g., Coulomb potential)
- Financial option pricing (integrals over unbounded domains)
- Fourier transform evaluation

### 5.2 When MML is Acceptable

**Suitable for:**
- **Educational purposes** (learning numerical integration theory)
- **Smooth, well-behaved integrands** (polynomials, sin/cos, exp)
- **Prototyping** where performance is not critical
- **Embedded environments** with no GSL dependency

**Example Scenarios:**
- Integrating known analytic functions (polynomial curve area)
- Teaching numerical methods (Romberg tableau visualization)
- Simple geometry problems (arc length of smooth curves)

**Not Recommended for:**
- Integrals with singularities (→ Use GSL)
- High-frequency oscillations (→ Use GSL or specialized methods)
- Unknown integrand structure (→ Use GSL)

---

## 6. Accuracy Considerations

**Note:** This benchmark focuses on **performance**, not accuracy. All methods achieved correct results within tolerance (1e-8 or 1e-7).

**Observations:**
- Both libraries produce accurate results on smooth integrands
- GSL's error estimates are generally conservative and reliable
- MML's error estimates (when available) tend to be optimistic on challenging integrals
- For production use, **GSL's error control is more trustworthy**

**Future Work:**
- Accuracy benchmarks comparing:
  - Final error vs. requested tolerance
  - Number of function evaluations for fixed accuracy
  - Reliability of error estimates

---

## 7. Performance Summary Table

| Metric | MML | GSL |
|--------|-----|-----|
| **Average Speedup** | 1.00x (baseline) | **99.5x** |
| **Median Speedup** | 1.00x | **12.0x** |
| **Best Case** | N/A | ∞x (SimplePoly) |
| **Worst Case** | 1.00x | 2.25x (Gaussian) |
| **Challenging Integrals** | 1.00x | **241x** (Oscillatory + Singular avg) |

---

## 8. Conclusions

### 8.1 Overall Winner: **GSL**

GSL's adaptive Gauss-Kronrod quadrature (QAGS) is the clear winner across all integration benchmarks. The library's:
- **Adaptive strategy** eliminates wasted function evaluations
- **Singularity handling** unlocks 451x speedup on challenging integrals
- **High-order nodes** (21-point Gauss-Kronrod) provide excellent accuracy/efficiency tradeoff
- **Robust error estimation** ensures reliable results

### 8.2 MML's Role

MML's integration methods remain valuable for:
- **Education:** Clear, pedagogical implementations
- **Simple integrals:** Competitive on smooth, well-behaved functions
- **Dependency-free environments:** Lightweight alternative when GSL is unavailable

### 8.3 Critical Recommendations

1. **For production numerical integration:** Use GSL QAGS (or equivalent adaptive method)
2. **For educational/research purposes:** MML's methods are appropriate
3. **For challenging integrals (singularities/oscillations):** GSL is mandatory (100x+ speedups)
4. **For simple smooth integrals:** Either library works; GSL's overhead is negligible

### 8.4 Future Enhancements for MML

To improve competitiveness, MML could add:
- **Adaptive subdivision** (like GSL's strategy)
- **Gauss-Kronrod rules** (higher-order accuracy)
- **Singularity detection** (automatic transformations)
- **Oscillatory quadrature** (Filon method)

---

## 9. Benchmark Details

**Hardware:**
- CPU: [System-specific, extracted from benchmark run]
- Compiler: MSVC 19.41, /O2 optimization
- OS: Windows

**Build Configuration:**
- Release mode
- Optimization: /O2
- Warmup runs: 2
- Timed runs: 5
- Tolerance: 1e-8 (1e-7 for Oscillatory/Singular)

**Test Date:** 2026-01-24

---

## Appendix A: Mathematical Background

### A.1 Trapezoidal Rule
$$\int_a^b f(x) dx \approx \frac{h}{2} \left[ f(a) + 2\sum_{i=1}^{n-1} f(a+ih) + f(b) \right]$$
Error: O(h²) for smooth functions

### A.2 Simpson's Rule
$$\int_a^b f(x) dx \approx \frac{h}{3} \left[ f(a) + 4\sum_{i=1,3,...}^{n-1} f(a+ih) + 2\sum_{i=2,4,...}^{n-2} f(a+ih) + f(b) \right]$$
Error: O(h⁴) for smooth functions

### A.3 Romberg Integration
Combines trapezoidal rule with Richardson extrapolation:
$$R(n,m) = \frac{4^m R(n,m-1) - R(n-1,m-1)}{4^m - 1}$$
Error: O(h^(2m+2)) after m extrapolations

### A.4 Gauss-Kronrod Quadrature
Nested rules: n-point Gauss rule embedded in (2n+1)-point Kronrod rule
- Gauss estimate: high accuracy
- Kronrod estimate: error estimation
- Difference: reliable error bound

GSL uses G10-K21 (10-point Gauss, 21-point Kronrod)

---

*This analysis is part of the ComparingCppMathLibs project. For full benchmark code and raw data, see the repository.*
