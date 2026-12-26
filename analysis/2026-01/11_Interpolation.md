# Interpolation Benchmarks Analysis

## Overview

This document analyzes performance benchmarks for interpolation algorithms comparing **MML** and **GSL** libraries. Interpolation is critical for data fitting, graphics, and numerical methods.

## Test Configuration

| Parameter | Value |
|-----------|-------|
| Data Points | 50 (15 for polynomial) |
| Query Points | 10,000 |
| Iterations | 100 |
| Range | [0, 10] for sin(x), [-1, 1] for Runge |
| Test Functions | sin(x), 1/(1+25x²) |

## Benchmark Results

### Summary Table

| Test | MML (ms) | GSL (ms) | Winner | Speedup |
|------|----------|----------|--------|---------|
| **Linear** | 0.11 | 0.03 | GSL | 3.2x |
| **Polynomial** | 1.83 | 0.10 | GSL | **19.2x** |
| **CubicSpline** | 0.12 | 0.04 | GSL | 2.7x |
| **Barycentric** | 0.41 | N/A | MML only | - |
| **Runge** | 0.12 | 0.04 | GSL | 2.6x |
| **Akima** | N/A | 0.04 | GSL only | - |

**Overall Winner: GSL (4-0 in head-to-head tests)**

---

## Detailed Analysis

### 1. Linear Interpolation

**Result: GSL 3.2x faster**

| Library | Time (ms) | Notes |
|---------|-----------|-------|
| GSL | 0.03 | `gsl_interp_linear` |
| MML | 0.11 | `LinearInterpRealFunc` |

**Analysis:**
- Both use binary search for interval location + linear interpolation
- GSL's `gsl_interp_accel` accelerator provides O(1) lookup for sequential queries
- MML's `locate()` method performs fresh binary search each time
- GSL's C implementation has less overhead than MML's C++ abstractions

**Conclusion:** GSL's accelerator makes a significant difference for sequential queries.

---

### 2. Polynomial Interpolation

**Result: GSL 19.2x faster**

| Library | Time (ms) | Notes |
|---------|-----------|-------|
| GSL | 0.10 | `gsl_interp_polynomial` |
| MML | 1.83 | `PolynomInterpRealFunc` (Neville) |

**Analysis:**
- This is the largest performance gap observed
- **MML uses Neville's algorithm** - O(n²) per evaluation, numerically stable
- **GSL uses optimized Lagrange** - O(n) with precomputed barycentric weights
- For 15 points × 10,000 queries: MML does 2.25M operations vs GSL's 150K

**Algorithmic Complexity:**
```
MML (Neville):  O(n²) per query
GSL (Barycentric): O(n) per query (after O(n) setup)
```

**Conclusion:** Algorithmic difference explains 19x gap. GSL's choice is superior for evaluation-heavy workloads.

---

### 3. Cubic Spline Interpolation

**Result: GSL 2.7x faster**

| Library | Time (ms) | Notes |
|---------|-----------|-------|
| GSL | 0.04 | `gsl_interp_cspline` |
| MML | 0.12 | `SplineInterpRealFunc` |

**Analysis:**
- Both use natural cubic splines (second derivative = 0 at boundaries)
- Both solve tridiagonal system during construction (O(n))
- Evaluation is O(log n) for interval search + O(1) for polynomial
- Performance difference likely from:
  - GSL's accelerator for sequential lookups
  - GSL's SIMD-friendly memory layout
  - MML's virtual function overhead

**Conclusion:** Similar algorithms, but GSL's implementation is more optimized.

---

### 4. Barycentric Rational Interpolation (MML Only)

**Result: MML 0.41ms (no GSL equivalent)**

| Library | Time (ms) | Notes |
|---------|-----------|-------|
| MML | 0.41 | `BarycentricRationalInterp` (d=3) |

**Analysis:**
- MML offers **Floater-Hormann barycentric rational interpolation**
- Combines advantages of rational and polynomial interpolation
- No oscillation problems like high-degree polynomials
- Smooth interpolation without Runge phenomenon

**Advantages:**
- Handles poles and oscillatory data better than splines
- Parameter `d` controls smoothness vs locality trade-off
- O(n) evaluation after O(n) setup

**Conclusion:** Unique MML feature - valuable for challenging interpolation problems.

---

### 5. Runge Function Test

**Result: GSL 2.6x faster**

| Library | Time (ms) | Test |
|---------|-----------|------|
| GSL | 0.04 | Cubic spline on 1/(1+25x²) |
| MML | 0.12 | Cubic spline on 1/(1+25x²) |

**The Runge Phenomenon:**
```
f(x) = 1/(1+25x²) on [-1, 1]
```
This notorious function causes polynomial interpolation to oscillate wildly at edges.

**Analysis:**
- Both libraries use cubic splines for this test (not polynomial)
- Splines handle Runge function well - no oscillation
- Performance difference matches other spline tests (~2.7x)

**Key Insight:** Polynomial interpolation would fail badly here. MML's `BarycentricRationalInterp` would be the ideal choice.

---

### 6. Akima Spline (GSL Only)

**Result: GSL 0.04ms (no MML equivalent)**

| Library | Time (ms) | Notes |
|---------|-----------|-------|
| GSL | 0.04 | `gsl_interp_akima` |

**Analysis:**
- Akima spline is a modified cubic spline
- Uses slopes from 5 neighboring points to reduce oscillation
- Less sensitive to outliers than natural cubic splines
- C1 continuous (continuous first derivative, discontinuous second)

**Use Cases:**
- Noisy data where natural splines overshoot
- Scientific data with potential measurement errors
- When visual smoothness matters more than C2 continuity

**Conclusion:** Unique GSL feature - valuable for noisy real-world data.

---

## Algorithm Comparison

### Interpolation Methods Overview

| Method | Order | Continuity | Oscillation | Best For |
|--------|-------|------------|-------------|----------|
| Linear | O(n log n) eval | C0 | None | Fast approximation |
| Polynomial | O(n) eval* | C∞ | High at edges | Smooth functions |
| Cubic Spline | O(log n) eval | C2 | Low | General purpose |
| Akima | O(log n) eval | C1 | Very Low | Noisy data |
| Barycentric Rational | O(n) eval | C∞ | None | Challenging functions |

*GSL's barycentric polynomial; MML's Neville is O(n²)

---

## Library Feature Matrix

| Feature | MML | GSL |
|---------|-----|-----|
| Linear | ✓ | ✓ |
| Polynomial (Lagrange) | ✓ | ✓ |
| Polynomial (Neville) | ✓ | ✗ |
| Natural Cubic Spline | ✓ | ✓ |
| Clamped Cubic Spline | ✓ | ✓ |
| Akima Spline | ✗ | ✓ |
| Barycentric Rational | ✓ | ✗ |
| Steffen Spline | ✗ | ✓ |
| 2D Interpolation | ✓ | ✓ |

---

## Performance Patterns

### Why GSL Wins

1. **Accelerator Pattern**: `gsl_interp_accel` provides O(1) cache hits for sequential queries
2. **Barycentric Weights**: O(n) polynomial evaluation vs O(n²) Neville
3. **Pure C Implementation**: No virtual function calls, inline-friendly
4. **Memory Layout**: Cache-friendly array structures

### Where MML Excels

1. **Unique Algorithms**: Barycentric rational interpolation
2. **API Simplicity**: Function-like objects with `operator()`
3. **Clamped Splines**: Direct boundary derivative control
4. **Educational Value**: Clean, readable implementations

---

## Recommendations

### When to Use GSL
- **Performance-critical interpolation** - 3-19x faster
- **Sequential evaluation** - accelerator shines
- **Noisy data** - Akima splines reduce oscillation
- **Large datasets** - better algorithmic complexity

### When to Use MML
- **Barycentric rational interpolation** - unique feature
- **Learning/teaching** - clearer code structure
- **Clamped boundary conditions** - explicit control
- **Challenging functions** - rational avoids Runge phenomenon

### Algorithm Selection Guide

```
IF sequential queries with many evaluations:
    USE GSL with accelerator
    
IF data has outliers or noise:
    USE GSL Akima spline
    
IF function has poles or oscillation risk:
    USE MML BarycentricRationalInterp
    
IF simple/fast approximation needed:
    USE Linear (either library)
    
IF smooth C2 interpolation needed:
    USE Cubic Spline (GSL for speed)
```

---

## Conclusion

**GSL dominates interpolation performance** with a 3-19x advantage across all comparable methods. The polynomial interpolation gap (19x) is particularly significant due to algorithmic differences (O(n) vs O(n²)).

However, **MML offers unique value** with its Barycentric Rational Interpolation - a powerful technique for functions that would cause problems with polynomial or spline methods.

**Key Takeaway:** For raw performance, use GSL. For special problems (poles, oscillation), consider MML's barycentric rational interpolation.

---

## Test Details

**Test Functions:**
1. `sin(x)` on [0, 10] - Standard smooth function
2. `1/(1+25x²)` on [-1, 1] - Runge function (oscillation test)

**Methodology:**
- Construct interpolant from N data points
- Evaluate at 10,000 random query points
- Time construction + evaluation over 100 iterations
- Report average timing

**Libraries Tested:**
- MML: Custom C++ math library
- GSL: GNU Scientific Library 2.8

**Test Date:** 2025
