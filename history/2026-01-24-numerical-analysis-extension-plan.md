# Numerical Analysis Extension Plan
**Date:** 2026-01-24  
**Author:** AI Agent  
**Purpose:** Extend SpeedComparison framework with 5 new numerical analysis categories

---

## Executive Summary

Extend existing benchmark framework to include:
1. **Derivation** - Numerical differentiation
2. **Integration** - Numerical integration (quadrature)
3. **ODE Solvers** - Ordinary differential equation solvers
4. **Interpolation** - Function interpolation methods
5. **Root Finding** - Nonlinear equation solvers

**Scope:** Compare **MML, Boost, and GSL only** (not all 7 libraries)

---

## Current State Analysis

### Existing Framework (✅ Complete)
- **VecMatBasic** - 4 benchmarks (Add, DotProd, Transpose, VecNorm)
- **VecMatAdvanced** - 5 benchmarks (MatChain, MatExp, NBody, KMeans, RayTri)
- **Solvers** - 7 benchmarks (LinSolve, Gram, Inverse, Cholesky, QR, SVD, LstSq)
- **EigenSolvers** - 2 benchmarks (EigenGen, EigenSym)

**Total:** 18 benchmarks, 7 libraries

### Existing Demo Apps
**MML demos (app_mml/):**
- ✅ `mml_integration.cpp` - IntegrateTrap, IntegrateSimpson, IntegrateRomberg
- ✅ `mml_derivation.cpp` - Empty (needs implementation)
- ✅ `mml_ode_solvers.cpp` - Empty (needs implementation)
- ✅ `mml_root_finding.cpp` - Empty (needs implementation)
- ❌ No interpolation demo

**GSL demos (app_gsl/):**
- ✅ `gsl_integration.cpp` - gsl_integration_qags
- ✅ `gsl_van_der_pol.cpp` - ODE solver example
- ❌ No derivation demo
- ❌ No interpolation demo
- ❌ No root finding demo

**Boost demos (app_boost/):**
- ✅ `boost_ode_int.cpp` - boost::numeric::odeint
- ✅ `boost_van_der_pol_stiff.cpp` - Stiff ODE example
- ❌ No integration demo
- ❌ No derivation demo
- ❌ No interpolation demo
- ❌ No root finding demo

---

## Library Capabilities Assessment

### MML (libs/MML/mml/)
**Available:**
- ✅ `core/Integration/` - Trapezoidal, Simpson, Romberg
- ✅ `core/Derivation/` - Numerical differentiation
- ✅ `algorithms/RootFinding/` - Bisection, Newton, Secant, etc.
- ✅ `algorithms/ODESolvers/` - Euler, RK4, adaptive methods
- ✅ `algorithms/CurveFitting.h` - Likely includes interpolation

**Status:** Well-equipped for all 5 categories

---

### GSL (GNU Scientific Library)
**Available:**
- ✅ `gsl_integration.h` - QNG, QAG, QAGS, QAGP (adaptive quadrature)
- ✅ `gsl_deriv.h` - Central, forward, backward differences
- ✅ `gsl_odeiv2.h` - ODE solvers (RK4, RK8, Adams, etc.)
- ✅ `gsl_interp.h` - Linear, polynomial, cubic spline, Akima
- ✅ `gsl_roots.h` - Bisection, Brent, Newton, etc.

**Status:** Full support for all 5 categories

---

### Boost
**Available:**
- ✅ `boost/numeric/odeint.hpp` - ODE integration (excellent)
- ⚠️ `boost/math/differentiation/` - Autodiff (not numerical differentiation)
- ❌ No direct numerical integration (quadrature) library
- ⚠️ `boost/math/interpolators/` - Some interpolation support
- ⚠️ Root finding via `boost::math::tools::` (limited)

**Status:** Strong ODE, weak/missing integration and derivation

---

## Proposed Benchmark Categories

### Category 5: Derivation (Numerical Differentiation)

**Benchmarks:**
1. **FirstDeriv** - First derivative f'(x) at a point
2. **SecondDeriv** - Second derivative f''(x) at a point
3. **PartialDeriv** - Partial derivative ∂f/∂x for multivariate function
4. **Gradient** - Full gradient ∇f for vector function
5. **Jacobian** - Jacobian matrix computation

**Test Functions:**
- Simple: f(x) = sin(x), f(x) = x³
- Multivariate: f(x,y) = x²+y², f(x,y) = exp(-(x²+y²))

**Libraries:** MML, GSL, (Boost autodiff - separate benchmark?)

---

### Category 6: Integration (Numerical Quadrature)

**Benchmarks:**
1. **SimplePoly** - Integrate x² from 0 to 1 (exact = 1/3)
2. **TrigFunc** - Integrate sin(x) from 0 to π (exact = 2)
3. **Gaussian** - Integrate exp(-x²) from -∞ to ∞ (exact = √π)
4. **Oscillatory** - Integrate sin(1/x) from 0 to 1 (difficult)
5. **Singular** - Integrate 1/√x from 0 to 1 (integrable singularity)

**Metrics:**
- Time to achieve 1e-8 tolerance
- Number of function evaluations
- Actual error vs requested tolerance

**Libraries:** MML, GSL, (Boost - use external library or skip)

---

### Category 7: ODE Solvers

**Benchmarks:**
1. **HarmonicOsc** - Simple harmonic oscillator (x'' + x = 0)
2. **VanDerPol** - Van der Pol oscillator (stiff for large μ)
3. **Lorenz** - Lorenz attractor (chaotic system)
4. **SIR** - SIR epidemic model (3 coupled ODEs)
5. **Pendulum** - Nonlinear pendulum (sin(θ) term)

**Test Parameters:**
- Fixed time span: t ∈ [0, 10]
- Target tolerance: 1e-6
- Measure: Time to integrate + final error

**Libraries:** MML, GSL, Boost

---

### Category 8: Interpolation

**Benchmarks:**
1. **LinearInterp** - Linear interpolation (50 points)
2. **PolyInterp** - Polynomial interpolation (Lagrange, 20 points)
3. **CubicSpline** - Cubic spline (50 points)
4. **Akima** - Akima spline (smooth, 50 points)
5. **BarycentricInterp** - Barycentric rational interpolation

**Test Functions:**
- Smooth: f(x) = sin(x)
- Non-smooth: f(x) = |x|
- Runge: f(x) = 1/(1+25x²) (difficult for polynomial)

**Metrics:**
- Construction time (build interpolant)
- Evaluation time (1000 queries)
- Max error at test points

**Libraries:** MML, GSL, (Boost if available)

---

### Category 9: Root Finding

**Benchmarks:**
1. **PolyRoot** - Find root of x³ - x - 2 = 0 (exact root = 1.5214...)
2. **TransRoot** - Find root of cos(x) - x = 0
3. **ExpRoot** - Find root of exp(x) - 3x = 0
4. **MultRoot** - Multiple roots: (x-1)²(x-2) = 0
5. **System2D** - 2D system: x²+y²=1, x-y=0

**Metrics:**
- Iterations to converge (tolerance 1e-10)
- Time to convergence
- Final residual |f(x*)|

**Libraries:** MML, GSL, (Boost - limited support)

---

## Implementation Architecture

### Benchmark Files to Create

```
src/app_speed_comparison/
├── bench_derivation.h          # Derivation benchmarks (3 libs)
├── bench_integration.h         # Integration benchmarks (3 libs)
├── bench_ode.h                 # ODE solver benchmarks (3 libs)
├── bench_interpolation.h       # Interpolation benchmarks (3 libs)
└── bench_rootfinding.h         # Root finding benchmarks (3 libs)
```

**Note:** Header files (not `.cpp`) to allow template flexibility

---

### Framework Extensions

**benchmark_framework.h additions:**
```cpp
namespace BenchCategory {
    constexpr const char* DERIVATION = "Derivation";
    constexpr const char* INTEGRATION = "Integration";
    constexpr const char* ODE = "ODE Solvers";
    constexpr const char* INTERPOLATION = "Interpolation";
    constexpr const char* ROOTFINDING = "Root Finding";
}

struct BenchmarkConfig {
    // Derivation
    static constexpr int DERIV_POINTS = 100;
    static constexpr Real DERIV_H = 1e-5;
    static constexpr int DERIV_DIM = 10; // For gradient/Jacobian
    
    // Integration
    static constexpr Real INTEG_TOL = 1e-8;
    static constexpr int INTEG_MAX_EVALS = 10000;
    
    // ODE
    static constexpr Real ODE_T0 = 0.0;
    static constexpr Real ODE_T1 = 10.0;
    static constexpr Real ODE_TOL = 1e-6;
    static constexpr int ODE_STEPS = 1000;
    
    // Interpolation
    static constexpr int INTERP_DATA_POINTS = 50;
    static constexpr int INTERP_EVAL_POINTS = 1000;
    
    // Root Finding
    static constexpr Real ROOT_TOL = 1e-10;
    static constexpr int ROOT_MAX_ITER = 100;
};
```

---

### Main Driver Updates

**main_speed_comparison.cpp:**
```cpp
// After existing benchmarks...

std::cout << "[8/12] Running MML numerical analysis..." << std::endl;
run_mml_numerics(suite);

std::cout << "[9/12] Running GSL numerical analysis..." << std::endl;
run_gsl_numerics(suite);

std::cout << "[10/12] Running Boost numerical analysis..." << std::endl;
run_boost_numerics(suite);

// OR organize by category:
std::cout << "[8/12] Running Derivation benchmarks..." << std::endl;
run_derivation_benchmarks(suite);

std::cout << "[9/12] Running Integration benchmarks..." << std::endl;
run_integration_benchmarks(suite);

// etc...
```

---

## Test Data Requirements

### Shared Test Functions

Create `test_functions.h` with standard test functions:
```cpp
// Univariate functions
Real f_poly(Real x);       // x³ - 2x + 1
Real f_trig(Real x);       // sin(x) + cos(2x)
Real f_exp(Real x);        // exp(-x²)
Real f_runge(Real x);      // 1/(1+25x²)

// Multivariate functions
Real f_sphere(const Vector& x);  // Σxᵢ²
Real f_rosenbrock(const Vector& x); // (1-x₁)² + 100(x₂-x₁²)²

// ODE right-hand sides
void ode_harmonic(Real t, const Vector& y, Vector& dydt);
void ode_vanderpol(Real t, const Vector& y, Vector& dydt);
void ode_lorenz(Real t, const Vector& y, Vector& dydt);
```

---

## Validation Strategy

Each benchmark should verify correctness:
1. **Derivation:** Compare to analytical derivative (if known)
2. **Integration:** Compare to exact integral value
3. **ODE:** Compare to reference solution (RK45 with tight tolerance)
4. **Interpolation:** Check error at known points
5. **Root Finding:** Verify |f(x*)| < tolerance

**Failure Handling:**
- Record incorrect results as benchmark failure
- Add note explaining failure (e.g., "Converged to wrong root")
- Still report timing for debugging

---

## Performance Expectations

### Likely Winners by Category

**Derivation:**
- GSL (optimized central differences)
- MML (Richardson extrapolation?)

**Integration:**
- GSL (QAGS adaptive quadrature is gold standard)
- MML (Romberg should be competitive)

**ODE:**
- Boost (odeint is excellent, many algorithms)
- GSL (mature, reliable)
- MML (educational, likely slower)

**Interpolation:**
- GSL (well-optimized splines)
- MML (if using templates)

**Root Finding:**
- GSL (Brent's method, well-tuned)
- MML (Newton-Raphson should be fast)

---

## Documentation Requirements

After implementation, create:
1. `analysis/08_Derivation.md` - Derivation benchmarks
2. `analysis/09_Integration.md` - Integration benchmarks
3. `analysis/10_ODE_Solvers.md` - ODE solver benchmarks
4. `analysis/11_Interpolation.md` - Interpolation benchmarks
5. `analysis/12_RootFinding.md` - Root finding benchmarks
6. Update `analysis/01_Executive_Summary.md` with new categories

---

## Implementation Phases

### Phase 1: Framework Setup (Epic bd-ext-001)
- Update `benchmark_framework.h` with new categories
- Create test function library (`test_functions.h`)
- Add configuration constants

### Phase 2: Integration (Task bd-ext-002)
- Implement MML integration benchmarks
- Implement GSL integration benchmarks
- (Skip Boost or use external library)
- Create analysis document

### Phase 3: Derivation (Task bd-ext-003)
- Implement MML derivation benchmarks
- Implement GSL derivation benchmarks
- (Skip Boost numeric differentiation)
- Create analysis document

### Phase 4: ODE Solvers (Task bd-ext-004)
- Implement MML ODE benchmarks
- Implement GSL ODE benchmarks
- Implement Boost ODE benchmarks
- Create analysis document

### Phase 5: Interpolation (Task bd-ext-005)
- Implement MML interpolation benchmarks
- Implement GSL interpolation benchmarks
- (Check Boost availability)
- Create analysis document

### Phase 6: Root Finding (Task bd-ext-006)
- Implement MML root finding benchmarks
- Implement GSL root finding benchmarks
- (Check Boost availability)
- Create analysis document

### Phase 7: Documentation (Task bd-ext-007)
- Update README.md
- Update Executive Summary
- Create per-category analysis docs
- Update Selection Guide

---

## Risk Assessment

### Technical Risks
1. **Boost coverage incomplete** - May need to mark N/A for some benchmarks
2. **MML implementations incomplete** - Some demos are empty files
3. **Performance variation** - ODE/integration highly dependent on tolerance settings
4. **API differences** - Each library has different calling conventions

### Mitigation
- Define clear N/A handling (report "Not Implemented" in results)
- Implement missing MML demos first
- Use consistent tolerance settings across libraries
- Create adapter wrappers for uniform interface

---

## Success Criteria

✅ All 5 new categories benchmarked  
✅ At least 3 benchmarks per category  
✅ MML, GSL always benchmarked (Boost optional)  
✅ Results validated against known solutions  
✅ Analysis documents created (markdown)  
✅ Performance rankings clear  
✅ Recommendations per use case  

---

## Timeline Estimate

**Total:** ~12-16 hours of focused work

- Phase 1 (Framework): 2 hours
- Phase 2 (Integration): 2 hours
- Phase 3 (Derivation): 2 hours
- Phase 4 (ODE): 3 hours (most complex)
- Phase 5 (Interpolation): 2 hours
- Phase 6 (Root Finding): 2 hours
- Phase 7 (Documentation): 3 hours

**Dependencies:** Linear progression, each phase depends on previous

---

## Next Steps

1. Create Beads epic: `bd create "Numerical Analysis Extension" --type epic`
2. Create subtasks for each phase
3. Start with Phase 1 (framework setup)
4. Iterate through phases sequentially
5. Run benchmarks after each phase completion
6. Generate analysis documents

---

## Conclusion

This extension will add **25+ new benchmarks** across **5 categories**, focusing on **numerical analysis algorithms** where MML, GSL, and Boost excel. The existing framework architecture is robust and easily extensible. Main challenge is implementing missing MML demos and handling Boost's limited coverage in some areas.

**Key Insight:** This completes the "numerical methods" coverage, complementing existing linear algebra focus. Final benchmark suite will cover both **linear algebra** (18 benchmarks, 7 libs) and **numerical analysis** (25+ benchmarks, 3 libs).
