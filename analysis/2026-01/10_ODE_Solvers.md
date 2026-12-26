# ODE Solver Performance Analysis

**Category**: Ordinary Differential Equation Integration  
**Libraries Tested**: MML, GSL, Boost.odeint  
**Date**: 2025-01-21

## Overview

ODE (Ordinary Differential Equation) solvers are fundamental tools for simulating dynamic systems in physics, engineering, biology, and many other fields. This benchmark compares the performance of three C++ libraries implementing the classical 4th-order Runge-Kutta (RK4) method for fixed-step integration.

## Test Configuration

| Parameter | Value |
|-----------|-------|
| Time span | t ∈ [0, 10] |
| Step count | 1000 |
| Step size | 0.01 |
| Iterations | 100 solves per test |
| Warmup runs | 3 |
| Timed runs | 5 |

## Test Problems

| Test | System | Dimension | Initial Conditions | Description |
|------|--------|-----------|-------------------|-------------|
| HarmonicOsc | x'' + 0.15x' + x = 0 | 2D | [1, 0] | Damped oscillator |
| VanDerPol | x'' - μ(1-x²)x' + x = 0 | 2D | [2, 0] | Nonlinear oscillator (μ=1) |
| Lorenz | Lorenz attractor | 3D | [1, 1, 1] | Chaotic system (σ=10, ρ=28, β=8/3) |
| SIR | Epidemic model | 3D | [0.99, 0.01, 0] | Population dynamics (β=0.3, γ=0.1) |
| Pendulum | θ'' + (g/L)sin(θ) = 0 | 2D | [3, 0] | Large-angle pendulum |

## Results

### Performance Summary

| Library | HarmonicOsc | VanDerPol | Lorenz | SIR | Pendulum |
|---------|-------------|-----------|--------|-----|----------|
| **Boost** | **2.97 ms** | **3.14 ms** | **3.28 ms** | **3.19 ms** | **5.15 ms** |
| MML | 11.05 ms | 10.97 ms | 11.54 ms | 11.14 ms | 13.10 ms |
| GSL | 12.11 ms | 13.48 ms | 14.40 ms | 14.28 ms | 20.83 ms |

### Speedup Ratios (vs slowest)

| Test | Boost | MML | GSL |
|------|-------|-----|-----|
| HarmonicOsc | **4.08x** | 1.10x | 1.00x |
| VanDerPol | **4.29x** | 1.23x | 1.00x |
| Lorenz | **4.39x** | 1.25x | 1.00x |
| SIR | **4.48x** | 1.28x | 1.00x |
| Pendulum | **4.05x** | 1.59x | 1.00x |

### Relative Performance (Boost = 1.0)

| Test | Boost | MML | GSL |
|------|-------|-----|-----|
| HarmonicOsc | 1.00x | 3.72x | 4.08x |
| VanDerPol | 1.00x | 3.49x | 4.29x |
| Lorenz | 1.00x | 3.52x | 4.39x |
| SIR | 1.00x | 3.49x | 4.48x |
| Pendulum | 1.00x | 2.54x | 4.05x |

## Analysis

### Winner: Boost.odeint (5/5 tests)

Boost.odeint dominates all five ODE benchmarks with remarkable consistency:
- **3.5-4.5x faster than GSL**
- **2.5-3.7x faster than MML**

### Performance Characteristics

#### Boost.odeint
- **Fastest across all tests** with significant margins
- Uses header-only implementation with aggressive inlining
- Expression templates eliminate temporary allocations
- Compile-time polymorphism avoids virtual function overhead
- Modern C++ (lambdas, type traits) enables optimal code generation
- `integrate_const()` with `runge_kutta4<state_type>` highly optimized

#### MML (My Math Library)
- **Second place** in all tests, ~10% faster than GSL
- Clean OOP design with function pointer-based callbacks
- Uses `ODESystemFixedStepSolver` with `RungeKutta4_StepCalculator`
- Stores full solution trajectory (`ODESystemSolution`)
- Memory allocation for solution storage adds overhead

#### GSL (GNU Scientific Library)
- **Third place** consistently across all tests
- C library with function pointer callbacks via `gsl_odeiv2_driver`
- Driver allocation/deallocation per solve adds overhead
- `gsl_odeiv2_step_rk4` implementation includes adaptive step logic
- General-purpose design trades performance for flexibility

### Performance Insights

1. **Template Metaprogramming Advantage**: Boost's compile-time approach generates specialized code for each ODE system, eliminating virtual function overhead and enabling aggressive inlining.

2. **Memory Allocation**: MML and GSL allocate solution storage and driver structures per solve, while Boost works with user-provided state vectors directly.

3. **System Complexity Impact**: The Pendulum test shows the largest performance gap due to `sin()` calls - Boost's tighter loops minimize function call overhead.

4. **3D vs 2D Systems**: The 3D systems (Lorenz, SIR) show similar performance to 2D systems, indicating overhead is dominated by solver machinery rather than RHS evaluation.

## Algorithm Details

All three libraries implement the classical RK4 method:

```
k₁ = h·f(tₙ, yₙ)
k₂ = h·f(tₙ + h/2, yₙ + k₁/2)
k₃ = h·f(tₙ + h/2, yₙ + k₂/2)
k₄ = h·f(tₙ + h, yₙ + k₃)
yₙ₊₁ = yₙ + (k₁ + 2k₂ + 2k₃ + k₄)/6
```

The algorithmic complexity is identical; performance differences arise from:
- **Inlining**: Boost inlines everything; MML/GSL use function pointers
- **Allocation**: Boost uses stack; MML stores trajectory; GSL uses heap drivers
- **Abstraction cost**: Virtual functions (MML) vs function pointers (GSL) vs templates (Boost)

## Recommendations

### For High-Performance ODE Integration
**Use Boost.odeint** - the clear performance winner by a factor of 3-4x.

### For Educational or Prototype Code
**MML** offers a clean, readable OOP interface with reasonable performance. The function pointer approach is familiar to C programmers transitioning to C++.

### For C Codebases or Mixed Language Projects
**GSL** provides a stable, well-documented C interface. Performance is acceptable for most applications.

### Optimization Opportunities

1. **MML**: Consider adding a lightweight integration mode that doesn't store the full trajectory.
2. **GSL**: Reuse driver allocations across multiple solves for the same system.
3. **All**: For long integrations, adaptive step methods (RK45, RK8pd) may be faster while maintaining accuracy.

## Future Work

- Benchmark adaptive step methods (Runge-Kutta-Fehlberg, Dormand-Prince)
- Test stiff ODE solvers (implicit Runge-Kutta, BDF methods)
- Compare parallel ODE integration (ensemble simulations)
- Evaluate accuracy vs performance tradeoffs

## Conclusion

**Boost.odeint is the undisputed champion** for ODE solving performance in C++. Its template-based design eliminates virtually all runtime overhead, achieving 3-4x speedups over traditional function pointer approaches. For performance-critical simulations, Boost.odeint is the clear choice.

MML provides a good middle ground with clean C++ OOP design, while GSL remains valuable for C interoperability and well-documented scientific computing interfaces.
