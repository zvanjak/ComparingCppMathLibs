# Why MML's integration and ODE solvers are slow

**Date:** 2026-12-26
**MML:** 2.1 pre-release (`e9a6f46bb`). The files involved are the same in current master (`47d7a9ac4`).
**Patch:** [patches/mml-integration-ode-speed.patch](patches/mml-integration-ode-speed.patch), tried on a scratch copy only. MML itself is unchanged.

**Update, same day:** the fixes are on branch `claude/integration-ode-speed` of MinimalMathLibrary, extended to all
fixed-step methods. MML's full test suite passes there. The branch replaces the patch file, which is kept as
the record of this experiment.

## Result

Medians of three runs of this project's benchmark, in milliseconds:

| Test | MML now | MML patched | Gain | Boost | GSL |
|---|---:|---:|---:|---:|---:|
| ODE HarmonicOsc | 28.2 | 2.85 | 9.9x | 2.93 | 12.6 |
| ODE VanDerPol | 28.3 | 2.96 | 9.6x | 3.08 | 14.1 |
| ODE Lorenz | 28.6 | 3.15 | 9.1x | 3.26 | 13.4 |
| ODE SIR | 28.7 | 3.00 | 9.6x | 3.18 | 13.6 |
| ODE Pendulum | 31.5 | 4.90 | 6.4x | 5.02 | 22.7 |
| Integration SimplePoly | 0.56 | 0.22 | 2.5x | 0.021 | 0.037 |
| Integration TrigFunc | 0.60 | 0.25 | 2.4x | 0.071 | 0.12 |
| Integration Gaussian | 4.16 | 1.58 | 2.6x | 0.20 | 0.31 |
| Integration Oscillatory | 26.7 | 9.88 | 2.7x | 4.36 | 3.56 |
| Integration Singular | 1.79 | 0.91 | 2.0x | 0.18 | 0.98 |

These runs were faster overall than the ones in [Speed_Comparison.md](Speed_Comparison.md), so compare only within this table.

## ODE solvers: memory allocation on every step

`RungeKutta4_StepCalculator::calcStep` creates three `Vector<Real>` objects per step. A 1000-step solution
makes 3007 heap allocations, and they take about 90% of the time. Storing the whole trajectory, which
Boost's test does not do, costs nothing measurable.

**Fix:** the solver keeps the work vectors and passes them to each step. Allocations drop from 3007 to 10,
the results are bit-identical, and MML ends up level with Boost and within 14% of a hand-written loop.

The patch covers RK4 only; the branch covers all of them. In unmodified MML the other step calculators used with the fixed-step solver (Euler-Cromer,
Verlet, midpoint, Cash-Karp, Dormand-Prince 5 and 8) allocate the same way. The adaptive steppers in
`ODESteppers.h` already keep their work vectors.

## Integration: too much work around each function value

One integral of the simple polynomial takes 559 ns, of which its 15 function evaluations take 17 ns.

| Cause | Where | Fix |
|---|---|---|
| Every product goes through `frexp` and `ldexp` to avoid overflow. This is the largest cost. | `IntegrationDetail::Product` | Multiply normally and use the scaled path only when a partial product leaves the normal range. Bit-identical. |
| Each point is scaled by the interval width separately, about 36 products per rule | `IntegrateGK15Impl` | Sum first, scale once, as QUADPACK does, with the old path as fallback |
| `std::isfinite` is a library call in this compiler | `RequireFinite` | Compare with the largest finite value |
| Queue entries carry a full result with two strings, and the queue is copied before acceptance | `RefineCells` | Keep only value and error, and accept directly when nothing was subdivided |
| Each refinement level builds an error message that is thrown away | `RefinementResult`, used by trapezoid, Simpson, Romberg and open Romberg | Build it only when it is kept |

The Gauss-Kronrod rule itself drops from 423 to 53 ns. About 165 ns of queue and result handling per integral
remains, which is why the cheapest integrals are still 10 times slower than Boost. Accepting the
first estimate before setting up the queue would be the next step; it has not been tried.

## Checks

- The benchmark's answers are correct with the patch, and MML's other benchmark rows do not change beyond noise.
- ODE and singular integral results are bit-identical. The Gauss-Kronrod results differ at most in the last digits.
- 13 hard integrands were compared before and after, including overflow, underflow, NaN and very wide ranges. All succeed or fail as before.
- MML's own test suite was run on the branch, not on this patch.
- Only the 15-point rule is rewritten. The 21 and 31-point rules gain from the cheaper products only.
