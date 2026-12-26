# Feature Coverage: MML, Boost and GSL

**Date:** 2026-12-26
**Versions:** MML 2.1 pre-release, Boost 1.93, GSL 2.9
**Source:** each library's public headers, not its documentation or older tables

MML is a general numerical library, so it is compared with the two others of that kind. Eigen,
Armadillo, Blaze and MKL cover linear algebra only and are left to the speed comparison.

"Boost" means everything in Boost that does numerics: Math, uBLAS, Odeint, Random, Geometry,
Polygon, QVM, Interval and Multiprecision. "MML" means the core library; features that live in the
separate MML-Packages are named in the text.

✅ covered · 🟡 partly covered · ❌ missing

## Summary

| Area | Features | MML | Boost | GSL |
|---|---:|---:|---:|---:|
| Linear algebra | 13 | 12 | 2 + 2 partly | 9 + 2 partly |
| Calculus | 12 | 11 | 3 + 5 partly | 6 + 1 partly |
| Differential equations | 10 | 10 | 6 | 3 + 1 partly |
| Roots, optimisation and fitting | 9 | 6 + 1 partly | 6 + 1 partly | 7 + 1 partly |
| Interpolation and approximation | 9 | 7 | 4 + 4 partly | 8 |
| Special functions, statistics and random numbers | 9 | 5 + 1 partly | 8 | 8 + 1 partly |
| Geometry | 8 | 7 + 1 partly | 3 + 5 partly | 0 |
| Number types and tooling | 3 | 1 + 1 partly | 2 | 0 + 1 partly |
| **Total** | **73** | **59 + 4 partly** | **34 + 17 partly** | **41 + 7 partly** |

The rows were chosen for this comparison, and areas where MML is strong, such as geometry and vector
calculus, are split finely. That favours MML in the totals, so read them as a map, not a score. The
table also says nothing about accuracy, maturity or speed.

- **MML is the broadest of the three where numerics meets geometry and physics.** Vector calculus in
  curvilinear coordinates, metric tensors, line and surface integrals, DAEs,
  boundary value problems, event detection and dynamical systems analysis exist only in MML.
- **GSL is the deepest in classical numerics and data analysis:** nonlinear and robust fitting,
  special functions, specialised quadrature, multistep stiff ODE solvers, wavelets, running statistics.
- **Boost is the strongest on precision and generality:** any number type including arbitrary
  precision, the most distributions, high-quality 1D quadrature, global optimisers. Its dense linear
  algebra stops at LU.

## Linear algebra

| Feature | MML | Boost | GSL |
|---|---|---|---|
| LU, solve, inverse, determinant | ✅ | ✅ uBLAS | ✅ |
| Cholesky | ✅ | ❌ | ✅ also modified, pivoted, LDLT |
| QR and least squares | ✅ | ❌ | ✅ also pivoted, LQ, COD, updates |
| SVD | ✅ real and complex | ❌ | ✅ real |
| Symmetric and Hermitian eigenproblems | ✅ | ❌ | ✅ |
| General real eigenproblem | ✅ | ❌ | ✅ |
| General complex eigenproblem | ✅ | ❌ | ❌ |
| Generalised eigenproblem (A x = λ B x) | ❌ | ❌ | ✅ |
| Banded and tridiagonal systems | ✅ | 🟡 storage only | ✅ |
| Sparse storage | ✅ COO, CSR, CSC | ✅ | ✅ COO, CSC, CSR |
| Sparse iterative solvers | ✅ CG, BiCGSTAB, GMRES, 4 preconditioners | ❌ | 🟡 GMRES |
| Matrix analysis (rank, null space, definiteness, conditioning) | ✅ | ❌ | 🟡 rank, condition number |
| Tensors | ✅ rank 2 to 5, with index variance | 🟡 uBLAS multi-arrays | ❌ |

## Calculus

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Numerical derivatives | ✅ orders 2 to 8, up to third derivative | 🟡 first derivative | ✅ up to tenth derivative, step search |
| Gradient, Jacobian, Hessian | ✅ | 🟡 gradient and Hessian, by automatic differentiation | 🟡 gradient and Jacobian |
| Automatic differentiation | ✅ forward and reverse | ✅ forward and reverse | ❌ |
| Adaptive 1D quadrature | ✅ Gauss-Kronrod, Romberg | ✅ Gauss-Kronrod, tanh-sinh | ✅ QAG family, CQUAD, Romberg |
| Infinite ranges and endpoint singularities | ✅ | ✅ | ✅ |
| Gaussian rules (Legendre, Hermite, Laguerre, ...) | ✅ | 🟡 Legendre, Hermite | ✅ |
| Fourier-type and principal value integrals | ❌ | 🟡 Fourier (Ooura) | ✅ QAWO, QAWF, QAWC |
| Deterministic 2D and 3D integration | ✅ also adaptive | ❌ | ❌ |
| Monte Carlo integration | ✅ plain, stratified | 🟡 plain | ✅ plain, MISER, VEGAS |
| Line and surface integrals | ✅ | ❌ | ❌ |
| Gradient, divergence, curl, Laplacian in Cartesian, spherical, cylindrical coordinates | ✅ | ❌ | ❌ |
| Complex analysis (contour integrals, residues, winding numbers) | ✅ | ❌ | ❌ |

## Differential equations

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Fixed-step and adaptive Runge-Kutta | ✅ up to order 8 | ✅ up to order 8 | ✅ up to order 8 |
| Bulirsch-Stoer | ✅ | ✅ | 🟡 implicit variant |
| Multistep methods | ✅ BDF2 | ✅ Adams | ✅ Adams, BDF |
| Stiff solvers | ✅ backward Euler, BDF2, Rosenbrock | ✅ Rosenbrock, implicit Euler | ✅ implicit RK, BDF, Bader-Deuflhard |
| Symplectic methods | ✅ Verlet, leapfrog | ✅ also higher order | ❌ |
| Dense output | ✅ | ✅ | ❌ |
| Event detection | ✅ | ❌ | ❌ |
| Boundary value problems | ✅ shooting | ❌ | ❌ |
| Differential-algebraic equations | ✅ BDF, Radau IIA, RODAS | ❌ | ❌ |
| Dynamical systems (Lyapunov exponents, bifurcations, Poincaré sections) | ✅ | ❌ | ❌ |

## Roots, optimisation and fitting

| Feature | MML | Boost | GSL |
|---|---|---|---|
| 1D root finding | ✅ | ✅ also TOMS 748, Halley | ✅ |
| Polynomial roots | ✅ | ✅ | ✅ |
| Nonlinear systems | 🟡 Newton | ❌ | ✅ Newton, hybrid, Broyden |
| 1D minimisation | ✅ | ✅ | ✅ |
| Local multidimensional minimisation | ✅ Nelder-Mead, Powell, CG, BFGS, L-BFGS | ✅ L-BFGS, gradient descent | ✅ Nelder-Mead, CG, BFGS |
| Constrained minimisation | ✅ bounds, augmented Lagrangian | ✅ bounds, balls, simplex | ❌ |
| Global optimisation | ❌ | ✅ differential evolution, CMA-ES, jSO | 🟡 simulated annealing |
| Linear least-squares fitting | ✅ also ridge, Tikhonov | 🟡 straight line | ✅ also ridge, robust |
| Nonlinear least-squares fitting | ❌ | ❌ | ✅ Levenberg-Marquardt, dogleg |

## Interpolation and approximation

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Linear and polynomial | ✅ | ❌ | ✅ |
| Cubic spline | ✅ | 🟡 equal spacing only | ✅ |
| Akima, monotone cubic | ✅ | ✅ | ✅ |
| Barycentric rational | ✅ | ✅ | ❌ |
| 2D interpolation | ✅ bilinear, bicubic | 🟡 bilinear | ✅ bilinear, bicubic |
| B-spline bases and smoothing | ❌ | 🟡 cardinal | ✅ |
| Chebyshev approximation | ✅ | ✅ | ✅ |
| FFT | ✅ any length, real, DCT, DST, windows | ✅ any length, real | ✅ any length, real |
| Wavelets | ❌ | 🟡 Daubechies functions | ✅ 1D and 2D transforms |

## Special functions, statistics and random numbers

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Common special functions (gamma, beta, Bessel, elliptic, Airy, ...) | ✅ | ✅ | ✅ |
| Hypergeometric functions | ❌ | ✅ | ✅ |
| Physics functions (Coulomb, Fermi-Dirac, 3j/6j, Mathieu) | ❌ | ❌ | ✅ |
| Descriptive statistics, correlation | ✅ | ✅ | ✅ also running and moving-window |
| Probability distributions | ✅ 20 | ✅ over 35 | ✅ over 30 |
| Hypothesis tests | ❌ in MML-Packages | ✅ | 🟡 t statistic |
| Histograms | ✅ | ✅ | ✅ 1D and 2D |
| Random generators | 🟡 one engine | ✅ many | ✅ many |
| Quasi-random sequences | ✅ Halton, Sobol | ✅ Sobol, Faure, Niederreiter | ✅ Halton, Sobol, Niederreiter |

## Geometry

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Points, lines, planes, bodies in 2D and 3D | ✅ | 🟡 2D and basic 3D | ❌ |
| Convex hull | ✅ 2D and 3D | 🟡 2D | ❌ |
| Delaunay and Voronoi | ✅ | 🟡 Voronoi | ❌ |
| Spatial index | ✅ k-d tree | ✅ R-tree | ❌ |
| Boolean operations on polygons | 🟡 approximate | ✅ | ❌ |
| Quaternions and rotations | ✅ | ✅ | ❌ |
| Parametric curves and surfaces, curvature | ✅ | 🟡 interpolating curves (Catmull-Rom, Bézier) | ❌ |
| Coordinate transformations and metric tensors | ✅ | 🟡 map projections | ❌ |

## Number types and tooling

| Feature | MML | Boost | GSL |
|---|---|---|---|
| Choice of precision | 🟡 float, double or long double per build | ✅ any type, arbitrary precision | 🟡 double, some long double and float |
| Interval arithmetic | ❌ | ✅ | ❌ |
| Visualisation and data loading | ✅ plots open in separate viewer programs | ❌ | ❌ |
| Language | C++20, header-only | C++, mostly header-only | C, compiled |
| Licence | MIT | Boost | GPL |

## What MML would need to close the gaps

These are the rows both or either of the others cover and MML does not:

1. **Nonlinear least squares** (GSL). The largest practical gap; MML has the linear algebra it needs.
2. **Global optimisation** (Boost, partly GSL).
3. **Hypothesis tests** in the core, or a pointer to MML-Packages. The result type for them already exists in the core.
4. **Generalised eigenproblems** (GSL).
5. **Hypergeometric and physics special functions** (GSL, partly Boost).
6. **B-splines, wavelets, Fourier-type integrals** (GSL).
