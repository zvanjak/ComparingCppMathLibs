
---

# Overview of C++ Mathematical & Numerical Libraries

This document provides a structured overview of major C++ libraries used for mathematical computation, numerical analysis, optimization, symbolic math, HPC, and scientific computing.

It complements an existing stack consisting of:

- Eigen  
- GSL  
- Boost  
- Blaze  
- Armadillo  
- Intel MKL  
- MinimalMathLibrary (custom)

The goal is to highlight additional libraries worth knowing about, grouped by domain.

---

## 1. Heavy-Duty Linear Algebra & HPC Frameworks

### OpenBLAS
- Open-source BLAS/LAPACK implementation.
- Strong CPU optimizations, good alternative to MKL.

### BLIS
- Modern BLAS framework from the FLAME project.
- Clean architecture, useful for understanding BLAS kernel design.
- **Status**: Source code (v2.0) available in `libs/blis/`, but requires Unix build tools (bash/make) - no native Windows/MSVC support.

### cuBLAS / cuSOLVER (NVIDIA)
- GPU-accelerated BLAS and solvers.
- Essential for CPU vs GPU performance comparisons.

### MAGMA
- Hybrid CPU/GPU linear algebra.
- Bridges LAPACK with CUDA.

### oneMKL (SYCL/DPC++)
- Intel’s cross-platform MKL successor.
- Supports heterogeneous hardware (CPU, GPU, FPGA).

---

## 2. Symbolic Mathematics

### SymEngine
- Fast C++ symbolic math library.
- Supports symbolic differentiation, simplification, polynomial algebra.

### GiNaC
- Mature symbolic algebra system.
- CAS-style operations.

### Piranha
- Polynomial and series algebra.
- Good for high-order expansions.

---

## 3. Optimization & Nonlinear Solvers

### Ceres Solver (Google)
- Nonlinear least squares, bundle adjustment.
- Widely used in robotics and computer vision.

### NLopt
- Large collection of global and local optimization algorithms.
- Includes derivative-free methods.

### Ipopt
- Large-scale nonlinear optimization with constraints.
- Excellent for engineering and scientific problems.

### dlib Optimization
- Clean API, powerful solvers.
- Good for practical optimization tasks.

---

## 4. Probability, Statistics & Randomness

### Boost.Random / Boost.Math
- High-quality RNGs, distributions, special functions.

### Random123
- Counter-based RNGs (Philox, Threefry).
- Ideal for parallel simulations.

### Stan Math Library
- Automatic differentiation + probability distributions.
- Foundation of the Stan probabilistic programming language.

---

## 5. Automatic Differentiation (AD)

### autodiff (C++17)
- Header-only, clean API.
- Forward, reverse, and higher-order derivatives.

### CppAD
- Mature AD library.
- Used in control systems and optimization.

### Adept
- Lightweight reverse-mode AD.
- Fast Jacobian/gradient computation.

---

## 6. Parallel & Distributed Math Frameworks

### Kokkos
- Performance portability layer for HPC.
- Single codebase for CPU, CUDA, HIP, SYCL.

### RAJA
- Similar to Kokkos; used at LLNL.

### HPX
- Asynchronous C++ runtime.
- Enables parallel numerical algorithms.

### MPI Libraries (OpenMPI, MPICH)
- For distributed linear algebra and large-scale simulations.

---

## 7. Special-Purpose Numerical Libraries

### FFTW
- The gold standard for FFTs.
- Essential for spectral methods.

### Sparse Libraries
- SuiteSparse (CHOLMOD, UMFPACK)  
- Intel MKL Sparse  
- PETSc (large-scale PDE solvers)

### CGAL
- Computational geometry (meshes, triangulations, convex hulls).

### VTK-m
- Parallel math for visualization pipelines.

---

## 8. Machine Learning & Tensor Libraries

### xtensor
- NumPy-like multidimensional arrays.
- Supports broadcasting and expression templates.

### ArrayFire
- GPU/CPU accelerated array library.
- Clean and expressive API.

### LibTorch (PyTorch C++ API) / TensorFlow C++
- Heavyweight, but useful for autodiff + tensor math.

---

## 9. Arbitrary Precision & Big Number Math

### GMP
- Arbitrary precision integers and rationals.

### MPFR
- Arbitrary precision floating-point.

### Arb
- Arbitrary precision ball arithmetic (intervals with guaranteed error bounds).
- Excellent for rigorous numerical analysis.

---

## 10. Domain-Specific Numerical Libraries

### OpenCV
- Includes matrix ops, SVD, eigenvalues, optimization, convolutions.
- Good for demonstrating math applied to images.

### QuantLib
- Financial mathematics (Monte Carlo, PDE solvers, optimization).
- Real-world domain application.

---

# Recommended Additions for a Demo App

## Essential
- FFTW  
- Ceres Solver  
- SymEngine  
- xtensor  
- autodiff or CppAD  

## Valuable Extras
- OpenBLAS  
- ArrayFire  
- GMP / MPFR  
- SuiteSparse  

This combination covers:
- Dense and sparse linear algebra  
- FFTs  
- Optimization  
- Symbolic math  
- Automatic differentiation  
- GPU acceleration  
- Arbitrary precision  

---

If you'd like, I can also prepare a minimal version, a comparison table, or a version formatted specifically for GitHub README style.
