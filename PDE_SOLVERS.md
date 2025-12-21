# C++ PDE Solver Libraries Overview

A comprehensive guide to Partial Differential Equation solver libraries in C++, organized by complexity and use case.

---

## 🟢 Basic / Educational Level

Libraries suitable for learning PDE fundamentals and prototyping simple problems.

| Library | Description | Best For |
|---------|-------------|----------|
| **Eigen + Manual FDM** | Use Eigen for linear algebra, implement finite differences yourself | Learning FDM fundamentals |
| **ViennaCL** | Header-only, GPU-accelerated linear algebra | Simple PDEs with GPU acceleration |
| **Armadillo + Solvers** | MATLAB-like syntax for matrix assembly | Prototyping 1D/2D problems |

**Characteristics**:
- Manual mesh handling
- Explicit time-stepping schemes
- Structured grids only
- Good for understanding the underlying mathematics

---

## 🟡 Intermediate Level

Full-featured libraries with documentation, tutorials, and active communities.

| Library | Description | Methods | License | Website |
|---------|-------------|---------|---------|---------|
| **deal.II** | Comprehensive FEM library | FEM (hp-adaptive) | LGPL | [dealii.org](https://www.dealii.org/) |
| **MFEM** | Lightweight, high-order FEM | FEM, DG, AMR | BSD-3 | [mfem.org](https://mfem.org/) |
| **Dune** | Modular toolbox for PDEs | FEM, FV, DG | GPL | [dune-project.org](https://www.dune-project.org/) |
| **FEniCS/DOLFINx** | Python/C++ FEM with UFL | FEM (variational) | LGPL | [fenicsproject.org](https://fenicsproject.org/) |
| **libMesh** | Parallel adaptive FEM | FEM, AMR | LGPL | [libmesh.github.io](https://libmesh.github.io/) |
| **Nektar++** | High-order spectral/hp | Spectral elements | MIT | [nektar.info](https://www.nektar.info/) |

### Highlights

**deal.II**
- Most extensively documented FEM library
- 80+ tutorial programs covering various PDE types
- Very active community and mailing list
- Excellent for learning FEM implementation

**MFEM**
- Developed at Lawrence Livermore National Laboratory
- Excellent support for high-order methods
- GPU acceleration (CUDA, HIP, OpenMP)
- Clean, modern C++ API

**Dune** (Distributed and Unified Numerics Environment)
- Highly modular architecture
- Supports FEM, FV, and DG methods
- Strong in research applications
- Note: Source code available in `libs/DUNE/` in this repository

**FEniCS**
- Unique approach: write PDEs in mathematical notation (UFL)
- Automatic code generation
- Great for rapid prototyping
- Strong Python interface

**Nektar++**
- Spectral/hp element methods
- Excellent for high-accuracy solutions
- Good for wave propagation, CFD

---

## 🔴 Advanced / Professional / HPC Level

Industrial-strength libraries for large-scale simulations.

| Library | Description | Scale | Organization | Website |
|---------|-------------|-------|--------------|---------|
| **PETSc** | Parallel solvers & preconditioners | Exascale | Argonne | [petsc.org](https://petsc.org/) |
| **Trilinos** | Massive solver ecosystem | Exascale | Sandia | [trilinos.github.io](https://trilinos.github.io/) |
| **Hypre** | Multigrid preconditioners | HPC | LLNL | [GitHub](https://github.com/hypre-space/hypre) |
| **OpenFOAM** | CFD-focused, FVM | Industrial | ESI/OpenCFD | [openfoam.com](https://www.openfoam.com/) |
| **MOOSE** | Multiphysics framework | Nuclear/DOE | INL | [mooseframework.inl.gov](https://mooseframework.inl.gov/) |
| **Firedrake** | Code generation from UFL | Research | Imperial | [firedrakeproject.org](https://www.firedrakeproject.org/) |

### Highlights

**PETSc** (Portable, Extensible Toolkit for Scientific Computation)
- De facto standard for parallel linear/nonlinear solvers
- Extensive preconditioner library
- Used as backend by many other libraries
- Steep learning curve but extremely powerful

**Trilinos**
- Collection of 50+ packages
- Covers everything: linear algebra, meshing, optimization, UQ
- Heavily used in DOE applications
- Modular: use only what you need

**OpenFOAM**
- Industry standard for CFD
- Finite Volume Method
- Extensive turbulence models
- Large user community

**MOOSE** (Multiphysics Object-Oriented Simulation Environment)
- Built on libMesh and PETSc
- Designed for coupled multiphysics
- Strong in nuclear engineering applications
- Input file-driven simulations

---

## Comparison by PDE Type

| PDE Type | Recommended Libraries |
|----------|----------------------|
| **Heat/Diffusion** | deal.II, MFEM, Dune, FEniCS |
| **Wave Equations** | Nektar++, MFEM, deal.II |
| **Navier-Stokes/CFD** | OpenFOAM, Nektar++, deal.II |
| **Elasticity/Structural** | deal.II, FEniCS, MOOSE |
| **Electromagnetics** | MFEM, deal.II |
| **Multiphysics/Coupled** | MOOSE, Trilinos, FEniCS |
| **High-order/Spectral** | Nektar++, MFEM |
| **Porous Media** | DUNE, OpenFOAM |
| **Quantum/Schrödinger** | deal.II, custom |

---

## Comparison by Numerical Method

| Method | Libraries |
|--------|-----------|
| **Finite Difference (FDM)** | Manual (Eigen/Armadillo), PETSc |
| **Finite Element (FEM)** | deal.II, MFEM, FEniCS, libMesh, Dune |
| **Finite Volume (FVM)** | OpenFOAM, Dune, PETSc |
| **Discontinuous Galerkin (DG)** | MFEM, deal.II, Nektar++, Dune |
| **Spectral Elements** | Nektar++, MFEM |
| **Boundary Element (BEM)** | BEM++, Bempp |

---

## Windows Compatibility

| Library | Windows Support | Notes |
|---------|----------------|-------|
| **Eigen-based DIY** | ✅ Excellent | Header-only |
| **MFEM** | ✅ Good | CMake-based, vcpkg available |
| **deal.II** | ⚠️ Possible | Complex dependencies, Cygwin/WSL recommended |
| **Dune** | ⚠️ Limited | Linux-focused development |
| **FEniCS** | ❌ Docker/WSL | No native Windows |
| **PETSc** | ⚠️ Difficult | MSYS2/Cygwin required |
| **OpenFOAM** | ❌ WSL only | Linux-native |
| **Trilinos** | ⚠️ Complex | Many dependencies |
| **Nektar++** | ⚠️ Limited | CMake-based, some issues |

---

## Getting Started Recommendations

### For Learning
1. **Start with MFEM** - Clean API, excellent examples, reasonable Windows support
2. **Then deal.II** - Best documentation, huge tutorial gallery (80+ examples)

### For Research
- **FEniCS** if you prefer Python-like mathematical notation
- **deal.II** for traditional C++ FEM with extensive features

### For Production/Industry
- **OpenFOAM** for CFD (requires Linux/WSL)
- **MOOSE** for multiphysics applications

### For HPC
- **PETSc** as solver backend
- **Trilinos** for comprehensive ecosystem

---

## Key Concepts

### Mesh Types
- **Structured**: Regular grids (FDM-friendly)
- **Unstructured**: Triangles/tetrahedra (FEM-friendly)
- **Adaptive (AMR)**: Refine where needed

### Discretization Methods
- **FDM**: Simple, fast, structured grids
- **FEM**: Flexible geometry, weak formulation
- **FVM**: Conservative, good for fluids
- **DG**: High-order, discontinuous solutions
- **Spectral**: Very high accuracy, smooth solutions

### Solver Types
- **Direct**: LU, Cholesky (small-medium problems)
- **Iterative**: CG, GMRES, BiCGSTAB (large problems)
- **Multigrid**: Optimal complexity for elliptic PDEs
- **Domain Decomposition**: Parallel scalability

---

## Resources

### Books
- "Numerical Solution of PDEs by the Finite Element Method" - Claes Johnson
- "The Finite Element Method" - Zienkiewicz & Taylor
- "Finite Difference Methods for ODEs and PDEs" - LeVeque

### Online Courses
- MIT OCW 18.085/18.086 (Computational Science)
- deal.II Video Lectures (YouTube)
- FEniCS Tutorial

### Communities
- [Computational Science Stack Exchange](https://scicomp.stackexchange.com/)
- Library-specific mailing lists and forums
- GitHub discussions for each project

---

## Status in This Repository

| Library | Status |
|---------|--------|
| **Dune** | ✅ Source in `libs/DUNE/` (not integrated - Linux-focused) |
| **Others** | Not included - see individual project websites |

---

*Last updated: December 2025*
