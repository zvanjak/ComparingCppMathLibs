///////////////////////////////////////////////////////////////////////////////////////////
// PDE.h - Main Header for PDE Solver Module
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary
//
// Provides a single include for all PDE solver functionality:
//   - Sparse matrix formats (COO, CSR, CSC)
//   - Iterative linear solvers (CG, BiCGSTAB, GMRES)
//   - Preconditioners (Jacobi, SSOR, ILU)
//   - Grid infrastructure (1D, 2D, 3D grids, boundary conditions)
//   - Elliptic PDE solvers (Poisson, Laplace)
//   - Parabolic PDE solvers (Heat/Diffusion equation)
//   - Hyperbolic PDE solvers (Wave, Advection equations)
//
// Usage:
//   #include "mml/pde/PDE.h"
//   using namespace MML::PDE;
//
// For selective includes, use individual headers:
//   #include "mml/pde/sparse/SparseMatrix.h"
//   #include "mml/pde/solvers/ConjugateGradient.h"
//   #include "mml/pde/elliptic/PoissonSolver.h"
//   etc.
//
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_H
#define MML_PDE_H

// ============================================================================
// Sparse Matrix Infrastructure
// ============================================================================
// Efficient storage formats for large sparse matrices arising from PDE discretization

#include "sparse/SparseMatrix.h"      // Base class and utilities
#include "sparse/SparseMatrixCOO.h"   // Coordinate format (construction)
#include "sparse/SparseMatrixCSR.h"   // Compressed Sparse Row (SpMV)
#include "sparse/SparseMatrixCSC.h"   // Compressed Sparse Column (direct solvers)

// ============================================================================
// Iterative Linear Solvers
// ============================================================================
// Krylov subspace methods for solving Ax = b

#include "solvers/IterativeSolverBase.h"  // Base class and result types
#include "solvers/ConjugateGradient.h"    // CG for SPD matrices
#include "solvers/BiCGSTAB.h"             // BiCGSTAB for non-symmetric
#include "solvers/GMRES.h"                // GMRES for general matrices
#include "solvers/Preconditioners.h"      // Jacobi, SSOR, ILU preconditioners
#include "solvers/IterativeSolvers.h"     // Convenience header

// ============================================================================
// Grid Infrastructure
// ============================================================================
// Structured grids, boundary conditions, and grid functions

#include "grid/Grid.h"                // Grid base concepts
#include "grid/Grid1D.h"              // 1D uniform grid
#include "grid/Grid2D.h"              // 2D uniform grid
#include "grid/Grid3D.h"              // 3D uniform grid
#include "grid/GridFunction.h"        // Functions defined on grids
#include "grid/BoundaryConditions.h"  // Dirichlet, Neumann, Periodic BCs
#include "grid/Stencils.h"            // Finite difference stencils

// ============================================================================
// Elliptic PDE Solvers
// ============================================================================
// Steady-state boundary value problems: -∇²u = f

#include "elliptic/PoissonSolver.h"   // Poisson equation solver (1D, 2D, 3D)

// ============================================================================
// Parabolic PDE Solvers
// ============================================================================
// Time-dependent diffusion: ∂u/∂t = α∇²u

#include "parabolic/HeatSolver.h"     // Heat/diffusion equation (1D, 2D, 3D)

// ============================================================================
// Hyperbolic PDE Solvers
// ============================================================================
// Wave propagation and transport: ∂²u/∂t² = c²∇²u, ∂u/∂t + c·∇u = 0

#include "hyperbolic/WaveSolver.h"      // Wave equation (1D, 2D)
#include "hyperbolic/AdvectionSolver.h" // Advection equation (1D, 2D)

// ============================================================================
// Testing and Validation
// ============================================================================
// Manufactured solutions and benchmark problems for solver validation

#include "testbeds/ManufacturedSolutions.h"  // Analytical solutions for testing
#include "testbeds/BenchmarkProblems.h"      // Standard benchmark problems

// ============================================================================
// Namespace Convenience
// ============================================================================

namespace MML {
namespace PDE {

/**
 * @brief PDE Module version information
 */
struct PDEVersion {
    static constexpr int major = 1;
    static constexpr int minor = 0;
    static constexpr int patch = 0;
    static constexpr const char* string = "1.0.0";
};

/**
 * @brief Print PDE module capabilities
 */
inline void printCapabilities() {
    std::cout << "MML PDE Solver Module v" << PDEVersion::string << "\n";
    std::cout << "========================================\n";
    std::cout << "\nSparse Matrices:\n";
    std::cout << "  - COO (Coordinate format)\n";
    std::cout << "  - CSR (Compressed Sparse Row)\n";
    std::cout << "  - CSC (Compressed Sparse Column)\n";
    std::cout << "\nIterative Solvers:\n";
    std::cout << "  - Conjugate Gradient (SPD matrices)\n";
    std::cout << "  - BiCGSTAB (non-symmetric matrices)\n";
    std::cout << "  - GMRES (general matrices)\n";
    std::cout << "\nPreconditioners:\n";
    std::cout << "  - Jacobi (diagonal scaling)\n";
    std::cout << "  - SSOR (symmetric SOR)\n";
    std::cout << "  - ILU(0) (incomplete LU)\n";
    std::cout << "\nGrid Infrastructure:\n";
    std::cout << "  - 1D, 2D, 3D uniform grids\n";
    std::cout << "  - Dirichlet, Neumann, Periodic BCs\n";
    std::cout << "  - Grid functions and stencils\n";
    std::cout << "\nPDE Solvers:\n";
    std::cout << "  - Elliptic: Poisson (1D, 2D, 3D)\n";
    std::cout << "  - Parabolic: Heat/Diffusion (1D, 2D, 3D)\n";
    std::cout << "  - Hyperbolic: Wave (1D, 2D), Advection (1D, 2D)\n";
}

} // namespace PDE
} // namespace MML

#endif // MML_PDE_H
