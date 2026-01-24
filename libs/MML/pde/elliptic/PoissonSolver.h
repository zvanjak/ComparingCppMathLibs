///////////////////////////////////////////////////////////////////////////////////////////
// PoissonSolver.h - Finite Difference Solver for Poisson and Laplace Equations
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary - PDE Solver Module
//
// Solves elliptic PDEs of the form:
//   ∇²u = f(x)     in Ω       (Poisson equation)
//   ∇²u = 0        in Ω       (Laplace equation)
//
// with Dirichlet, Neumann, or Robin boundary conditions.
//
// Features:
// - 1D, 2D, and 3D Poisson solvers
// - Standard 5-point (2D) and 7-point (3D) stencils
// - Integration with iterative solvers (CG, BiCGSTAB, GMRES)
// - Manufactured solution validation
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_POISSON_SOLVER_H
#define MML_PDE_POISSON_SOLVER_H

#include <functional>
#include <cmath>
#include <iostream>

#include "../sparse/SparseMatrixCOO.h"
#include "../sparse/SparseMatrixCSR.h"
#include "../solvers/IterativeSolvers.h"
#include "../grid/Grid.h"
#include "../grid/Grid1D.h"
#include "../grid/Grid2D.h"
#include "../grid/Grid3D.h"
#include "../grid/GridFunction.h"
#include "../grid/BoundaryConditions.h"

namespace MML::PDE
{
    using Sparse::SparseMatrixCOO;
    using Sparse::SparseMatrixCSR;

    ///////////////////////////////////////////////////////////////////////
    ///                      1D Poisson Solver                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 1D Poisson equation: -u'' = f(x)
     * 
     * Uses second-order central differences:
     *   -u''(x_i) ≈ (-u_{i-1} + 2u_i - u_{i+1}) / h²
     * 
     * The negative sign convention gives a positive-definite matrix.
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class PoissonSolver1D {
    private:
        Grid1D<T> grid_;
        BoundaryConditions1D<T> bc_;
        std::function<T(T)> source_;
        
    public:
        /**
         * @brief Construct solver for given grid and boundary conditions
         */
        PoissonSolver1D(const Grid1D<T>& grid, const BoundaryConditions1D<T>& bc)
            : grid_(grid), bc_(bc), source_([](T) { return T(0); }) {}
        
        /**
         * @brief Set the source term f(x) in -∇²u = f
         */
        void setSource(std::function<T(T)> f) {
            source_ = f;
        }
        
        /**
         * @brief Assemble the discrete Laplacian matrix and RHS vector
         * 
         * Creates the matrix A and vector b for the system Au = b
         * where A is the negative discrete Laplacian with BCs applied.
         */
        std::pair<SparseMatrixCSR<T>, std::vector<T>> assemble() const {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T h2inv = T(1) / (h * h);
            
            // Build matrix in COO format
            SparseMatrixCOO<T> coo(n, n);
            std::vector<T> b(n, T(0));
            
            // Interior nodes: -u_{i-1} + 2u_i - u_{i+1} = h² f_i
            for (int i = 1; i < n - 1; ++i) {
                coo.addEntry(i, i - 1, -h2inv);
                coo.addEntry(i, i, 2.0 * h2inv);
                coo.addEntry(i, i + 1, -h2inv);
                b[i] = source_(grid_.x(i));
            }
            
            // Boundary nodes (will be modified by BC application)
            coo.addEntry(0, 0, 2.0 * h2inv);
            coo.addEntry(0, 1, -h2inv);
            coo.addEntry(n - 1, n - 2, -h2inv);
            coo.addEntry(n - 1, n - 1, 2.0 * h2inv);
            
            // Convert to CSR
            SparseMatrixCSR<T> A(coo);
            
            // Apply boundary conditions
            bc_.apply(A, b, grid_);
            
            return {std::move(A), std::move(b)};
        }
        
        /**
         * @brief Solve the Poisson equation
         * 
         * @param tol Convergence tolerance for iterative solver
         * @param maxIter Maximum iterations
         * @return Solution as a GridFunction1D
         */
        GridFunction1D<T> solve(T tol = T(1e-10), int maxIter = 10000) const {
            auto [A, b] = assemble();
            
            // Initial guess: zero
            std::vector<T> x(grid_.numNodes(), T(0));
            
            // Apply Dirichlet BCs to initial guess
            GridFunction1D<T> u(grid_);
            for (int i = 0; i < grid_.numNodes(); ++i) {
                u(i) = T(0);
            }
            bc_.applyToFunction(u);
            for (int i = 0; i < grid_.numNodes(); ++i) {
                x[i] = u(i);
            }
            
            // Solve using CG (matrix is SPD for Dirichlet BCs)
            SolverConfig<T> config;
            config.setTolerance(tol).setMaxIterations(maxIter);
            auto result = solveCG(A, b, x, config);
            
            // Copy solution to grid function
            for (int i = 0; i < grid_.numNodes(); ++i) {
                u(i) = x[i];
            }
            
            return u;
        }
        
        /**
         * @brief Get the discretization matrix (for analysis/debugging)
         */
        SparseMatrixCSR<T> getMatrix() const {
            auto [A, b] = assemble();
            return A;
        }
        
        const Grid1D<T>& grid() const { return grid_; }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      2D Poisson Solver                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 2D Poisson equation: -∇²u = f(x,y)
     * 
     * Uses the standard 5-point stencil:
     *   -∇²u(x_i, y_j) ≈ (4u_{i,j} - u_{i-1,j} - u_{i+1,j} - u_{i,j-1} - u_{i,j+1}) / h²
     * 
     * For non-square grids (dx ≠ dy):
     *   -∇²u ≈ -(u_{i-1,j} - 2u_{i,j} + u_{i+1,j})/dx² 
     *          -(u_{i,j-1} - 2u_{i,j} + u_{i,j+1})/dy²
     * 
     * @tparam T Numeric type
     */
    template<typename T>
    class PoissonSolver2D {
    private:
        Grid2D<T> grid_;
        BoundaryConditions2D<T> bc_;
        std::function<T(T, T)> source_;
        
    public:
        PoissonSolver2D(const Grid2D<T>& grid, const BoundaryConditions2D<T>& bc)
            : grid_(grid), bc_(bc), source_([](T, T) { return T(0); }) {}
        
        void setSource(std::function<T(T, T)> f) {
            source_ = f;
        }
        
        /**
         * @brief Assemble the discrete Laplacian matrix and RHS
         * 
         * Matrix ordering: lexicographic (row-major)
         *   idx = i + j * nx  where i is x-index, j is y-index
         */
        std::pair<SparseMatrixCSR<T>, std::vector<T>> assemble() const {
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            int n = nx * ny;
            
            T dx = grid_.dx();
            T dy = grid_.dy();
            T dx2inv = T(1) / (dx * dx);
            T dy2inv = T(1) / (dy * dy);
            T diag = T(2) * (dx2inv + dy2inv);
            
            SparseMatrixCOO<T> coo(n, n);
            std::vector<T> b(n, T(0));
            
            // Build matrix for all nodes
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    int idx = grid_.index(i, j);
                    T x = grid_.x(i);
                    T y = grid_.y(j);
                    
                    // Always add diagonal (needed for BC application)
                    coo.addEntry(idx, idx, diag);
                    
                    // Interior nodes get full stencil
                    bool isInterior = (i > 0 && i < nx - 1 && j > 0 && j < ny - 1);
                    
                    if (isInterior) {
                        // 5-point stencil for interior
                        coo.addEntry(idx, grid_.index(i - 1, j), -dx2inv);  // Left
                        coo.addEntry(idx, grid_.index(i + 1, j), -dx2inv);  // Right
                        coo.addEntry(idx, grid_.index(i, j - 1), -dy2inv);  // Bottom
                        coo.addEntry(idx, grid_.index(i, j + 1), -dy2inv);  // Top
                        
                        b[idx] = source_(x, y);
                    } else {
                        // Boundary nodes: add neighbor entries for BC application
                        if (i > 0) coo.addEntry(idx, grid_.index(i - 1, j), -dx2inv);
                        if (i < nx - 1) coo.addEntry(idx, grid_.index(i + 1, j), -dx2inv);
                        if (j > 0) coo.addEntry(idx, grid_.index(i, j - 1), -dy2inv);
                        if (j < ny - 1) coo.addEntry(idx, grid_.index(i, j + 1), -dy2inv);
                    }
                }
            }
            
            // Convert to CSR
            SparseMatrixCSR<T> A(coo);
            
            // Apply boundary conditions
            bc_.apply(A, b, grid_);
            
            return {std::move(A), std::move(b)};
        }
        
        /**
         * @brief Solve the Poisson equation
         */
        GridFunction2D<T> solve(T tol = T(1e-10), int maxIter = 10000) const {
            auto [A, b] = assemble();
            
            int n = grid_.numNodes();
            std::vector<T> x(n, T(0));
            
            // Initialize with Dirichlet BC values
            GridFunction2D<T> u(grid_);
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    u(i, j) = T(0);
                }
            }
            bc_.applyToFunction(u);
            
            // Copy to solution vector
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    x[grid_.index(i, j)] = u(i, j);
                }
            }
            
            // Solve with CG
            SolverConfig<T> config;
            config.setTolerance(tol).setMaxIterations(maxIter);
            auto result = solveCG(A, b, x, config);
            
            if (result.status != SolverStatus::Success) {
                std::cerr << "Warning: PoissonSolver2D did not converge after " 
                          << result.iterations << " iterations. Residual: " 
                          << result.residualNorm << "\n";
            }
            
            // Copy solution back to grid function
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    u(i, j) = x[grid_.index(i, j)];
                }
            }
            
            return u;
        }
        
        /**
         * @brief Solve and return detailed results
         */
        struct SolveResult {
            GridFunction2D<T> solution;
            bool converged;
            int iterations;
            T residual;
        };
        
        SolveResult solveDetailed(T tol = T(1e-10), int maxIter = 10000) const {
            auto [A, b] = assemble();
            
            int n = grid_.numNodes();
            std::vector<T> x(n, T(0));
            
            GridFunction2D<T> u(grid_);
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    u(i, j) = T(0);
                }
            }
            bc_.applyToFunction(u);
            
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    x[grid_.index(i, j)] = u(i, j);
                }
            }
            
            SolverConfig<T> config;
            config.setTolerance(tol).setMaxIterations(maxIter);
            auto result = solveCG(A, b, x, config);
            
            for (int j = 0; j < grid_.numNodesY(); ++j) {
                for (int i = 0; i < grid_.numNodesX(); ++i) {
                    u(i, j) = x[grid_.index(i, j)];
                }
            }
            
            bool converged = (result.status == SolverStatus::Success);
            return {std::move(u), converged, result.iterations, result.residualNorm};
        }
        
        SparseMatrixCSR<T> getMatrix() const {
            auto [A, b] = assemble();
            return A;
        }
        
        const Grid2D<T>& grid() const { return grid_; }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      3D Poisson Solver                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 3D Poisson equation: -∇²u = f(x,y,z)
     * 
     * Uses the standard 7-point stencil.
     */
    template<typename T>
    class PoissonSolver3D {
    private:
        Grid3D<T> grid_;
        BoundaryConditions3D<T> bc_;
        std::function<T(T, T, T)> source_;
        
    public:
        PoissonSolver3D(const Grid3D<T>& grid, const BoundaryConditions3D<T>& bc)
            : grid_(grid), bc_(bc), source_([](T, T, T) { return T(0); }) {}
        
        void setSource(std::function<T(T, T, T)> f) {
            source_ = f;
        }
        
        std::pair<SparseMatrixCSR<T>, std::vector<T>> assemble() const {
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            int nz = grid_.numNodesZ();
            int n = nx * ny * nz;
            
            T dx = grid_.dx();
            T dy = grid_.dy();
            T dz = grid_.dz();
            T dx2inv = T(1) / (dx * dx);
            T dy2inv = T(1) / (dy * dy);
            T dz2inv = T(1) / (dz * dz);
            T diag = T(2) * (dx2inv + dy2inv + dz2inv);
            
            SparseMatrixCOO<T> coo(n, n);
            std::vector<T> b(n, T(0));
            
            for (int k = 0; k < nz; ++k) {
                for (int j = 0; j < ny; ++j) {
                    for (int i = 0; i < nx; ++i) {
                        int idx = grid_.index(i, j, k);
                        T x = grid_.x(i);
                        T y = grid_.y(j);
                        T z = grid_.z(k);
                        
                        coo.addEntry(idx, idx, diag);
                        
                        bool isInterior = (i > 0 && i < nx - 1 && 
                                          j > 0 && j < ny - 1 &&
                                          k > 0 && k < nz - 1);
                        
                        if (isInterior) {
                            coo.addEntry(idx, grid_.index(i - 1, j, k), -dx2inv);
                            coo.addEntry(idx, grid_.index(i + 1, j, k), -dx2inv);
                            coo.addEntry(idx, grid_.index(i, j - 1, k), -dy2inv);
                            coo.addEntry(idx, grid_.index(i, j + 1, k), -dy2inv);
                            coo.addEntry(idx, grid_.index(i, j, k - 1), -dz2inv);
                            coo.addEntry(idx, grid_.index(i, j, k + 1), -dz2inv);
                            
                            b[idx] = source_(x, y, z);
                        } else {
                            if (i > 0) coo.addEntry(idx, grid_.index(i - 1, j, k), -dx2inv);
                            if (i < nx - 1) coo.addEntry(idx, grid_.index(i + 1, j, k), -dx2inv);
                            if (j > 0) coo.addEntry(idx, grid_.index(i, j - 1, k), -dy2inv);
                            if (j < ny - 1) coo.addEntry(idx, grid_.index(i, j + 1, k), -dy2inv);
                            if (k > 0) coo.addEntry(idx, grid_.index(i, j, k - 1), -dz2inv);
                            if (k < nz - 1) coo.addEntry(idx, grid_.index(i, j, k + 1), -dz2inv);
                        }
                    }
                }
            }
            
            SparseMatrixCSR<T> A(coo);
            bc_.apply(A, b, grid_);
            
            return {std::move(A), std::move(b)};
        }
        
        GridFunction3D<T> solve(T tol = T(1e-10), int maxIter = 10000) const {
            auto [A, b] = assemble();
            
            int n = grid_.numNodes();
            std::vector<T> x(n, T(0));
            
            GridFunction3D<T> u(grid_);
            grid_.forEachNode([&](int i, int j, int k, T, T, T) {
                u(i, j, k) = T(0);
            });
            bc_.applyToFunction(u);
            
            grid_.forEachNode([&](int i, int j, int k, T, T, T) {
                x[grid_.index(i, j, k)] = u(i, j, k);
            });
            
            SolverConfig<T> config;
            config.setTolerance(tol).setMaxIterations(maxIter);
            auto result = solveCG(A, b, x, config);
            
            grid_.forEachNode([&](int i, int j, int k, T, T, T) {
                u(i, j, k) = x[grid_.index(i, j, k)];
            });
            
            return u;
        }
        
        const Grid3D<T>& grid() const { return grid_; }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                   Manufactured Solutions                        ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Collection of manufactured solutions for testing
     * 
     * These are exact solutions to Poisson's equation with known
     * source terms, used for validating numerical accuracy.
     */
    namespace ManufacturedSolutions {
        
        // 1D: u(x) = sin(πx), -u'' = π²sin(πx), u(0)=u(1)=0
        template<typename T>
        struct SinPi1D {
            static T solution(T x) { 
                return std::sin(M_PI * x); 
            }
            static T source(T x) { 
                return M_PI * M_PI * std::sin(M_PI * x); 
            }
            static T leftBC() { return T(0); }
            static T rightBC() { return T(0); }
        };
        
        // 1D: u(x) = x(1-x), -u'' = 2, u(0)=u(1)=0
        template<typename T>
        struct Parabola1D {
            static T solution(T x) { 
                return x * (T(1) - x); 
            }
            static T source(T) { 
                return T(2); 
            }
            static T leftBC() { return T(0); }
            static T rightBC() { return T(0); }
        };
        
        // 2D: u(x,y) = sin(πx)sin(πy), -∇²u = 2π²sin(πx)sin(πy)
        template<typename T>
        struct SinPi2D {
            static T solution(T x, T y) { 
                return std::sin(M_PI * x) * std::sin(M_PI * y); 
            }
            static T source(T x, T y) { 
                return T(2) * M_PI * M_PI * std::sin(M_PI * x) * std::sin(M_PI * y); 
            }
            static T boundaryValue(T, T) { return T(0); }
        };
        
        // 2D: u(x,y) = x(1-x)y(1-y), -∇²u = 2[y(1-y) + x(1-x)]
        template<typename T>
        struct Parabola2D {
            static T solution(T x, T y) {
                return x * (T(1) - x) * y * (T(1) - y);
            }
            static T source(T x, T y) {
                return T(2) * (y * (T(1) - y) + x * (T(1) - x));
            }
            static T boundaryValue(T, T) { return T(0); }
        };
        
        // 2D: u(x,y) = exp(x)sin(πy), tests non-homogeneous BCs
        template<typename T>
        struct ExpSin2D {
            static T solution(T x, T y) {
                return std::exp(x) * std::sin(M_PI * y);
            }
            static T source(T x, T y) {
                // -∇²u = -(∂²u/∂x² + ∂²u/∂y²)
                // ∂²u/∂x² = exp(x)sin(πy)
                // ∂²u/∂y² = -π²exp(x)sin(πy)
                // -∇²u = (π² - 1)exp(x)sin(πy)
                return (M_PI * M_PI - T(1)) * std::exp(x) * std::sin(M_PI * y);
            }
            static T boundaryValue(T x, T y) {
                return solution(x, y);
            }
        };
        
        // 3D: u(x,y,z) = sin(πx)sin(πy)sin(πz)
        template<typename T>
        struct SinPi3D {
            static T solution(T x, T y, T z) {
                return std::sin(M_PI * x) * std::sin(M_PI * y) * std::sin(M_PI * z);
            }
            static T source(T x, T y, T z) {
                return T(3) * M_PI * M_PI * std::sin(M_PI * x) * std::sin(M_PI * y) * std::sin(M_PI * z);
            }
            static T boundaryValue(T, T, T) { return T(0); }
        };
    }

    ///////////////////////////////////////////////////////////////////////
    ///                      Error Computation                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Compute L∞ (max) error between numerical and exact solution
     */
    template<typename T, typename F>
    T errorLInf(const GridFunction1D<T>& numerical, F exact) {
        T maxErr = T(0);
        const auto& grid = numerical.grid();
        for (int i = 0; i < grid.numNodes(); ++i) {
            T err = std::abs(numerical(i) - exact(grid.x(i)));
            maxErr = std::max(maxErr, err);
        }
        return maxErr;
    }
    
    template<typename T, typename F>
    T errorLInf(const GridFunction2D<T>& numerical, F exact) {
        T maxErr = T(0);
        const auto& grid = numerical.grid();
        for (int j = 0; j < grid.numNodesY(); ++j) {
            for (int i = 0; i < grid.numNodesX(); ++i) {
                T err = std::abs(numerical(i, j) - exact(grid.x(i), grid.y(j)));
                maxErr = std::max(maxErr, err);
            }
        }
        return maxErr;
    }
    
    /**
     * @brief Compute L² (RMS) error between numerical and exact solution
     */
    template<typename T, typename F>
    T errorL2(const GridFunction1D<T>& numerical, F exact) {
        T sumSq = T(0);
        const auto& grid = numerical.grid();
        for (int i = 0; i < grid.numNodes(); ++i) {
            T err = numerical(i) - exact(grid.x(i));
            sumSq += err * err;
        }
        return std::sqrt(sumSq * grid.dx());
    }
    
    template<typename T, typename F>
    T errorL2(const GridFunction2D<T>& numerical, F exact) {
        T sumSq = T(0);
        const auto& grid = numerical.grid();
        for (int j = 0; j < grid.numNodesY(); ++j) {
            for (int i = 0; i < grid.numNodesX(); ++i) {
                T err = numerical(i, j) - exact(grid.x(i), grid.y(j));
                sumSq += err * err;
            }
        }
        return std::sqrt(sumSq * grid.dx() * grid.dy());
    }

} // namespace MML::PDE

#endif // MML_PDE_POISSON_SOLVER_H
