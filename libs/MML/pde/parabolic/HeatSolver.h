///////////////////////////////////////////////////////////////////////////////////////////
// HeatSolver.h - Finite Difference Solver for Heat and Diffusion Equations
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary - PDE Solver Module
//
// Solves parabolic PDEs of the form:
//   ∂u/∂t = α∇²u + f(x,t)     in Ω × (0,T]     (Heat equation)
//
// with initial conditions and Dirichlet/Neumann boundary conditions.
//
// Time Integration Schemes:
// - Forward Euler (FTCS): Explicit, O(Δt), conditionally stable
// - Backward Euler (BTCS): Implicit, O(Δt), unconditionally stable
// - Crank-Nicolson: Implicit, O(Δt²), unconditionally stable (recommended)
// - θ-method: Generalized scheme, θ∈[0,1]
//
// Features:
// - 1D, 2D, and 3D heat equation solvers
// - Multiple time stepping schemes
// - Automatic CFL stability check for explicit methods
// - Observer pattern for solution snapshots
// - Energy/conservation monitoring
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_HEAT_SOLVER_H
#define MML_PDE_HEAT_SOLVER_H

#include <functional>
#include <cmath>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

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
    ///                     Time Stepping Schemes                       ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Time integration schemes for parabolic PDEs
     */
    enum class TimeScheme {
        ForwardEuler,    ///< Explicit, O(Δt), conditionally stable: Δt ≤ h²/(2α·dim)
        BackwardEuler,   ///< Implicit, O(Δt), unconditionally stable
        CrankNicolson,   ///< Implicit, O(Δt²), unconditionally stable (recommended)
        Theta            ///< θ-method: θ=0 (FE), θ=0.5 (CN), θ=1 (BE)
    };

    /**
     * @brief Result of a heat equation solve
     */
    template<typename T>
    struct HeatSolveResult {
        bool stable;              ///< Whether solution remained stable
        int steps;                ///< Number of time steps taken
        T finalTime;              ///< Final simulation time reached
        T maxTemperature;         ///< Maximum temperature at final time
        T minTemperature;         ///< Minimum temperature at final time
        T totalEnergy;            ///< Integral of u over domain (conservation check)
        std::string message;      ///< Status message
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      1D Heat Solver                             ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 1D heat equation: ∂u/∂t = α·∂²u/∂x²
     * 
     * Spatial discretization: Central differences (2nd order)
     *   ∂²u/∂x² ≈ (u_{i-1} - 2u_i + u_{i+1}) / h²
     * 
     * Time discretization: θ-method
     *   (u^{n+1} - u^n)/Δt = α·[(1-θ)·L·u^n + θ·L·u^{n+1}]
     * 
     * where L is the discrete Laplacian operator.
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class HeatSolver1D {
    private:
        Grid1D<T> grid_;
        BoundaryConditions1D<T> bc_;
        T alpha_;                              // Thermal diffusivity
        T currentTime_;
        std::vector<T> solution_;              // Current solution values
        std::function<T(T, T)> source_;        // Source term f(x, t)
        std::function<void(T, const std::vector<T>&)> observer_;
        T theta_;                              // θ parameter for θ-method
        
        // Precomputed matrices for implicit schemes
        SparseMatrixCSR<T> implicitMatrix_;
        bool matricesAssembled_;
        T assembledDt_;
        
    public:
        /**
         * @brief Construct heat solver
         * @param grid Spatial grid
         * @param bc Boundary conditions
         * @param alpha Thermal diffusivity (α > 0)
         */
        HeatSolver1D(const Grid1D<T>& grid, const BoundaryConditions1D<T>& bc, T alpha)
            : grid_(grid), bc_(bc), alpha_(alpha), currentTime_(T(0)),
              solution_(grid.numNodes(), T(0)), source_([](T, T) { return T(0); }),
              theta_(T(0.5)), matricesAssembled_(false), assembledDt_(T(0)) {
            if (alpha <= T(0)) {
                throw std::invalid_argument("Thermal diffusivity must be positive");
            }
        }
        
        /**
         * @brief Set initial condition u(x, 0) = u0(x)
         */
        void setInitialCondition(std::function<T(T)> u0) {
            for (int i = 0; i < grid_.numNodes(); ++i) {
                solution_[i] = u0(grid_.x(i));
            }
            currentTime_ = T(0);
            matricesAssembled_ = false;  // Need to reassemble with new BCs
        }
        
        /**
         * @brief Set source term f(x, t) in ∂u/∂t = α∇²u + f
         */
        void setSource(std::function<T(T, T)> f) {
            source_ = f;
        }
        
        /**
         * @brief Set observer for solution snapshots
         * 
         * Observer is called after each time step with (time, solution).
         * Useful for animation, data collection, or convergence monitoring.
         */
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        /**
         * @brief Set θ parameter for θ-method
         * @param theta 0 = Forward Euler, 0.5 = Crank-Nicolson, 1 = Backward Euler
         */
        void setTheta(T theta) {
            if (theta < T(0) || theta > T(1)) {
                throw std::invalid_argument("Theta must be in [0, 1]");
            }
            theta_ = theta;
            matricesAssembled_ = false;
        }
        
        /**
         * @brief Get current simulation time
         */
        T getTime() const { return currentTime_; }
        
        /**
         * @brief Get current solution
         */
        const std::vector<T>& getSolution() const { return solution_; }
        
        /**
         * @brief Get grid
         */
        const Grid1D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief Compute CFL stability limit for explicit method
         * @return Maximum stable time step for Forward Euler
         */
        T computeCFLLimit() const {
            T h = grid_.dx();
            return h * h / (T(2) * alpha_);
        }
        
        /**
         * @brief Check if given time step is stable for explicit method
         */
        bool isStable(T dt) const {
            return dt <= computeCFLLimit();
        }
        
        /**
         * @brief Perform one time step using specified scheme
         * @param dt Time step size
         * @param scheme Time integration scheme
         * @return true if step was stable
         */
        bool step(T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            switch (scheme) {
                case TimeScheme::ForwardEuler:
                    return stepForwardEuler(dt);
                case TimeScheme::BackwardEuler:
                    theta_ = T(1);
                    return stepTheta(dt);
                case TimeScheme::CrankNicolson:
                    theta_ = T(0.5);
                    return stepTheta(dt);
                case TimeScheme::Theta:
                    return stepTheta(dt);
                default:
                    return stepTheta(dt);
            }
        }
        
        /**
         * @brief Solve until final time
         * @param finalTime Target simulation time
         * @param dt Time step size
         * @param scheme Time integration scheme
         * @return Solve result with statistics
         */
        HeatSolveResult<T> solve(T finalTime, T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            HeatSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            
            // Check stability for explicit scheme
            if (scheme == TimeScheme::ForwardEuler && !isStable(dt)) {
                result.stable = false;
                result.message = "Warning: dt exceeds CFL limit for Forward Euler";
            }
            
            // Call observer with initial condition
            if (observer_) {
                observer_(currentTime_, solution_);
            }
            
            // Time stepping loop
            while (currentTime_ < finalTime - dt * T(0.5)) {
                T actualDt = std::min(dt, finalTime - currentTime_);
                
                if (!step(actualDt, scheme)) {
                    result.stable = false;
                    result.message = "Solution became unstable at t = " + std::to_string(currentTime_);
                    break;
                }
                
                result.steps++;
                
                // Check for NaN/Inf
                for (const auto& u : solution_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged (NaN/Inf) at t = " + std::to_string(currentTime_);
                        break;
                    }
                }
                
                if (!result.stable) break;
                
                // Call observer
                if (observer_) {
                    observer_(currentTime_, solution_);
                }
            }
            
            // Compute statistics
            result.finalTime = currentTime_;
            result.maxTemperature = *std::max_element(solution_.begin(), solution_.end());
            result.minTemperature = *std::min_element(solution_.begin(), solution_.end());
            
            // Compute total energy (integral of u)
            T h = grid_.dx();
            result.totalEnergy = T(0);
            for (int i = 0; i < grid_.numNodes(); ++i) {
                T weight = (i == 0 || i == grid_.numNodes() - 1) ? h / T(2) : h;
                result.totalEnergy += weight * solution_[i];
            }
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        /**
         * @brief Forward Euler (FTCS) explicit step
         * 
         * u^{n+1} = u^n + Δt·α·L·u^n
         * 
         * Stability: Δt ≤ h²/(2α)
         */
        bool stepForwardEuler(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = alpha_ * dt / (h * h);  // Diffusion number
            
            std::vector<T> newSolution(n);
            
            // Interior points
            for (int i = 1; i < n - 1; ++i) {
                newSolution[i] = solution_[i] + r * (solution_[i-1] - T(2)*solution_[i] + solution_[i+1])
                               + dt * source_(grid_.x(i), currentTime_);
            }
            
            // Apply boundary conditions
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        /**
         * @brief θ-method implicit step
         * 
         * (I - θ·Δt·α·L)·u^{n+1} = (I + (1-θ)·Δt·α·L)·u^n + Δt·f^{n+θ}
         * 
         * θ=0: Forward Euler, θ=0.5: Crank-Nicolson, θ=1: Backward Euler
         */
        bool stepTheta(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = alpha_ * dt / (h * h);
            
            // Assemble implicit matrix if needed
            if (!matricesAssembled_ || std::abs(assembledDt_ - dt) > T(1e-14)) {
                assembleImplicitMatrix(dt);
            }
            
            // Build RHS: (I + (1-θ)·r·L)·u^n + Δt·f^{n+θ}
            std::vector<T> rhs(n, T(0));
            T explicitCoeff = (T(1) - theta_) * r;
            T tMid = currentTime_ + theta_ * dt;  // Time for source evaluation
            
            for (int i = 1; i < n - 1; ++i) {
                rhs[i] = solution_[i] 
                       + explicitCoeff * (solution_[i-1] - T(2)*solution_[i] + solution_[i+1])
                       + dt * source_(grid_.x(i), tMid);
            }
            
            // Apply boundary conditions to RHS
            applyBoundaryConditionsToRHS(rhs, currentTime_ + dt);
            
            // Solve linear system
            std::vector<T> newSolution(n, T(0));
            
            // Initial guess: current solution
            newSolution = solution_;
            
            SolverConfig<T> config;
            config.tolerance = T(1e-10);
            config.maxIterations = 1000;
            
            auto result = solveCG(implicitMatrix_, rhs, newSolution, config);
            
            if (result.status != SolverStatus::Success) {
                std::cerr << "Warning: CG did not converge at t=" << currentTime_ 
                          << ", residual=" << result.residualNorm << std::endl;
            }
            
            // Enforce boundary values exactly
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        /**
         * @brief Assemble the implicit matrix (I - θ·Δt·α·L)
         */
        void assembleImplicitMatrix(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = alpha_ * dt / (h * h);
            T implicitCoeff = theta_ * r;
            
            SparseMatrixCOO<T> coo(n, n);
            
            // Interior: (I - θ·r·L) where L has [-1, 2, -1]/h² structure
            // Matrix: diag = 1 + 2·θ·r, off-diag = -θ·r
            for (int i = 1; i < n - 1; ++i) {
                coo.addEntry(i, i - 1, -implicitCoeff);
                coo.addEntry(i, i, T(1) + T(2) * implicitCoeff);
                coo.addEntry(i, i + 1, -implicitCoeff);
            }
            
            // Boundary rows: identity (Dirichlet) or modified for Neumann
            coo.addEntry(0, 0, T(1));
            coo.addEntry(n - 1, n - 1, T(1));
            
            implicitMatrix_ = SparseMatrixCSR<T>(coo);
            matricesAssembled_ = true;
            assembledDt_ = dt;
        }
        
        /**
         * @brief Apply boundary conditions to solution vector
         */
        void applyBoundaryConditions(std::vector<T>& u, T t) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            
            // Left boundary
            const auto& leftBC = bc_.left();
            if (leftBC.type == BCType::Dirichlet) {
                T x = grid_.x(0);
                u[0] = leftBC.value ? leftBC.value(x) : T(0);
            } else if (leftBC.type == BCType::Neumann) {
                // One-sided difference: u_1 - u_0 = h·g
                T x = grid_.x(0);
                T g = leftBC.value ? leftBC.value(x) : T(0);
                u[0] = u[1] - h * g;
            }
            
            // Right boundary
            const auto& rightBC = bc_.right();
            if (rightBC.type == BCType::Dirichlet) {
                T x = grid_.x(n-1);
                u[n-1] = rightBC.value ? rightBC.value(x) : T(0);
            } else if (rightBC.type == BCType::Neumann) {
                T x = grid_.x(n-1);
                T g = rightBC.value ? rightBC.value(x) : T(0);
                u[n-1] = u[n-2] + h * g;
            }
        }
        
        /**
         * @brief Apply boundary conditions to RHS for implicit solve
         */
        void applyBoundaryConditionsToRHS(std::vector<T>& rhs, T t) {
            int n = grid_.numNodes();
            
            // For Dirichlet BCs, set RHS to boundary value
            const auto& leftBC = bc_.left();
            if (leftBC.type == BCType::Dirichlet) {
                T x = grid_.x(0);
                rhs[0] = leftBC.value ? leftBC.value(x) : T(0);
            }
            
            const auto& rightBC = bc_.right();
            if (rightBC.type == BCType::Dirichlet) {
                T x = grid_.x(n-1);
                rhs[n-1] = rightBC.value ? rightBC.value(x) : T(0);
            }
        }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      2D Heat Solver                             ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 2D heat equation: ∂u/∂t = α(∂²u/∂x² + ∂²u/∂y²)
     * 
     * Uses the standard 5-point stencil for the Laplacian.
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class HeatSolver2D {
    private:
        Grid2D<T> grid_;
        BoundaryConditions2D<T> bc_;
        T alpha_;
        T currentTime_;
        std::vector<T> solution_;
        std::function<T(T, T, T)> source_;  // f(x, y, t)
        std::function<void(T, const std::vector<T>&)> observer_;
        T theta_;
        
        SparseMatrixCSR<T> implicitMatrix_;
        bool matricesAssembled_;
        T assembledDt_;
        
    public:
        HeatSolver2D(const Grid2D<T>& grid, const BoundaryConditions2D<T>& bc, T alpha)
            : grid_(grid), bc_(bc), alpha_(alpha), currentTime_(T(0)),
              solution_(grid.numNodes(), T(0)), source_([](T, T, T) { return T(0); }),
              theta_(T(0.5)), matricesAssembled_(false), assembledDt_(T(0)) {
            if (alpha <= T(0)) {
                throw std::invalid_argument("Thermal diffusivity must be positive");
            }
        }
        
        void setInitialCondition(std::function<T(T, T)> u0) {
            grid_.forEachNode([&](int i, int j, T x, T y) {
                solution_[grid_.index(i, j)] = u0(x, y);
            });
            currentTime_ = T(0);
            matricesAssembled_ = false;
        }
        
        void setSource(std::function<T(T, T, T)> f) {
            source_ = f;
        }
        
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        void setTheta(T theta) {
            if (theta < T(0) || theta > T(1)) {
                throw std::invalid_argument("Theta must be in [0, 1]");
            }
            theta_ = theta;
            matricesAssembled_ = false;
        }
        
        T getTime() const { return currentTime_; }
        const std::vector<T>& getSolution() const { return solution_; }
        const Grid2D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief CFL limit for 2D: Δt ≤ h²/(4α) for equal spacing
         */
        T computeCFLLimit() const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T h2 = T(1) / (T(1)/(hx*hx) + T(1)/(hy*hy));
            return h2 / (T(2) * alpha_);
        }
        
        bool isStable(T dt) const {
            return dt <= computeCFLLimit();
        }
        
        bool step(T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            switch (scheme) {
                case TimeScheme::ForwardEuler:
                    return stepForwardEuler(dt);
                case TimeScheme::BackwardEuler:
                    theta_ = T(1);
                    return stepTheta(dt);
                case TimeScheme::CrankNicolson:
                    theta_ = T(0.5);
                    return stepTheta(dt);
                case TimeScheme::Theta:
                    return stepTheta(dt);
                default:
                    return stepTheta(dt);
            }
        }
        
        HeatSolveResult<T> solve(T finalTime, T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            HeatSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            
            if (scheme == TimeScheme::ForwardEuler && !isStable(dt)) {
                result.stable = false;
                result.message = "Warning: dt exceeds CFL limit for Forward Euler";
            }
            
            if (observer_) {
                observer_(currentTime_, solution_);
            }
            
            while (currentTime_ < finalTime - dt * T(0.5)) {
                T actualDt = std::min(dt, finalTime - currentTime_);
                
                if (!step(actualDt, scheme)) {
                    result.stable = false;
                    result.message = "Solution became unstable at t = " + std::to_string(currentTime_);
                    break;
                }
                
                result.steps++;
                
                for (const auto& u : solution_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged (NaN/Inf) at t = " + std::to_string(currentTime_);
                        break;
                    }
                }
                
                if (!result.stable) break;
                
                if (observer_) {
                    observer_(currentTime_, solution_);
                }
            }
            
            result.finalTime = currentTime_;
            result.maxTemperature = *std::max_element(solution_.begin(), solution_.end());
            result.minTemperature = *std::min_element(solution_.begin(), solution_.end());
            
            T hx = grid_.dx();
            T hy = grid_.dy();
            result.totalEnergy = T(0);
            grid_.forEachNode([&](int i, int j, T x, T y) {
                T wx = (i == 0 || i == grid_.numNodesX() - 1) ? hx / T(2) : hx;
                T wy = (j == 0 || j == grid_.numNodesY() - 1) ? hy / T(2) : hy;
                result.totalEnergy += wx * wy * solution_[grid_.index(i, j)];
            });
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        bool stepForwardEuler(T dt) {
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx = alpha_ * dt / (hx * hx);
            T ry = alpha_ * dt / (hy * hy);
            
            std::vector<T> newSolution(grid_.numNodes());
            
            // Interior points: explicit 5-point stencil
            for (int i = 1; i < nx - 1; ++i) {
                for (int j = 1; j < ny - 1; ++j) {
                    int idx = grid_.index(i, j);
                    T Lx = solution_[grid_.index(i-1, j)] - T(2)*solution_[idx] + solution_[grid_.index(i+1, j)];
                    T Ly = solution_[grid_.index(i, j-1)] - T(2)*solution_[idx] + solution_[grid_.index(i, j+1)];
                    
                    newSolution[idx] = solution_[idx] + rx * Lx + ry * Ly
                                     + dt * source_(grid_.x(i), grid_.y(j), currentTime_);
                }
            }
            
            // Apply boundary conditions
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        bool stepTheta(T dt) {
            int N = grid_.numNodes();
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx = alpha_ * dt / (hx * hx);
            T ry = alpha_ * dt / (hy * hy);
            
            if (!matricesAssembled_ || std::abs(assembledDt_ - dt) > T(1e-14)) {
                assembleImplicitMatrix(dt);
            }
            
            // Build RHS
            std::vector<T> rhs(N, T(0));
            T explicitRx = (T(1) - theta_) * rx;
            T explicitRy = (T(1) - theta_) * ry;
            T tMid = currentTime_ + theta_ * dt;
            
            for (int i = 1; i < nx - 1; ++i) {
                for (int j = 1; j < ny - 1; ++j) {
                    int idx = grid_.index(i, j);
                    T Lx = solution_[grid_.index(i-1, j)] - T(2)*solution_[idx] + solution_[grid_.index(i+1, j)];
                    T Ly = solution_[grid_.index(i, j-1)] - T(2)*solution_[idx] + solution_[grid_.index(i, j+1)];
                    
                    rhs[idx] = solution_[idx] + explicitRx * Lx + explicitRy * Ly
                             + dt * source_(grid_.x(i), grid_.y(j), tMid);
                }
            }
            
            applyBoundaryConditionsToRHS(rhs, currentTime_ + dt);
            
            std::vector<T> newSolution = solution_;
            
            SolverConfig<T> config;
            config.tolerance = T(1e-8);  // Relax tolerance for stability
            config.maxIterations = 5000;
            
            auto result = solveCG(implicitMatrix_, rhs, newSolution, config);
            
            if (result.status != SolverStatus::Success && result.residualNorm > T(1e-6)) {
                std::cerr << "Warning: CG did not converge at t=" << currentTime_ 
                          << ", residual=" << result.residualNorm << std::endl;
            }
            
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        void assembleImplicitMatrix(T dt) {
            int N = grid_.numNodes();
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx = theta_ * alpha_ * dt / (hx * hx);
            T ry = theta_ * alpha_ * dt / (hy * hy);
            
            SparseMatrixCOO<T> coo(N, N);
            
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < ny; ++j) {
                    int idx = grid_.index(i, j);
                    
                    if (grid_.isBoundary(i, j)) {
                        // Dirichlet BC: identity row
                        coo.addEntry(idx, idx, T(1));
                    } else {
                        // Interior: I - θ·Δt·α·L
                        coo.addEntry(idx, idx, T(1) + T(2)*rx + T(2)*ry);
                        coo.addEntry(idx, grid_.index(i-1, j), -rx);
                        coo.addEntry(idx, grid_.index(i+1, j), -rx);
                        coo.addEntry(idx, grid_.index(i, j-1), -ry);
                        coo.addEntry(idx, grid_.index(i, j+1), -ry);
                    }
                }
            }
            
            implicitMatrix_ = SparseMatrixCSR<T>(coo);
            matricesAssembled_ = true;
            assembledDt_ = dt;
        }
        
        void applyBoundaryConditions(std::vector<T>& u, [[maybe_unused]] T t) {
            grid_.forEachBoundary([&](int i, int j, T x, T y, BoundarySide side) {
                const auto& bc = bc_.get(side);
                if (bc.type == BCType::Dirichlet && bc.value) {
                    u[grid_.index(i, j)] = bc.value(x, y);
                }
            });
        }
        
        void applyBoundaryConditionsToRHS(std::vector<T>& rhs, [[maybe_unused]] T t) {
            grid_.forEachBoundary([&](int i, int j, T x, T y, BoundarySide side) {
                const auto& bc = bc_.get(side);
                if (bc.type == BCType::Dirichlet && bc.value) {
                    rhs[grid_.index(i, j)] = bc.value(x, y);
                }
            });
        }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      3D Heat Solver                             ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 3D heat equation: ∂u/∂t = α(∂²u/∂x² + ∂²u/∂y² + ∂²u/∂z²)
     * 
     * Uses the standard 7-point stencil for the Laplacian.
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class HeatSolver3D {
    private:
        Grid3D<T> grid_;
        BoundaryConditions3D<T> bc_;
        T alpha_;
        T currentTime_;
        std::vector<T> solution_;
        std::function<T(T, T, T, T)> source_;  // f(x, y, z, t)
        std::function<void(T, const std::vector<T>&)> observer_;
        T theta_;
        
        SparseMatrixCSR<T> implicitMatrix_;
        bool matricesAssembled_;
        T assembledDt_;
        
    public:
        HeatSolver3D(const Grid3D<T>& grid, const BoundaryConditions3D<T>& bc, T alpha)
            : grid_(grid), bc_(bc), alpha_(alpha), currentTime_(T(0)),
              solution_(grid.numNodes(), T(0)), source_([](T, T, T, T) { return T(0); }),
              theta_(T(0.5)), matricesAssembled_(false), assembledDt_(T(0)) {
            if (alpha <= T(0)) {
                throw std::invalid_argument("Thermal diffusivity must be positive");
            }
        }
        
        void setInitialCondition(std::function<T(T, T, T)> u0) {
            grid_.forEachNode([&](int i, int j, int k, T x, T y, T z) {
                solution_[grid_.index(i, j, k)] = u0(x, y, z);
            });
            currentTime_ = T(0);
            matricesAssembled_ = false;
        }
        
        void setSource(std::function<T(T, T, T, T)> f) {
            source_ = f;
        }
        
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        void setTheta(T theta) {
            if (theta < T(0) || theta > T(1)) {
                throw std::invalid_argument("Theta must be in [0, 1]");
            }
            theta_ = theta;
            matricesAssembled_ = false;
        }
        
        T getTime() const { return currentTime_; }
        const std::vector<T>& getSolution() const { return solution_; }
        const Grid3D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief CFL limit for 3D: Δt ≤ 1/(2α·(1/hx² + 1/hy² + 1/hz²))
         */
        T computeCFLLimit() const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T hz = grid_.dz();
            T sumInvH2 = T(1)/(hx*hx) + T(1)/(hy*hy) + T(1)/(hz*hz);
            return T(1) / (T(2) * alpha_ * sumInvH2);
        }
        
        bool isStable(T dt) const {
            return dt <= computeCFLLimit();
        }
        
        bool step(T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            switch (scheme) {
                case TimeScheme::ForwardEuler:
                    return stepForwardEuler(dt);
                case TimeScheme::BackwardEuler:
                    theta_ = T(1);
                    return stepTheta(dt);
                case TimeScheme::CrankNicolson:
                    theta_ = T(0.5);
                    return stepTheta(dt);
                case TimeScheme::Theta:
                    return stepTheta(dt);
                default:
                    return stepTheta(dt);
            }
        }
        
        HeatSolveResult<T> solve(T finalTime, T dt, TimeScheme scheme = TimeScheme::CrankNicolson) {
            HeatSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            
            if (scheme == TimeScheme::ForwardEuler && !isStable(dt)) {
                result.stable = false;
                result.message = "Warning: dt exceeds CFL limit for Forward Euler";
            }
            
            if (observer_) {
                observer_(currentTime_, solution_);
            }
            
            while (currentTime_ < finalTime - dt * T(0.5)) {
                T actualDt = std::min(dt, finalTime - currentTime_);
                
                if (!step(actualDt, scheme)) {
                    result.stable = false;
                    result.message = "Solution became unstable at t = " + std::to_string(currentTime_);
                    break;
                }
                
                result.steps++;
                
                for (const auto& u : solution_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged (NaN/Inf) at t = " + std::to_string(currentTime_);
                        break;
                    }
                }
                
                if (!result.stable) break;
                
                if (observer_) {
                    observer_(currentTime_, solution_);
                }
            }
            
            result.finalTime = currentTime_;
            result.maxTemperature = *std::max_element(solution_.begin(), solution_.end());
            result.minTemperature = *std::min_element(solution_.begin(), solution_.end());
            
            T hx = grid_.dx();
            T hy = grid_.dy();
            T hz = grid_.dz();
            result.totalEnergy = T(0);
            grid_.forEachNode([&](int i, int j, int k, T x, T y, T z) {
                T wx = (i == 0 || i == grid_.numNodesX() - 1) ? hx / T(2) : hx;
                T wy = (j == 0 || j == grid_.numNodesY() - 1) ? hy / T(2) : hy;
                T wz = (k == 0 || k == grid_.numNodesZ() - 1) ? hz / T(2) : hz;
                result.totalEnergy += wx * wy * wz * solution_[grid_.index(i, j, k)];
            });
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        bool stepForwardEuler(T dt) {
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            int nz = grid_.numNodesZ();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T hz = grid_.dz();
            T rx = alpha_ * dt / (hx * hx);
            T ry = alpha_ * dt / (hy * hy);
            T rz = alpha_ * dt / (hz * hz);
            
            std::vector<T> newSolution(grid_.numNodes());
            
            for (int i = 1; i < nx - 1; ++i) {
                for (int j = 1; j < ny - 1; ++j) {
                    for (int k = 1; k < nz - 1; ++k) {
                        int idx = grid_.index(i, j, k);
                        T Lx = solution_[grid_.index(i-1, j, k)] - T(2)*solution_[idx] + solution_[grid_.index(i+1, j, k)];
                        T Ly = solution_[grid_.index(i, j-1, k)] - T(2)*solution_[idx] + solution_[grid_.index(i, j+1, k)];
                        T Lz = solution_[grid_.index(i, j, k-1)] - T(2)*solution_[idx] + solution_[grid_.index(i, j, k+1)];
                        
                        newSolution[idx] = solution_[idx] + rx * Lx + ry * Ly + rz * Lz
                                         + dt * source_(grid_.x(i), grid_.y(j), grid_.z(k), currentTime_);
                    }
                }
            }
            
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        bool stepTheta(T dt) {
            int N = grid_.numNodes();
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            int nz = grid_.numNodesZ();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T hz = grid_.dz();
            T rx = alpha_ * dt / (hx * hx);
            T ry = alpha_ * dt / (hy * hy);
            T rz = alpha_ * dt / (hz * hz);
            
            if (!matricesAssembled_ || std::abs(assembledDt_ - dt) > T(1e-14)) {
                assembleImplicitMatrix(dt);
            }
            
            std::vector<T> rhs(N, T(0));
            T explicitRx = (T(1) - theta_) * rx;
            T explicitRy = (T(1) - theta_) * ry;
            T explicitRz = (T(1) - theta_) * rz;
            T tMid = currentTime_ + theta_ * dt;
            
            for (int i = 1; i < nx - 1; ++i) {
                for (int j = 1; j < ny - 1; ++j) {
                    for (int k = 1; k < nz - 1; ++k) {
                        int idx = grid_.index(i, j, k);
                        T Lx = solution_[grid_.index(i-1, j, k)] - T(2)*solution_[idx] + solution_[grid_.index(i+1, j, k)];
                        T Ly = solution_[grid_.index(i, j-1, k)] - T(2)*solution_[idx] + solution_[grid_.index(i, j+1, k)];
                        T Lz = solution_[grid_.index(i, j, k-1)] - T(2)*solution_[idx] + solution_[grid_.index(i, j, k+1)];
                        
                        rhs[idx] = solution_[idx] + explicitRx * Lx + explicitRy * Ly + explicitRz * Lz
                                 + dt * source_(grid_.x(i), grid_.y(j), grid_.z(k), tMid);
                    }
                }
            }
            
            applyBoundaryConditionsToRHS(rhs, currentTime_ + dt);
            
            std::vector<T> newSolution = solution_;
            
            SolverConfig<T> config;
            config.tolerance = T(1e-8);  // Relax tolerance for stability
            config.maxIterations = 5000;
            
            auto result = solveCG(implicitMatrix_, rhs, newSolution, config);
            
            if (result.status != SolverStatus::Success && result.residualNorm > T(1e-6)) {
                std::cerr << "Warning: CG did not converge at t=" << currentTime_ 
                          << ", residual=" << result.residualNorm << std::endl;
            }
            
            applyBoundaryConditions(newSolution, currentTime_ + dt);
            
            solution_ = std::move(newSolution);
            currentTime_ += dt;
            
            return true;
        }
        
        void assembleImplicitMatrix(T dt) {
            int N = grid_.numNodes();
            int nx = grid_.numNodesX();
            int ny = grid_.numNodesY();
            int nz = grid_.numNodesZ();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T hz = grid_.dz();
            T rx = theta_ * alpha_ * dt / (hx * hx);
            T ry = theta_ * alpha_ * dt / (hy * hy);
            T rz = theta_ * alpha_ * dt / (hz * hz);
            
            SparseMatrixCOO<T> coo(N, N);
            
            for (int i = 0; i < nx; ++i) {
                for (int j = 0; j < ny; ++j) {
                    for (int k = 0; k < nz; ++k) {
                        int idx = grid_.index(i, j, k);
                        
                        if (grid_.isBoundary(i, j, k)) {
                            coo.addEntry(idx, idx, T(1));
                        } else {
                            coo.addEntry(idx, idx, T(1) + T(2)*rx + T(2)*ry + T(2)*rz);
                            coo.addEntry(idx, grid_.index(i-1, j, k), -rx);
                            coo.addEntry(idx, grid_.index(i+1, j, k), -rx);
                            coo.addEntry(idx, grid_.index(i, j-1, k), -ry);
                            coo.addEntry(idx, grid_.index(i, j+1, k), -ry);
                            coo.addEntry(idx, grid_.index(i, j, k-1), -rz);
                            coo.addEntry(idx, grid_.index(i, j, k+1), -rz);
                        }
                    }
                }
            }
            
            implicitMatrix_ = SparseMatrixCSR<T>(coo);
            matricesAssembled_ = true;
            assembledDt_ = dt;
        }
        
        void applyBoundaryConditions(std::vector<T>& u, [[maybe_unused]] T t) {
            grid_.forEachBoundary([&](int i, int j, int k, T x, T y, T z, BoundarySide side) {
                const auto& bc = bc_.get(side);
                if (bc.type == BCType::Dirichlet && bc.value) {
                    u[grid_.index(i, j, k)] = bc.value(x, y, z);
                }
            });
        }
        
        void applyBoundaryConditionsToRHS(std::vector<T>& rhs, [[maybe_unused]] T t) {
            grid_.forEachBoundary([&](int i, int j, int k, T x, T y, T z, BoundarySide side) {
                const auto& bc = bc_.get(side);
                if (bc.type == BCType::Dirichlet && bc.value) {
                    rhs[grid_.index(i, j, k)] = bc.value(x, y, z);
                }
            });
        }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                   Manufactured Solutions                        ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Analytical solutions for testing heat equation solvers
     */
    namespace HeatManufacturedSolutions {
        
        /**
         * @brief 1D Exponentially decaying sinusoid
         * 
         * u(x, t) = exp(-α·π²·t) · sin(πx)
         * 
         * Satisfies ∂u/∂t = α·∂²u/∂x² on [0,1] with u(0,t) = u(1,t) = 0
         */
        template<typename T>
        struct ExpDecaySin1D {
            T alpha;
            
            ExpDecaySin1D(T a = T(1)) : alpha(a) {}
            
            T solution(T x, T t) const {
                return std::exp(-alpha * M_PI * M_PI * t) * std::sin(M_PI * x);
            }
            
            T initial(T x) const {
                return std::sin(M_PI * x);
            }
            
            T source(T x, T t) const {
                return T(0);  // Homogeneous heat equation
            }
            
            T boundary(T x, T t) const {
                return T(0);  // Dirichlet zero at x=0 and x=1
            }
        };
        
        /**
         * @brief 2D Exponentially decaying sinusoid
         * 
         * u(x, y, t) = exp(-α·2π²·t) · sin(πx) · sin(πy)
         * 
         * Satisfies ∂u/∂t = α·∇²u on [0,1]² with zero Dirichlet BCs
         */
        template<typename T>
        struct ExpDecaySin2D {
            T alpha;
            
            ExpDecaySin2D(T a = T(1)) : alpha(a) {}
            
            T solution(T x, T y, T t) const {
                return std::exp(-alpha * T(2) * M_PI * M_PI * t) * std::sin(M_PI * x) * std::sin(M_PI * y);
            }
            
            T initial(T x, T y) const {
                return std::sin(M_PI * x) * std::sin(M_PI * y);
            }
            
            T source(T x, T y, T t) const {
                return T(0);
            }
            
            T boundary(T x, T y, T t) const {
                return T(0);
            }
        };
        
        /**
         * @brief 1D Heat with source term
         * 
         * Choose u(x,t) = sin(πx)·(1 + t), then
         * ∂u/∂t = sin(πx)
         * ∂²u/∂x² = -π²·sin(πx)·(1+t)
         * 
         * Source: f = sin(πx) + α·π²·sin(πx)·(1+t)
         */
        template<typename T>
        struct WithSource1D {
            T alpha;
            
            WithSource1D(T a = T(1)) : alpha(a) {}
            
            T solution(T x, T t) const {
                return std::sin(M_PI * x) * (T(1) + t);
            }
            
            T initial(T x) const {
                return std::sin(M_PI * x);
            }
            
            T source(T x, T t) const {
                return std::sin(M_PI * x) + alpha * M_PI * M_PI * std::sin(M_PI * x) * (T(1) + t);
            }
            
            T boundary(T x, T t) const {
                return T(0);
            }
        };
        
        /**
         * @brief Room cooling model (simplified)
         * 
         * Initial: Hot room at temperature T_hot
         * Boundary: One side at T_cold (window), others at T_hot (walls)
         */
        template<typename T>
        struct RoomCooling2D {
            T T_hot;
            T T_cold;
            
            RoomCooling2D(T hot = T(20), T cold = T(0)) : T_hot(hot), T_cold(cold) {}
            
            T initial(T x, T y) const {
                return T_hot;  // Room starts at hot temperature
            }
            
            T boundary(T x, T y, T t) const {
                // Cold at x=0 (window), hot everywhere else
                if (std::abs(x) < T(1e-10)) {
                    return T_cold;  // Window - cold air
                }
                return T_hot;  // Other walls - insulated/warm
            }
        };
    }

    ///////////////////////////////////////////////////////////////////////
    ///                      Error Computation                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Compute L∞ error for 1D heat solver against exact solution
     */
    template<typename T, typename F>
    T heatErrorLInf1D(const HeatSolver1D<T>& solver, F&& exact) {
        const auto& sol = solver.getSolution();
        const auto& grid = solver.getGrid();
        T t = solver.getTime();
        
        T maxErr = T(0);
        for (int i = 0; i < grid.numNodes(); ++i) {
            T err = std::abs(sol[i] - exact(grid.x(i), t));
            maxErr = std::max(maxErr, err);
        }
        return maxErr;
    }
    
    /**
     * @brief Compute L² error for 1D heat solver
     */
    template<typename T, typename F>
    T heatErrorL2_1D(const HeatSolver1D<T>& solver, F&& exact) {
        const auto& sol = solver.getSolution();
        const auto& grid = solver.getGrid();
        T t = solver.getTime();
        T h = grid.dx();
        
        T sumSq = T(0);
        for (int i = 0; i < grid.numNodes(); ++i) {
            T err = sol[i] - exact(grid.x(i), t);
            T weight = (i == 0 || i == grid.numNodes() - 1) ? h / T(2) : h;
            sumSq += weight * err * err;
        }
        return std::sqrt(sumSq);
    }
    
    /**
     * @brief Compute L∞ error for 2D heat solver
     */
    template<typename T, typename F>
    T heatErrorLInf2D(const HeatSolver2D<T>& solver, F&& exact) {
        const auto& sol = solver.getSolution();
        const auto& grid = solver.getGrid();
        T t = solver.getTime();
        
        T maxErr = T(0);
        grid.forEachNode([&](int i, int j, T x, T y) {
            T err = std::abs(sol[grid.index(i, j)] - exact(x, y, t));
            maxErr = std::max(maxErr, err);
        });
        return maxErr;
    }

} // namespace MML::PDE

#endif // MML_PDE_HEAT_SOLVER_H
