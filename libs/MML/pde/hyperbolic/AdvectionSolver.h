///////////////////////////////////////////////////////////////////////////////////////////
// AdvectionSolver.h - Finite Difference Solver for Advection Equations
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary - PDE Solver Module
//
// Solves first-order hyperbolic PDEs of the form:
//   ∂u/∂t + c·∂u/∂x = 0        in Ω × (0,T]     (Linear advection)
//   ∂u/∂t + a·∇u = 0           (Multi-dimensional advection)
//
// with initial condition u(x, 0) = u₀(x) and appropriate boundary conditions.
//
// The advection equation models pure transport/convection without diffusion.
// The solution translates: u(x, t) = u₀(x - ct)
//
// Numerical Schemes:
// - Upwind (First-order): Stable, but diffusive
// - Lax-Friedrichs: Simple, stable, diffusive
// - Lax-Wendroff: Second-order, some dispersion
// - Beam-Warming: Second-order upwind
// - FTCS: Centered differences - UNCONDITIONALLY UNSTABLE (for reference only)
//
// CFL Stability Condition: |c|·Δt/h ≤ 1
//
// Features:
// - 1D and 2D advection solvers
// - Multiple numerical schemes
// - Periodic and inflow/outflow boundary conditions
// - Mass conservation monitoring
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_ADVECTION_SOLVER_H
#define MML_PDE_ADVECTION_SOLVER_H

#include <functional>
#include <cmath>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <numeric>

#include "../grid/Grid.h"
#include "../grid/Grid1D.h"
#include "../grid/Grid2D.h"
#include "../grid/BoundaryConditions.h"

namespace MML::PDE
{
    ///////////////////////////////////////////////////////////////////////
    ///                   Advection Equation Schemes                    ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Numerical schemes for advection equations
     */
    enum class AdvectionScheme {
        Upwind,          ///< First-order upwind - stable, O(h) diffusive
        LaxFriedrichs,   ///< First-order centered with averaging - simple, diffusive
        LaxWendroff,     ///< Second-order - less diffusion, some dispersion (wiggles)
        BeamWarming,     ///< Second-order upwind - alternative to Lax-Wendroff
        FTCS             ///< Forward Time, Centered Space - UNSTABLE! (for demonstration)
    };

    /**
     * @brief Result of an advection equation solve
     */
    template<typename T>
    struct AdvectionSolveResult {
        bool stable;              ///< Whether solution remained stable
        int steps;                ///< Number of time steps taken
        T finalTime;              ///< Final simulation time reached
        T maxValue;               ///< Maximum value at final time
        T minValue;               ///< Minimum value at final time
        T totalMass;              ///< Integral of u over domain (conservation check)
        T initialMass;            ///< Initial total mass
        T massError;              ///< Relative mass error |M - M₀|/M₀
        T maxAbsValue;            ///< Maximum absolute value (for oscillation detection)
        std::string message;      ///< Status message
    };

    ///////////////////////////////////////////////////////////////////////
    ///                    1D Advection Solver                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 1D linear advection equation: ∂u/∂t + c·∂u/∂x = 0
     * 
     * The advection equation describes transport of a quantity u at constant
     * velocity c. The exact solution is u(x, t) = u₀(x - ct), i.e., the 
     * initial profile translates without changing shape.
     * 
     * Key numerical challenges:
     * - Standard centered differences are unconditionally unstable
     * - Upwinding is needed for stability
     * - Numerical diffusion smears sharp features
     * - Numerical dispersion causes spurious oscillations
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class AdvectionSolver1D {
    private:
        Grid1D<T> grid_;
        T velocity_;                           // Advection velocity c
        T currentTime_;
        std::vector<T> solution_;
        std::function<void(T, const std::vector<T>&)> observer_;
        T initialMass_;
        bool periodic_;                        // Use periodic boundary conditions
        
    public:
        /**
         * @brief Construct advection solver
         * @param grid Spatial grid
         * @param velocity Advection velocity c (can be positive or negative)
         * @param periodic Use periodic boundary conditions (default: true)
         */
        AdvectionSolver1D(const Grid1D<T>& grid, T velocity, bool periodic = true)
            : grid_(grid), velocity_(velocity), currentTime_(T(0)),
              solution_(grid.numNodes(), T(0)), initialMass_(T(0)), periodic_(periodic) {
        }
        
        /**
         * @brief Set initial condition u(x, 0) = u0(x)
         */
        void setInitialCondition(std::function<T(T)> u0) {
            for (int i = 0; i < grid_.numNodes(); ++i) {
                solution_[i] = u0(grid_.x(i));
            }
            currentTime_ = T(0);
            initialMass_ = computeMass();
        }
        
        /**
         * @brief Set observer for solution snapshots
         */
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        /**
         * @brief Enable/disable periodic boundary conditions
         */
        void setPeriodic(bool periodic) {
            periodic_ = periodic;
        }
        
        T getTime() const { return currentTime_; }
        const std::vector<T>& getSolution() const { return solution_; }
        const Grid1D<T>& getGrid() const { return grid_; }
        T getVelocity() const { return velocity_; }
        
        /**
         * @brief Compute CFL stability limit
         * @return Maximum stable time step: Δt_max = h/|c|
         */
        T computeCFLLimit() const {
            if (velocity_ == T(0)) return std::numeric_limits<T>::max();
            return grid_.dx() / std::abs(velocity_);
        }
        
        /**
         * @brief Compute Courant number |c|·Δt/h
         */
        T computeCourantNumber(T dt) const {
            return std::abs(velocity_) * dt / grid_.dx();
        }
        
        /**
         * @brief Check if time step satisfies CFL condition
         */
        bool isStable(T dt) const {
            return computeCourantNumber(dt) <= T(1);
        }
        
        /**
         * @brief Compute total mass (integral of u)
         */
        T computeMass() const {
            T h = grid_.dx();
            T mass = T(0);
            for (int i = 0; i < grid_.numNodes(); ++i) {
                T weight = (i == 0 || i == grid_.numNodes() - 1) ? h / T(2) : h;
                mass += weight * solution_[i];
            }
            return mass;
        }
        
        /**
         * @brief Perform one time step
         * @param dt Time step size
         * @param scheme Numerical scheme to use
         * @return true if step was stable
         */
        bool step(T dt, AdvectionScheme scheme = AdvectionScheme::Upwind) {
            switch (scheme) {
                case AdvectionScheme::Upwind:
                    return stepUpwind(dt);
                case AdvectionScheme::LaxFriedrichs:
                    return stepLaxFriedrichs(dt);
                case AdvectionScheme::LaxWendroff:
                    return stepLaxWendroff(dt);
                case AdvectionScheme::BeamWarming:
                    return stepBeamWarming(dt);
                case AdvectionScheme::FTCS:
                    return stepFTCS(dt);  // Warning: unstable!
                default:
                    return stepUpwind(dt);
            }
        }
        
        /**
         * @brief Solve until final time
         * @param finalTime Target simulation time
         * @param dt Time step size
         * @param scheme Numerical scheme
         * @return Solve result with statistics
         */
        AdvectionSolveResult<T> solve(T finalTime, T dt, AdvectionScheme scheme = AdvectionScheme::Upwind) {
            AdvectionSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            result.initialMass = initialMass_;
            
            // Check CFL condition
            T courant = computeCourantNumber(dt);
            if (courant > T(1) && scheme != AdvectionScheme::FTCS) {
                result.message = "Warning: CFL condition violated (r = " + 
                                std::to_string(courant) + ")";
            }
            
            if (scheme == AdvectionScheme::FTCS) {
                result.message = "Warning: FTCS scheme is unconditionally unstable!";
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
                    result.message = "Step failed at t = " + std::to_string(currentTime_);
                    break;
                }
                
                result.steps++;
                
                // Check for NaN/Inf or blow-up
                T maxAbs = T(0);
                for (const auto& u : solution_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged (NaN/Inf) at t = " + 
                                        std::to_string(currentTime_);
                        break;
                    }
                    maxAbs = std::max(maxAbs, std::abs(u));
                }
                
                // Detect blow-up (solution growing much larger than initial)
                if (maxAbs > T(1000) * (std::abs(initialMass_) + T(1))) {
                    result.stable = false;
                    result.message = "Solution blowing up at t = " + std::to_string(currentTime_);
                    break;
                }
                
                if (!result.stable) break;
                
                // Call observer
                if (observer_) {
                    observer_(currentTime_, solution_);
                }
            }
            
            // Compute statistics
            result.finalTime = currentTime_;
            result.maxValue = *std::max_element(solution_.begin(), solution_.end());
            result.minValue = *std::min_element(solution_.begin(), solution_.end());
            result.totalMass = computeMass();
            result.massError = std::abs(result.totalMass - result.initialMass) /
                              (std::abs(result.initialMass) + T(1e-15));
            result.maxAbsValue = T(0);
            for (const auto& u : solution_) {
                result.maxAbsValue = std::max(result.maxAbsValue, std::abs(u));
            }
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        /**
         * @brief Get index with periodic wrapping
         */
        int periodicIndex(int i) const {
            int n = grid_.numNodes();
            if (periodic_) {
                // Wrap around (exclude last point which equals first for periodic)
                int np = n - 1;  // Number of unique points
                while (i < 0) i += np;
                while (i >= np) i -= np;
            } else {
                i = std::max(0, std::min(n - 1, i));
            }
            return i;
        }
        
        /**
         * @brief First-order upwind scheme
         * 
         * For c > 0 (rightward flow): u_i^{n+1} = u_i^n - r·(u_i^n - u_{i-1}^n)
         * For c < 0 (leftward flow):  u_i^{n+1} = u_i^n - r·(u_{i+1}^n - u_i^n)
         * 
         * Uses information from upwind direction (where flow comes from).
         * Stable for |r| ≤ 1. First-order accurate, introduces numerical diffusion.
         */
        bool stepUpwind(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = velocity_ * dt / h;  // Courant number (signed)
            
            std::vector<T> u_new(n);
            
            if (velocity_ >= T(0)) {
                // Flow to the right - use left-biased stencil
                for (int i = 0; i < n; ++i) {
                    int im1 = periodicIndex(i - 1);
                    u_new[i] = solution_[i] - r * (solution_[i] - solution_[im1]);
                }
            } else {
                // Flow to the left - use right-biased stencil
                for (int i = 0; i < n; ++i) {
                    int ip1 = periodicIndex(i + 1);
                    u_new[i] = solution_[i] - r * (solution_[ip1] - solution_[i]);
                }
            }
            
            // Handle non-periodic boundaries
            if (!periodic_) {
                if (velocity_ > T(0)) {
                    // Inflow at left boundary - keep boundary value or use specified BC
                    // For now, extrapolate
                } else {
                    // Inflow at right boundary
                }
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
        
        /**
         * @brief Lax-Friedrichs scheme
         * 
         * u_i^{n+1} = (u_{i+1}^n + u_{i-1}^n)/2 - (r/2)·(u_{i+1}^n - u_{i-1}^n)
         * 
         * Averages neighbors before applying centered difference.
         * Stable for |r| ≤ 1. Very diffusive.
         */
        bool stepLaxFriedrichs(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = velocity_ * dt / h;
            
            std::vector<T> u_new(n);
            
            for (int i = 0; i < n; ++i) {
                int im1 = periodicIndex(i - 1);
                int ip1 = periodicIndex(i + 1);
                
                T avg = T(0.5) * (solution_[ip1] + solution_[im1]);
                T flux = T(0.5) * r * (solution_[ip1] - solution_[im1]);
                u_new[i] = avg - flux;
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
        
        /**
         * @brief Lax-Wendroff scheme
         * 
         * u_i^{n+1} = u_i^n - (r/2)·(u_{i+1}^n - u_{i-1}^n) 
         *                   + (r²/2)·(u_{i+1}^n - 2u_i^n + u_{i-1}^n)
         * 
         * Second-order accurate in both space and time.
         * Stable for |r| ≤ 1. Less diffusive than upwind but can produce
         * spurious oscillations (dispersion) near discontinuities.
         */
        bool stepLaxWendroff(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = velocity_ * dt / h;
            T r2 = r * r;
            
            std::vector<T> u_new(n);
            
            for (int i = 0; i < n; ++i) {
                int im1 = periodicIndex(i - 1);
                int ip1 = periodicIndex(i + 1);
                
                // First-order centered flux term
                T flux1 = T(0.5) * r * (solution_[ip1] - solution_[im1]);
                
                // Second-order correction (diffusion-like)
                T flux2 = T(0.5) * r2 * (solution_[ip1] - T(2) * solution_[i] + solution_[im1]);
                
                u_new[i] = solution_[i] - flux1 + flux2;
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
        
        /**
         * @brief Beam-Warming scheme (second-order upwind)
         * 
         * For c > 0:
         * u_i^{n+1} = u_i^n - (r/2)·(3u_i^n - 4u_{i-1}^n + u_{i-2}^n)
         *                   + (r²/2)·(u_i^n - 2u_{i-1}^n + u_{i-2}^n)
         * 
         * Second-order accurate with upwind bias.
         * Less oscillatory than Lax-Wendroff for smooth solutions.
         */
        bool stepBeamWarming(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = velocity_ * dt / h;
            T r2 = r * r;
            
            std::vector<T> u_new(n);
            
            if (velocity_ >= T(0)) {
                for (int i = 0; i < n; ++i) {
                    int im1 = periodicIndex(i - 1);
                    int im2 = periodicIndex(i - 2);
                    
                    T flux1 = T(0.5) * r * (T(3) * solution_[i] - T(4) * solution_[im1] + solution_[im2]);
                    T flux2 = T(0.5) * r2 * (solution_[i] - T(2) * solution_[im1] + solution_[im2]);
                    
                    u_new[i] = solution_[i] - flux1 + flux2;
                }
            } else {
                for (int i = 0; i < n; ++i) {
                    int ip1 = periodicIndex(i + 1);
                    int ip2 = periodicIndex(i + 2);
                    
                    T flux1 = T(0.5) * r * (-T(3) * solution_[i] + T(4) * solution_[ip1] - solution_[ip2]);
                    T flux2 = T(0.5) * r2 * (solution_[i] - T(2) * solution_[ip1] + solution_[ip2]);
                    
                    u_new[i] = solution_[i] - flux1 + flux2;
                }
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
        
        /**
         * @brief Forward Time, Centered Space (FTCS) - UNSTABLE!
         * 
         * u_i^{n+1} = u_i^n - (r/2)·(u_{i+1}^n - u_{i-1}^n)
         * 
         * This scheme is UNCONDITIONALLY UNSTABLE for the advection equation!
         * Included only for educational purposes to demonstrate instability.
         */
        bool stepFTCS(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = velocity_ * dt / h;
            
            std::vector<T> u_new(n);
            
            for (int i = 0; i < n; ++i) {
                int im1 = periodicIndex(i - 1);
                int ip1 = periodicIndex(i + 1);
                
                u_new[i] = solution_[i] - T(0.5) * r * (solution_[ip1] - solution_[im1]);
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                    2D Advection Solver                          ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 2D linear advection equation: ∂u/∂t + a·∂u/∂x + b·∂u/∂y = 0
     * 
     * Models transport in 2D at constant velocity (a, b).
     * 
     * CFL Stability Condition: |a|·Δt/hx + |b|·Δt/hy ≤ 1
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class AdvectionSolver2D {
    private:
        Grid2D<T> grid_;
        T velocityX_;                          // x-component of velocity
        T velocityY_;                          // y-component of velocity
        T currentTime_;
        std::vector<T> solution_;
        std::function<void(T, const std::vector<T>&)> observer_;
        T initialMass_;
        bool periodicX_;
        bool periodicY_;
        
    public:
        /**
         * @brief Construct 2D advection solver
         * @param grid 2D spatial grid
         * @param vx x-component of advection velocity
         * @param vy y-component of advection velocity
         * @param periodicX Use periodic BCs in x-direction
         * @param periodicY Use periodic BCs in y-direction
         */
        AdvectionSolver2D(const Grid2D<T>& grid, T vx, T vy, 
                          bool periodicX = true, bool periodicY = true)
            : grid_(grid), velocityX_(vx), velocityY_(vy), currentTime_(T(0)),
              solution_(grid.numNodes(), T(0)), initialMass_(T(0)),
              periodicX_(periodicX), periodicY_(periodicY) {
        }
        
        /**
         * @brief Set initial condition u(x, y, 0) = u0(x, y)
         */
        void setInitialCondition(std::function<T(T, T)> u0) {
            for (int j = 0; j < grid_.ny(); ++j) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    solution_[grid_.index(i, j)] = u0(grid_.x(i), grid_.y(j));
                }
            }
            currentTime_ = T(0);
            initialMass_ = computeMass();
        }
        
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        T getTime() const { return currentTime_; }
        const std::vector<T>& getSolution() const { return solution_; }
        const Grid2D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief Compute CFL stability limit
         */
        T computeCFLLimit() const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T vxAbs = std::abs(velocityX_);
            T vyAbs = std::abs(velocityY_);
            if (vxAbs + vyAbs < T(1e-15)) return std::numeric_limits<T>::max();
            return T(1) / (vxAbs / hx + vyAbs / hy);
        }
        
        /**
         * @brief Compute Courant number
         */
        T computeCourantNumber(T dt) const {
            return std::abs(velocityX_) * dt / grid_.dx() + 
                   std::abs(velocityY_) * dt / grid_.dy();
        }
        
        bool isStable(T dt) const {
            return computeCourantNumber(dt) <= T(1);
        }
        
        /**
         * @brief Compute total mass
         */
        T computeMass() const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T mass = T(0);
            for (const auto& u : solution_) {
                mass += u;
            }
            return mass * hx * hy;
        }
        
        /**
         * @brief Perform one time step using dimensional splitting (upwind)
         */
        bool step(T dt, AdvectionScheme scheme = AdvectionScheme::Upwind) {
            // Dimensional splitting: first x-sweep, then y-sweep
            return stepDimensionalSplit(dt, scheme);
        }
        
        /**
         * @brief Solve until final time
         */
        AdvectionSolveResult<T> solve(T finalTime, T dt, AdvectionScheme scheme = AdvectionScheme::Upwind) {
            AdvectionSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            result.initialMass = initialMass_;
            
            if (!isStable(dt)) {
                result.message = "Warning: CFL condition may be violated";
            }
            
            if (observer_) {
                observer_(currentTime_, solution_);
            }
            
            while (currentTime_ < finalTime - dt * T(0.5)) {
                if (!step(dt, scheme)) {
                    result.stable = false;
                    break;
                }
                result.steps++;
                
                for (const auto& u : solution_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged";
                        break;
                    }
                }
                if (!result.stable) break;
                
                if (observer_) {
                    observer_(currentTime_, solution_);
                }
            }
            
            result.finalTime = currentTime_;
            result.maxValue = *std::max_element(solution_.begin(), solution_.end());
            result.minValue = *std::min_element(solution_.begin(), solution_.end());
            result.totalMass = computeMass();
            result.massError = std::abs(result.totalMass - result.initialMass) /
                              (std::abs(result.initialMass) + T(1e-15));
            result.maxAbsValue = T(0);
            for (const auto& u : solution_) {
                result.maxAbsValue = std::max(result.maxAbsValue, std::abs(u));
            }
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        int periodicIndexX(int i) const {
            int nx = grid_.nx();
            if (periodicX_) {
                int np = nx - 1;
                while (i < 0) i += np;
                while (i >= np) i -= np;
            } else {
                i = std::max(0, std::min(nx - 1, i));
            }
            return i;
        }
        
        int periodicIndexY(int j) const {
            int ny = grid_.ny();
            if (periodicY_) {
                int np = ny - 1;
                while (j < 0) j += np;
                while (j >= np) j -= np;
            } else {
                j = std::max(0, std::min(ny - 1, j));
            }
            return j;
        }
        
        /**
         * @brief Dimensional splitting with upwind
         */
        bool stepDimensionalSplit(T dt, AdvectionScheme scheme) {
            int nx = grid_.nx();
            int ny = grid_.ny();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx = velocityX_ * dt / hx;
            T ry = velocityY_ * dt / hy;
            
            std::vector<T> u_new(solution_.size());
            
            // Combined x and y update (operator splitting)
            for (int j = 0; j < ny; ++j) {
                for (int i = 0; i < nx; ++i) {
                    int idx = grid_.index(i, j);
                    
                    // X-direction upwind
                    T fluxX;
                    if (velocityX_ >= T(0)) {
                        int im1 = periodicIndexX(i - 1);
                        fluxX = rx * (solution_[idx] - solution_[grid_.index(im1, j)]);
                    } else {
                        int ip1 = periodicIndexX(i + 1);
                        fluxX = rx * (solution_[grid_.index(ip1, j)] - solution_[idx]);
                    }
                    
                    // Y-direction upwind
                    T fluxY;
                    if (velocityY_ >= T(0)) {
                        int jm1 = periodicIndexY(j - 1);
                        fluxY = ry * (solution_[idx] - solution_[grid_.index(i, jm1)]);
                    } else {
                        int jp1 = periodicIndexY(j + 1);
                        fluxY = ry * (solution_[grid_.index(i, jp1)] - solution_[idx]);
                    }
                    
                    u_new[idx] = solution_[idx] - fluxX - fluxY;
                }
            }
            
            solution_ = u_new;
            currentTime_ += dt;
            return true;
        }
    };

} // namespace MML::PDE

#endif // MML_PDE_ADVECTION_SOLVER_H
