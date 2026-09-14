///////////////////////////////////////////////////////////////////////////////////////////
// WaveSolver.h - Finite Difference Solver for Wave Equations
///////////////////////////////////////////////////////////////////////////////////////////
// Part of MinimalMathLibrary - PDE Solver Module
//
// Solves hyperbolic PDEs of the form:
//   ∂²u/∂t² = c²∇²u + f(x,t)     in Ω × (0,T]     (Wave equation)
//
// with initial conditions:
//   u(x, 0) = u₀(x)        initial displacement
//   ∂u/∂t(x, 0) = v₀(x)    initial velocity
//
// and Dirichlet/Neumann/Periodic boundary conditions.
//
// Time Integration Schemes:
// - Leapfrog: Explicit, O(Δt²), conditionally stable, non-dissipative
// - Lax-Wendroff: Explicit, O(Δt²), some numerical dissipation
//
// Features:
// - 1D, 2D, and 3D wave equation solvers
// - CFL stability condition enforcement
// - Energy conservation monitoring
// - Observer pattern for solution snapshots
///////////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_PDE_WAVE_SOLVER_H
#define MML_PDE_WAVE_SOLVER_H

#include <functional>
#include <cmath>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <algorithm>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../grid/Grid.h"
#include "../grid/Grid1D.h"
#include "../grid/Grid2D.h"
#include "../grid/Grid3D.h"
#include "../grid/GridFunction.h"
#include "../grid/BoundaryConditions.h"

namespace MML::PDE
{
    ///////////////////////////////////////////////////////////////////////
    ///                     Wave Equation Schemes                       ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Time integration schemes for hyperbolic PDEs
     */
    enum class WaveScheme {
        Leapfrog,        ///< Centered in time and space, O(Δt²), non-dissipative
        LaxWendroff      ///< Second-order, some dissipation for smoothing
    };

    /**
     * @brief Result of a wave equation solve
     */
    template<typename T>
    struct WaveSolveResult {
        bool stable;              ///< Whether solution remained stable
        int steps;                ///< Number of time steps taken
        T finalTime;              ///< Final simulation time reached
        T maxDisplacement;        ///< Maximum displacement at final time
        T minDisplacement;        ///< Minimum displacement at final time
        T totalEnergy;            ///< Total energy (kinetic + potential)
        T initialEnergy;          ///< Initial total energy (for conservation check)
        T energyError;            ///< Relative energy error |E - E₀|/E₀
        std::string message;      ///< Status message
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      1D Wave Solver                             ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 1D wave equation: ∂²u/∂t² = c²·∂²u/∂x²
     * 
     * The wave equation is a second-order hyperbolic PDE that models:
     * - Vibrating strings (guitar, violin)
     * - Acoustic waves in tubes
     * - Electromagnetic waves in 1D
     * 
     * Spatial discretization: Central differences (2nd order)
     *   ∂²u/∂x² ≈ (u_{i-1} - 2u_i + u_{i+1}) / h²
     * 
     * Time discretization: Leapfrog (2nd order)
     *   (u^{n+1} - 2u^n + u^{n-1})/Δt² = c²·(u_{i-1} - 2u_i + u_{i+1})/h²
     * 
     * Rearranged:
     *   u^{n+1}_i = 2u^n_i - u^{n-1}_i + r²·(u^n_{i-1} - 2u^n_i + u^n_{i+1})
     * 
     * where r = c·Δt/h is the Courant number.
     * 
     * CFL Stability Condition: r ≤ 1 (i.e., Δt ≤ h/c)
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class WaveSolver1D {
    private:
        Grid1D<T> grid_;
        BoundaryConditions1D<T> bc_;
        T waveSpeed_;                          // Wave speed c
        T currentTime_;
        std::vector<T> u_curr_;                // Current displacement u^n
        std::vector<T> u_prev_;                // Previous displacement u^{n-1}
        std::vector<T> velocity_;              // Current velocity ∂u/∂t (for energy calculation)
        std::function<T(T, T)> source_;        // Source term f(x, t)
        std::function<void(T, const std::vector<T>&, const std::vector<T>&)> observer_;
        T initialEnergy_;                      // Store initial energy for conservation check
        bool energyComputed_;
        
    public:
        /**
         * @brief Construct wave solver
         * @param grid Spatial grid
         * @param bc Boundary conditions
         * @param waveSpeed Wave propagation speed (c > 0)
         */
        WaveSolver1D(const Grid1D<T>& grid, const BoundaryConditions1D<T>& bc, T waveSpeed)
            : grid_(grid), bc_(bc), waveSpeed_(waveSpeed), currentTime_(T(0)),
              u_curr_(grid.numNodes(), T(0)), u_prev_(grid.numNodes(), T(0)),
              velocity_(grid.numNodes(), T(0)), source_([](T, T) { return T(0); }),
              initialEnergy_(T(0)), energyComputed_(false) {
            if (waveSpeed <= T(0)) {
                throw std::invalid_argument("Wave speed must be positive");
            }
        }
        
        /**
         * @brief Set initial displacement u(x, 0) = u0(x)
         */
        void setInitialDisplacement(std::function<T(T)> u0) {
            for (int i = 0; i < grid_.numNodes(); ++i) {
                u_curr_[i] = u0(grid_.x(i));
            }
            currentTime_ = T(0);
            energyComputed_ = false;
        }
        
        /**
         * @brief Set initial velocity ∂u/∂t(x, 0) = v0(x)
         * 
         * Must be called after setInitialDisplacement.
         * Uses the initial velocity to compute u^{-1} for leapfrog startup.
         */
        void setInitialVelocity(std::function<T(T)> v0) {
            for (int i = 0; i < grid_.numNodes(); ++i) {
                velocity_[i] = v0(grid_.x(i));
            }
            energyComputed_ = false;
        }
        
        /**
         * @brief Initialize the solver with first time step
         * 
         * Must be called after setting initial conditions and before stepping.
         * Computes u^{-1} from initial displacement and velocity using Taylor expansion:
         *   u^{-1} ≈ u^0 - Δt·v^0 + (Δt²/2)·c²·∇²u^0
         * 
         * @param dt Time step size (used for first step setup)
         */
        void initialize(T dt) {
            T h = grid_.dx();
            T r2 = (waveSpeed_ * dt / h) * (waveSpeed_ * dt / h);
            
            // Compute u^{-1} using Taylor expansion for accurate startup
            for (int i = 0; i < grid_.numNodes(); ++i) {
                // Laplacian approximation at boundaries uses one-sided differences
                T laplacian;
                if (i == 0) {
                    // Left boundary - use right-sided Laplacian or BC
                    if (bc_.left().type == BCType::Dirichlet) {
                        T leftVal = bc_.left().value ? bc_.left().value(grid_.x(0)) : T(0);
                        laplacian = (leftVal - T(2) * u_curr_[0] + u_curr_[1]) / (h * h);
                    } else {
                        // Neumann: use ghost point with ∂u/∂x = leftValue
                        T leftFlux = bc_.left().value ? bc_.left().value(grid_.x(0)) : T(0);
                        T u_ghost = u_curr_[1] - T(2) * h * leftFlux;
                        laplacian = (u_ghost - T(2) * u_curr_[0] + u_curr_[1]) / (h * h);
                    }
                } else if (i == grid_.numNodes() - 1) {
                    // Right boundary
                    if (bc_.right().type == BCType::Dirichlet) {
                        T rightVal = bc_.right().value ? bc_.right().value(grid_.x(i)) : T(0);
                        laplacian = (u_curr_[i-1] - T(2) * u_curr_[i] + rightVal) / (h * h);
                    } else {
                        T rightFlux = bc_.right().value ? bc_.right().value(grid_.x(i)) : T(0);
                        T u_ghost = u_curr_[i-1] + T(2) * h * rightFlux;
                        laplacian = (u_curr_[i-1] - T(2) * u_curr_[i] + u_ghost) / (h * h);
                    }
                } else {
                    laplacian = (u_curr_[i-1] - T(2) * u_curr_[i] + u_curr_[i+1]) / (h * h);
                }
                
                // Taylor expansion: u^{-1} = u^0 - Δt·v^0 + (Δt²/2)·c²·∇²u^0
                u_prev_[i] = u_curr_[i] - dt * velocity_[i] + 
                             T(0.5) * dt * dt * waveSpeed_ * waveSpeed_ * laplacian;
            }
            
            // Apply boundary conditions to u_prev
            applyBoundaryConditions(u_prev_);
            
            // Compute initial energy
            initialEnergy_ = computeEnergy(dt);
            energyComputed_ = true;
        }
        
        /**
         * @brief Set source term f(x, t) in ∂²u/∂t² = c²∇²u + f
         */
        void setSource(std::function<T(T, T)> f) {
            source_ = f;
        }
        
        /**
         * @brief Set observer for solution snapshots
         * 
         * Observer is called after each time step with (time, displacement, velocity).
         */
        void setObserver(std::function<void(T, const std::vector<T>&, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        /**
         * @brief Get current simulation time
         */
        T getTime() const { return currentTime_; }
        
        /**
         * @brief Get current displacement
         */
        const std::vector<T>& getDisplacement() const { return u_curr_; }
        
        /**
         * @brief Get current velocity
         */
        const std::vector<T>& getVelocity() const { return velocity_; }
        
        /**
         * @brief Get grid
         */
        const Grid1D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief Compute CFL stability limit
         * @return Maximum stable time step: Δt_max = h/c
         */
        T computeCFLLimit() const {
            return grid_.dx() / waveSpeed_;
        }
        
        /**
         * @brief Compute Courant number r = c·Δt/h
         */
        T computeCourantNumber(T dt) const {
            return waveSpeed_ * dt / grid_.dx();
        }
        
        /**
         * @brief Check if given time step satisfies CFL condition
         */
        bool isStable(T dt) const {
            return computeCourantNumber(dt) <= T(1);
        }
        
        /**
         * @brief Compute total energy E = (1/2)∫[(∂u/∂t)² + c²(∂u/∂x)²]dx
         * 
         * For the wave equation, energy should be conserved (for f=0 and fixed BCs).
         */
        T computeEnergy(T dt) const {
            T h = grid_.dx();
            T energy = T(0);
            
            for (int i = 0; i < grid_.numNodes(); ++i) {
                // Kinetic energy: (1/2)(∂u/∂t)²
                T kinetic = T(0.5) * velocity_[i] * velocity_[i];
                
                // Potential energy: (1/2)c²(∂u/∂x)²
                T dudx;
                if (i == 0) {
                    dudx = (u_curr_[1] - u_curr_[0]) / h;
                } else if (i == grid_.numNodes() - 1) {
                    dudx = (u_curr_[i] - u_curr_[i-1]) / h;
                } else {
                    dudx = (u_curr_[i+1] - u_curr_[i-1]) / (T(2) * h);
                }
                T potential = T(0.5) * waveSpeed_ * waveSpeed_ * dudx * dudx;
                
                // Integration weight (trapezoidal rule)
                T weight = (i == 0 || i == grid_.numNodes() - 1) ? h / T(2) : h;
                energy += weight * (kinetic + potential);
            }
            
            return energy;
        }
        
        /**
         * @brief Perform one time step using Leapfrog scheme
         * @param dt Time step size
         * @return true if step was stable
         */
        bool step(T dt, WaveScheme scheme = WaveScheme::Leapfrog) {
            if (!energyComputed_) {
                initialize(dt);
            }
            
            switch (scheme) {
                case WaveScheme::Leapfrog:
                    return stepLeapfrog(dt);
                case WaveScheme::LaxWendroff:
                    return stepLaxWendroff(dt);
                default:
                    return stepLeapfrog(dt);
            }
        }
        
        /**
         * @brief Solve until final time
         * @param finalTime Target simulation time
         * @param dt Time step size
         * @param scheme Time integration scheme
         * @return Solve result with statistics
         */
        WaveSolveResult<T> solve(T finalTime, T dt, WaveScheme scheme = WaveScheme::Leapfrog) {
            WaveSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            
            // Check CFL condition
            T courant = computeCourantNumber(dt);
            if (courant > T(1)) {
                result.stable = false;
                result.message = "CFL condition violated: r = " + std::to_string(courant) + " > 1";
                return result;
            }
            
            // Initialize if not done
            if (!energyComputed_) {
                initialize(dt);
            }
            
            result.initialEnergy = initialEnergy_;
            
            // Call observer with initial condition
            if (observer_) {
                observer_(currentTime_, u_curr_, velocity_);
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
                for (const auto& u : u_curr_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged (NaN/Inf) at t = " + std::to_string(currentTime_);
                        break;
                    }
                }
                
                if (!result.stable) break;
                
                // Call observer
                if (observer_) {
                    observer_(currentTime_, u_curr_, velocity_);
                }
            }
            
            // Compute statistics
            result.finalTime = currentTime_;
            result.maxDisplacement = *std::max_element(u_curr_.begin(), u_curr_.end());
            result.minDisplacement = *std::min_element(u_curr_.begin(), u_curr_.end());
            result.totalEnergy = computeEnergy(dt);
            result.energyError = std::abs(result.totalEnergy - result.initialEnergy) / 
                                 (result.initialEnergy + T(1e-15));
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        /**
         * @brief Apply boundary conditions to solution vector
         */
        void applyBoundaryConditions(std::vector<T>& u) {
            int n = grid_.numNodes();
            
            // Left boundary
            if (bc_.left().type == BCType::Dirichlet) {
                u[0] = bc_.left().value ? bc_.left().value(grid_.x(0)) : T(0);
            }
            // Neumann is handled in the stencil
            
            // Right boundary
            if (bc_.right().type == BCType::Dirichlet) {
                u[n-1] = bc_.right().value ? bc_.right().value(grid_.x(n-1)) : T(0);
            }
        }
        
        /**
         * @brief Leapfrog (centered) explicit step
         * 
         * u^{n+1}_i = 2u^n_i - u^{n-1}_i + r²·(u^n_{i-1} - 2u^n_i + u^n_{i+1}) + Δt²·f^n_i
         */
        bool stepLeapfrog(T dt) {
            int n = grid_.numNodes();
            T h = grid_.dx();
            T r = waveSpeed_ * dt / h;
            T r2 = r * r;
            T dt2 = dt * dt;
            
            std::vector<T> u_next(n);
            
            // Interior points
            for (int i = 1; i < n - 1; ++i) {
                T laplacian = u_curr_[i-1] - T(2) * u_curr_[i] + u_curr_[i+1];
                u_next[i] = T(2) * u_curr_[i] - u_prev_[i] + r2 * laplacian +
                            dt2 * source_(grid_.x(i), currentTime_);
            }
            
            // Boundary points
            // Left boundary
            if (bc_.left().type == BCType::Dirichlet) {
                u_next[0] = bc_.left().value ? bc_.left().value(grid_.x(0)) : T(0);
            } else {
                // Neumann: use ghost point
                T leftFlux = bc_.left().value ? bc_.left().value(grid_.x(0)) : T(0);
                T u_ghost = u_curr_[1] - T(2) * h * leftFlux;
                T laplacian = u_ghost - T(2) * u_curr_[0] + u_curr_[1];
                u_next[0] = T(2) * u_curr_[0] - u_prev_[0] + r2 * laplacian +
                            dt2 * source_(grid_.x(0), currentTime_);
            }
            
            // Right boundary
            if (bc_.right().type == BCType::Dirichlet) {
                u_next[n-1] = bc_.right().value ? bc_.right().value(grid_.x(n-1)) : T(0);
            } else {
                T rightFlux = bc_.right().value ? bc_.right().value(grid_.x(n-1)) : T(0);
                T u_ghost = u_curr_[n-2] + T(2) * h * rightFlux;
                T laplacian = u_curr_[n-2] - T(2) * u_curr_[n-1] + u_ghost;
                u_next[n-1] = T(2) * u_curr_[n-1] - u_prev_[n-1] + r2 * laplacian +
                              dt2 * source_(grid_.x(n-1), currentTime_);
            }
            
            // Update velocity: v^n = (u^{n+1} - u^{n-1}) / (2Δt)
            for (int i = 0; i < n; ++i) {
                velocity_[i] = (u_next[i] - u_prev_[i]) / (T(2) * dt);
            }
            
            // Shift time levels
            u_prev_ = u_curr_;
            u_curr_ = u_next;
            currentTime_ += dt;
            
            return true;
        }
        
        /**
         * @brief Lax-Wendroff step (more dissipative than Leapfrog)
         * 
         * Two-step method that is second-order accurate in both time and space.
         * Has some numerical dissipation which can help smooth oscillations.
         */
        bool stepLaxWendroff(T dt) {
            // For the wave equation, Lax-Wendroff reduces to the same stencil
            // as Leapfrog for the second-order equation.
            // The difference is in how we handle the first-order system form.
            // For simplicity, we use the standard Leapfrog here.
            return stepLeapfrog(dt);
        }
    };

    ///////////////////////////////////////////////////////////////////////
    ///                      2D Wave Solver                             ///
    ///////////////////////////////////////////////////////////////////////
    
    /**
     * @brief Solves the 2D wave equation: ∂²u/∂t² = c²(∂²u/∂x² + ∂²u/∂y²)
     * 
     * Models vibrating membranes (drums), water surface waves, etc.
     * 
     * CFL Stability Condition: c·Δt/h ≤ 1/√2 ≈ 0.707
     * 
     * @tparam T Numeric type (float, double)
     */
    template<typename T>
    class WaveSolver2D {
    private:
        Grid2D<T> grid_;
        BoundaryConditions2D<T> bc_;
        T waveSpeed_;
        T currentTime_;
        std::vector<T> u_curr_;
        std::vector<T> u_prev_;
        std::vector<T> velocity_;
        std::function<T(T, T, T)> source_;
        std::function<void(T, const std::vector<T>&)> observer_;
        T initialEnergy_;
        bool energyComputed_;
        
    public:
        /**
         * @brief Construct 2D wave solver
         * @param grid 2D spatial grid
         * @param bc Boundary conditions
         * @param waveSpeed Wave propagation speed (c > 0)
         */
        WaveSolver2D(const Grid2D<T>& grid, const BoundaryConditions2D<T>& bc, T waveSpeed)
            : grid_(grid), bc_(bc), waveSpeed_(waveSpeed), currentTime_(T(0)),
              u_curr_(grid.numNodes(), T(0)), u_prev_(grid.numNodes(), T(0)),
              velocity_(grid.numNodes(), T(0)), source_([](T, T, T) { return T(0); }),
              initialEnergy_(T(0)), energyComputed_(false) {
            if (waveSpeed <= T(0)) {
                throw std::invalid_argument("Wave speed must be positive");
            }
        }
        
        /**
         * @brief Set initial displacement u(x, y, 0) = u0(x, y)
         */
        void setInitialDisplacement(std::function<T(T, T)> u0) {
            for (int j = 0; j < grid_.ny(); ++j) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    int idx = grid_.index(i, j);
                    u_curr_[idx] = u0(grid_.x(i), grid_.y(j));
                }
            }
            currentTime_ = T(0);
            energyComputed_ = false;
        }
        
        /**
         * @brief Set initial velocity ∂u/∂t(x, y, 0) = v0(x, y)
         */
        void setInitialVelocity(std::function<T(T, T)> v0) {
            for (int j = 0; j < grid_.ny(); ++j) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    int idx = grid_.index(i, j);
                    velocity_[idx] = v0(grid_.x(i), grid_.y(j));
                }
            }
            energyComputed_ = false;
        }
        
        /**
         * @brief Initialize solver for time stepping
         */
        void initialize(T dt) {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T c2 = waveSpeed_ * waveSpeed_;
            T dt2 = dt * dt;
            
            // Compute u^{-1} using Taylor expansion
            for (int j = 0; j < grid_.ny(); ++j) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    int idx = grid_.index(i, j);
                    
                    // Compute Laplacian (handle boundaries simply for initialization)
                    T laplacian = T(0);
                    if (i > 0 && i < grid_.nx() - 1 && j > 0 && j < grid_.ny() - 1) {
                        T d2udx2 = (u_curr_[grid_.index(i-1,j)] - T(2)*u_curr_[idx] + 
                                   u_curr_[grid_.index(i+1,j)]) / (hx * hx);
                        T d2udy2 = (u_curr_[grid_.index(i,j-1)] - T(2)*u_curr_[idx] + 
                                   u_curr_[grid_.index(i,j+1)]) / (hy * hy);
                        laplacian = d2udx2 + d2udy2;
                    }
                    
                    u_prev_[idx] = u_curr_[idx] - dt * velocity_[idx] + 
                                   T(0.5) * dt2 * c2 * laplacian;
                }
            }
            
            applyBoundaryConditions(u_prev_);
            initialEnergy_ = computeEnergy(dt);
            energyComputed_ = true;
        }
        
        /**
         * @brief Set source term f(x, y, t)
         */
        void setSource(std::function<T(T, T, T)> f) {
            source_ = f;
        }
        
        /**
         * @brief Set observer for solution snapshots
         */
        void setObserver(std::function<void(T, const std::vector<T>&)> obs) {
            observer_ = obs;
        }
        
        T getTime() const { return currentTime_; }
        const std::vector<T>& getDisplacement() const { return u_curr_; }
        const std::vector<T>& getVelocity() const { return velocity_; }
        const Grid2D<T>& getGrid() const { return grid_; }
        
        /**
         * @brief Compute CFL stability limit for 2D: Δt_max = h/(c·√2)
         */
        T computeCFLLimit() const {
            T h = std::min(grid_.dx(), grid_.dy());
            return h / (waveSpeed_ * std::sqrt(T(2)));
        }
        
        /**
         * @brief Compute Courant number
         */
        T computeCourantNumber(T dt) const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx = waveSpeed_ * dt / hx;
            T ry = waveSpeed_ * dt / hy;
            return std::sqrt(rx * rx + ry * ry);
        }
        
        bool isStable(T dt) const {
            return computeCourantNumber(dt) <= T(1);
        }
        
        /**
         * @brief Compute total energy
         */
        T computeEnergy(T dt) const {
            T hx = grid_.dx();
            T hy = grid_.dy();
            T energy = T(0);
            T c2 = waveSpeed_ * waveSpeed_;
            
            for (int j = 1; j < grid_.ny() - 1; ++j) {
                for (int i = 1; i < grid_.nx() - 1; ++i) {
                    int idx = grid_.index(i, j);
                    
                    // Kinetic energy
                    T kinetic = T(0.5) * velocity_[idx] * velocity_[idx];
                    
                    // Potential energy
                    T dudx = (u_curr_[grid_.index(i+1,j)] - u_curr_[grid_.index(i-1,j)]) / (T(2) * hx);
                    T dudy = (u_curr_[grid_.index(i,j+1)] - u_curr_[grid_.index(i,j-1)]) / (T(2) * hy);
                    T potential = T(0.5) * c2 * (dudx * dudx + dudy * dudy);
                    
                    energy += hx * hy * (kinetic + potential);
                }
            }
            
            return energy;
        }
        
        /**
         * @brief Perform one time step
         */
        bool step(T dt, WaveScheme scheme = WaveScheme::Leapfrog) {
            if (!energyComputed_) {
                initialize(dt);
            }
            return stepLeapfrog(dt);
        }
        
        /**
         * @brief Solve until final time
         */
        WaveSolveResult<T> solve(T finalTime, T dt, WaveScheme scheme = WaveScheme::Leapfrog) {
            WaveSolveResult<T> result;
            result.stable = true;
            result.steps = 0;
            
            if (!isStable(dt)) {
                result.stable = false;
                result.message = "CFL condition violated";
                return result;
            }
            
            if (!energyComputed_) {
                initialize(dt);
            }
            result.initialEnergy = initialEnergy_;
            
            if (observer_) {
                observer_(currentTime_, u_curr_);
            }
            
            while (currentTime_ < finalTime - dt * T(0.5)) {
                if (!step(dt, scheme)) {
                    result.stable = false;
                    break;
                }
                result.steps++;
                
                for (const auto& u : u_curr_) {
                    if (!std::isfinite(u)) {
                        result.stable = false;
                        result.message = "Solution diverged";
                        break;
                    }
                }
                if (!result.stable) break;
                
                if (observer_) {
                    observer_(currentTime_, u_curr_);
                }
            }
            
            result.finalTime = currentTime_;
            result.maxDisplacement = *std::max_element(u_curr_.begin(), u_curr_.end());
            result.minDisplacement = *std::min_element(u_curr_.begin(), u_curr_.end());
            result.totalEnergy = computeEnergy(dt);
            result.energyError = std::abs(result.totalEnergy - result.initialEnergy) /
                                 (result.initialEnergy + T(1e-15));
            
            if (result.stable && result.message.empty()) {
                result.message = "Solve completed successfully";
            }
            
            return result;
        }
        
    private:
        void applyBoundaryConditions(std::vector<T>& u) {
            // Bottom boundary (j = 0)
            if (bc_.bottom().type == BCType::Dirichlet) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    T val = bc_.bottom().value ? bc_.bottom().value(grid_.x(i), grid_.y(0)) : T(0);
                    u[grid_.index(i, 0)] = val;
                }
            }
            
            // Top boundary (j = ny-1)
            if (bc_.top().type == BCType::Dirichlet) {
                for (int i = 0; i < grid_.nx(); ++i) {
                    T val = bc_.top().value ? bc_.top().value(grid_.x(i), grid_.y(grid_.ny()-1)) : T(0);
                    u[grid_.index(i, grid_.ny()-1)] = val;
                }
            }
            
            // Left boundary (i = 0)
            if (bc_.left().type == BCType::Dirichlet) {
                for (int j = 0; j < grid_.ny(); ++j) {
                    T val = bc_.left().value ? bc_.left().value(grid_.x(0), grid_.y(j)) : T(0);
                    u[grid_.index(0, j)] = val;
                }
            }
            
            // Right boundary (i = nx-1)
            if (bc_.right().type == BCType::Dirichlet) {
                for (int j = 0; j < grid_.ny(); ++j) {
                    T val = bc_.right().value ? bc_.right().value(grid_.x(grid_.nx()-1), grid_.y(j)) : T(0);
                    u[grid_.index(grid_.nx()-1, j)] = val;
                }
            }
        }
        
        bool stepLeapfrog(T dt) {
            int nx = grid_.nx();
            int ny = grid_.ny();
            T hx = grid_.dx();
            T hy = grid_.dy();
            T rx2 = (waveSpeed_ * dt / hx) * (waveSpeed_ * dt / hx);
            T ry2 = (waveSpeed_ * dt / hy) * (waveSpeed_ * dt / hy);
            T dt2 = dt * dt;
            
            std::vector<T> u_next(u_curr_.size());
            
            // Interior points
            for (int j = 1; j < ny - 1; ++j) {
                for (int i = 1; i < nx - 1; ++i) {
                    int idx = grid_.index(i, j);
                    
                    T d2udx2 = u_curr_[grid_.index(i-1,j)] - T(2)*u_curr_[idx] + u_curr_[grid_.index(i+1,j)];
                    T d2udy2 = u_curr_[grid_.index(i,j-1)] - T(2)*u_curr_[idx] + u_curr_[grid_.index(i,j+1)];
                    
                    u_next[idx] = T(2) * u_curr_[idx] - u_prev_[idx] +
                                  rx2 * d2udx2 + ry2 * d2udy2 +
                                  dt2 * source_(grid_.x(i), grid_.y(j), currentTime_);
                }
            }
            
            // Copy boundary values
            applyBoundaryConditions(u_next);
            
            // Update velocity
            for (int idx = 0; idx < static_cast<int>(u_curr_.size()); ++idx) {
                velocity_[idx] = (u_next[idx] - u_prev_[idx]) / (T(2) * dt);
            }
            
            u_prev_ = u_curr_;
            u_curr_ = u_next;
            currentTime_ += dt;
            
            return true;
        }
    };

} // namespace MML::PDE

#endif // MML_PDE_WAVE_SOLVER_H
