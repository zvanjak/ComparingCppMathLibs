// Shared Test Functions for Numerical Analysis Benchmarks
// Provides standardized test functions for derivation, integration, ODE, interpolation, root finding

#ifndef TEST_FUNCTIONS_H
#define TEST_FUNCTIONS_H

#include <cmath>
#include <vector>
#include <functional>

namespace TestFunctions {

// =========================================================================
// UNIVARIATE FUNCTIONS (for derivation, integration, root finding)
// =========================================================================

// Polynomial: f(x) = x^3 - 2x + 1
// f'(x) = 3x^2 - 2
// ∫f(x)dx = x^4/4 - x^2 + x + C
inline double f_poly(double x) {
    return x*x*x - 2*x + 1;
}

inline double f_poly_deriv(double x) {
    return 3*x*x - 2;
}

inline double f_poly_deriv2(double x) {
    return 6*x;
}

// Simple quadratic: f(x) = x^2
// f'(x) = 2x
// ∫f(x)dx from 0 to 1 = 1/3 (exact)
inline double f_square(double x) {
    return x * x;
}

inline double f_square_deriv(double x) {
    return 2 * x;
}

// Trigonometric: f(x) = sin(x)
// f'(x) = cos(x)
// ∫sin(x)dx from 0 to π = 2 (exact)
inline double f_sin(double x) {
    return std::sin(x);
}

inline double f_sin_deriv(double x) {
    return std::cos(x);
}

inline double f_sin_deriv2(double x) {
    return -std::sin(x);
}

// Mixed trig: f(x) = sin(x) + cos(2x)
// f'(x) = cos(x) - 2sin(2x)
inline double f_trig_mixed(double x) {
    return std::sin(x) + std::cos(2*x);
}

inline double f_trig_mixed_deriv(double x) {
    return std::cos(x) - 2*std::sin(2*x);
}

// Exponential: f(x) = exp(-x^2)  (Gaussian)
// f'(x) = -2x * exp(-x^2)
// ∫exp(-x^2)dx from -∞ to ∞ = √π (exact)
// ∫exp(-x^2)dx from 0 to 1 ≈ 0.746824132812
inline double f_gaussian(double x) {
    return std::exp(-x * x);
}

inline double f_gaussian_deriv(double x) {
    return -2 * x * std::exp(-x * x);
}

// Exponential: f(x) = exp(x)
// f'(x) = exp(x)
inline double f_exp(double x) {
    return std::exp(x);
}

inline double f_exp_deriv(double x) {
    return std::exp(x);
}

// Runge function: f(x) = 1/(1 + 25x^2)
// Difficult for polynomial interpolation
inline double f_runge(double x) {
    return 1.0 / (1.0 + 25.0 * x * x);
}

// Absolute value: f(x) = |x|
// Non-smooth at x=0, tests interpolation robustness
inline double f_abs(double x) {
    return std::abs(x);
}

// Oscillatory: f(x) = sin(1/x)  (for x > 0)
// Difficult to integrate near x=0
inline double f_oscillatory(double x) {
    if (x <= 1e-10) return 0.0; // Avoid division by zero
    return std::sin(1.0 / x);
}

// Singular: f(x) = 1/sqrt(x)  (for x > 0)
// Integrable singularity at x=0
// ∫(1/sqrt(x))dx from 0 to 1 = 2 (exact)
inline double f_singular(double x) {
    if (x <= 1e-10) return 1e10; // Large value near zero
    return 1.0 / std::sqrt(x);
}

// =========================================================================
// ROOT FINDING TEST FUNCTIONS
// =========================================================================

// Polynomial with known root: f(x) = x^3 - x - 2
// Root: x ≈ 1.521379706804568
inline double f_poly_root(double x) {
    return x*x*x - x - 2.0;
}

inline double f_poly_root_deriv(double x) {
    return 3*x*x - 1.0;
}

// Transcendental: f(x) = cos(x) - x
// Root: x ≈ 0.739085133215161
inline double f_trans_root(double x) {
    return std::cos(x) - x;
}

inline double f_trans_root_deriv(double x) {
    return -std::sin(x) - 1.0;
}

// Exponential: f(x) = exp(x) - 3x
// Root: x ≈ 0.619061286855120 and x ≈ 1.512134551657842
inline double f_exp_root(double x) {
    return std::exp(x) - 3.0 * x;
}

inline double f_exp_root_deriv(double x) {
    return std::exp(x) - 3.0;
}

// Multiple root: f(x) = (x-1)^2 * (x-2)
// Roots: x = 1 (double), x = 2 (simple)
inline double f_mult_root(double x) {
    return (x - 1.0) * (x - 1.0) * (x - 2.0);
}

inline double f_mult_root_deriv(double x) {
    return 2*(x - 1.0)*(x - 2.0) + (x - 1.0)*(x - 1.0);
}

// =========================================================================
// MULTIVARIATE FUNCTIONS (for gradient, Jacobian)
// =========================================================================

// Sphere function: f(x) = Σ x_i^2
// Gradient: ∇f = 2x
inline double f_sphere(const std::vector<double>& x) {
    double sum = 0.0;
    for (double xi : x) {
        sum += xi * xi;
    }
    return sum;
}

inline std::vector<double> f_sphere_gradient(const std::vector<double>& x) {
    std::vector<double> grad(x.size());
    for (size_t i = 0; i < x.size(); ++i) {
        grad[i] = 2.0 * x[i];
    }
    return grad;
}

// Rosenbrock function: f(x,y) = (1-x)^2 + 100(y - x^2)^2
// Minimum at (1,1), f(1,1) = 0
inline double f_rosenbrock(const std::vector<double>& x) {
    if (x.size() < 2) return 0.0;
    double a = 1.0 - x[0];
    double b = x[1] - x[0]*x[0];
    return a*a + 100.0*b*b;
}

// 2D Gaussian: f(x,y) = exp(-(x^2 + y^2))
inline double f_gaussian_2d(const std::vector<double>& x) {
    if (x.size() < 2) return 0.0;
    return std::exp(-(x[0]*x[0] + x[1]*x[1]));
}

// =========================================================================
// ODE RIGHT-HAND SIDES
// =========================================================================

// Simple Harmonic Oscillator: x'' + x = 0
// As system: x' = v, v' = -x
// Exact solution: x(t) = A*cos(t) + B*sin(t)
inline void ode_harmonic(double t, const std::vector<double>& y, std::vector<double>& dydt) {
    dydt[0] = y[1];        // x' = v
    dydt[1] = -y[0];       // v' = -x
}

// Van der Pol Oscillator: x'' - μ(1-x^2)x' + x = 0
// Stiff for large μ
inline void ode_vanderpol(double t, const std::vector<double>& y, std::vector<double>& dydt, double mu = 1.0) {
    dydt[0] = y[1];                              // x' = v
    dydt[1] = mu * (1.0 - y[0]*y[0]) * y[1] - y[0];  // v' = μ(1-x^2)v - x
}

// Lorenz System (chaotic attractor)
// x' = σ(y - x)
// y' = x(ρ - z) - y
// z' = xy - βz
inline void ode_lorenz(double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const double sigma = 10.0;
    const double rho = 28.0;
    const double beta = 8.0/3.0;
    
    dydt[0] = sigma * (y[1] - y[0]);           // x'
    dydt[1] = y[0] * (rho - y[2]) - y[1];      // y'
    dydt[2] = y[0] * y[1] - beta * y[2];       // z'
}

// SIR Epidemic Model
// S' = -β*S*I
// I' = β*S*I - γ*I
// R' = γ*I
inline void ode_sir(double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const double beta = 0.5;   // Infection rate
    const double gamma = 0.1;  // Recovery rate
    
    double S = y[0];
    double I = y[1];
    double R = y[2];
    
    dydt[0] = -beta * S * I;           // S'
    dydt[1] = beta * S * I - gamma * I; // I'
    dydt[2] = gamma * I;                // R'
}

// Nonlinear Pendulum: θ'' + (g/L)sin(θ) = 0
// As system: θ' = ω, ω' = -(g/L)sin(θ)
inline void ode_pendulum(double t, const std::vector<double>& y, std::vector<double>& dydt) {
    const double g_over_L = 1.0; // g/L
    
    dydt[0] = y[1];                  // θ' = ω
    dydt[1] = -g_over_L * std::sin(y[0]); // ω' = -(g/L)sin(θ)
}

// Damped Harmonic Oscillator: x'' + 2ζω₀x' + ω₀²x = 0
inline void ode_damped_harmonic(double t, const std::vector<double>& y, std::vector<double>& dydt, 
                                 double zeta = 0.15, double omega0 = 1.0) {
    dydt[0] = y[1];                                    // x' = v
    dydt[1] = -2.0*zeta*omega0*y[1] - omega0*omega0*y[0]; // v' = -2ζω₀v - ω₀²x
}

// =========================================================================
// INTERPOLATION TEST DATA GENERATORS
// =========================================================================

// Generate data points for interpolation tests
inline void generate_data_points(int n, double xmin, double xmax, 
                                  std::function<double(double)> func,
                                  std::vector<double>& x_data, 
                                  std::vector<double>& y_data) {
    x_data.resize(n);
    y_data.resize(n);
    
    for (int i = 0; i < n; ++i) {
        x_data[i] = xmin + (xmax - xmin) * i / (n - 1);
        y_data[i] = func(x_data[i]);
    }
}

// Generate evaluation points (different from data points)
inline std::vector<double> generate_eval_points(int n, double xmin, double xmax) {
    std::vector<double> x_eval(n);
    for (int i = 0; i < n; ++i) {
        // Offset by half-step to ensure different from data points
        x_eval[i] = xmin + (xmax - xmin) * (i + 0.5) / n;
    }
    return x_eval;
}

// =========================================================================
// EXACT SOLUTIONS (for validation)
// =========================================================================

// Exact values for integration tests
constexpr double INTEG_X2_0_TO_1 = 1.0 / 3.0;              // ∫x² dx from 0 to 1
constexpr double INTEG_SIN_0_TO_PI = 2.0;                  // ∫sin(x) dx from 0 to π
constexpr double INTEG_GAUSSIAN_INF = 1.77245385090552;   // ∫exp(-x²) dx from -∞ to ∞ = √π
constexpr double INTEG_INV_SQRT_0_TO_1 = 2.0;             // ∫(1/√x) dx from 0 to 1

// Known roots
constexpr double ROOT_POLY = 1.521379706804568;            // x³ - x - 2 = 0
constexpr double ROOT_TRANS = 0.739085133215161;           // cos(x) - x = 0
constexpr double ROOT_EXP1 = 0.619061286855120;            // exp(x) - 3x = 0 (smaller)
constexpr double ROOT_EXP2 = 1.512134551657842;            // exp(x) - 3x = 0 (larger)

// Mathematical constants
constexpr double PI = 3.14159265358979323846;
constexpr double E = 2.71828182845904523536;
constexpr double SQRT_PI = 1.77245385090552;

} // namespace TestFunctions

#endif // TEST_FUNCTIONS_H
