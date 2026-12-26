#ifndef NUMERIC_PROBLEMS_H
#define NUMERIC_PROBLEMS_H

// Integration and derivation problems with their exact answers, shared by the MML, GSL and
// Boost programs so that all three compute the same thing.

#include "benchmark_framework.h"
#include <cmath>

namespace Problems {

// ---- Integration ----
struct Integral { const char* name; double (*f)(double); double a, b, exact; };

inline double poly(double x) { return x * x * x - 2.0 * x + 1.0; }
inline double sine(double x) { return std::sin(x); }
inline double gaussian(double x) { return std::exp(-x * x); }
inline double oscillatory(double x) { return std::sin(1.0 / x); }
inline double singular(double x) { return 1.0 / std::sqrt(x); }

inline const Integral smooth_integrals[] = {
    {"SimplePoly",  poly,        0.0,  1.0,                0.25},
    {"TrigFunc",    sine,        0.0,  3.14159265358979324, 2.0},
    {"Gaussian",    gaussian,    -3.0, 3.0,                1.7724146965190422},
    {"Oscillatory", oscillatory, 0.01, 1.0,                0.5039818931754154},
};
inline const Integral singular_integral = {"Singular", singular, 0.0, 1.0, 2.0};

// ---- Derivation: each test sums the derivatives at DERIV_POINTS points ----
constexpr int N = BenchmarkConfig::DERIV_POINTS;
inline double point(int i) { return -2.0 + 4.0 * i / N; }

template<typename F>
double sum_over_points(F&& f) {
    double sum = 0.0;
    for (int i = 0; i < N; ++i) sum += f(point(i));
    return sum;
}

// FirstDeriv: sin'(x)
inline double first_exact() { return sum_over_points([](double x) { return std::cos(x); }); }
// SecondDeriv: sin''(x)
inline double second_exact() { return sum_over_points([](double x) { return -std::sin(x); }); }
// PartialDeriv: d/dx exp(-(x^2+y^2)) at y = 1; |x| breaks the symmetry that would cancel the sum
inline double partial_point(double x) { return std::abs(x); }
inline double partial_exact() {
    return sum_over_points([](double x) { x = std::abs(x); return -2.0 * x * std::exp(-(x * x + 1.0)); });
}
// Gradient: sum of the components of grad(x^2+y^2+z^2) at (x, 0.5, 0.3)
constexpr double GRAD_Y = 0.5, GRAD_Z = 0.3;
inline double gradient_exact() { return sum_over_points([](double x) { return 2.0 * (x + GRAD_Y + GRAD_Z); }); }
// Jacobian: sum of the entries for F(x,y) = [x^2 + y, x + y^2] at (x, 0.5)
constexpr double JAC_Y = 0.5;
inline double jacobian_exact() { return sum_over_points([](double x) { return 2.0 * x + 1.0 + 1.0 + 2.0 * JAC_Y; }); }

// SecondDeriv loses about half the digits with finite differences
constexpr double FIRST_TOL = 1e-7;
constexpr double SECOND_TOL = 1e-4;

// ---- Root finding: 1000 roots summed ----
constexpr double ROOT_SCALE = BenchmarkConfig::ROOT_ITERATIONS;
constexpr double ROOT_POLY = 1.5213797068045676 * ROOT_SCALE;
constexpr double ROOT_TRANS = 0.7390851332151607 * ROOT_SCALE;
constexpr double ROOT_EXP = 0.6190612867359451 * ROOT_SCALE;
constexpr double ROOT_MULT = 2.0 * ROOT_SCALE;
constexpr double ROOT_PI = 3.14159265358979324 * ROOT_SCALE;
constexpr double ROOT_CHECK = 1e-9;

// ---- ODEs: first component after RK4 with ODE_STEPS steps, summed over ODE_ITERATIONS runs.
// GSL's rk4 combines two half steps, so its answers differ slightly (Lorenz is chaotic).
constexpr double ODE_SCALE = BenchmarkConfig::ODE_ITERATIONS;
constexpr double ODE_HARMONICOSC = -0.4219094506856486 * ODE_SCALE;
constexpr double ODE_VANDERPOL = -2.0083407836624554 * ODE_SCALE;
constexpr double ODE_LORENZ = -4.902819483748822 * ODE_SCALE;
constexpr double ODE_SIR = 0.9044993454236161 * ODE_SCALE;
constexpr double ODE_PENDULUM = 2.9250558083546707 * ODE_SCALE;
constexpr double ODE_CHECK = 1e-4;

} // namespace Problems

#endif // NUMERIC_PROBLEMS_H
