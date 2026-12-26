// Boost uBLAS Benchmark Implementation
// Note: Boost uBLAS does not have built-in eigensolvers
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "benchmark_framework.h"
#include "numeric_problems.h"
#include <boost/math/differentiation/finite_difference.hpp>
#include <boost/math/differentiation/autodiff.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/quadrature/tanh_sinh.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/math/interpolators/barycentric_rational.hpp>
#include <boost/math/interpolators/makima.hpp>
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/math/tools/roots.hpp>
#include <boost/numeric/odeint.hpp>

namespace ublas = boost::numeric::ublas;

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    ublas::matrix<double> random_matrix(int rows, int cols) {
        ublas::matrix<double> M(rows, cols);
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j)
                M(i, j) = dist(gen);
        return M;
    }
    
    ublas::matrix<double> random_spd_matrix(int n) {
        ublas::matrix<double> A = random_matrix(n, n);
        ublas::matrix<double> result = ublas::prod(ublas::trans(A), A);
        for (int i = 0; i < n; ++i)
            result(i, i) += n;
        return result;
    }
    
    ublas::vector<double> random_vector(int n) {
        ublas::vector<double> v(n);
        for (int i = 0; i < n; ++i)
            v(i) = dist(gen);
        return v;
    }
    
    // LU solve helper for Boost
    ublas::vector<double> lu_solve(ublas::matrix<double> A, const ublas::vector<double>& b) {
        ublas::permutation_matrix<std::size_t> pm(A.size1());
        ublas::lu_factorize(A, pm);
        ublas::vector<double> x = b;
        ublas::lu_substitute(A, pm, x);
        return x;
    }
    
    // Matrix inverse helper
    ublas::matrix<double> matrix_inverse(ublas::matrix<double> A) {
        ublas::permutation_matrix<std::size_t> pm(A.size1());
        ublas::lu_factorize(A, pm);
        ublas::matrix<double> inv = ublas::identity_matrix<double>(A.size1());
        ublas::lu_substitute(A, pm, inv);
        return inv;
    }
}

static void run_boost_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    
    gen.seed(42);
    
    // =========================================================================
    //                        VECMAT BASIC CATEGORY
    // =========================================================================
    
    // Test: Matrix Addition
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> B = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Boost", "Add", time);
    }
    
    // Test: Dot Product
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        ublas::vector<double> a(VEC_N), b(VEC_N);
        for (int i = 0; i < VEC_N; ++i) {
            a(i) = dist(gen);
            b(i) = dist(gen);
        }
        double result;
        
        double time = benchmark([&]() {
            result = ublas::inner_prod(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Boost", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> AT;
        
        double time = benchmark([&]() {
            AT = ublas::trans(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Boost", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        ublas::vector<double> v(VEC_N);
        for (int i = 0; i < VEC_N; ++i) {
            v(i) = dist(gen);
        }
        double result;
        
        double time = benchmark([&]() {
            result = ublas::norm_2(v);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Boost", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain
    {
        ublas::matrix<double> A = random_matrix(N, N);
        ublas::matrix<double> B = random_matrix(N, N);
        ublas::matrix<double> C = random_matrix(N, N);
        ublas::matrix<double> result;
        
        double time = benchmark([&]() {
            ublas::matrix<double> temp = ublas::prod(A, B);
            result = ublas::prod(temp, C);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Boost", "MatChain", time);
    }
    
    // Test: Matrix Exponential (Taylor series)
    {
        const int EXP_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        ublas::matrix<double> A = random_matrix(EXP_N, EXP_N);
        for (size_t i = 0; i < A.size1(); ++i)
            for (size_t j = 0; j < A.size2(); ++j)
                A(i, j) *= 0.01;
        
        ublas::matrix<double> result;
        
        double time = benchmark([&]() {
            ublas::matrix<double> expA = ublas::identity_matrix<double>(EXP_N);
            ublas::matrix<double> term = ublas::identity_matrix<double>(EXP_N);
            ublas::matrix<double> temp(EXP_N, EXP_N);
            
            for (int k = 1; k <= TERMS; ++k) {
                temp.clear();
                for (size_t i = 0; i < EXP_N; ++i) {
                    for (size_t j = 0; j < EXP_N; ++j) {
                        for (size_t p = 0; p < EXP_N; ++p) {
                            temp(i, j) += term(i, p) * A(p, j);
                        }
                    }
                }
                term = temp;
                term /= static_cast<double>(k);
                expA += term;
            }
            result = expA;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Boost", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Use ublas::vector<double>(3) for positions, velocities, accelerations
        std::vector<ublas::vector<double>> pos(NB), vel(NB), acc(NB);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            pos[i].resize(3);
            vel[i].resize(3);
            acc[i].resize(3);
            
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            pos[i](0) = r * std::sin(theta) * std::cos(phi);
            pos[i](1) = r * std::sin(theta) * std::sin(phi);
            pos[i](2) = r * std::cos(theta);
            
            vel[i](0) = (rnd() - 0.5) * 0.1;
            vel[i](1) = (rnd() - 0.5) * 0.1;
            vel[i](2) = (rnd() - 0.5) * 0.1;
            
            acc[i](0) = acc[i](1) = acc[i](2) = 0.0;
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                acc[i](0) = acc[i](1) = acc[i](2) = 0.0;
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    ublas::vector<double> r_ij = pos[j] - pos[i];
                    double dist_sq = ublas::inner_prod(r_ij, r_ij) + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    acc[i] += r_ij * (G * mass[j] / dist_cubed);
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                for (int i = 0; i < NB; ++i) {
                    pos[i] += vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::vector<ublas::vector<double>> old_acc = acc;
                for (int i = 0; i < NB; ++i) {
                    acc[i](0) = acc[i](1) = acc[i](2) = 0.0;
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        ublas::vector<double> r_ij = pos[j] - pos[i];
                        double dist_sq = ublas::inner_prod(r_ij, r_ij) + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        acc[i] += r_ij * (G * mass[j] / dist_cubed);
                    }
                }
                
                for (int i = 0; i < NB; ++i) {
                    vel[i] += (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Boost", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        std::vector<ublas::vector<double>> points(N), centroids(K), true_centers(K);
        for (int i = 0; i < K; ++i) {
            true_centers[i].resize(3);
            true_centers[i](0) = rnd() * 100.0;
            true_centers[i](1) = rnd() * 100.0;
            true_centers[i](2) = rnd() * 100.0;
        }
        for (int i = 0; i < N; ++i) {
            points[i].resize(3);
            int c = i % K;
            points[i](0) = true_centers[c](0) + (rnd() - 0.5) * 10.0;
            points[i](1) = true_centers[c](1) + (rnd() - 0.5) * 10.0;
            points[i](2) = true_centers[c](2) + (rnd() - 0.5) * 10.0;
        }
        for (int i = 0; i < K; ++i)
            centroids[i].resize(3);
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            for (int i = 0; i < K; ++i)
                centroids[i] = points[std::rand() % N];
            
            for (int iter = 0; iter < ITERS; ++iter) {
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        ublas::vector<double> diff = points[i] - centroids[j];
                        double d = ublas::inner_prod(diff, diff);
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                std::vector<ublas::vector<double>> sums(K);
                for (int j = 0; j < K; ++j) { sums[j].resize(3); sums[j](0) = sums[j](1) = sums[j](2) = 0; }
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    sums[assignments[i]] += points[i];
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) centroids[j] = sums[j] / (double)counts[j];
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Boost", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        // Cross product helper for ublas 3-vectors
        auto cross3 = [](const ublas::vector<double>& a, const ublas::vector<double>& b) {
            ublas::vector<double> r(3);
            r(0) = a(1)*b(2) - a(2)*b(1);
            r(1) = a(2)*b(0) - a(0)*b(2);
            r(2) = a(0)*b(1) - a(1)*b(0);
            return r;
        };
        
        struct Triangle { ublas::vector<double> v0, v1, v2; };
        struct Ray { ublas::vector<double> origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            double cx = rnd()*100-50, cy = rnd()*100-50, cz = rnd()*100-50;
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0.resize(3); tris[i].v1.resize(3); tris[i].v2.resize(3);
            tris[i].v0(0) = cx + rnd()*s; tris[i].v0(1) = cy + rnd()*s; tris[i].v0(2) = cz + rnd()*s;
            tris[i].v1(0) = cx + rnd()*s; tris[i].v1(1) = cy + rnd()*s; tris[i].v1(2) = cz + rnd()*s;
            tris[i].v2(0) = cx + rnd()*s; tris[i].v2(1) = cy + rnd()*s; tris[i].v2(2) = cz + rnd()*s;
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin.resize(3); rays[i].dir.resize(3);
            rays[i].origin(0) = rnd()*200-100; rays[i].origin(1) = rnd()*200-100; rays[i].origin(2) = rnd()*200-100;
            double dx = rnd()-0.5, dy = rnd()-0.5, dz = rnd()-0.5;
            double len = std::sqrt(dx*dx + dy*dy + dz*dz);
            rays[i].dir(0) = dx/len; rays[i].dir(1) = dy/len; rays[i].dir(2) = dz/len;
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            for (int r = 0; r < NR; ++r) {
                const ublas::vector<double>& ro = rays[r].origin;
                const ublas::vector<double>& rd = rays[r].dir;
                for (int t = 0; t < NT; ++t) {
                    ublas::vector<double> e1 = tris[t].v1 - tris[t].v0;
                    ublas::vector<double> e2 = tris[t].v2 - tris[t].v0;
                    ublas::vector<double> h = cross3(rd, e2);
                    double a = ublas::inner_prod(e1, h);
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    ublas::vector<double> sv = ro - tris[t].v0;
                    double u = f * ublas::inner_prod(sv, h);
                    if (u < 0.0 || u > 1.0) continue;
                    ublas::vector<double> q = cross3(sv, e1);
                    double v = f * ublas::inner_prod(rd, q);
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = f * ublas::inner_prod(e2, q);
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Boost", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve
    {
        ublas::matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);
        ublas::vector<double> b = random_vector(SOLVE_N);
        ublas::vector<double> x;
        
        double time = benchmark([&]() {
            x = lu_solve(A, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Boost", "LinSolve", time);
    }
    
    // Test: Gram Matrix
    {
        ublas::matrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
        ublas::matrix<double> gram;
        
        double time = benchmark([&]() {
            gram = ublas::prod(ublas::trans(A), A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Boost", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        ublas::matrix<double> A = random_matrix(INV_N, INV_N);
        ublas::matrix<double> inv;
        
        double time = benchmark([&]() {
            inv = matrix_inverse(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Boost", "Inverse", time);
    }
    
    // Note: Boost uBLAS does not provide built-in Cholesky, QR, SVD, or Least Squares decompositions
    // These advanced solver categories are not available for Boost uBLAS
    
    // Note: Boost uBLAS does not provide eigenvalue solvers
    // EigenSolvers category not available for Boost
    
    // =========================================================================
    //                         ROOT FINDING CATEGORY
    // =========================================================================
    
    using namespace boost::math::tools;
    
    // Tolerance functor for eps_tolerance
    auto tol = [](double a, double b) {
        return std::abs(b - a) < BenchmarkConfig::ROOT_TOL;
    };
    
    // Test: Polynomial root - x^3 - x - 2 = 0  (root ≈ 1.5214)
    {
        auto poly = [](double x) { return x*x*x - x - 2.0; };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                std::uintmax_t max_iter = 100;
                auto result = toms748_solve(poly, 1.0, 2.0, tol, max_iter);
                sum += (result.first + result.second) / 2.0;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "Boost", "PolyRoot", time, Problems::ROOT_POLY, Problems::ROOT_CHECK);
    }
    
    // Test: Transcendental root - cos(x) - x = 0  (root ≈ 0.7391)
    {
        auto trans = [](double x) { return std::cos(x) - x; };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                std::uintmax_t max_iter = 100;
                auto result = toms748_solve(trans, 0.0, 1.0, tol, max_iter);
                sum += (result.first + result.second) / 2.0;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "Boost", "TransRoot", time, Problems::ROOT_TRANS, Problems::ROOT_CHECK);
    }
    
    // Test: Exponential root - exp(x) - 3x = 0  (root ≈ 0.6191)
    {
        auto expfn = [](double x) { return std::exp(x) - 3.0*x; };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                std::uintmax_t max_iter = 100;
                auto result = toms748_solve(expfn, 0.0, 1.0, tol, max_iter);
                sum += (result.first + result.second) / 2.0;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "Boost", "ExpRoot", time, Problems::ROOT_EXP, Problems::ROOT_CHECK);
    }
    
    // Test: Multiple root - (x-1)^2 * (x-2) = 0  (root at 2)
    {
        auto multroot = [](double x) { return (x - 1.0) * (x - 1.0) * (x - 2.0); };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                std::uintmax_t max_iter = 100;
                auto result = toms748_solve(multroot, 1.6, 2.5, tol, max_iter);
                sum += (result.first + result.second) / 2.0;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "Boost", "MultRoot", time, Problems::ROOT_MULT, Problems::ROOT_CHECK);
    }
    
    // Test: Newton-Raphson - sin(x) = 0  (root at π)
    // Boost newton_raphson_iterate requires functor returning tuple<f, f'>
    {
        auto sin_fdf = [](double x) -> std::pair<double, double> {
            return {std::sin(x), std::cos(x)};
        };
        
        int digits = 34;  // 1e-10 relative, like ROOT_TOL in the other programs
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                std::uintmax_t max_iter = 100;
                double root = newton_raphson_iterate(sin_fdf, 3.0, 2.5, 3.5, digits, max_iter);
                sum += root;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "Boost", "NewtonRoot", time, Problems::ROOT_PI, Problems::ROOT_CHECK);
    }
    
    std::cout << "  Boost: Done" << std::endl;
}

// ===================================================================================
// BOOST ODE BENCHMARKS
// ===================================================================================

static void run_boost_ode_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running Boost ODE benchmarks..." << std::endl;
    
    using namespace boost::numeric::odeint;
    using state_type = std::vector<double>;
    
    const double T0 = BenchmarkConfig::ODE_T0;
    const double T1 = BenchmarkConfig::ODE_T1;
    const double STEP_SIZE = (T1 - T0) / BenchmarkConfig::ODE_STEPS;
    
    // Using RK4 fixed step for consistency with MML and GSL
    runge_kutta4<state_type> stepper;
    
    // 1. Harmonic Oscillator: x'' + gamma*x' + x = 0
    {
        const double gamma = 0.15;
        auto harmonic_osc = [gamma](const state_type& y, state_type& dydt, double) {
            dydt[0] = y[1];
            dydt[1] = -y[0] - gamma * y[1];
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                state_type y = {1.0, 0.0};
                integrate_const(stepper, harmonic_osc, y, T0, T1, STEP_SIZE);
                sum += y[0];
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "Boost", "HarmonicOsc", time, Problems::ODE_HARMONICOSC, Problems::ODE_CHECK);
    }
    
    // 2. Van der Pol Oscillator: x'' - mu*(1-x^2)*x' + x = 0
    {
        const double mu = 1.0;
        auto van_der_pol = [mu](const state_type& y, state_type& dydt, double) {
            dydt[0] = y[1];
            dydt[1] = mu * (1.0 - y[0] * y[0]) * y[1] - y[0];
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                state_type y = {2.0, 0.0};
                integrate_const(stepper, van_der_pol, y, T0, T1, STEP_SIZE);
                sum += y[0];
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "Boost", "VanDerPol", time, Problems::ODE_VANDERPOL, Problems::ODE_CHECK);
    }
    
    // 3. Lorenz System
    {
        const double sigma = 10.0, rho = 28.0, beta = 8.0/3.0;
        auto lorenz = [sigma, rho, beta](const state_type& y, state_type& dydt, double) {
            dydt[0] = sigma * (y[1] - y[0]);
            dydt[1] = y[0] * (rho - y[2]) - y[1];
            dydt[2] = y[0] * y[1] - beta * y[2];
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                state_type y = {1.0, 1.0, 1.0};
                integrate_const(stepper, lorenz, y, T0, T1, STEP_SIZE);
                sum += y[0];
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "Boost", "Lorenz", time, Problems::ODE_LORENZ, Problems::ODE_CHECK);
    }
    
    // 4. SIR Epidemic Model
    {
        const double beta_sir = 0.3, gamma_sir = 0.1;
        auto sir_model = [beta_sir, gamma_sir](const state_type& y, state_type& dydt, double) {
            dydt[0] = -beta_sir * y[0] * y[1];           // dS/dt
            dydt[1] = beta_sir * y[0] * y[1] - gamma_sir * y[1];  // dI/dt
            dydt[2] = gamma_sir * y[1];                   // dR/dt
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                state_type y = {0.99, 0.01, 0.0};
                integrate_const(stepper, sir_model, y, T0, T1, STEP_SIZE);
                sum += y[0];
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "Boost", "SIR", time, Problems::ODE_SIR, Problems::ODE_CHECK);
    }
    
    // 5. Nonlinear Pendulum: theta'' + (g/L)*sin(theta) = 0
    {
        const double gOverL = 9.81;
        auto pendulum = [gOverL](const state_type& y, state_type& dydt, double) {
            dydt[0] = y[1];
            dydt[1] = -gOverL * std::sin(y[0]);
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                state_type y = {3.0, 0.0};  // Large angle: ~172 degrees
                integrate_const(stepper, pendulum, y, T0, T1, STEP_SIZE);
                sum += y[0];
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "Boost", "Pendulum", time, Problems::ODE_PENDULUM, Problems::ODE_CHECK);
    }
    
    std::cout << "  Boost ODE: Done" << std::endl;
}

// ===================================================================================
// BOOST INTEGRATION AND DERIVATION BENCHMARKS
// ===================================================================================

static void run_boost_calculus_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running Boost Integration and Derivation benchmarks..." << std::endl;
    
    using boost::math::quadrature::gauss_kronrod;
    using boost::math::differentiation::finite_difference_derivative;
    using boost::math::differentiation::make_fvar;
    
    // Adaptive Gauss-Kronrod; tanh-sinh for the endpoint singularity
    boost::math::quadrature::tanh_sinh<double> tanh_sinh;
    for (const auto& p : Problems::smooth_integrals) {
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += gauss_kronrod<double, 21>::integrate(p.f, p.a, p.b, 15, BenchmarkConfig::INTEG_TOL);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "Boost", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    {
        const auto& p = Problems::singular_integral;
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += tanh_sinh.integrate(p.f, p.a, p.b, BenchmarkConfig::INTEG_TOL);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "Boost", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    
    // Fourth-order central differences; Boost has no finite-difference second derivative, so autodiff there
    {
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                return finite_difference_derivative<decltype(&Problems::sine), double, 4>(&Problems::sine, x);
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "Boost", "FirstDeriv", time, Problems::first_exact(), Problems::FIRST_TOL);
    }
    {
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                using std::sin;
                return sin(make_fvar<double, 2>(x)).derivative(2);
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "Boost", "SecondDeriv", time, Problems::second_exact(), Problems::SECOND_TOL);
    }
    {
        double y = 1.0;
        auto f = [&y](double t) { return std::exp(-(t * t + y * y)); };
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                return finite_difference_derivative<decltype(f), double, 4>(f, Problems::partial_point(x));
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "Boost", "PartialDeriv", time, Problems::partial_exact(), Problems::FIRST_TOL);
    }
    {
        double v[3];
        auto f = [&v](int k, double t) {
            double u[3] = {v[0], v[1], v[2]};
            u[k] = t;
            return u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        };
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                v[0] = x; v[1] = Problems::GRAD_Y; v[2] = Problems::GRAD_Z;
                double sum = 0.0;
                for (int k = 0; k < 3; ++k) {
                    auto fk = [&f, k](double t) { return f(k, t); };
                    sum += finite_difference_derivative<decltype(fk), double, 4>(fk, v[k]);
                }
                return sum;
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "Boost", "Gradient", time, Problems::gradient_exact(), Problems::FIRST_TOL);
    }
    {
        double v[2];
        auto f = [&v](int row, int col, double t) {
            double u[2] = {v[0], v[1]};
            u[col] = t;
            return row == 0 ? u[0] * u[0] + u[1] : u[0] + u[1] * u[1];
        };
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                v[0] = x; v[1] = Problems::JAC_Y;
                double sum = 0.0;
                for (int row = 0; row < 2; ++row)
                    for (int col = 0; col < 2; ++col) {
                        auto e = [&f, row, col](double t) { return f(row, col, t); };
                        sum += finite_difference_derivative<decltype(e), double, 4>(e, v[col]);
                    }
                return sum;
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "Boost", "Jacobian", time, Problems::jacobian_exact(), Problems::FIRST_TOL);
    }
    
    std::cout << "  Boost Integration and Derivation: Done" << std::endl;
}

// ===================================================================================
// BOOST INTERPOLATION BENCHMARKS (Boost has no linear or global polynomial interpolation)
// ===================================================================================

static void run_boost_interp_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running Boost Interpolation benchmarks..." << std::endl;
    
    const int N = BenchmarkConfig::INTERP_DATA_POINTS;
    const int QUERIES = BenchmarkConfig::INTERP_QUERY_POINTS;
    const double XMIN = BenchmarkConfig::INTERP_XMIN;
    const double XMAX = BenchmarkConfig::INTERP_XMAX;
    
    std::vector<double> x(N), y(N), runge(N), query(QUERIES), runge_query(QUERIES);
    for (int i = 0; i < N; ++i) {
        x[i] = XMIN + (XMAX - XMIN) * i / (N - 1);
        y[i] = std::sin(x[i]);
        const double t = -1.0 + 2.0 * i / (N - 1);
        runge[i] = 1.0 / (1.0 + 25.0 * t * t);
    }
    for (int i = 0; i < QUERIES; ++i) {
        query[i] = std::min(XMIN + (XMAX - XMIN) * i / (QUERIES - 1), x.back());
        runge_query[i] = -1.0 + 2.0 * i / (QUERIES - 1);
    }
    
    auto run = [&](const char* test, auto make, const std::vector<double>& at) {
        double time = benchmark([&]() {
            auto interp = make();
            double sum = 0.0;
            for (double q : at) sum += interp(q);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_result(BenchCategory::INTERPOLATION, "Boost", test, time);
    };
    
    using boost::math::interpolators::cardinal_cubic_b_spline;
    run("CubicSpline", [&] { return cardinal_cubic_b_spline<double>(y.begin(), y.end(), XMIN, x[1] - x[0]); }, query);
    run("Barycentric", [&] { return boost::math::interpolators::barycentric_rational<double>(x.data(), y.data(), N, 3); }, query);
    run("Akima", [&] {  // modified Akima
        return boost::math::interpolators::makima<std::vector<double>>(std::vector<double>(x), std::vector<double>(y));
    }, query);
    run("Runge", [&] { return cardinal_cubic_b_spline<double>(runge.begin(), runge.end(), -1.0, 2.0 / (N - 1)); }, runge_query);
    
    std::cout << "  Boost Interpolation: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "Boost"; }
std::string bench_backend() { return "own C++ code"; }
void bench_run(BenchmarkSuite& suite) {
    run_boost_benchmarks(suite);
    run_boost_calculus_benchmarks(suite);
    run_boost_interp_benchmarks(suite);
    run_boost_ode_benchmarks(suite);
}
