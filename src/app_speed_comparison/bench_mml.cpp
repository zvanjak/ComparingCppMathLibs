// MML Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "test_functions.h"
#include "mml/MMLBase.h"
#include "mml/base/Vector.h"
#include "mml/base/VectorTypes.h"
#include "mml/base/Matrix.h"
#include "mml/base/Function.h"
#include "mml/core/LinAlgEqSolvers.h"
#include "mml/algorithms/EigenSystemSolvers.h"
#include "mml/core/Integration/Integration1D.h"
#include "mml/core/Derivation/DerivationRealFunction.h"
#include "mml/core/Derivation/DerivationScalarFunction.h"
#include "mml/core/Derivation/Jacobians.h"

using namespace MML;

namespace {
    // Random number generator
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Matrix<double> random_matrix(int rows, int cols) {
        Matrix<double> M(rows, cols);
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j)
                M(i, j) = dist(gen);
        return M;
    }
    
    Matrix<double> random_spd_matrix(int n) {
        Matrix<double> A = random_matrix(n, n);
        Matrix<double> AT = A.GetTranspose();
        Matrix<double> result = AT * A;
        // Add diagonal dominance
        for (int i = 0; i < n; ++i)
            result(i, i) += n;
        return result;
    }
    
    Matrix<double> random_symmetric_matrix(int n) {
        Matrix<double> A = random_matrix(n, n);
        Matrix<double> result(n, n);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                result(i, j) = (A(i, j) + A(j, i)) / 2.0;
        // Add diagonal dominance for numerical stability
        for (int i = 0; i < n; ++i)
            result(i, i) += n;
        return result;
    }
    
    Vector<double> random_vector(int n) {
        Vector<double> v(n);
        for (int i = 0; i < n; ++i)
            v[i] = dist(gen);
        return v;
    }
}

void run_mml_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    const int EIGEN_N = BenchmarkConfig::EIGEN_SIZE;
    
    // Reset RNG for reproducibility
    gen.seed(42);
    
    // =========================================================================
    //                        VECMAT BASIC CATEGORY
    // =========================================================================
    
    // Test: Matrix Addition
    {
        Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> B = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "Add", time);
    }
    
    // Test: Dot Product (large vectors)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Vector<double> a = random_vector(VN);
        Vector<double> b = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = Utils::ScalarProduct(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> AT;
        
        double time = benchmark([&]() {
            AT = A.GetTranspose();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Vector<double> v = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = v.NormL2();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain Multiplication (A * B * C)
    {
        Matrix<double> A = random_matrix(N, N);
        Matrix<double> B = random_matrix(N, N);
        Matrix<double> C = random_matrix(N, N);
        Matrix<double> result;
        
        double time = benchmark([&]() {
            result = A * B * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MML", "MatChain", time);
    }
    
    // Test: Matrix Exponential (Taylor series)
    {
        const int ME_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        Matrix<double> A = random_matrix(ME_N, ME_N);
        for (int i = 0; i < ME_N; ++i)
            for (int j = 0; j < ME_N; ++j)
                A(i,j) *= 0.1;
        Matrix<double> expA;
        
        double time = benchmark([&]() {
            Matrix<double> I = Matrix<double>::GetUnitMatrix(ME_N);
            Matrix<double> term = I;
            expA = I;
            for (int k = 1; k < TERMS; ++k) {
                term = term * A;
                for (int i = 0; i < ME_N; ++i)
                    for (int j = 0; j < ME_N; ++j)
                        term(i,j) /= k;
                expA = expA + term;
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MML", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Initialize particles
        std::vector<Vec3Cart> pos(NB), vel(NB), acc(NB);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            pos[i] = Vec3Cart{r * std::sin(theta) * std::cos(phi),
                              r * std::sin(theta) * std::sin(phi),
                              r * std::cos(theta)};
            vel[i] = Vec3Cart{(rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1};
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                acc[i] = Vec3Cart{0.0, 0.0, 0.0};
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    Vec3Cart r_ij = pos[j] - pos[i];
                    double dist_sq = r_ij * r_ij + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    acc[i] = acc[i] + r_ij * (G * mass[j] / dist_cubed);
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                for (int i = 0; i < NB; ++i) {
                    pos[i] = pos[i] + vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::vector<Vec3Cart> old_acc = acc;
                for (int i = 0; i < NB; ++i) {
                    acc[i] = Vec3Cart{0.0, 0.0, 0.0};
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        Vec3Cart r_ij = pos[j] - pos[i];
                        double dist_sq = r_ij * r_ij + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        acc[i] = acc[i] + r_ij * (G * mass[j] / dist_cubed);
                    }
                }
                
                for (int i = 0; i < NB; ++i) {
                    vel[i] = vel[i] + (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MML", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        // Generate points in K natural clusters
        std::vector<Vec3Cart> points(N);
        std::vector<Vec3Cart> true_centers(K);
        for (int i = 0; i < K; ++i)
            true_centers[i] = Vec3Cart{rnd() * 100.0, rnd() * 100.0, rnd() * 100.0};
        for (int i = 0; i < N; ++i) {
            int c = i % K;
            points[i] = Vec3Cart{true_centers[c].X() + (rnd() - 0.5) * 10.0,
                                 true_centers[c].Y() + (rnd() - 0.5) * 10.0,
                                 true_centers[c].Z() + (rnd() - 0.5) * 10.0};
        }
        
        std::vector<Vec3Cart> centroids(K);
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            // Initialize centroids
            for (int i = 0; i < K; ++i)
                centroids[i] = points[std::rand() % N];
            
            for (int iter = 0; iter < ITERS; ++iter) {
                // Assignment step
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        Vec3Cart diff = points[i] - centroids[j];
                        double d = diff * diff;
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                // Update step
                std::vector<Vec3Cart> sums(K, Vec3Cart{0,0,0});
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    sums[assignments[i]] = sums[assignments[i]] + points[i];
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) centroids[j] = sums[j] / (double)counts[j];
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MML", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        struct Triangle { Vec3Cart v0, v1, v2; };
        struct Ray { Vec3Cart origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            Vec3Cart c{rnd()*100-50, rnd()*100-50, rnd()*100-50};
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0 = c + Vec3Cart{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v1 = c + Vec3Cart{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v2 = c + Vec3Cart{rnd()*s, rnd()*s, rnd()*s};
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin = Vec3Cart{rnd()*200-100, rnd()*200-100, rnd()*200-100};
            Vec3Cart d{rnd()-0.5, rnd()-0.5, rnd()-0.5};
            rays[i].dir = d.GetAsUnitVector();
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            for (int r = 0; r < NR; ++r) {
                const Vec3Cart& ro = rays[r].origin;
                const Vec3Cart& rd = rays[r].dir;
                for (int t = 0; t < NT; ++t) {
                    Vec3Cart e1 = tris[t].v1 - tris[t].v0;
                    Vec3Cart e2 = tris[t].v2 - tris[t].v0;
                    Vec3Cart h = VectorProduct(rd, e2);
                    double a = e1 * h;
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    Vec3Cart s = ro - tris[t].v0;
                    double u = f * (s * h);
                    if (u < 0.0 || u > 1.0) continue;
                    Vec3Cart q = VectorProduct(s, e1);
                    double v = f * (rd * q);
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = f * (e2 * q);
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MML", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear System Solve (Ax = b using LU)
    {
        Matrix<double> A = random_spd_matrix(SOLVE_N);
        Vector<double> b = random_vector(SOLVE_N);
        Vector<double> x(SOLVE_N);
        
        double time = benchmark([&]() {
            LUSolver<double> solver(A);
            x = solver.Solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "LinSolve", time);
    }
    
    // Test: Gram Matrix (A^T * A)
    {
        Matrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
        Matrix<double> gram;
        
        double time = benchmark([&]() {
            Matrix<double> AT = A.GetTranspose();
            gram = AT * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        Matrix<double> A = random_spd_matrix(INV_N);
        Matrix<double> inv;
        
        double time = benchmark([&]() {
            inv = A.GetInverse();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition
    {
        Matrix<double> A = random_spd_matrix(SOLVE_N);
        
        double time = benchmark([&]() {
            CholeskySolver<double> solver(A);
            (void)solver;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        Matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            QRSolver<double> solver(A);
            (void)solver;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "QR", time);
    }
    
    // Test: SVD
    {
        Matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            SVDecompositionSolver solver(A);
            (void)solver;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "SVD", time);
    }
    
    // Test: Least Squares (via SVD)
    {
        const int M = SOLVE_N;
        const int NN = SOLVE_N / 2;
        Matrix<double> A = random_matrix(M, NN);
        Vector<double> b = random_vector(M);
        Vector<double> x;
        
        double time = benchmark([&]() {
            SVDecompositionSolver solver(A);
            x = solver.Solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MML", "LstSq", time);
    }
    
    // =========================================================================
    //                         EIGENSOLVERS CATEGORY
    // =========================================================================
    
    // Test: General Eigenvalue Problem (non-symmetric)
    {
        Matrix<double> A = random_matrix(EIGEN_N, EIGEN_N);
        // Scale for numerical stability
        for (int i = 0; i < EIGEN_N; ++i)
            for (int j = 0; j < EIGEN_N; ++j)
                A(i,j) *= 0.5;
        
        double time = benchmark([&]() {
            auto result = EigenSolver::Solve(A, 1e-10, 500);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "MML", "EigenGen", time);
    }
    
    // Test: Symmetric Eigenvalue Problem (Jacobi)
    {
        Matrix<double> A = random_symmetric_matrix(EIGEN_N);
        
        double time = benchmark([&]() {
            auto result = SymmMatEigenSolverJacobi::Solve(A, 1e-10);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "MML", "EigenSym", time);
    }
    
    // =========================================================================
    //                       INTEGRATION CATEGORY
    // =========================================================================
    
    const Real TOL = BenchmarkConfig::INTEG_TOL;
    
    // Test: SimplePoly - ∫₀¹ x² dx = 1/3
    {
        std::function<Real(Real)> poly_func = TestFunctions::f_poly;
        RealFunctionFromStdFunc func(poly_func);
        
        double time = benchmark([&]() {
            auto result = IntegrateSimpson(func, 0.0, 1.0, TOL);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "MML", "SimplePoly", time);
    }
    
    // Test: TrigFunc - ∫₀ᵖⁱ sin(x) dx = 2
    {
        std::function<Real(Real)> sin_func = TestFunctions::f_sin;
        RealFunctionFromStdFunc func(sin_func);
        
        double time = benchmark([&]() {
            auto result = IntegrateSimpson(func, 0.0, Constants::PI, TOL);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "MML", "TrigFunc", time);
    }
    
    // Test: Gaussian - ∫₋₃³ exp(-x²) dx ≈ 1.7724538... × 2
    {
        std::function<Real(Real)> gauss_func = TestFunctions::f_gaussian;
        RealFunctionFromStdFunc func(gauss_func);
        
        double time = benchmark([&]() {
            auto result = IntegrateRomberg(func, -3.0, 3.0, TOL);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "MML", "Gaussian", time);
    }
    
    // Test: Oscillatory - ∫₀.₀₁¹ sin(1/x) dx (challenging)
    {
        std::function<Real(Real)> osc_func = TestFunctions::f_oscillatory;
        RealFunctionFromStdFunc func(osc_func);
        
        double time = benchmark([&]() {
            auto result = IntegrateRomberg(func, 0.01, 1.0, TOL * 10);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "MML", "Oscillatory", time);
    }
    
    // Test: Singular - ∫₀¹ 1/√x dx = 2 (weakly singular at x=0)
    {
        std::function<Real(Real)> sing_func = TestFunctions::f_singular;
        RealFunctionFromStdFunc func(sing_func);
        
        double time = benchmark([&]() {
            auto result = IntegrateTrap(func, 0.001, 1.0, TOL * 10);
            (void)result;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "MML", "Singular", time);
    }
    
    // =========================================================================
    //                       DERIVATION CATEGORY
    // =========================================================================
    
    const int DERIV_POINTS = BenchmarkConfig::DERIV_POINTS;
    const Real DERIV_H = BenchmarkConfig::DERIV_H;
    
    // Test: FirstDeriv - f'(x) for sin(x) at multiple points
    {
        std::function<Real(Real)> sin_func = TestFunctions::f_sin;
        RealFunctionFromStdFunc func(sin_func);
        
        double time = benchmark([&]() {
            Real sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                Real x = -3.0 + 6.0 * i / DERIV_POINTS;
                sum += Derivation::NDer2(func, x, DERIV_H);
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "MML", "FirstDeriv", time);
    }
    
    // Test: SecondDeriv - f''(x) for x^3 at multiple points
    {
        std::function<Real(Real)> poly_func = TestFunctions::f_poly;
        RealFunctionFromStdFunc func(poly_func);
        
        double time = benchmark([&]() {
            Real sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                Real x = -2.0 + 4.0 * i / DERIV_POINTS;
                // Second derivative using central differences twice
                Real x1 = func(x + DERIV_H);
                Real x0 = func(x);
                Real xm1 = func(x - DERIV_H);
                sum += (x1 - 2*x0 + xm1) / (DERIV_H * DERIV_H);
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "MML", "SecondDeriv", time);
    }
    
    // Test: PartialDeriv - ∂f/∂x for 2D function
    {
        auto gauss_2d = [](const VectorN<Real, 2>& x) {
            return std::exp(-(x[0]*x[0] + x[1]*x[1]));
        };
        ScalarFunctionFromStdFunc<2> func(gauss_2d);
        
        double time = benchmark([&]() {
            Real sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                VectorN<Real, 2> point;
                point[0] = -2.0 + 4.0 * i / DERIV_POINTS;
                point[1] = 1.0;
                sum += Derivation::NDer2Partial<2>(func, 0, point, DERIV_H);
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "MML", "PartialDeriv", time);
    }
    
    // Test: Gradient - ∇f for 3D function
    {
        auto sphere = [](const VectorN<Real, 3>& x) {
            return x[0]*x[0] + x[1]*x[1] + x[2]*x[2];
        };
        ScalarFunctionFromStdFunc<3> func(sphere);
        
        double time = benchmark([&]() {
            VectorN<Real, 3> sum;
            sum[0] = 0; sum[1] = 0; sum[2] = 0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                VectorN<Real, 3> point;
                point[0] = -1.0 + 2.0 * i / DERIV_POINTS;
                point[1] = 0.5;
                point[2] = -0.5;
                auto grad = Derivation::NDer2PartialByAll<3>(func, point, DERIV_H);
                sum = sum + grad;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "MML", "Gradient", time);
    }
    
    // Test: Jacobian - 2x2 system
    {
        auto vec_func = [](const VectorN<Real, 2>& x) {
            VectorN<Real, 2> result;
            result[0] = x[0]*x[0] + x[1];
            result[1] = x[0] + x[1]*x[1];
            return result;
        };
        VectorFunctionFromStdFunc<2> func(vec_func);
        
        double time = benchmark([&]() {
            MatrixNM<Real, 2, 2> sum;
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j)
                    sum(i, j) = 0.0;
            
            for (int i = 0; i < DERIV_POINTS; ++i) {
                VectorN<Real, 2> point;
                point[0] = -1.0 + 2.0 * i / DERIV_POINTS;
                point[1] = 0.5;
                auto jac = Derivation::calcJacobian<2>(func, point);
                sum = sum + jac;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "MML", "Jacobian", time);
    }
    
    std::cout << "  MML: Done" << std::endl;
}
