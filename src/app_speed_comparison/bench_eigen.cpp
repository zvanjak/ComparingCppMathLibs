// Eigen Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "openblas_info.h"
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Eigen::MatrixXd random_matrix(int rows, int cols) {
        return Eigen::MatrixXd::NullaryExpr(rows, cols, [&]() { return dist(gen); });
    }
    
    Eigen::MatrixXd random_spd_matrix(int n) {
        Eigen::MatrixXd A = random_matrix(n, n);
        Eigen::MatrixXd result = A.transpose() * A;
        result.diagonal().array() += n;
        return result;
    }
    
    Eigen::MatrixXd random_symmetric_matrix(int n) {
        Eigen::MatrixXd A = random_matrix(n, n);
        Eigen::MatrixXd result = (A + A.transpose()) / 2.0;
        result.diagonal().array() += n;
        return result;
    }
    
    Eigen::VectorXd random_vector(int n) {
        return Eigen::VectorXd::NullaryExpr(n, [&]() { return dist(gen); });
    }
}

static void run_eigen_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    const int EIGEN_N = BenchmarkConfig::EIGEN_SIZE;
    
    gen.seed(42);
    
    // =========================================================================
    //                        VECMAT BASIC CATEGORY
    // =========================================================================
    
    // Test: Matrix Addition
    {
        Eigen::MatrixXd A = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd B = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Eigen", "Add", time);
    }
    
    // Test: Dot Product (large vectors)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Eigen::VectorXd a = Eigen::VectorXd::NullaryExpr(VN, [&]() { return dist(gen); });
        Eigen::VectorXd b = Eigen::VectorXd::NullaryExpr(VN, [&]() { return dist(gen); });
        double result;
        
        double time = benchmark([&]() {
            result = a.dot(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Eigen", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        Eigen::MatrixXd A = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd AT;
        
        double time = benchmark([&]() {
            AT = A.transpose().eval();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Eigen", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Eigen::VectorXd v = Eigen::VectorXd::NullaryExpr(VN, [&]() { return dist(gen); });
        double result;
        
        double time = benchmark([&]() {
            result = v.norm();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Eigen", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain
    {
        Eigen::MatrixXd A = random_matrix(N, N);
        Eigen::MatrixXd B = random_matrix(N, N);
        Eigen::MatrixXd C = random_matrix(N, N);
        Eigen::MatrixXd result;
        
        double time = benchmark([&]() {
            result = A * B * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Eigen", "MatChain", time);
    }
    
    // Test: Matrix Exponential (Taylor series)
    {
        const int ME_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        Eigen::MatrixXd A = random_matrix(ME_N, ME_N) * 0.1;
        Eigen::MatrixXd expA;
        
        double time = benchmark([&]() {
            Eigen::MatrixXd I = Eigen::MatrixXd::Identity(ME_N, ME_N);
            Eigen::MatrixXd term = I;
            expA = I;
            for (int k = 1; k < TERMS; ++k) {
                term = term * A / k;
                expA += term;
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Eigen", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Initialize particles using Eigen::Vector3d
        std::vector<Eigen::Vector3d> pos(NB), vel(NB), acc(NB);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            pos[i] = Eigen::Vector3d(r * std::sin(theta) * std::cos(phi),
                                     r * std::sin(theta) * std::sin(phi),
                                     r * std::cos(theta));
            vel[i] = Eigen::Vector3d((rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1);
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                acc[i] = Eigen::Vector3d::Zero();
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    Eigen::Vector3d r_ij = pos[j] - pos[i];
                    double dist_sq = r_ij.squaredNorm() + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    acc[i] += r_ij * (G * mass[j] / dist_cubed);
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                for (int i = 0; i < NB; ++i) {
                    pos[i] += vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::vector<Eigen::Vector3d> old_acc = acc;
                for (int i = 0; i < NB; ++i) {
                    acc[i] = Eigen::Vector3d::Zero();
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        Eigen::Vector3d r_ij = pos[j] - pos[i];
                        double dist_sq = r_ij.squaredNorm() + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        acc[i] += r_ij * (G * mass[j] / dist_cubed);
                    }
                }
                
                for (int i = 0; i < NB; ++i) {
                    vel[i] += (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Eigen", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        std::vector<Eigen::Vector3d> points(N);
        std::vector<Eigen::Vector3d> true_centers(K);
        for (int i = 0; i < K; ++i)
            true_centers[i] = Eigen::Vector3d(rnd() * 100.0, rnd() * 100.0, rnd() * 100.0);
        for (int i = 0; i < N; ++i) {
            int c = i % K;
            points[i] = Eigen::Vector3d(true_centers[c](0) + (rnd() - 0.5) * 10.0,
                                        true_centers[c](1) + (rnd() - 0.5) * 10.0,
                                        true_centers[c](2) + (rnd() - 0.5) * 10.0);
        }
        
        std::vector<Eigen::Vector3d> centroids(K);
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            for (int i = 0; i < K; ++i)
                centroids[i] = points[std::rand() % N];
            
            for (int iter = 0; iter < ITERS; ++iter) {
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        double d = (points[i] - centroids[j]).squaredNorm();
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                std::vector<Eigen::Vector3d> sums(K, Eigen::Vector3d::Zero());
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    sums[assignments[i]] += points[i];
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) centroids[j] = sums[j] / (double)counts[j];
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Eigen", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        struct Triangle { Eigen::Vector3d v0, v1, v2; };
        struct Ray { Eigen::Vector3d origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            Eigen::Vector3d c(rnd()*100-50, rnd()*100-50, rnd()*100-50);
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0 = c + Eigen::Vector3d(rnd()*s, rnd()*s, rnd()*s);
            tris[i].v1 = c + Eigen::Vector3d(rnd()*s, rnd()*s, rnd()*s);
            tris[i].v2 = c + Eigen::Vector3d(rnd()*s, rnd()*s, rnd()*s);
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin = Eigen::Vector3d(rnd()*200-100, rnd()*200-100, rnd()*200-100);
            Eigen::Vector3d d(rnd()-0.5, rnd()-0.5, rnd()-0.5);
            rays[i].dir = d.normalized();
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            for (int r = 0; r < NR; ++r) {
                const Eigen::Vector3d& ro = rays[r].origin;
                const Eigen::Vector3d& rd = rays[r].dir;
                for (int t = 0; t < NT; ++t) {
                    Eigen::Vector3d e1 = tris[t].v1 - tris[t].v0;
                    Eigen::Vector3d e2 = tris[t].v2 - tris[t].v0;
                    Eigen::Vector3d h = rd.cross(e2);
                    double a = e1.dot(h);
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    Eigen::Vector3d sv = ro - tris[t].v0;
                    double u = f * sv.dot(h);
                    if (u < 0.0 || u > 1.0) continue;
                    Eigen::Vector3d q = sv.cross(e1);
                    double v = f * rd.dot(q);
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = f * e2.dot(q);
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Eigen", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve (LU)
    {
        Eigen::MatrixXd A = random_matrix(SOLVE_N, SOLVE_N);
        Eigen::VectorXd b = random_vector(SOLVE_N);
        Eigen::VectorXd x;
        
        double time = benchmark([&]() {
            x = A.lu().solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "LinSolve", time);
    }
    
    // Test: Gram Matrix
    {
        Eigen::MatrixXd A = random_matrix(GRAM_ROWS, GRAM_COLS);
        Eigen::MatrixXd gram;
        
        double time = benchmark([&]() {
            gram = A.transpose() * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        Eigen::MatrixXd A = random_matrix(INV_N, INV_N);
        Eigen::MatrixXd inv;
        
        double time = benchmark([&]() {
            inv = A.inverse();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition (LLT for SPD matrices)
    {
        Eigen::MatrixXd A = random_spd_matrix(SOLVE_N);
        
        double time = benchmark([&]() {
            Eigen::LLT<Eigen::MatrixXd> llt(A);
            (void)llt;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        Eigen::MatrixXd A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            Eigen::HouseholderQR<Eigen::MatrixXd> qr(A);
            Eigen::MatrixXd Q = qr.householderQ();
            Eigen::MatrixXd R = qr.matrixQR().triangularView<Eigen::Upper>();
            (void)Q; (void)R;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "QR", time);
    }
    
    // Test: SVD (BDCSVD, Eigen's recommendation for large matrices)
    {
        Eigen::MatrixXd A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            Eigen::BDCSVD<Eigen::MatrixXd> svd(A, Eigen::ComputeFullU | Eigen::ComputeFullV);
            (void)svd;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "SVD", time);
    }
    
    // Test: Least Squares (via QR)
    {
        const int M = SOLVE_N;
        const int NN = SOLVE_N / 2;
        Eigen::MatrixXd A = random_matrix(M, NN);
        Eigen::VectorXd b = random_vector(M);
        Eigen::VectorXd x;
        
        double time = benchmark([&]() {
            x = A.householderQr().solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Eigen", "LstSq", time);
    }
    
    // =========================================================================
    //                         EIGENSOLVERS CATEGORY
    // =========================================================================
    
    // Test: General Eigenvalue Problem (non-symmetric)
    {
        Eigen::MatrixXd A = random_matrix(EIGEN_N, EIGEN_N) * 0.5;
        
        double time = benchmark([&]() {
            Eigen::EigenSolver<Eigen::MatrixXd> solver(A);
            auto eigenvalues = solver.eigenvalues();
            (void)eigenvalues;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "Eigen", "EigenGen", time);
    }
    
    // Test: Symmetric Eigenvalue Problem (SelfAdjoint - more efficient)
    {
        Eigen::MatrixXd A = random_symmetric_matrix(EIGEN_N);
        
        double time = benchmark([&]() {
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(A);
            auto eigenvalues = solver.eigenvalues();
            (void)eigenvalues;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "Eigen", "EigenSym", time);
    }
    
    std::cout << "  Eigen: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "Eigen"; }
std::string bench_backend() { return openblas_backend(); }
void bench_run(BenchmarkSuite& suite) {
    run_eigen_benchmarks(suite);
}
