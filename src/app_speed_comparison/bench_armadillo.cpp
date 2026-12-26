// Armadillo Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "openblas_info.h"
#include <armadillo>

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    arma::mat random_matrix(int rows, int cols) {
        arma::mat M(rows, cols);
        M.imbue([&]() { return dist(gen); });
        return M;
    }
    
    arma::mat random_spd_matrix(int n) {
        arma::mat A = random_matrix(n, n);
        arma::mat result = A.t() * A;
        result.diag() += n;
        return result;
    }
    
    arma::mat random_symmetric_matrix(int n) {
        arma::mat A = random_matrix(n, n);
        arma::mat result = (A + A.t()) / 2.0;
        result.diag() += n;
        return result;
    }
    
    arma::vec random_vector(int n) {
        arma::vec v(n);
        v.imbue([&]() { return dist(gen); });
        return v;
    }
}

static void run_armadillo_benchmarks(BenchmarkSuite& suite) {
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
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat B = random_matrix(LARGE_N, LARGE_N);
        arma::mat C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Armadillo", "Add", time);
    }
    
    // Test: Dot Product
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        arma::vec a(VEC_N, arma::fill::randu);
        arma::vec b(VEC_N, arma::fill::randu);
        double result;
        
        double time = benchmark([&]() {
            result = arma::dot(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Armadillo", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat AT;
        
        double time = benchmark([&]() {
            AT = A.t();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Armadillo", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        arma::vec v(VEC_N, arma::fill::randu);
        double result;
        
        double time = benchmark([&]() {
            result = arma::norm(v, 2);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Armadillo", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain (A * B * C)
    {
        arma::mat A = random_matrix(N, N);
        arma::mat B = random_matrix(N, N);
        arma::mat C = random_matrix(N, N);
        arma::mat result;
        
        double time = benchmark([&]() {
            arma::mat temp = A * B;
            result = temp * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Armadillo", "MatChain", time);
    }
    
    // Test: Matrix Exponential (native)
    {
        const int EXP_N = BenchmarkConfig::MATEXP_SIZE;
        arma::mat A(EXP_N, EXP_N, arma::fill::randu);
        A *= 0.01;
        arma::mat result;
        
        double time = benchmark([&]() {
            result = arma::expmat(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Armadillo", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Use arma::vec3 for positions, velocities, accelerations
        std::vector<arma::vec3> pos(NB), vel(NB), acc(NB);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            pos[i] = {r * std::sin(theta) * std::cos(phi),
                      r * std::sin(theta) * std::sin(phi),
                      r * std::cos(theta)};
            vel[i] = {(rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1};
            acc[i].zeros();
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                acc[i].zeros();
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    arma::vec3 r_ij = pos[j] - pos[i];
                    double dist_sq = arma::dot(r_ij, r_ij) + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    acc[i] += r_ij * (G * mass[j] / dist_cubed);
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                for (int i = 0; i < NB; ++i) {
                    pos[i] += vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::vector<arma::vec3> old_acc = acc;
                for (int i = 0; i < NB; ++i) {
                    acc[i].zeros();
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        arma::vec3 r_ij = pos[j] - pos[i];
                        double dist_sq = arma::dot(r_ij, r_ij) + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        acc[i] += r_ij * (G * mass[j] / dist_cubed);
                    }
                }
                
                for (int i = 0; i < NB; ++i) {
                    vel[i] += (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Armadillo", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        std::vector<arma::vec3> points(N), centroids(K), true_centers(K);
        for (int i = 0; i < K; ++i)
            true_centers[i] = {rnd() * 100.0, rnd() * 100.0, rnd() * 100.0};
        for (int i = 0; i < N; ++i) {
            int c = i % K;
            points[i] = {true_centers[c](0) + (rnd() - 0.5) * 10.0,
                         true_centers[c](1) + (rnd() - 0.5) * 10.0,
                         true_centers[c](2) + (rnd() - 0.5) * 10.0};
        }
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            for (int i = 0; i < K; ++i)
                centroids[i] = points[std::rand() % N];
            
            for (int iter = 0; iter < ITERS; ++iter) {
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        arma::vec3 diff = points[i] - centroids[j];
                        double d = arma::dot(diff, diff);
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                std::vector<arma::vec3> sums(K);
                for (int j = 0; j < K; ++j) sums[j].zeros();
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    sums[assignments[i]] += points[i];
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) centroids[j] = sums[j] / (double)counts[j];
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Armadillo", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        struct Triangle { arma::vec3 v0, v1, v2; };
        struct Ray { arma::vec3 origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            arma::vec3 c = {rnd()*100-50, rnd()*100-50, rnd()*100-50};
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0 = c + arma::vec3{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v1 = c + arma::vec3{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v2 = c + arma::vec3{rnd()*s, rnd()*s, rnd()*s};
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin = {rnd()*200-100, rnd()*200-100, rnd()*200-100};
            arma::vec3 d = {rnd()-0.5, rnd()-0.5, rnd()-0.5};
            rays[i].dir = arma::normalise(d);
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            for (int r = 0; r < NR; ++r) {
                const arma::vec3& ro = rays[r].origin;
                const arma::vec3& rd = rays[r].dir;
                for (int t = 0; t < NT; ++t) {
                    arma::vec3 e1 = tris[t].v1 - tris[t].v0;
                    arma::vec3 e2 = tris[t].v2 - tris[t].v0;
                    arma::vec3 h = arma::cross(rd, e2);
                    double a = arma::dot(e1, h);
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    arma::vec3 sv = ro - tris[t].v0;
                    double u = f * arma::dot(sv, h);
                    if (u < 0.0 || u > 1.0) continue;
                    arma::vec3 q = arma::cross(sv, e1);
                    double v = f * arma::dot(rd, q);
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = f * arma::dot(e2, q);
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Armadillo", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve
    {
        arma::mat A = random_matrix(SOLVE_N, SOLVE_N);
        arma::vec b = random_vector(SOLVE_N);
        arma::vec x;
        
        double time = benchmark([&]() {
            x = arma::solve(A, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "LinSolve", time);
    }
    
    // Test: Gram Matrix
    {
        arma::mat A = random_matrix(GRAM_ROWS, GRAM_COLS);
        arma::mat gram;
        
        double time = benchmark([&]() {
            gram = A.t() * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        arma::mat A = random_matrix(INV_N, INV_N);
        arma::mat inv;
        
        double time = benchmark([&]() {
            inv = arma::inv(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition
    {
        arma::mat A = random_spd_matrix(SOLVE_N);
        arma::mat L;
        
        double time = benchmark([&]() {
            L = arma::chol(A, "lower");
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        arma::mat A = random_matrix(SOLVE_N, SOLVE_N);
        arma::mat Q, R;
        
        double time = benchmark([&]() {
            arma::qr(Q, R, A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "QR", time);
    }
    
    // Test: SVD
    {
        arma::mat A = random_matrix(SOLVE_N, SOLVE_N);
        arma::mat U, V;
        arma::vec s;
        
        double time = benchmark([&]() {
            arma::svd(U, s, V, A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "SVD", time);
    }
    
    // Test: Least Squares
    {
        const int M = SOLVE_N;
        const int NN = SOLVE_N / 2;
        arma::mat A = random_matrix(M, NN);
        arma::vec b = random_vector(M);
        arma::vec x;
        
        double time = benchmark([&]() {
            x = arma::solve(A, b);  // Automatically uses QR for overdetermined
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "LstSq", time);
    }
    
    // =========================================================================
    //                         EIGENSOLVERS CATEGORY
    // =========================================================================
    
    // Test: General Eigenvalue Problem (non-symmetric)
    {
        arma::mat A = random_matrix(EIGEN_N, EIGEN_N) * 0.5;
        
        double time = benchmark([&]() {
            arma::cx_vec eigval;
            arma::cx_mat eigvec;
            arma::eig_gen(eigval, eigvec, A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "Armadillo", "EigenGen", time);
    }
    
    // Test: Symmetric Eigenvalue Problem
    {
        arma::mat A = random_symmetric_matrix(EIGEN_N);
        
        double time = benchmark([&]() {
            arma::vec eigval;
            arma::mat eigvec;
            arma::eig_sym(eigval, eigvec, A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "Armadillo", "EigenSym", time);
    }
    
    std::cout << "  Armadillo: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "Armadillo"; }
std::string bench_backend() { return "reference LAPACK on " + openblas_backend(); }
void bench_run(BenchmarkSuite& suite) {
    run_armadillo_benchmarks(suite);
}
