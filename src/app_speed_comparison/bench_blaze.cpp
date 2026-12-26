// Blaze Benchmark Implementation
// Note: Blaze does not have built-in eigensolvers
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "openblas_info.h"
#include <blaze/Math.h>

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    blaze::DynamicMatrix<double> random_matrix(int rows, int cols) {
        blaze::DynamicMatrix<double> M(rows, cols);
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j)
                M(i, j) = dist(gen);
        return M;
    }
    
    blaze::DynamicMatrix<double> random_spd_matrix(int n) {
        blaze::DynamicMatrix<double> A = random_matrix(n, n);
        blaze::DynamicMatrix<double> result = blaze::trans(A) * A;
        for (int i = 0; i < n; ++i)
            result(i, i) += n;
        return result;
    }
    
    blaze::DynamicVector<double> random_vector(int n) {
        blaze::DynamicVector<double> v(n);
        for (int i = 0; i < n; ++i)
            v[i] = dist(gen);
        return v;
    }
}

static void run_blaze_benchmarks(BenchmarkSuite& suite) {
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
        blaze::DynamicMatrix<double> A = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> B = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Blaze", "Add", time);
    }
    
    // Test: Dot Product
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        blaze::DynamicVector<double> a(VEC_N), b(VEC_N);
        for (int i = 0; i < VEC_N; ++i) {
            a[i] = dist(gen);
            b[i] = dist(gen);
        }
        double result;
        
        double time = benchmark([&]() {
            result = blaze::dot(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Blaze", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        blaze::DynamicMatrix<double> A = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> AT;
        
        double time = benchmark([&]() {
            AT = blaze::trans(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Blaze", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        blaze::DynamicVector<double> v(VEC_N);
        for (int i = 0; i < VEC_N; ++i) {
            v[i] = dist(gen);
        }
        double result;
        
        double time = benchmark([&]() {
            result = blaze::norm(v);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "Blaze", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain
    {
        blaze::DynamicMatrix<double> A = random_matrix(N, N);
        blaze::DynamicMatrix<double> B = random_matrix(N, N);
        blaze::DynamicMatrix<double> C = random_matrix(N, N);
        blaze::DynamicMatrix<double> result;
        
        double time = benchmark([&]() {
            result = A * B * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Blaze", "MatChain", time);
    }
    
    // Test: Matrix Exponential (Taylor series)
    {
        const int EXP_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        blaze::DynamicMatrix<double> A = random_matrix(EXP_N, EXP_N);
        A *= 0.01;
        
        blaze::DynamicMatrix<double> result;
        
        double time = benchmark([&]() {
            blaze::DynamicMatrix<double> expA(EXP_N, EXP_N, 0.0);
            for (int i = 0; i < EXP_N; ++i) expA(i, i) = 1.0;
            
            blaze::DynamicMatrix<double> term(EXP_N, EXP_N, 0.0);
            for (int i = 0; i < EXP_N; ++i) term(i, i) = 1.0;
            
            for (int k = 1; k <= TERMS; ++k) {
                term = term * A / static_cast<double>(k);
                expA += term;
            }
            result = expA;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Blaze", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Use blaze::StaticVector<double, 3> for positions, velocities, accelerations
        std::vector<blaze::StaticVector<double, 3>> pos(NB), vel(NB), acc(NB);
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
            acc[i] = {0.0, 0.0, 0.0};
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                acc[i] = {0.0, 0.0, 0.0};
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    blaze::StaticVector<double, 3> r_ij = pos[j] - pos[i];
                    double dist_sq = blaze::dot(r_ij, r_ij) + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    acc[i] += r_ij * (G * mass[j] / dist_cubed);
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                for (int i = 0; i < NB; ++i) {
                    pos[i] += vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::vector<blaze::StaticVector<double, 3>> old_acc = acc;
                for (int i = 0; i < NB; ++i) {
                    acc[i] = {0.0, 0.0, 0.0};
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        blaze::StaticVector<double, 3> r_ij = pos[j] - pos[i];
                        double dist_sq = blaze::dot(r_ij, r_ij) + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        acc[i] += r_ij * (G * mass[j] / dist_cubed);
                    }
                }
                
                for (int i = 0; i < NB; ++i) {
                    vel[i] += (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Blaze", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        std::vector<blaze::StaticVector<double, 3>> points(N), centroids(K), true_centers(K);
        for (int i = 0; i < K; ++i)
            true_centers[i] = {rnd() * 100.0, rnd() * 100.0, rnd() * 100.0};
        for (int i = 0; i < N; ++i) {
            int c = i % K;
            points[i] = {true_centers[c][0] + (rnd() - 0.5) * 10.0,
                         true_centers[c][1] + (rnd() - 0.5) * 10.0,
                         true_centers[c][2] + (rnd() - 0.5) * 10.0};
        }
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            for (int i = 0; i < K; ++i)
                centroids[i] = points[std::rand() % N];
            
            for (int iter = 0; iter < ITERS; ++iter) {
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        blaze::StaticVector<double, 3> diff = points[i] - centroids[j];
                        double d = blaze::dot(diff, diff);
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                std::vector<blaze::StaticVector<double, 3>> sums(K, blaze::StaticVector<double, 3>{0,0,0});
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    sums[assignments[i]] += points[i];
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) centroids[j] = sums[j] / (double)counts[j];
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Blaze", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        // Cross product helper for Blaze StaticVector<3>
        auto cross3 = [](const blaze::StaticVector<double, 3>& a, const blaze::StaticVector<double, 3>& b) {
            return blaze::StaticVector<double, 3>{
                a[1]*b[2] - a[2]*b[1],
                a[2]*b[0] - a[0]*b[2],
                a[0]*b[1] - a[1]*b[0]
            };
        };
        
        struct Triangle { blaze::StaticVector<double, 3> v0, v1, v2; };
        struct Ray { blaze::StaticVector<double, 3> origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            blaze::StaticVector<double, 3> c = {rnd()*100-50, rnd()*100-50, rnd()*100-50};
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0 = c + blaze::StaticVector<double, 3>{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v1 = c + blaze::StaticVector<double, 3>{rnd()*s, rnd()*s, rnd()*s};
            tris[i].v2 = c + blaze::StaticVector<double, 3>{rnd()*s, rnd()*s, rnd()*s};
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin = {rnd()*200-100, rnd()*200-100, rnd()*200-100};
            blaze::StaticVector<double, 3> d = {rnd()-0.5, rnd()-0.5, rnd()-0.5};
            rays[i].dir = d / blaze::norm(d);
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            for (int r = 0; r < NR; ++r) {
                const blaze::StaticVector<double, 3>& ro = rays[r].origin;
                const blaze::StaticVector<double, 3>& rd = rays[r].dir;
                for (int t = 0; t < NT; ++t) {
                    blaze::StaticVector<double, 3> e1 = tris[t].v1 - tris[t].v0;
                    blaze::StaticVector<double, 3> e2 = tris[t].v2 - tris[t].v0;
                    blaze::StaticVector<double, 3> h = cross3(rd, e2);
                    double a = blaze::dot(e1, h);
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    blaze::StaticVector<double, 3> sv = ro - tris[t].v0;
                    double u = f * blaze::dot(sv, h);
                    if (u < 0.0 || u > 1.0) continue;
                    blaze::StaticVector<double, 3> q = cross3(sv, e1);
                    double v = f * blaze::dot(rd, q);
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = f * blaze::dot(e2, q);
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "Blaze", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve (using LU)
    {
        blaze::DynamicMatrix<double> A = random_spd_matrix(SOLVE_N);
        blaze::DynamicVector<double> b = random_vector(SOLVE_N);
        blaze::DynamicVector<double> x;
        
        double time = benchmark([&]() {
            blaze::DynamicMatrix<double> L, U;
            blaze::DynamicMatrix<double, blaze::columnMajor> P;
            blaze::lu(A, L, U, P);
            blaze::DynamicVector<double> pb = P * b;
            blaze::DynamicVector<double> y = blaze::solve(L, pb);
            x = blaze::solve(U, y);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Blaze", "LinSolve", time);
    }
    
    // Test: Gram Matrix
    {
        blaze::DynamicMatrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
        blaze::DynamicMatrix<double> gram;
        
        double time = benchmark([&]() {
            gram = blaze::trans(A) * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Blaze", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        blaze::DynamicMatrix<double> A = random_spd_matrix(INV_N);
        blaze::DynamicMatrix<double> inv;
        
        double time = benchmark([&]() {
            inv = blaze::inv(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Blaze", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition (LLH - lower triangular)
    {
        blaze::DynamicMatrix<double> A = random_spd_matrix(SOLVE_N);
        blaze::DynamicMatrix<double> L;
        
        double time = benchmark([&]() {
            L.resize(SOLVE_N, SOLVE_N);
            blaze::llh(A, L);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Blaze", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        blaze::DynamicMatrix<double> A = random_matrix(SOLVE_N, SOLVE_N);
        blaze::DynamicMatrix<double> Q;
        blaze::DynamicMatrix<double> R;
        
        double time = benchmark([&]() {
            blaze::qr(A, Q, R);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Blaze", "QR", time);
    }
    
    // Note: Blaze does not provide built-in SVD or general least squares
    // SVD and LstSq categories not available for Blaze
    
    // Note: Blaze does not provide eigenvalue solvers
    // EigenSolvers category not available for Blaze
    
    std::cout << "  Blaze: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "Blaze"; }
std::string bench_backend() { return "reference LAPACK on " + openblas_backend(); }
void bench_run(BenchmarkSuite& suite) {
    run_blaze_benchmarks(suite);
}
