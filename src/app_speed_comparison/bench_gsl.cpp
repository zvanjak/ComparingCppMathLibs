// GSL Benchmark Implementation
#include <cmath>
#include <random>
#include <memory>

#include "bench_interface.h"
#include "test_functions.h"
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_deriv.h>

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    // RAII wrappers for GSL types
    struct GslMatrixDeleter {
        void operator()(gsl_matrix* m) { if (m) gsl_matrix_free(m); }
    };
    struct GslVectorDeleter {
        void operator()(gsl_vector* v) { if (v) gsl_vector_free(v); }
    };
    struct GslPermutationDeleter {
        void operator()(gsl_permutation* p) { if (p) gsl_permutation_free(p); }
    };
    struct GslVectorComplexDeleter {
        void operator()(gsl_vector_complex* v) { if (v) gsl_vector_complex_free(v); }
    };
    struct GslMatrixComplexDeleter {
        void operator()(gsl_matrix_complex* m) { if (m) gsl_matrix_complex_free(m); }
    };
    struct GslEigenNonsymmvWorkspaceDeleter {
        void operator()(gsl_eigen_nonsymmv_workspace* w) { if (w) gsl_eigen_nonsymmv_free(w); }
    };
    struct GslEigenSymmvWorkspaceDeleter {
        void operator()(gsl_eigen_symmv_workspace* w) { if (w) gsl_eigen_symmv_free(w); }
    };
    
    using MatrixPtr = std::unique_ptr<gsl_matrix, GslMatrixDeleter>;
    using VectorPtr = std::unique_ptr<gsl_vector, GslVectorDeleter>;
    using PermPtr = std::unique_ptr<gsl_permutation, GslPermutationDeleter>;
    using VectorComplexPtr = std::unique_ptr<gsl_vector_complex, GslVectorComplexDeleter>;
    using MatrixComplexPtr = std::unique_ptr<gsl_matrix_complex, GslMatrixComplexDeleter>;
    using EigenNonsymmvWorkspacePtr = std::unique_ptr<gsl_eigen_nonsymmv_workspace, GslEigenNonsymmvWorkspaceDeleter>;
    using EigenSymmvWorkspacePtr = std::unique_ptr<gsl_eigen_symmv_workspace, GslEigenSymmvWorkspaceDeleter>;
    
    MatrixPtr random_matrix(int rows, int cols) {
        MatrixPtr M(gsl_matrix_alloc(rows, cols));
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j)
                gsl_matrix_set(M.get(), i, j, dist(gen));
        return M;
    }
    
    MatrixPtr random_spd_matrix(int n) {
        MatrixPtr A = random_matrix(n, n);
        MatrixPtr result(gsl_matrix_alloc(n, n));
        // result = A^T * A
        gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, A.get(), A.get(), 0.0, result.get());
        // Add diagonal
        for (int i = 0; i < n; ++i)
            gsl_matrix_set(result.get(), i, i, gsl_matrix_get(result.get(), i, i) + n);
        return result;
    }
    
    MatrixPtr random_symmetric_matrix(int n) {
        MatrixPtr A = random_matrix(n, n);
        MatrixPtr result(gsl_matrix_alloc(n, n));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                double val = (gsl_matrix_get(A.get(), i, j) + gsl_matrix_get(A.get(), j, i)) / 2.0;
                gsl_matrix_set(result.get(), i, j, val);
            }
        }
        // Add diagonal for stability
        for (int i = 0; i < n; ++i)
            gsl_matrix_set(result.get(), i, i, gsl_matrix_get(result.get(), i, i) + n);
        return result;
    }
    
    VectorPtr random_vector(int n) {
        VectorPtr v(gsl_vector_alloc(n));
        for (int i = 0; i < n; ++i)
            gsl_vector_set(v.get(), i, dist(gen));
        return v;
    }
}

void run_gsl_benchmarks(BenchmarkSuite& suite) {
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
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr B = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr C(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_memcpy(C.get(), A.get());
            gsl_matrix_add(C.get(), B.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "GSL", "Add", time);
    }
    
    // Test: Dot Product (large vectors)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        VectorPtr a(gsl_vector_alloc(VN));
        VectorPtr b(gsl_vector_alloc(VN));
        for (int i = 0; i < VN; ++i) {
            gsl_vector_set(a.get(), i, dist(gen));
            gsl_vector_set(b.get(), i, dist(gen));
        }
        double result;
        
        double time = benchmark([&]() {
            gsl_blas_ddot(a.get(), b.get(), &result);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "GSL", "DotProd", time);
    }
    
    // Test: Matrix Transpose
    {
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr AT(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_transpose_memcpy(AT.get(), A.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "GSL", "Transpose", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        VectorPtr v(gsl_vector_alloc(VN));
        for (int i = 0; i < VN; ++i)
            gsl_vector_set(v.get(), i, dist(gen));
        double result;
        
        double time = benchmark([&]() {
            result = gsl_blas_dnrm2(v.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "GSL", "VecNorm", time);
    }
    
    // =========================================================================
    //                        VECMAT ADVANCED CATEGORY
    // =========================================================================
    
    // Test: Matrix Chain (A * B * C)
    {
        MatrixPtr A = random_matrix(N, N);
        MatrixPtr B = random_matrix(N, N);
        MatrixPtr C = random_matrix(N, N);
        MatrixPtr temp(gsl_matrix_alloc(N, N));
        MatrixPtr result(gsl_matrix_alloc(N, N));
        
        double time = benchmark([&]() {
            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A.get(), B.get(), 0.0, temp.get());
            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, temp.get(), C.get(), 0.0, result.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "GSL", "MatChain", time);
    }
    
    // Test: Matrix Exponential (Taylor series)
    {
        const int ME_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        MatrixPtr A = random_matrix(ME_N, ME_N);
        gsl_matrix_scale(A.get(), 0.1);
        MatrixPtr expA(gsl_matrix_alloc(ME_N, ME_N));
        
        double time = benchmark([&]() {
            MatrixPtr term(gsl_matrix_alloc(ME_N, ME_N));
            MatrixPtr temp(gsl_matrix_alloc(ME_N, ME_N));
            
            gsl_matrix_set_identity(expA.get());
            gsl_matrix_set_identity(term.get());
            
            for (int k = 1; k < TERMS; ++k) {
                gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, term.get(), A.get(), 0.0, temp.get());
                gsl_matrix_memcpy(term.get(), temp.get());
                gsl_matrix_scale(term.get(), 1.0 / k);
                gsl_matrix_add(expA.get(), term.get());
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "GSL", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Use GSL vectors for positions, velocities, accelerations (3 components each)
        std::vector<VectorPtr> pos(NB), vel(NB), acc(NB);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            pos[i] = VectorPtr(gsl_vector_alloc(3));
            vel[i] = VectorPtr(gsl_vector_alloc(3));
            acc[i] = VectorPtr(gsl_vector_alloc(3));
            
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            gsl_vector_set(pos[i].get(), 0, r * std::sin(theta) * std::cos(phi));
            gsl_vector_set(pos[i].get(), 1, r * std::sin(theta) * std::sin(phi));
            gsl_vector_set(pos[i].get(), 2, r * std::cos(theta));
            
            gsl_vector_set(vel[i].get(), 0, (rnd() - 0.5) * 0.1);
            gsl_vector_set(vel[i].get(), 1, (rnd() - 0.5) * 0.1);
            gsl_vector_set(vel[i].get(), 2, (rnd() - 0.5) * 0.1);
            
            gsl_vector_set_zero(acc[i].get());
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            VectorPtr r_ij(gsl_vector_alloc(3));
            
            // Compute initial accelerations
            for (int i = 0; i < NB; ++i) {
                gsl_vector_set_zero(acc[i].get());
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    gsl_vector_memcpy(r_ij.get(), pos[j].get());
                    gsl_vector_sub(r_ij.get(), pos[i].get());
                    double dist_sq = 0;
                    gsl_blas_ddot(r_ij.get(), r_ij.get(), &dist_sq);
                    dist_sq += SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    gsl_blas_daxpy(G * mass[j] / dist_cubed, r_ij.get(), acc[i].get());
                }
            }
            
            // Velocity Verlet integration
            std::vector<VectorPtr> old_acc(NB);
            for (int i = 0; i < NB; ++i)
                old_acc[i] = VectorPtr(gsl_vector_alloc(3));
            
            for (int step = 0; step < STEPS; ++step) {
                // Update positions
                for (int i = 0; i < NB; ++i) {
                    gsl_blas_daxpy(dt, vel[i].get(), pos[i].get());
                    gsl_blas_daxpy(0.5 * dt * dt, acc[i].get(), pos[i].get());
                }
                
                // Store old accelerations
                for (int i = 0; i < NB; ++i)
                    gsl_vector_memcpy(old_acc[i].get(), acc[i].get());
                
                // Compute new accelerations
                for (int i = 0; i < NB; ++i) {
                    gsl_vector_set_zero(acc[i].get());
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        gsl_vector_memcpy(r_ij.get(), pos[j].get());
                        gsl_vector_sub(r_ij.get(), pos[i].get());
                        double dist_sq = 0;
                        gsl_blas_ddot(r_ij.get(), r_ij.get(), &dist_sq);
                        dist_sq += SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        gsl_blas_daxpy(G * mass[j] / dist_cubed, r_ij.get(), acc[i].get());
                    }
                }
                
                // Update velocities
                for (int i = 0; i < NB; ++i) {
                    gsl_blas_daxpy(0.5 * dt, old_acc[i].get(), vel[i].get());
                    gsl_blas_daxpy(0.5 * dt, acc[i].get(), vel[i].get());
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "GSL", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int N = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        std::srand(456);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        std::vector<VectorPtr> points(N), centroids(K), true_centers(K);
        for (int i = 0; i < K; ++i) {
            true_centers[i] = VectorPtr(gsl_vector_alloc(3));
            gsl_vector_set(true_centers[i].get(), 0, rnd() * 100.0);
            gsl_vector_set(true_centers[i].get(), 1, rnd() * 100.0);
            gsl_vector_set(true_centers[i].get(), 2, rnd() * 100.0);
        }
        for (int i = 0; i < N; ++i) {
            points[i] = VectorPtr(gsl_vector_alloc(3));
            int c = i % K;
            gsl_vector_set(points[i].get(), 0, gsl_vector_get(true_centers[c].get(), 0) + (rnd() - 0.5) * 10.0);
            gsl_vector_set(points[i].get(), 1, gsl_vector_get(true_centers[c].get(), 1) + (rnd() - 0.5) * 10.0);
            gsl_vector_set(points[i].get(), 2, gsl_vector_get(true_centers[c].get(), 2) + (rnd() - 0.5) * 10.0);
        }
        for (int i = 0; i < K; ++i)
            centroids[i] = VectorPtr(gsl_vector_alloc(3));
        std::vector<int> assignments(N);
        
        double time = benchmark([&]() {
            for (int i = 0; i < K; ++i)
                gsl_vector_memcpy(centroids[i].get(), points[std::rand() % N].get());
            
            VectorPtr diff(gsl_vector_alloc(3));
            for (int iter = 0; iter < ITERS; ++iter) {
                for (int i = 0; i < N; ++i) {
                    double min_dist = 1e30;
                    for (int j = 0; j < K; ++j) {
                        gsl_vector_memcpy(diff.get(), points[i].get());
                        gsl_vector_sub(diff.get(), centroids[j].get());
                        double d = 0;
                        gsl_blas_ddot(diff.get(), diff.get(), &d);
                        if (d < min_dist) { min_dist = d; assignments[i] = j; }
                    }
                }
                std::vector<VectorPtr> sums(K);
                for (int j = 0; j < K; ++j) {
                    sums[j] = VectorPtr(gsl_vector_calloc(3));
                }
                std::vector<int> counts(K, 0);
                for (int i = 0; i < N; ++i) {
                    gsl_vector_add(sums[assignments[i]].get(), points[i].get());
                    counts[assignments[i]]++;
                }
                for (int j = 0; j < K; ++j)
                    if (counts[j] > 0) gsl_vector_scale(sums[j].get(), 1.0 / counts[j]);
                for (int j = 0; j < K; ++j)
                    gsl_vector_memcpy(centroids[j].get(), sums[j].get());
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "GSL", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection (Möller-Trumbore)
    {
        const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
        const int NR = BenchmarkConfig::RAYTRI_RAYS;
        const double EPS = 1e-9;
        
        std::srand(789);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        // Helper for cross product (GSL doesn't have one for 3D)
        auto cross3 = [](gsl_vector* a, gsl_vector* b, gsl_vector* result) {
            double a0 = gsl_vector_get(a, 0), a1 = gsl_vector_get(a, 1), a2 = gsl_vector_get(a, 2);
            double b0 = gsl_vector_get(b, 0), b1 = gsl_vector_get(b, 1), b2 = gsl_vector_get(b, 2);
            gsl_vector_set(result, 0, a1*b2 - a2*b1);
            gsl_vector_set(result, 1, a2*b0 - a0*b2);
            gsl_vector_set(result, 2, a0*b1 - a1*b0);
        };
        
        struct Triangle { VectorPtr v0, v1, v2; };
        struct Ray { VectorPtr origin, dir; };
        
        std::vector<Triangle> tris(NT);
        for (int i = 0; i < NT; ++i) {
            double cx = rnd()*100-50, cy = rnd()*100-50, cz = rnd()*100-50;
            double s = 1.0 + rnd() * 5.0;
            tris[i].v0 = VectorPtr(gsl_vector_alloc(3));
            tris[i].v1 = VectorPtr(gsl_vector_alloc(3));
            tris[i].v2 = VectorPtr(gsl_vector_alloc(3));
            gsl_vector_set(tris[i].v0.get(), 0, cx + rnd()*s); gsl_vector_set(tris[i].v0.get(), 1, cy + rnd()*s); gsl_vector_set(tris[i].v0.get(), 2, cz + rnd()*s);
            gsl_vector_set(tris[i].v1.get(), 0, cx + rnd()*s); gsl_vector_set(tris[i].v1.get(), 1, cy + rnd()*s); gsl_vector_set(tris[i].v1.get(), 2, cz + rnd()*s);
            gsl_vector_set(tris[i].v2.get(), 0, cx + rnd()*s); gsl_vector_set(tris[i].v2.get(), 1, cy + rnd()*s); gsl_vector_set(tris[i].v2.get(), 2, cz + rnd()*s);
        }
        
        std::vector<Ray> rays(NR);
        for (int i = 0; i < NR; ++i) {
            rays[i].origin = VectorPtr(gsl_vector_alloc(3));
            rays[i].dir = VectorPtr(gsl_vector_alloc(3));
            gsl_vector_set(rays[i].origin.get(), 0, rnd()*200-100);
            gsl_vector_set(rays[i].origin.get(), 1, rnd()*200-100);
            gsl_vector_set(rays[i].origin.get(), 2, rnd()*200-100);
            double dx = rnd()-0.5, dy = rnd()-0.5, dz = rnd()-0.5;
            double len = std::sqrt(dx*dx + dy*dy + dz*dz);
            gsl_vector_set(rays[i].dir.get(), 0, dx/len);
            gsl_vector_set(rays[i].dir.get(), 1, dy/len);
            gsl_vector_set(rays[i].dir.get(), 2, dz/len);
        }
        
        long long hits = 0;
        double time = benchmark([&]() {
            hits = 0;
            VectorPtr e1(gsl_vector_alloc(3)), e2(gsl_vector_alloc(3)), h(gsl_vector_alloc(3));
            VectorPtr sv(gsl_vector_alloc(3)), q(gsl_vector_alloc(3));
            
            for (int r = 0; r < NR; ++r) {
                gsl_vector* ro = rays[r].origin.get();
                gsl_vector* rd = rays[r].dir.get();
                for (int t = 0; t < NT; ++t) {
                    gsl_vector_memcpy(e1.get(), tris[t].v1.get()); gsl_vector_sub(e1.get(), tris[t].v0.get());
                    gsl_vector_memcpy(e2.get(), tris[t].v2.get()); gsl_vector_sub(e2.get(), tris[t].v0.get());
                    cross3(rd, e2.get(), h.get());
                    double a = 0; gsl_blas_ddot(e1.get(), h.get(), &a);
                    if (std::abs(a) < EPS) continue;
                    double f = 1.0 / a;
                    gsl_vector_memcpy(sv.get(), ro); gsl_vector_sub(sv.get(), tris[t].v0.get());
                    double u = 0; gsl_blas_ddot(sv.get(), h.get(), &u); u *= f;
                    if (u < 0.0 || u > 1.0) continue;
                    cross3(sv.get(), e1.get(), q.get());
                    double v = 0; gsl_blas_ddot(rd, q.get(), &v); v *= f;
                    if (v < 0.0 || u + v > 1.0) continue;
                    double th = 0; gsl_blas_ddot(e2.get(), q.get(), &th); th *= f;
                    if (th > EPS) hits++;
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "GSL", "RayTri", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve (LU)
    {
        MatrixPtr A = random_spd_matrix(SOLVE_N);
        VectorPtr b = random_vector(SOLVE_N);
        VectorPtr x(gsl_vector_alloc(SOLVE_N));
        
        double time = benchmark([&]() {
            MatrixPtr LU(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_matrix_memcpy(LU.get(), A.get());
            
            PermPtr perm(gsl_permutation_alloc(SOLVE_N));
            int signum;
            gsl_linalg_LU_decomp(LU.get(), perm.get(), &signum);
            gsl_linalg_LU_solve(LU.get(), perm.get(), b.get(), x.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "LinSolve", time);
    }
    
    // Test: Gram Matrix (A^T * A)
    {
        MatrixPtr A = random_matrix(GRAM_ROWS, GRAM_COLS);
        MatrixPtr gram(gsl_matrix_alloc(GRAM_COLS, GRAM_COLS));
        
        double time = benchmark([&]() {
            gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, A.get(), A.get(), 0.0, gram.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        MatrixPtr A = random_spd_matrix(INV_N);
        MatrixPtr inv(gsl_matrix_alloc(INV_N, INV_N));
        
        double time = benchmark([&]() {
            MatrixPtr LU(gsl_matrix_alloc(INV_N, INV_N));
            gsl_matrix_memcpy(LU.get(), A.get());
            
            PermPtr perm(gsl_permutation_alloc(INV_N));
            int signum;
            gsl_linalg_LU_decomp(LU.get(), perm.get(), &signum);
            gsl_linalg_LU_invert(LU.get(), perm.get(), inv.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition
    {
        MatrixPtr A = random_spd_matrix(SOLVE_N);
        
        double time = benchmark([&]() {
            MatrixPtr L(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_matrix_memcpy(L.get(), A.get());
            gsl_linalg_cholesky_decomp1(L.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        MatrixPtr A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            MatrixPtr QR(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_matrix_memcpy(QR.get(), A.get());
            VectorPtr tau(gsl_vector_alloc(SOLVE_N));
            gsl_linalg_QR_decomp(QR.get(), tau.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "QR", time);
    }
    
    // Test: SVD
    {
        MatrixPtr A = random_matrix(SOLVE_N, SOLVE_N);
        
        double time = benchmark([&]() {
            MatrixPtr Acopy(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_matrix_memcpy(Acopy.get(), A.get());
            MatrixPtr V(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            VectorPtr S(gsl_vector_alloc(SOLVE_N));
            VectorPtr work(gsl_vector_alloc(SOLVE_N));
            gsl_linalg_SV_decomp(Acopy.get(), V.get(), S.get(), work.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "SVD", time);
    }
    
    // Test: Least Squares (via QR)
    {
        const int M = SOLVE_N;
        const int NN = SOLVE_N / 2;
        MatrixPtr A = random_matrix(M, NN);
        VectorPtr b = random_vector(M);
        
        double time = benchmark([&]() {
            MatrixPtr Acopy(gsl_matrix_alloc(M, NN));
            gsl_matrix_memcpy(Acopy.get(), A.get());
            VectorPtr bcopy(gsl_vector_alloc(M));
            gsl_vector_memcpy(bcopy.get(), b.get());
            VectorPtr x(gsl_vector_alloc(NN));
            VectorPtr residual(gsl_vector_alloc(M));
            VectorPtr tau(gsl_vector_alloc(NN));
            gsl_linalg_QR_decomp(Acopy.get(), tau.get());
            gsl_linalg_QR_lssolve(Acopy.get(), tau.get(), bcopy.get(), x.get(), residual.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "GSL", "LstSq", time);
    }
    
    // =========================================================================
    //                         EIGENSOLVERS CATEGORY
    // =========================================================================
    
    // Test: General Eigenvalue Problem (non-symmetric)
    {
        MatrixPtr A = random_matrix(EIGEN_N, EIGEN_N);
        gsl_matrix_scale(A.get(), 0.5);
        
        double time = benchmark([&]() {
            MatrixPtr Acopy(gsl_matrix_alloc(EIGEN_N, EIGEN_N));
            gsl_matrix_memcpy(Acopy.get(), A.get());
            
            VectorComplexPtr eval(gsl_vector_complex_alloc(EIGEN_N));
            MatrixComplexPtr evec(gsl_matrix_complex_alloc(EIGEN_N, EIGEN_N));
            EigenNonsymmvWorkspacePtr w(gsl_eigen_nonsymmv_alloc(EIGEN_N));
            
            gsl_eigen_nonsymmv(Acopy.get(), eval.get(), evec.get(), w.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "GSL", "EigenGen", time);
    }
    
    // Test: Symmetric Eigenvalue Problem
    {
        MatrixPtr A = random_symmetric_matrix(EIGEN_N);
        
        double time = benchmark([&]() {
            MatrixPtr Acopy(gsl_matrix_alloc(EIGEN_N, EIGEN_N));
            gsl_matrix_memcpy(Acopy.get(), A.get());
            
            VectorPtr eval(gsl_vector_alloc(EIGEN_N));
            MatrixPtr evec(gsl_matrix_alloc(EIGEN_N, EIGEN_N));
            EigenSymmvWorkspacePtr w(gsl_eigen_symmv_alloc(EIGEN_N));
            
            gsl_eigen_symmv(Acopy.get(), eval.get(), evec.get(), w.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "GSL", "EigenSym", time);
    }
    
    // =========================================================================
    //                       INTEGRATION CATEGORY
    // =========================================================================
    
    const double TOL = BenchmarkConfig::INTEG_TOL;
    const size_t MAX_INTERVALS = BenchmarkConfig::INTEG_MAX_EVALS / 10;  // Conservative estimate
    
    struct GslIntegrationWorkspaceDeleter {
        void operator()(gsl_integration_workspace* w) { if (w) gsl_integration_workspace_free(w); }
    };
    using IntegrationWorkspacePtr = std::unique_ptr<gsl_integration_workspace, GslIntegrationWorkspaceDeleter>;
    
    // Test: SimplePoly - ∫₀¹ x² dx = 1/3
    {
        auto poly_func = TestFunctions::f_poly;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&poly_func)>(params);
            return (*func)(x);
        };
        F.params = &poly_func;
        
        IntegrationWorkspacePtr workspace(gsl_integration_workspace_alloc(MAX_INTERVALS));
        
        double time = benchmark([&]() {
            double result, error;
            gsl_integration_qags(&F, 0.0, 1.0, 0, TOL, MAX_INTERVALS, workspace.get(), &result, &error);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "GSL", "SimplePoly", time);
    }
    
    // Test: TrigFunc - ∫₀ᵖⁱ sin(x) dx = 2
    {
        auto sin_func = TestFunctions::f_sin;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&sin_func)>(params);
            return (*func)(x);
        };
        F.params = &sin_func;
        
        IntegrationWorkspacePtr workspace(gsl_integration_workspace_alloc(MAX_INTERVALS));
        
        double time = benchmark([&]() {
            double result, error;
            gsl_integration_qags(&F, 0.0, M_PI, 0, TOL, MAX_INTERVALS, workspace.get(), &result, &error);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "GSL", "TrigFunc", time);
    }
    
    // Test: Gaussian - ∫₋₃³ exp(-x²) dx
    {
        auto gauss_func = TestFunctions::f_gaussian;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&gauss_func)>(params);
            return (*func)(x);
        };
        F.params = &gauss_func;
        
        IntegrationWorkspacePtr workspace(gsl_integration_workspace_alloc(MAX_INTERVALS));
        
        double time = benchmark([&]() {
            double result, error;
            gsl_integration_qags(&F, -3.0, 3.0, 0, TOL, MAX_INTERVALS, workspace.get(), &result, &error);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "GSL", "Gaussian", time);
    }
    
    // Test: Oscillatory - ∫₀.₀₁¹ sin(1/x) dx
    {
        auto osc_func = TestFunctions::f_oscillatory;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&osc_func)>(params);
            return (*func)(x);
        };
        F.params = &osc_func;
        
        IntegrationWorkspacePtr workspace(gsl_integration_workspace_alloc(MAX_INTERVALS * 2));
        
        double time = benchmark([&]() {
            double result, error;
            gsl_integration_qags(&F, 0.01, 1.0, 0, TOL * 10, MAX_INTERVALS * 2, workspace.get(), &result, &error);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "GSL", "Oscillatory", time);
    }
    
    // Test: Singular - ∫₀¹ 1/√x dx = 2 (weakly singular at x=0)
    {
        auto sing_func = TestFunctions::f_singular;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&sing_func)>(params);
            return (*func)(x);
        };
        F.params = &sing_func;
        
        IntegrationWorkspacePtr workspace(gsl_integration_workspace_alloc(MAX_INTERVALS));
        
        double time = benchmark([&]() {
            double result, error;
            gsl_integration_qags(&F, 0.001, 1.0, 0, TOL * 10, MAX_INTERVALS, workspace.get(), &result, &error);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTEGRATION, "GSL", "Singular", time);
    }
    
    // =========================================================================
    //                       DERIVATION CATEGORY
    // =========================================================================
    
    const int DERIV_POINTS = BenchmarkConfig::DERIV_POINTS;
    const double DERIV_H = BenchmarkConfig::DERIV_H;
    
    // Test: FirstDeriv - f'(x) for sin(x) at multiple points
    {
        auto sin_func = TestFunctions::f_sin;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&sin_func)>(params);
            return (*func)(x);
        };
        F.params = &sin_func;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                double x = -3.0 + 6.0 * i / DERIV_POINTS;
                double result, error;
                gsl_deriv_central(&F, x, DERIV_H, &result, &error);
                sum += result;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "GSL", "FirstDeriv", time);
    }
    
    // Test: SecondDeriv - f''(x) for x^3 at multiple points
    {
        // GSL doesn't have direct second derivative, so we use finite differences
        auto poly_func = TestFunctions::f_poly;
        gsl_function F;
        F.function = [](double x, void* params) -> double {
            auto* func = static_cast<decltype(&poly_func)>(params);
            return (*func)(x);
        };
        F.params = &poly_func;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                double x = -2.0 + 4.0 * i / DERIV_POINTS;
                // Second derivative via finite differences
                double x1 = F.function(x + DERIV_H, F.params);
                double x0 = F.function(x, F.params);
                double xm1 = F.function(x - DERIV_H, F.params);
                sum += (x1 - 2*x0 + xm1) / (DERIV_H * DERIV_H);
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "GSL", "SecondDeriv", time);
    }
    
    // Test: PartialDeriv - ∂f/∂x for 2D function
    {
        // For partial derivatives, we fix one variable and differentiate wrt other
        auto gauss_2d_x = [](double x, void* params) -> double {
            double y = *static_cast<double*>(params);
            return std::exp(-(x*x + y*y));
        };
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < DERIV_POINTS; ++i) {
                double x = -2.0 + 4.0 * i / DERIV_POINTS;
                double y = 1.0;
                gsl_function F;
                F.function = gauss_2d_x;
                F.params = &y;
                double result, error;
                gsl_deriv_central(&F, x, DERIV_H, &result, &error);
                sum += result;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "GSL", "PartialDeriv", time);
    }
    
    // Test: Gradient - ∇f for 3D function
    {
        // Gradient computation using partial derivatives
        auto sphere_x = [](double x, void* params) -> double {
            double* yz = static_cast<double*>(params);
            return x*x + yz[0]*yz[0] + yz[1]*yz[1];
        };
        auto sphere_y = [](double y, void* params) -> double {
            double* xz = static_cast<double*>(params);
            return xz[0]*xz[0] + y*y + xz[1]*xz[1];
        };
        auto sphere_z = [](double z, void* params) -> double {
            double* xy = static_cast<double*>(params);
            return xy[0]*xy[0] + xy[1]*xy[1] + z*z;
        };
        
        double time = benchmark([&]() {
            double sum[3] = {0, 0, 0};
            for (int i = 0; i < DERIV_POINTS; ++i) {
                double x = -1.0 + 2.0 * i / DERIV_POINTS;
                double y = 0.5;
                double z = -0.5;
                
                // Partial wrt x
                double yz[2] = {y, z};
                gsl_function Fx;
                Fx.function = sphere_x;
                Fx.params = yz;
                double dx, err;
                gsl_deriv_central(&Fx, x, DERIV_H, &dx, &err);
                
                // Partial wrt y
                double xz[2] = {x, z};
                gsl_function Fy;
                Fy.function = sphere_y;
                Fy.params = xz;
                double dy;
                gsl_deriv_central(&Fy, y, DERIV_H, &dy, &err);
                
                // Partial wrt z
                double xy[2] = {x, y};
                gsl_function Fz;
                Fz.function = sphere_z;
                Fz.params = xy;
                double dz;
                gsl_deriv_central(&Fz, z, DERIV_H, &dz, &err);
                
                sum[0] += dx;
                sum[1] += dy;
                sum[2] += dz;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "GSL", "Gradient", time);
    }
    
    // Test: Jacobian - 2x2 system
    {
        // Jacobian matrix via partial derivatives
        auto f1_x = [](double x, void* params) -> double {
            double y = *static_cast<double*>(params);
            return x*x + y;
        };
        auto f1_y = [](double y, void* params) -> double {
            double x = *static_cast<double*>(params);
            return x*x + y;
        };
        auto f2_x = [](double x, void* params) -> double {
            double y = *static_cast<double*>(params);
            return x + y*y;
        };
        auto f2_y = [](double y, void* params) -> double {
            double x = *static_cast<double*>(params);
            return x + y*y;
        };
        
        double time = benchmark([&]() {
            double sum[4] = {0, 0, 0, 0};
            for (int i = 0; i < DERIV_POINTS; ++i) {
                double x = -1.0 + 2.0 * i / DERIV_POINTS;
                double y = 0.5;
                
                // J(0,0) = ∂f1/∂x
                gsl_function F;
                F.function = f1_x;
                F.params = &y;
                double result, error;
                gsl_deriv_central(&F, x, DERIV_H, &result, &error);
                sum[0] += result;
                
                // J(0,1) = ∂f1/∂y
                F.function = f1_y;
                F.params = &x;
                gsl_deriv_central(&F, y, DERIV_H, &result, &error);
                sum[1] += result;
                
                // J(1,0) = ∂f2/∂x
                F.function = f2_x;
                F.params = &y;
                gsl_deriv_central(&F, x, DERIV_H, &result, &error);
                sum[2] += result;
                
                // J(1,1) = ∂f2/∂y
                F.function = f2_y;
                F.params = &x;
                gsl_deriv_central(&F, y, DERIV_H, &result, &error);
                sum[3] += result;
            }
            (void)sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::DERIVATION, "GSL", "Jacobian", time);
    }
    
    std::cout << "  GSL: Done" << std::endl;
}
