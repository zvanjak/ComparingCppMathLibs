// GSL Benchmark Implementation
#include <cmath>
#include <random>
#include <memory>

#include "bench_interface.h"
#include "numeric_problems.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_deriv.h>
#include <gsl/gsl_deriv_jacobian.h>
#include <gsl/gsl_version.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_interp.h>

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

static void run_gsl_benchmarks(BenchmarkSuite& suite) {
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
        MatrixPtr A = random_matrix(SOLVE_N, SOLVE_N);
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
        MatrixPtr A = random_matrix(INV_N, INV_N);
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
            MatrixPtr Q(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            MatrixPtr R(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_linalg_QR_unpack(QR.get(), tau.get(), Q.get(), R.get());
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
    //                         ROOT FINDING CATEGORY
    // =========================================================================
    
    // GSL root finder RAII wrapper
    struct GslRootFsolverDeleter {
        void operator()(gsl_root_fsolver* s) { if (s) gsl_root_fsolver_free(s); }
    };
    using RootFsolverPtr = std::unique_ptr<gsl_root_fsolver, GslRootFsolverDeleter>;
    
    // Test: Polynomial root - x^3 - x - 2 = 0  (root ≈ 1.5214)
    {
        auto poly_func = [](double x, void*) -> double { return x*x*x - x - 2.0; };
        gsl_function F;
        F.function = poly_func;
        F.params = nullptr;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                RootFsolverPtr solver(gsl_root_fsolver_alloc(gsl_root_fsolver_brent));
                double x_lo = 1.0, x_hi = 2.0;
                gsl_root_fsolver_set(solver.get(), &F, x_lo, x_hi);
                
                int status;
                int iter = 0, max_iter = 100;
                do {
                    iter++;
                    status = gsl_root_fsolver_iterate(solver.get());
                    double root = gsl_root_fsolver_root(solver.get());
                    x_lo = gsl_root_fsolver_x_lower(solver.get());
                    x_hi = gsl_root_fsolver_x_upper(solver.get());
                    status = gsl_root_test_interval(x_lo, x_hi, 0, BenchmarkConfig::ROOT_TOL);
                    if (status == GSL_SUCCESS) {
                        sum += root;
                        break;
                    }
                } while (status == GSL_CONTINUE && iter < max_iter);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "GSL", "PolyRoot", time, Problems::ROOT_POLY, Problems::ROOT_CHECK);
    }
    
    // Test: Transcendental root - cos(x) - x = 0  (root ≈ 0.7391)
    {
        auto trans_func = [](double x, void*) -> double { return std::cos(x) - x; };
        gsl_function F;
        F.function = trans_func;
        F.params = nullptr;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                RootFsolverPtr solver(gsl_root_fsolver_alloc(gsl_root_fsolver_brent));
                double x_lo = 0.0, x_hi = 1.0;
                gsl_root_fsolver_set(solver.get(), &F, x_lo, x_hi);
                
                int status;
                int iter = 0, max_iter = 100;
                do {
                    iter++;
                    status = gsl_root_fsolver_iterate(solver.get());
                    double root = gsl_root_fsolver_root(solver.get());
                    x_lo = gsl_root_fsolver_x_lower(solver.get());
                    x_hi = gsl_root_fsolver_x_upper(solver.get());
                    status = gsl_root_test_interval(x_lo, x_hi, 0, BenchmarkConfig::ROOT_TOL);
                    if (status == GSL_SUCCESS) {
                        sum += root;
                        break;
                    }
                } while (status == GSL_CONTINUE && iter < max_iter);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "GSL", "TransRoot", time, Problems::ROOT_TRANS, Problems::ROOT_CHECK);
    }
    
    // Test: Exponential root - exp(x) - 3x = 0  (root ≈ 0.6191)
    {
        auto exp_func = [](double x, void*) -> double { return std::exp(x) - 3.0*x; };
        gsl_function F;
        F.function = exp_func;
        F.params = nullptr;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                RootFsolverPtr solver(gsl_root_fsolver_alloc(gsl_root_fsolver_brent));
                double x_lo = 0.0, x_hi = 1.0;
                gsl_root_fsolver_set(solver.get(), &F, x_lo, x_hi);
                
                int status;
                int iter = 0, max_iter = 100;
                do {
                    iter++;
                    status = gsl_root_fsolver_iterate(solver.get());
                    double root = gsl_root_fsolver_root(solver.get());
                    x_lo = gsl_root_fsolver_x_lower(solver.get());
                    x_hi = gsl_root_fsolver_x_upper(solver.get());
                    status = gsl_root_test_interval(x_lo, x_hi, 0, BenchmarkConfig::ROOT_TOL);
                    if (status == GSL_SUCCESS) {
                        sum += root;
                        break;
                    }
                } while (status == GSL_CONTINUE && iter < max_iter);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "GSL", "ExpRoot", time, Problems::ROOT_EXP, Problems::ROOT_CHECK);
    }
    
    // Test: Multiple root - (x-1)^2 * (x-2) = 0  (root at 2)
    {
        auto mult_func = [](double x, void*) -> double { 
            return (x - 1.0) * (x - 1.0) * (x - 2.0); 
        };
        gsl_function F;
        F.function = mult_func;
        F.params = nullptr;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                RootFsolverPtr solver(gsl_root_fsolver_alloc(gsl_root_fsolver_brent));
                double x_lo = 1.6, x_hi = 2.5;
                gsl_root_fsolver_set(solver.get(), &F, x_lo, x_hi);
                
                int status;
                int iter = 0, max_iter = 100;
                do {
                    iter++;
                    status = gsl_root_fsolver_iterate(solver.get());
                    double root = gsl_root_fsolver_root(solver.get());
                    x_lo = gsl_root_fsolver_x_lower(solver.get());
                    x_hi = gsl_root_fsolver_x_upper(solver.get());
                    status = gsl_root_test_interval(x_lo, x_hi, 0, BenchmarkConfig::ROOT_TOL);
                    if (status == GSL_SUCCESS) {
                        sum += root;
                        break;
                    }
                } while (status == GSL_CONTINUE && iter < max_iter);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "GSL", "MultRoot", time, Problems::ROOT_MULT, Problems::ROOT_CHECK);
    }
    
    // Test: Newton-Raphson - sin(x) = 0  (root at π)
    // GSL Newton requires derivative, use fdfsolver
    {
        struct sin_params { };
        
        auto sin_f = [](double x, void*) -> double { return std::sin(x); };
        auto sin_df = [](double x, void*) -> double { return std::cos(x); };
        auto sin_fdf = [](double x, void*, double* f, double* df) {
            *f = std::sin(x);
            *df = std::cos(x);
        };
        
        gsl_function_fdf FDF;
        FDF.f = sin_f;
        FDF.df = sin_df;
        FDF.fdf = sin_fdf;
        FDF.params = nullptr;
        
        struct GslRootFdfsolverDeleter {
            void operator()(gsl_root_fdfsolver* s) { if (s) gsl_root_fdfsolver_free(s); }
        };
        using RootFdfsolverPtr = std::unique_ptr<gsl_root_fdfsolver, GslRootFdfsolverDeleter>;
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
                RootFdfsolverPtr solver(gsl_root_fdfsolver_alloc(gsl_root_fdfsolver_newton));
                double x = 3.0; // Initial guess near π
                gsl_root_fdfsolver_set(solver.get(), &FDF, x);
                
                int status;
                int iter = 0, max_iter = 100;
                double x0;
                do {
                    iter++;
                    status = gsl_root_fdfsolver_iterate(solver.get());
                    x0 = x;
                    x = gsl_root_fdfsolver_root(solver.get());
                    status = gsl_root_test_delta(x, x0, 0, BenchmarkConfig::ROOT_TOL);
                } while (status == GSL_CONTINUE && iter < max_iter);
                sum += x;
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ROOTFINDING, "GSL", "NewtonRoot", time, Problems::ROOT_PI, Problems::ROOT_CHECK);
    }
    
    std::cout << "  GSL: Done" << std::endl;
}

// ===================================================================================
// GSL ODE BENCHMARKS
// ===================================================================================

// ODE system functions for GSL
namespace GslOdeSystems {

// 1. Harmonic Oscillator: x'' + gamma*x' + x = 0
// State: y[0] = x, y[1] = x'
int harmonic_osc(double t, const double y[], double f[], void *params) {
    (void)(t);
    double gamma = *(double *)params;  // damping coefficient
    f[0] = y[1];
    f[1] = -y[0] - gamma * y[1];
    return GSL_SUCCESS;
}

// 2. Van der Pol: x'' - mu*(1-x^2)*x' + x = 0
// State: y[0] = x, y[1] = x'
int van_der_pol(double t, const double y[], double f[], void *params) {
    (void)(t);
    double mu = *(double *)params;
    f[0] = y[1];
    f[1] = mu * (1.0 - y[0] * y[0]) * y[1] - y[0];
    return GSL_SUCCESS;
}

// 3. Lorenz System: dx/dt = sigma*(y-x), dy/dt = x*(rho-z)-y, dz/dt = x*y - beta*z
// params[0] = sigma, params[1] = rho, params[2] = beta
int lorenz(double t, const double y[], double f[], void *params) {
    (void)(t);
    double* p = (double*)params;
    double sigma = p[0], rho = p[1], beta = p[2];
    f[0] = sigma * (y[1] - y[0]);
    f[1] = y[0] * (rho - y[2]) - y[1];
    f[2] = y[0] * y[1] - beta * y[2];
    return GSL_SUCCESS;
}

// 4. SIR Model: dS/dt = -beta*S*I, dI/dt = beta*S*I - gamma*I, dR/dt = gamma*I
// params[0] = beta, params[1] = gamma
int sir_model(double t, const double y[], double f[], void *params) {
    (void)(t);
    double* p = (double*)params;
    double beta = p[0], gamma = p[1];
    f[0] = -beta * y[0] * y[1];
    f[1] = beta * y[0] * y[1] - gamma * y[1];
    f[2] = gamma * y[1];
    return GSL_SUCCESS;
}

// 5. Nonlinear Pendulum: theta'' + (g/L)*sin(theta) = 0
// State: y[0] = theta, y[1] = theta'
int pendulum(double t, const double y[], double f[], void *params) {
    (void)(t);
    double gOverL = *(double *)params;  // g/L
    f[0] = y[1];
    f[1] = -gOverL * std::sin(y[0]);
    return GSL_SUCCESS;
}

} // namespace GslOdeSystems

static void run_gsl_ode_benchmarks(BenchmarkSuite& suite) {
    // gsl_odeiv2_driver_apply_fixed_step gives up when its error estimate exceeds the tolerance
    const double FIXED_STEP_TOL = 1.0;
    std::cout << "Running GSL ODE benchmarks..." << std::endl;
    
    const int STEPS = BenchmarkConfig::ODE_STEPS;
    const double T0 = BenchmarkConfig::ODE_T0;
    const double T1 = BenchmarkConfig::ODE_T1;
    const double STEP_SIZE = (T1 - T0) / STEPS;
    
    // 1. Harmonic Oscillator
    {
        double gamma = 0.15;
        gsl_odeiv2_system sys = {GslOdeSystems::harmonic_osc, nullptr, 2, &gamma};
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                double y[2] = {1.0, 0.0};
                double t = T0;
                
                gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
                    &sys, gsl_odeiv2_step_rk4, STEP_SIZE, 
                    FIXED_STEP_TOL, FIXED_STEP_TOL);
                
                gsl_odeiv2_driver_apply_fixed_step(d, &t, STEP_SIZE, STEPS, y);
                
                sum += y[0];
                gsl_odeiv2_driver_free(d);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "GSL", "HarmonicOsc", time, Problems::ODE_HARMONICOSC, Problems::ODE_CHECK);
    }
    
    // 2. Van der Pol Oscillator
    {
        double mu = 1.0;
        gsl_odeiv2_system sys = {GslOdeSystems::van_der_pol, nullptr, 2, &mu};
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                double y[2] = {2.0, 0.0};
                double t = T0;
                
                gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
                    &sys, gsl_odeiv2_step_rk4, STEP_SIZE, 
                    FIXED_STEP_TOL, FIXED_STEP_TOL);
                
                gsl_odeiv2_driver_apply_fixed_step(d, &t, STEP_SIZE, STEPS, y);
                
                sum += y[0];
                gsl_odeiv2_driver_free(d);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "GSL", "VanDerPol", time, Problems::ODE_VANDERPOL, Problems::ODE_CHECK);
    }
    
    // 3. Lorenz System
    {
        double params[3] = {10.0, 28.0, 8.0/3.0};  // sigma, rho, beta
        gsl_odeiv2_system sys = {GslOdeSystems::lorenz, nullptr, 3, params};
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                double y[3] = {1.0, 1.0, 1.0};
                double t = T0;
                
                gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
                    &sys, gsl_odeiv2_step_rk4, STEP_SIZE, 
                    FIXED_STEP_TOL, FIXED_STEP_TOL);
                
                gsl_odeiv2_driver_apply_fixed_step(d, &t, STEP_SIZE, STEPS, y);
                
                sum += y[0];
                gsl_odeiv2_driver_free(d);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "GSL", "Lorenz", time, Problems::ODE_LORENZ, Problems::ODE_CHECK);
    }
    
    // 4. SIR Epidemic Model
    {
        double params[2] = {0.3, 0.1};  // beta, gamma
        gsl_odeiv2_system sys = {GslOdeSystems::sir_model, nullptr, 3, params};
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                double y[3] = {0.99, 0.01, 0.0};  // S, I, R
                double t = T0;
                
                gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
                    &sys, gsl_odeiv2_step_rk4, STEP_SIZE, 
                    FIXED_STEP_TOL, FIXED_STEP_TOL);
                
                gsl_odeiv2_driver_apply_fixed_step(d, &t, STEP_SIZE, STEPS, y);
                
                sum += y[0];
                gsl_odeiv2_driver_free(d);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "GSL", "SIR", time, Problems::ODE_SIR, Problems::ODE_CHECK);
    }
    
    // 5. Nonlinear Pendulum
    {
        double gOverL = 9.81;  // g/L
        gsl_odeiv2_system sys = {GslOdeSystems::pendulum, nullptr, 2, &gOverL};
        
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int iter = 0; iter < BenchmarkConfig::ODE_ITERATIONS; ++iter) {
                double y[2] = {3.0, 0.0};  // Large angle: ~172 degrees
                double t = T0;
                
                gsl_odeiv2_driver* d = gsl_odeiv2_driver_alloc_y_new(
                    &sys, gsl_odeiv2_step_rk4, STEP_SIZE, 
                    FIXED_STEP_TOL, FIXED_STEP_TOL);
                
                gsl_odeiv2_driver_apply_fixed_step(d, &t, STEP_SIZE, STEPS, y);
                
                sum += y[0];
                gsl_odeiv2_driver_free(d);
            }
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_checked_result(BenchCategory::ODE, "GSL", "Pendulum", time, Problems::ODE_PENDULUM, Problems::ODE_CHECK);
    }
    
    std::cout << "  GSL ODE: Done" << std::endl;
}

// ===================================================================================
// GSL INTERPOLATION BENCHMARKS
// ===================================================================================

static void run_gsl_interp_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running GSL Interpolation benchmarks..." << std::endl;
    
    const int N = BenchmarkConfig::INTERP_DATA_POINTS;
    const int QUERIES = BenchmarkConfig::INTERP_QUERY_POINTS;
    const double XMIN = BenchmarkConfig::INTERP_XMIN;
    const double XMAX = BenchmarkConfig::INTERP_XMAX;
    
    // Generate data points: y = sin(x)
    std::vector<double> x_data(N), y_data(N);
    for (int i = 0; i < N; ++i) {
        x_data[i] = XMIN + (XMAX - XMIN) * i / (N - 1);
        y_data[i] = std::sin(x_data[i]);
    }
    
    // Generate query points
    std::vector<double> query_pts(QUERIES);
    for (int i = 0; i < QUERIES; ++i) {
        query_pts[i] = XMIN + (XMAX - XMIN) * i / (QUERIES - 1);
    }
    
    // 1. Linear Interpolation
    {
        double time = benchmark([&]() {
            double sum = 0.0;
            gsl_interp* interp = gsl_interp_alloc(gsl_interp_linear, N);
            gsl_interp_accel* acc = gsl_interp_accel_alloc();
            gsl_interp_init(interp, x_data.data(), y_data.data(), N);
            
            for (int i = 0; i < QUERIES; ++i) {
                sum += gsl_interp_eval(interp, x_data.data(), y_data.data(), 
                                       query_pts[i], acc);
            }
            
            gsl_interp_free(interp);
            gsl_interp_accel_free(acc);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTERPOLATION, "GSL", "Linear", time);
    }
    
    // 2. Polynomial Interpolation - use smaller dataset
    {
        const int POLY_N = 15;
        std::vector<double> x_poly(POLY_N), y_poly(POLY_N);
        for (int i = 0; i < POLY_N; ++i) {
            x_poly[i] = XMIN + (XMAX - XMIN) * i / (POLY_N - 1);
            y_poly[i] = std::sin(x_poly[i]);
        }
        
        double time = benchmark([&]() {
            double sum = 0.0;
            gsl_interp* interp = gsl_interp_alloc(gsl_interp_polynomial, POLY_N);
            gsl_interp_accel* acc = gsl_interp_accel_alloc();
            gsl_interp_init(interp, x_poly.data(), y_poly.data(), POLY_N);
            
            for (int i = 0; i < QUERIES; ++i) {
                // Clamp to valid range for polynomial
                double x = std::max(x_poly[0], std::min(x_poly[POLY_N-1], query_pts[i]));
                sum += gsl_interp_eval(interp, x_poly.data(), y_poly.data(), x, acc);
            }
            
            gsl_interp_free(interp);
            gsl_interp_accel_free(acc);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTERPOLATION, "GSL", "Polynomial", time);
    }
    
    // 3. Cubic Spline
    {
        double time = benchmark([&]() {
            double sum = 0.0;
            gsl_spline* spline = gsl_spline_alloc(gsl_interp_cspline, N);
            gsl_interp_accel* acc = gsl_interp_accel_alloc();
            gsl_spline_init(spline, x_data.data(), y_data.data(), N);
            
            for (int i = 0; i < QUERIES; ++i) {
                sum += gsl_spline_eval(spline, query_pts[i], acc);
            }
            
            gsl_spline_free(spline);
            gsl_interp_accel_free(acc);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTERPOLATION, "GSL", "CubicSpline", time);
    }
    
    // 4. Akima Spline (available in GSL)
    {
        double time = benchmark([&]() {
            double sum = 0.0;
            gsl_spline* spline = gsl_spline_alloc(gsl_interp_akima, N);
            gsl_interp_accel* acc = gsl_interp_accel_alloc();
            gsl_spline_init(spline, x_data.data(), y_data.data(), N);
            
            for (int i = 0; i < QUERIES; ++i) {
                sum += gsl_spline_eval(spline, query_pts[i], acc);
            }
            
            gsl_spline_free(spline);
            gsl_interp_accel_free(acc);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTERPOLATION, "GSL", "Akima", time);
    }
    
    // 5. Runge Function Test
    {
        std::vector<double> x_runge(N), y_runge(N);
        for (int i = 0; i < N; ++i) {
            double t = -1.0 + 2.0 * i / (N - 1);
            x_runge[i] = t;
            y_runge[i] = 1.0 / (1.0 + 25.0 * t * t);
        }
        
        std::vector<double> runge_queries(QUERIES);
        for (int i = 0; i < QUERIES; ++i) {
            runge_queries[i] = -1.0 + 2.0 * i / (QUERIES - 1);
        }
        
        double time = benchmark([&]() {
            double sum = 0.0;
            gsl_spline* spline = gsl_spline_alloc(gsl_interp_cspline, N);
            gsl_interp_accel* acc = gsl_interp_accel_alloc();
            gsl_spline_init(spline, x_runge.data(), y_runge.data(), N);
            
            for (int i = 0; i < QUERIES; ++i) {
                sum += gsl_spline_eval(spline, runge_queries[i], acc);
            }
            
            gsl_spline_free(spline);
            gsl_interp_accel_free(acc);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::INTERPOLATION, "GSL", "Runge", time);
    }
    
    std::cout << "  GSL Interpolation: Done" << std::endl;
}

// ===================================================================================
// GSL INTEGRATION AND DERIVATION BENCHMARKS
// ===================================================================================

static void run_gsl_calculus_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running GSL Integration and Derivation benchmarks..." << std::endl;
    
    gsl_integration_workspace* w = gsl_integration_workspace_alloc(1000);
    auto integrate = [w](const Problems::Integral& p) {
        gsl_function F;
        F.function = [](double x, void* f) { return (*static_cast<double (**)(double)>(f))(x); };
        auto f = p.f;
        F.params = &f;
        double result, error;
        // Adaptive Gauss-Kronrod with extrapolation, GSL's general-purpose routine
        gsl_integration_qags(&F, p.a, p.b, BenchmarkConfig::INTEG_TOL, BenchmarkConfig::INTEG_TOL, 1000, w, &result, &error);
        return result;
    };
    for (const auto& p : Problems::smooth_integrals) {
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += integrate(p);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "GSL", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    {
        const auto& p = Problems::singular_integral;
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += integrate(p);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "GSL", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    gsl_integration_workspace_free(w);
    
    // Fourth-order central differences with a fixed step (gsl_deriv_adaptive would also search for the step)
    const double h = 1e-3;
    {
        gsl_deriv_parameters params = gsl_deriv_default_parameters(1, 4);
        gsl_function F{[](double x, void*) { return std::sin(x); }, nullptr};
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                double r, err; unsigned int neval;
                gsl_deriv_fixed(&params, &F, x, h, &r, &err, &neval);
                return r;
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "GSL", "FirstDeriv", time, Problems::first_exact(), Problems::FIRST_TOL);
    }
    {
        gsl_deriv_parameters params = gsl_deriv_default_parameters(2, 4);
        gsl_function F{[](double x, void*) { return std::sin(x); }, nullptr};
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                double r, err; unsigned int neval;
                gsl_deriv_fixed(&params, &F, x, h, &r, &err, &neval);
                return r;
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "GSL", "SecondDeriv", time, Problems::second_exact(), Problems::SECOND_TOL);
    }
    {
        gsl_deriv_parameters params = gsl_deriv_default_parameters(1, 4);
        gsl_function F{[](double x, void* y) { double b = *static_cast<double*>(y); return std::exp(-(x * x + b * b)); }, nullptr};
        double y = 1.0;
        F.params = &y;
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                double r, err; unsigned int neval;
                gsl_deriv_fixed(&params, &F, Problems::partial_point(x), h, &r, &err, &neval);
                return r;
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "GSL", "PartialDeriv", time, Problems::partial_exact(), Problems::FIRST_TOL);
    }
    {
        gsl_deriv_parameters params = gsl_deriv_default_parameters(1, 4);
        gsl_deriv_function F{[](const gsl_vector* v, void*) {
            const double a = gsl_vector_get(v, 0), b = gsl_vector_get(v, 1), c = gsl_vector_get(v, 2);
            return a * a + b * b + c * c;
        }, 3, nullptr};
        double xd[3] = {0.0, Problems::GRAD_Y, Problems::GRAD_Z}, hd[3] = {h, h, h}, gd[3], ed[3], wd[3];
        gsl_vector_view xv = gsl_vector_view_array(xd, 3), hv = gsl_vector_view_array(hd, 3), gv = gsl_vector_view_array(gd, 3),
                        ev = gsl_vector_view_array(ed, 3), wv = gsl_vector_view_array(wd, 3);
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                unsigned int neval;
                xd[0] = x;
                gsl_deriv_gradient_fixed(&params, &F, &xv.vector, &hv.vector, &gv.vector, &ev.vector, &neval, &wv.vector);
                return gd[0] + gd[1] + gd[2];
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "GSL", "Gradient", time, Problems::gradient_exact(), Problems::FIRST_TOL);
    }
    {
        gsl_deriv_parameters params = gsl_deriv_default_parameters(1, 4);
        gsl_deriv_vec_function F{[](const gsl_vector* v, void*, gsl_vector* out) -> int {
            const double a = gsl_vector_get(v, 0), b = gsl_vector_get(v, 1);
            gsl_vector_set(out, 0, a * a + b);
            gsl_vector_set(out, 1, a + b * b);
            return GSL_SUCCESS;
        }, 2, 2, nullptr};
        double xd[2] = {0.0, Problems::JAC_Y}, hd[2] = {h, h}, Jd[4], Ed[4];
        gsl_vector_view xv = gsl_vector_view_array(xd, 2), hv = gsl_vector_view_array(hd, 2);
        gsl_matrix_view Jv = gsl_matrix_view_array(Jd, 2, 2), Ev = gsl_matrix_view_array(Ed, 2, 2);
        gsl_deriv_jacobian_workspace* jw = gsl_deriv_jacobian_alloc(&params, 2, 2);
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                unsigned int neval;
                xd[0] = x;
                gsl_deriv_jacobian_fixed(&F, &xv.vector, &hv.vector, &Jv.matrix, &Ev.matrix, &neval, jw);
                return Jd[0] + Jd[1] + Jd[2] + Jd[3];
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        gsl_deriv_jacobian_free(jw);
        suite.add_checked_result(BenchCategory::DERIVATION, "GSL", "Jacobian", time, Problems::jacobian_exact(), Problems::FIRST_TOL);
    }
    
    std::cout << "  GSL Integration and Derivation: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "GSL"; }
std::string bench_backend() { return std::string("GSL ") + gsl_version + " with its own gslcblas"; }
void bench_run(BenchmarkSuite& suite) {
    run_gsl_benchmarks(suite);
    run_gsl_calculus_benchmarks(suite);
    run_gsl_ode_benchmarks(suite);
    run_gsl_interp_benchmarks(suite);
}
