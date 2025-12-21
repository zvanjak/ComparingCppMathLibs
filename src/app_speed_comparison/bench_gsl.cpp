// GSL Benchmark Implementation
#include <cmath>
#include <random>
#include <memory>

#include "bench_interface.h"
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>
#include <gsl/gsl_eigen.h>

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
    //                           VECMAT CATEGORY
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
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "MatChain", time);
    }
    
    // Test: Matrix Transpose
    {
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr AT(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_transpose_memcpy(AT.get(), A.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "Transpose", time);
    }
    
    // Test: Matrix Addition
    {
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr B = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr C(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_memcpy(C.get(), A.get());
            gsl_matrix_add(C.get(), B.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "Add", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "DotProd", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "VecNorm", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "MatExp", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "GSL", "NBody", time);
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
    
    std::cout << "  GSL: Done" << std::endl;
}
