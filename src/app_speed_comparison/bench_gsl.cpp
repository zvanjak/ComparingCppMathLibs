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
    
    using MatrixPtr = std::unique_ptr<gsl_matrix, GslMatrixDeleter>;
    using VectorPtr = std::unique_ptr<gsl_vector, GslVectorDeleter>;
    using PermPtr = std::unique_ptr<gsl_permutation, GslPermutationDeleter>;
    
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
    
    gen.seed(42);
    
    // Test 1: Matrix Chain (A * B * C)
    {
        MatrixPtr A = random_matrix(N, N);
        MatrixPtr B = random_matrix(N, N);
        MatrixPtr C = random_matrix(N, N);
        MatrixPtr temp(gsl_matrix_alloc(N, N));
        MatrixPtr result(gsl_matrix_alloc(N, N));
        
        double time = benchmark([&]() {
            // temp = A * B
            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A.get(), B.get(), 0.0, temp.get());
            // result = temp * C
            gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, temp.get(), C.get(), 0.0, result.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("GSL", "MatChain", time);
    }
    
    // Test 2: Linear Solve (LU)
    {
        MatrixPtr A = random_spd_matrix(SOLVE_N);
        VectorPtr b = random_vector(SOLVE_N);
        VectorPtr x(gsl_vector_alloc(SOLVE_N));
        
        double time = benchmark([&]() {
            // Make a copy since LU decomp is in-place
            MatrixPtr LU(gsl_matrix_alloc(SOLVE_N, SOLVE_N));
            gsl_matrix_memcpy(LU.get(), A.get());
            
            PermPtr perm(gsl_permutation_alloc(SOLVE_N));
            int signum;
            gsl_linalg_LU_decomp(LU.get(), perm.get(), &signum);
            gsl_linalg_LU_solve(LU.get(), perm.get(), b.get(), x.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("GSL", "LinSolve", time);
    }
    
    // Test 3: Gram Matrix (A^T * A)
    {
        MatrixPtr A = random_matrix(GRAM_ROWS, GRAM_COLS);
        MatrixPtr gram(gsl_matrix_alloc(GRAM_COLS, GRAM_COLS));
        
        double time = benchmark([&]() {
            gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, A.get(), A.get(), 0.0, gram.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("GSL", "Gram", time);
    }
    
    // Test 4: Matrix Inverse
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
        
        suite.add_result("GSL", "Inverse", time);
    }
    
    // Test 5: Matrix Transpose
    {
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr AT(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_transpose_memcpy(AT.get(), A.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("GSL", "Transpose", time);
    }
    
    // Test 6: Matrix Addition
    {
        MatrixPtr A = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr B = random_matrix(LARGE_N, LARGE_N);
        MatrixPtr C(gsl_matrix_alloc(LARGE_N, LARGE_N));
        
        double time = benchmark([&]() {
            gsl_matrix_memcpy(C.get(), A.get());
            gsl_matrix_add(C.get(), B.get());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("GSL", "Add", time);
    }
    
    std::cout << "  GSL: Done" << std::endl;
}
