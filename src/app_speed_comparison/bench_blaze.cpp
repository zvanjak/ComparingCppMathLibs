// Blaze Benchmark Implementation
// Note: Blaze does not have built-in eigensolvers
#include <cmath>
#include <random>

#include "bench_interface.h"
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

void run_blaze_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    
    gen.seed(42);
    
    // =========================================================================
    //                           VECMAT CATEGORY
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
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "MatChain", time);
    }
    
    // Test: Matrix Transpose
    {
        blaze::DynamicMatrix<double> A = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> AT;
        
        double time = benchmark([&]() {
            AT = blaze::trans(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "Transpose", time);
    }
    
    // Test: Matrix Addition
    {
        blaze::DynamicMatrix<double> A = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> B = random_matrix(LARGE_N, LARGE_N);
        blaze::DynamicMatrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "Add", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "DotProd", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "VecNorm", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Blaze", "MatExp", time);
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
    
    // Note: Blaze does not provide eigenvalue solvers
    // EigenSolvers category not available for Blaze
    
    std::cout << "  Blaze: Done" << std::endl;
}
