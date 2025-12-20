// Boost uBLAS Benchmark Implementation
// Note: Boost uBLAS does not have built-in eigensolvers
#include <cmath>
#include <random>

#include "bench_interface.h"
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/io.hpp>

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

void run_boost_benchmarks(BenchmarkSuite& suite) {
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
        ublas::matrix<double> A = random_matrix(N, N);
        ublas::matrix<double> B = random_matrix(N, N);
        ublas::matrix<double> C = random_matrix(N, N);
        ublas::matrix<double> result;
        
        double time = benchmark([&]() {
            ublas::matrix<double> temp = ublas::prod(A, B);
            result = ublas::prod(temp, C);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "MatChain", time);
    }
    
    // Test: Matrix Transpose
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> AT;
        
        double time = benchmark([&]() {
            AT = ublas::trans(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "Transpose", time);
    }
    
    // Test: Matrix Addition
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> B = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "Add", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "DotProd", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "VecNorm", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Boost", "MatExp", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve
    {
        ublas::matrix<double> A = random_spd_matrix(SOLVE_N);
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
        ublas::matrix<double> A = random_spd_matrix(INV_N);
        ublas::matrix<double> inv;
        
        double time = benchmark([&]() {
            inv = matrix_inverse(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Boost", "Inverse", time);
    }
    
    // Note: Boost uBLAS does not provide eigenvalue solvers
    // EigenSolvers category not available for Boost
    
    std::cout << "  Boost: Done" << std::endl;
}
