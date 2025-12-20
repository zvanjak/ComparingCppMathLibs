// Boost uBLAS Benchmark Implementation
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
    
    // Test 1: Matrix Chain
    {
        ublas::matrix<double> A = random_matrix(N, N);
        ublas::matrix<double> B = random_matrix(N, N);
        ublas::matrix<double> C = random_matrix(N, N);
        ublas::matrix<double> result;
        
        double time = benchmark([&]() {
            ublas::matrix<double> temp = ublas::prod(A, B);
            result = ublas::prod(temp, C);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "MatChain", time);
    }
    
    // Test 2: Linear Solve
    {
        ublas::matrix<double> A = random_spd_matrix(SOLVE_N);
        ublas::vector<double> b = random_vector(SOLVE_N);
        ublas::vector<double> x;
        
        double time = benchmark([&]() {
            x = lu_solve(A, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "LinSolve", time);
    }
    
    // Test 3: Gram Matrix
    {
        ublas::matrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
        ublas::matrix<double> gram;
        
        double time = benchmark([&]() {
            gram = ublas::prod(ublas::trans(A), A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "Gram", time);
    }
    
    // Test 4: Matrix Inverse
    {
        ublas::matrix<double> A = random_spd_matrix(INV_N);
        ublas::matrix<double> inv;
        
        double time = benchmark([&]() {
            inv = matrix_inverse(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "Inverse", time);
    }
    
    // Test 5: Matrix Transpose
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> AT;
        
        double time = benchmark([&]() {
            AT = ublas::trans(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "Transpose", time);
    }
    
    // Test 6: Matrix Addition
    {
        ublas::matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> B = random_matrix(LARGE_N, LARGE_N);
        ublas::matrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Boost", "Add", time);
    }
    
    std::cout << "  Boost: Done" << std::endl;
}
