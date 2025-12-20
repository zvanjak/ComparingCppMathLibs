// Armadillo Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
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
    
    arma::vec random_vector(int n) {
        arma::vec v(n);
        v.imbue([&]() { return dist(gen); });
        return v;
    }
}

void run_armadillo_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    
    gen.seed(42);
    
    // Test 1: Matrix Chain (A * B * C) - break into two operations to avoid BLAS issues
    {
        arma::mat A = random_matrix(N, N);
        arma::mat B = random_matrix(N, N);
        arma::mat C = random_matrix(N, N);
        arma::mat result;
        
        double time = benchmark([&]() {
            arma::mat temp = A * B;
            result = temp * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "MatChain", time);
    }
    
    // Test 2: Linear Solve
    {
        arma::mat A = random_spd_matrix(SOLVE_N);
        arma::vec b = random_vector(SOLVE_N);
        arma::vec x;
        
        double time = benchmark([&]() {
            x = arma::solve(A, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "LinSolve", time);
    }
    
    // Test 3: Gram Matrix
    {
        arma::mat A = random_matrix(GRAM_ROWS, GRAM_COLS);
        arma::mat gram;
        
        double time = benchmark([&]() {
            gram = A.t() * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "Gram", time);
    }
    
    // Test 4: Matrix Inverse
    {
        arma::mat A = random_spd_matrix(INV_N);
        arma::mat inv;
        
        double time = benchmark([&]() {
            inv = arma::inv(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "Inverse", time);
    }
    
    // Test 5: Matrix Transpose
    {
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat AT;
        
        double time = benchmark([&]() {
            AT = A.t();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "Transpose", time);
    }
    
    // Test 6: Matrix Addition
    {
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat B = random_matrix(LARGE_N, LARGE_N);
        arma::mat C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "Add", time);
    }
    
    // Test 7: Dot Product
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        arma::vec a(VEC_N, arma::fill::randu);
        arma::vec b(VEC_N, arma::fill::randu);
        double result;
        
        double time = benchmark([&]() {
            result = arma::dot(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "DotProd", time);
    }
    
    // Test 8: Vector Norm (L2)
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        arma::vec v(VEC_N, arma::fill::randu);
        double result;
        
        double time = benchmark([&]() {
            result = arma::norm(v, 2);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "VecNorm", time);
    }
    
    // Test 9: Matrix Exponential
    {
        const int EXP_N = BenchmarkConfig::MATEXP_SIZE;
        arma::mat A(EXP_N, EXP_N, arma::fill::randu);
        A *= 0.01; // Scale down for convergence
        arma::mat result;
        
        double time = benchmark([&]() {
            result = arma::expmat(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Armadillo", "MatExp", time);
    }
    
    std::cout << "  Armadillo: Done" << std::endl;
}
