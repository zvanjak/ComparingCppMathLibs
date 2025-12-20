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

void run_armadillo_benchmarks(BenchmarkSuite& suite) {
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
        arma::mat A = random_matrix(N, N);
        arma::mat B = random_matrix(N, N);
        arma::mat C = random_matrix(N, N);
        arma::mat result;
        
        double time = benchmark([&]() {
            arma::mat temp = A * B;
            result = temp * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "MatChain", time);
    }
    
    // Test: Matrix Transpose
    {
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat AT;
        
        double time = benchmark([&]() {
            AT = A.t();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "Transpose", time);
    }
    
    // Test: Matrix Addition
    {
        arma::mat A = random_matrix(LARGE_N, LARGE_N);
        arma::mat B = random_matrix(LARGE_N, LARGE_N);
        arma::mat C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "Add", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "DotProd", time);
    }
    
    // Test: Vector Norm (L2)
    {
        const int VEC_N = BenchmarkConfig::VEC_SIZE;
        arma::vec v(VEC_N, arma::fill::randu);
        double result;
        
        double time = benchmark([&]() {
            result = arma::norm(v, 2);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "VecNorm", time);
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
        
        suite.add_result(BenchCategory::VECMAT, "Armadillo", "MatExp", time);
    }
    
    // =========================================================================
    //                           SOLVERS CATEGORY
    // =========================================================================
    
    // Test: Linear Solve
    {
        arma::mat A = random_spd_matrix(SOLVE_N);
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
        arma::mat A = random_spd_matrix(INV_N);
        arma::mat inv;
        
        double time = benchmark([&]() {
            inv = arma::inv(A);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "Armadillo", "Inverse", time);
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
