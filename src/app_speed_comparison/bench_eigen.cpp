// Eigen Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include <Eigen/Dense>

namespace {
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Eigen::MatrixXd random_matrix(int rows, int cols) {
        return Eigen::MatrixXd::NullaryExpr(rows, cols, [&]() { return dist(gen); });
    }
    
    Eigen::MatrixXd random_spd_matrix(int n) {
        Eigen::MatrixXd A = random_matrix(n, n);
        Eigen::MatrixXd result = A.transpose() * A;
        result.diagonal().array() += n;
        return result;
    }
    
    Eigen::VectorXd random_vector(int n) {
        return Eigen::VectorXd::NullaryExpr(n, [&]() { return dist(gen); });
    }
}

void run_eigen_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    
    gen.seed(42);
    
    // Test 1: Matrix Chain
    {
        Eigen::MatrixXd A = random_matrix(N, N);
        Eigen::MatrixXd B = random_matrix(N, N);
        Eigen::MatrixXd C = random_matrix(N, N);
        Eigen::MatrixXd result;
        
        double time = benchmark([&]() {
            result = A * B * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "MatChain", time);
    }
    
    // Test 2: Linear Solve (LU)
    {
        Eigen::MatrixXd A = random_spd_matrix(SOLVE_N);
        Eigen::VectorXd b = random_vector(SOLVE_N);
        Eigen::VectorXd x;
        
        double time = benchmark([&]() {
            x = A.lu().solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "LinSolve", time);
    }
    
    // Test 3: Gram Matrix
    {
        Eigen::MatrixXd A = random_matrix(GRAM_ROWS, GRAM_COLS);
        Eigen::MatrixXd gram;
        
        double time = benchmark([&]() {
            gram = A.transpose() * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "Gram", time);
    }
    
    // Test 4: Matrix Inverse
    {
        Eigen::MatrixXd A = random_spd_matrix(INV_N);
        Eigen::MatrixXd inv;
        
        double time = benchmark([&]() {
            inv = A.inverse();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "Inverse", time);
    }
    
    // Test 5: Matrix Transpose
    {
        Eigen::MatrixXd A = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd AT;
        
        double time = benchmark([&]() {
            AT = A.transpose().eval();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "Transpose", time);
    }
    
    // Test 6: Matrix Addition
    {
        Eigen::MatrixXd A = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd B = random_matrix(LARGE_N, LARGE_N);
        Eigen::MatrixXd C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("Eigen", "Add", time);
    }
    
    std::cout << "  Eigen: Done" << std::endl;
}
