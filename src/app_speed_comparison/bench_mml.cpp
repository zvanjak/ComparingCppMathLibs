// MML Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "MMLBase.h"
#include "base/Vector.h"
#include "base/Matrix.h"
#include "core/LinAlgEqSolvers.h"

using namespace MML;

namespace {
    // Random number generator
    std::mt19937 gen(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Matrix<double> random_matrix(int rows, int cols) {
        Matrix<double> M(rows, cols);
        for (int i = 0; i < rows; ++i)
            for (int j = 0; j < cols; ++j)
                M(i, j) = dist(gen);
        return M;
    }
    
    Matrix<double> random_spd_matrix(int n) {
        Matrix<double> A = random_matrix(n, n);
        Matrix<double> AT = A.GetTranspose();
        Matrix<double> result = AT * A;
        // Add diagonal dominance
        for (int i = 0; i < n; ++i)
            result(i, i) += n;
        return result;
    }
    
    Vector<double> random_vector(int n) {
        Vector<double> v(n);
        for (int i = 0; i < n; ++i)
            v[i] = dist(gen);
        return v;
    }
}

void run_mml_benchmarks(BenchmarkSuite& suite) {
    const int N = BenchmarkConfig::CHAIN_SIZE;
    const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
    const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
    const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
    const int INV_N = BenchmarkConfig::INVERSE_SIZE;
    const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
    
    // Reset RNG for reproducibility
    gen.seed(42);
    
    // =====================================================================
    // Test 1: Matrix Chain Multiplication (A * B * C)
    // =====================================================================
    {
        Matrix<double> A = random_matrix(N, N);
        Matrix<double> B = random_matrix(N, N);
        Matrix<double> C = random_matrix(N, N);
        Matrix<double> result;
        
        double time = benchmark([&]() {
            result = A * B * C;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "MatChain", time);
    }
    
    // =====================================================================
    // Test 2: Linear System Solve (Ax = b using LU)
    // =====================================================================
    {
        Matrix<double> A = random_spd_matrix(SOLVE_N);
        Vector<double> b = random_vector(SOLVE_N);
        Vector<double> x(SOLVE_N);
        
        double time = benchmark([&]() {
            LUSolver<double> solver(A);
            x = solver.Solve(b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "LinSolve", time);
    }
    
    // =====================================================================
    // Test 3: Gram Matrix (A^T * A)
    // =====================================================================
    {
        Matrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
        Matrix<double> gram;
        
        double time = benchmark([&]() {
            Matrix<double> AT = A.GetTranspose();
            gram = AT * A;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "Gram", time);
    }
    
    // =====================================================================
    // Test 4: Matrix Inverse
    // =====================================================================
    {
        Matrix<double> A = random_spd_matrix(INV_N);
        Matrix<double> inv;
        
        double time = benchmark([&]() {
            inv = A.GetInverse();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "Inverse", time);
    }
    
    // =====================================================================
    // Test 5: Matrix Transpose
    // =====================================================================
    {
        Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> AT;
        
        double time = benchmark([&]() {
            AT = A.GetTranspose();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "Transpose", time);
    }
    
    // =====================================================================
    // Test 6: Matrix Addition
    // =====================================================================
    {
        Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> B = random_matrix(LARGE_N, LARGE_N);
        Matrix<double> C;
        
        double time = benchmark([&]() {
            C = A + B;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "Add", time);
    }
    
    // =====================================================================
    // Test 7: Dot Product (large vectors)
    // =====================================================================
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Vector<double> a = random_vector(VN);
        Vector<double> b = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = Utils::ScalarProduct(a, b);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "DotProd", time);
    }
    
    // =====================================================================
    // Test 8: Vector Norm (L2)
    // =====================================================================
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        Vector<double> v = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = v.NormL2();
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "VecNorm", time);
    }
    
    // =====================================================================
    // Test 9: Matrix Exponential (Taylor series: I + A + A²/2! + A³/3! + ...)
    // =====================================================================
    {
        const int ME_N = BenchmarkConfig::MATEXP_SIZE;
        const int TERMS = BenchmarkConfig::MATEXP_TERMS;
        Matrix<double> A = random_matrix(ME_N, ME_N);
        // Scale down to ensure convergence
        for (int i = 0; i < ME_N; ++i)
            for (int j = 0; j < ME_N; ++j)
                A(i,j) *= 0.1;
        Matrix<double> expA;
        
        double time = benchmark([&]() {
            Matrix<double> I = Matrix<double>::GetUnitMatrix(ME_N);
            Matrix<double> term = I;
            expA = I;
            for (int k = 1; k < TERMS; ++k) {
                term = term * A;
                for (int i = 0; i < ME_N; ++i)
                    for (int j = 0; j < ME_N; ++j)
                        term(i,j) /= k;
                expA = expA + term;
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result("MML", "MatExp", time);
    }
    
    std::cout << "  MML: Done" << std::endl;
}
