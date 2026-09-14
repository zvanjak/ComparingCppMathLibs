// Speed Comparison App - Main Entry Point
// Benchmarks all 6 math libraries and produces comparison tables

#include <cmath>
#include <iostream>
#include <string>

#include "benchmark_framework.h"
#include "bench_interface.h"

void print_header() {
    std::cout << R"(
╔═══════════════════════════════════════════════════════════════════════════════╗
║                                                                               ║
║        ██████╗███╗   ███╗██████╗  █████╗ ██████╗ ██╗███╗   ██╗ ██████╗        ║
║       ██╔════╝████╗ ████║██╔══██╗██╔══██╗██╔══██╗██║████╗  ██║██╔════╝        ║
║       ██║     ██╔████╔██║██████╔╝███████║██████╔╝██║██╔██╗ ██║██║  ███╗       ║
║       ██║     ██║╚██╔╝██║██╔═══╝ ██╔══██║██╔══██╗██║██║╚██╗██║██║   ██║       ║
║       ╚██████╗██║ ╚═╝ ██║██║     ██║  ██║██║  ██║██║██║ ╚████║╚██████╔╝       ║
║        ╚═════╝╚═╝     ╚═╝╚═╝     ╚═╝  ╚═╝╚═╝  ╚═╝╚═╝╚═╝  ╚═══╝ ╚═════╝        ║
║                                                                               ║
║                  C++ Math Library Speed Comparison Tool                       ║
║                                                                               ║
║  Libraries: MML • Eigen • GSL • Boost uBLAS • Armadillo • Blaze • MKL        ║
║                                                                               ║
╚═══════════════════════════════════════════════════════════════════════════════╝
)" << std::endl;
}

void print_config() {
    std::cout << "\nBenchmark Configuration:" << std::endl;
    std::cout << "  - Matrix Chain Size:    " << BenchmarkConfig::CHAIN_SIZE << "x" << BenchmarkConfig::CHAIN_SIZE << std::endl;
    std::cout << "  - Linear Solve Size:    " << BenchmarkConfig::SOLVE_SIZE << "x" << BenchmarkConfig::SOLVE_SIZE << std::endl;
    std::cout << "  - Gram Matrix Size:     " << BenchmarkConfig::GRAM_ROWS << "x" << BenchmarkConfig::GRAM_COLS << std::endl;
    std::cout << "  - Matrix Inverse Size:  " << BenchmarkConfig::INVERSE_SIZE << "x" << BenchmarkConfig::INVERSE_SIZE << std::endl;
    std::cout << "  - Large Matrix Ops:     " << BenchmarkConfig::LARGE_SIZE << "x" << BenchmarkConfig::LARGE_SIZE << std::endl;
    std::cout << "  - Eigen Problem Size:   " << BenchmarkConfig::EIGEN_SIZE << "x" << BenchmarkConfig::EIGEN_SIZE << std::endl;
    std::cout << "  - N-Body Simulation:    " << BenchmarkConfig::NBODY_PARTICLES << " particles, " << BenchmarkConfig::NBODY_TIMESTEPS << " steps" << std::endl;
    std::cout << "  - K-Means Clustering:   " << BenchmarkConfig::KMEANS_POINTS << " points, " << BenchmarkConfig::KMEANS_K << " clusters" << std::endl;
    std::cout << "  - Ray-Triangle Tests:   " << BenchmarkConfig::RAYTRI_RAYS << " rays x " << BenchmarkConfig::RAYTRI_TRIANGLES << " triangles" << std::endl;
    std::cout << "  - Vector Size:          " << BenchmarkConfig::VEC_SIZE << " elements" << std::endl;
    std::cout << "  - ODE Parameters:       t=[" << BenchmarkConfig::ODE_T0 << ", " << BenchmarkConfig::ODE_T1 << "], " << BenchmarkConfig::ODE_STEPS << " steps, tol=" << BenchmarkConfig::ODE_TOL << std::endl;
    std::cout << "  - Warmup Runs:          " << BenchmarkConfig::WARMUP_RUNS << std::endl;
    std::cout << "  - Timed Runs:           " << BenchmarkConfig::TIMED_RUNS << std::endl;
    std::cout << std::endl;
}

int main(int argc, char* argv[]) {
    print_header();
    print_config();
    
    BenchmarkSuite suite;
    
    std::cout << "\n[1/7] Running MML benchmarks..." << std::endl;
    run_mml_benchmarks(suite);
    
    std::cout << "[2/7] Running Eigen benchmarks..." << std::endl;
    run_eigen_benchmarks(suite);
    
    std::cout << "[3/7] Running GSL benchmarks..." << std::endl;
    run_gsl_benchmarks(suite);
    
    std::cout << "[4/7] Running Boost uBLAS benchmarks..." << std::endl;
    run_boost_benchmarks(suite);
    
    std::cout << "[5/7] Running Armadillo benchmarks..." << std::endl;
    run_armadillo_benchmarks(suite);
    
    std::cout << "[6/7] Running Blaze benchmarks..." << std::endl;
    run_blaze_benchmarks(suite);
    
    std::cout << "[7/7] Running Intel MKL benchmarks..." << std::endl;
    run_mkl_benchmarks(suite);
    
    // ODE Benchmarks (MML, GSL, Boost only)
    std::cout << "\n[ODE] Running ODE Solver benchmarks..." << std::endl;
    run_mml_ode_benchmarks(suite);
    run_gsl_ode_benchmarks(suite);
    run_boost_ode_benchmarks(suite);
    
    // Interpolation Benchmarks (MML, GSL)
    std::cout << "\n[INTERP] Running Interpolation benchmarks..." << std::endl;
    run_mml_interp_benchmarks(suite);
    run_gsl_interp_benchmarks(suite);
    
    std::cout << "\nAll benchmarks complete!" << std::endl;
    
    // Print detailed results grouped by category
    suite.print_results();
    
    // Print summary tables for each category
    suite.print_summary_tables();
    
    return 0;
}
