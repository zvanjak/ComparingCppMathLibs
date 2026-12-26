// Speed Comparison App - Main Entry Point
// Runs one benchmark program per library and produces the comparison tables

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "benchmark_framework.h"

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

// Runs one Bench_<Library> program and adds its results to the suite
bool run_library(const std::filesystem::path& folder, const std::string& library, BenchmarkSuite& suite) {
    const std::filesystem::path csv = folder / ("bench_" + library + ".csv");
    std::error_code ignored;
    std::filesystem::remove(csv, ignored);  // never read the results of an earlier run

    std::string command = "\"" + (folder / ("Bench_" + library)).string() + "\" \"" + csv.string() + "\"";
#ifdef _WIN32
    command = "\"" + command + "\"";  // cmd.exe strips the outer quotes
#endif
    return std::system(command.c_str()) == 0 && suite.read_csv(csv.string());
}

// SpeedComparison [library...] runs all libraries, or only the named ones
int main(int argc, char* argv[]) {
    print_header();
    print_config();
    
    std::vector<std::string> libraries = {"MML", "Eigen", "GSL", "Boost", "Armadillo", "Blaze", "MKL"};
    if (argc > 1) {
        const std::vector<std::string> requested(argv + 1, argv + argc);
        for (const auto& name : requested) {
            if (std::find(libraries.begin(), libraries.end(), name) == libraries.end()) {
                std::cerr << "Unknown library: " << name << std::endl;
                return 2;
            }
        }
        libraries = requested;
    }
    
    const std::filesystem::path folder = std::filesystem::absolute(argv[0]).parent_path();
    BenchmarkSuite suite;
    std::vector<std::string> failed;
    
    for (size_t i = 0; i < libraries.size(); ++i) {
        std::cout << "[" << i + 1 << "/" << libraries.size() << "] Running " << libraries[i] << " benchmarks..." << std::endl;
        if (!run_library(folder, libraries[i], suite)) failed.push_back(libraries[i]);
    }
    
    // Print detailed results grouped by category
    suite.print_results();
    
    // Print summary tables for each category
    suite.print_summary_tables();
    
    for (const auto& name : failed)
        std::cerr << "FAILED: no results from Bench_" << name << std::endl;
    return failed.empty() ? 0 : 1;
}
