// Benchmark Framework for Library Speed Comparison
// Provides timing utilities and result formatting

#ifndef BENCHMARK_FRAMEWORK_H
#define BENCHMARK_FRAMEWORK_H

#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <map>
#include <chrono>
#include <functional>
#include <algorithm>
#include <numeric>

// =========================================================================
// BENCHMARK CATEGORIES
// =========================================================================

// Extensible category system - add new categories as needed
namespace BenchCategory {
    // Linear Algebra categories (7 libraries: MML, Eigen, GSL, Boost, Armadillo, Blaze, MKL)
    constexpr const char* VECMAT_BASIC = "VecMatBasic";     // Basic vector/matrix ops
    constexpr const char* VECMAT_ADV = "VecMatAdvanced";    // Advanced vector/matrix algorithms
    constexpr const char* SOLVERS = "Solvers";              // Linear algebra solvers
    constexpr const char* EIGEN = "EigenSolvers";           // Eigenvalue problems
    
    // Numerical Analysis categories (3 libraries: MML, GSL, Boost)
    constexpr const char* DERIVATION = "Derivation";        // Numerical differentiation
    constexpr const char* INTEGRATION = "Integration";      // Numerical integration (quadrature)
    constexpr const char* ODE = "ODE Solvers";              // ODE integration
    constexpr const char* INTERPOLATION = "Interpolation";  // Function interpolation
    constexpr const char* ROOTFINDING = "Root Finding";     // Nonlinear equation solvers
    
    // Future categories (not yet implemented)
    constexpr const char* OPTIMIZATION = "Optimization";    // Optimization algorithms
    constexpr const char* SPECIAL = "Special";              // Special functions
}

// =========================================================================
// TIMING UTILITIES
// =========================================================================

struct BenchmarkResult {
    std::string category;       // Which category this belongs to
    std::string library_name;
    std::string test_name;
    double time_ms;
    bool success;
    std::string notes;
};

class Timer {
public:
    void start() {
        start_time = std::chrono::high_resolution_clock::now();
    }
    
    void stop() {
        end_time = std::chrono::high_resolution_clock::now();
    }
    
    double elapsed_ms() const {
        return std::chrono::duration<double, std::milli>(end_time - start_time).count();
    }
    
    double elapsed_us() const {
        return std::chrono::duration<double, std::micro>(end_time - start_time).count();
    }

private:
    std::chrono::high_resolution_clock::time_point start_time;
    std::chrono::high_resolution_clock::time_point end_time;
};

// Run a benchmark with warmup and multiple iterations
template<typename Func>
double benchmark(Func&& func, int warmup_runs = 2, int timed_runs = 5) {
    // Warmup
    for (int i = 0; i < warmup_runs; ++i) {
        func();
    }
    
    // Timed runs
    std::vector<double> times;
    times.reserve(timed_runs);
    Timer timer;
    
    for (int i = 0; i < timed_runs; ++i) {
        timer.start();
        func();
        timer.stop();
        times.push_back(timer.elapsed_ms());
    }
    
    // Return median time (more stable than mean)
    std::sort(times.begin(), times.end());
    return times[timed_runs / 2];
}

// =========================================================================
// RESULT COLLECTION
// =========================================================================

class BenchmarkSuite {
public:
    // Add result with category
    void add_result(const std::string& category, const std::string& library, 
                    const std::string& test, double time_ms, 
                    bool success = true, const std::string& notes = "") {
        results.push_back({category, library, test, time_ms, success, notes});
    }
    
    // Print results grouped by category
    void print_results() const {
        if (results.empty()) {
            std::cout << "No benchmark results to display." << std::endl;
            return;
        }
        
        // Get unique categories in order they appear
        std::vector<std::string> categories;
        for (const auto& r : results) {
            if (std::find(categories.begin(), categories.end(), r.category) == categories.end())
                categories.push_back(r.category);
        }
        
        // Print each category
        for (const auto& cat : categories) {
            print_category_results(cat);
        }
    }
    
    // Print summary table for each category
    void print_summary_tables() const {
        std::vector<std::string> categories;
        for (const auto& r : results) {
            if (std::find(categories.begin(), categories.end(), r.category) == categories.end())
                categories.push_back(r.category);
        }
        
        for (const auto& cat : categories) {
            print_category_summary(cat);
        }
    }
    
    // Get all unique categories
    std::vector<std::string> get_categories() const {
        std::vector<std::string> categories;
        for (const auto& r : results) {
            if (std::find(categories.begin(), categories.end(), r.category) == categories.end())
                categories.push_back(r.category);
        }
        return categories;
    }

private:
    std::vector<BenchmarkResult> results;
    
    // Print detailed results for a single category
    void print_category_results(const std::string& category) const {
        // Filter results for this category
        std::vector<BenchmarkResult> cat_results;
        for (const auto& r : results) {
            if (r.category == category)
                cat_results.push_back(r);
        }
        
        if (cat_results.empty()) return;
        
        // Get unique tests for this category
        std::vector<std::string> tests;
        for (const auto& r : cat_results) {
            if (std::find(tests.begin(), tests.end(), r.test_name) == tests.end())
                tests.push_back(r.test_name);
        }
        
        const int name_width = 12;
        const int col_width = 14;
        
        std::cout << "\n" << std::string(80, '=') << std::endl;
        std::cout << "                    " << category << " BENCHMARK RESULTS" << std::endl;
        std::cout << std::string(80, '=') << "\n" << std::endl;
        
        for (const auto& test : tests) {
            std::cout << "\n>>> " << test << " <<<\n" << std::endl;
            
            std::cout << std::left << std::setw(name_width) << "Library"
                      << std::right << std::setw(col_width) << "Time (ms)"
                      << std::setw(col_width) << "Speedup" << std::endl;
            std::cout << std::string(name_width + col_width * 2, '-') << std::endl;
            
            // Collect times for this test
            std::vector<std::pair<std::string, double>> test_results;
            for (const auto& r : cat_results) {
                if (r.test_name == test && r.success) {
                    test_results.push_back({r.library_name, r.time_ms});
                }
            }
            
            // Find slowest (baseline)
            double slowest = 0;
            for (const auto& tr : test_results)
                if (tr.second > slowest) slowest = tr.second;
            
            // Sort by time (fastest first)
            std::sort(test_results.begin(), test_results.end(),
                [](const auto& a, const auto& b) { return a.second < b.second; });
            
            for (const auto& tr : test_results) {
                double speedup = slowest / tr.second;
                std::cout << std::left << std::setw(name_width) << tr.first
                          << std::right << std::fixed << std::setprecision(2)
                          << std::setw(col_width) << tr.second
                          << std::setw(col_width - 1) << speedup << "x" << std::endl;
            }
        }
    }
    
    // Print summary table for a single category
    void print_category_summary(const std::string& category) const {
        // Filter results for this category
        std::vector<BenchmarkResult> cat_results;
        for (const auto& r : results) {
            if (r.category == category)
                cat_results.push_back(r);
        }
        
        if (cat_results.empty()) return;
        
        // Collect unique tests
        std::vector<std::string> tests;
        for (const auto& r : cat_results) {
            if (std::find(tests.begin(), tests.end(), r.test_name) == tests.end())
                tests.push_back(r.test_name);
        }
        
        std::vector<std::string> libraries = {"MML", "Eigen", "GSL", "Boost", "Armadillo", "Blaze"};
        
        const int lib_width = 12;
        const int col_width = 12;
        int table_width = lib_width + col_width * static_cast<int>(tests.size());
        
        std::cout << "\n" << std::string(table_width, '=') << std::endl;
        std::cout << "  " << category << " SUMMARY" << std::endl;
        std::cout << std::string(table_width, '=') << "\n" << std::endl;
        
        // Header
        std::cout << std::left << std::setw(lib_width) << "Library";
        for (const auto& test : tests) {
            std::string short_name = test.length() > 10 ? test.substr(0, 10) : test;
            std::cout << std::right << std::setw(col_width) << short_name;
        }
        std::cout << std::endl;
        std::cout << std::string(table_width, '-') << std::endl;
        
        // Data rows
        for (const auto& lib : libraries) {
            bool has_data = false;
            for (const auto& r : cat_results) {
                if (r.library_name == lib) { has_data = true; break; }
            }
            if (!has_data) continue;
            
            std::cout << std::left << std::setw(lib_width) << lib;
            for (const auto& test : tests) {
                double time = -1;
                for (const auto& r : cat_results) {
                    if (r.library_name == lib && r.test_name == test && r.success) {
                        time = r.time_ms;
                        break;
                    }
                }
                if (time >= 0) {
                    if (time < 1.0)
                        std::cout << std::right << std::fixed << std::setprecision(2) 
                                  << std::setw(col_width - 2) << time << "ms";
                    else
                        std::cout << std::right << std::fixed << std::setprecision(1) 
                                  << std::setw(col_width - 2) << time << "ms";
                } else {
                    std::cout << std::right << std::setw(col_width) << "N/A";
                }
            }
            std::cout << std::endl;
        }
        
        std::cout << std::string(table_width, '=') << std::endl;
    }
};

// =========================================================================
// BENCHMARK CONFIGURATION
// =========================================================================

struct BenchmarkConfig {
    // Matrix sizes for tests
    static constexpr int CHAIN_SIZE = 500;      // Matrix chain multiplication
    static constexpr int SOLVE_SIZE = 500;      // Linear system solve
    static constexpr int GRAM_ROWS = 500;       // Gram matrix A rows
    static constexpr int GRAM_COLS = 200;       // Gram matrix A cols
    static constexpr int INVERSE_SIZE = 300;    // Matrix inverse
    static constexpr int LARGE_SIZE = 500;      // Large ops (add, scale, transpose)
    
    // Vector sizes
    static constexpr int VEC_SIZE = 1000000;    // Large vector for dot product, norms
    
    // Matrix exponential
    static constexpr int MATEXP_SIZE = 100;     // Matrix exponential (Taylor series)
    static constexpr int MATEXP_TERMS = 20;     // Number of Taylor terms
    
    // Eigenvalue solver sizes
    static constexpr int EIGEN_SIZE = 200;      // Eigenvalue problem size
    
    // N-body simulation
    static constexpr int NBODY_PARTICLES = 300; // Number of particles
    static constexpr int NBODY_TIMESTEPS = 50;  // Number of simulation steps
    static constexpr double NBODY_DT = 0.001;   // Time step
    static constexpr double NBODY_G = 1.0;      // Gravitational constant
    static constexpr double NBODY_SOFTENING = 0.01; // Softening parameter
    
    // K-Means clustering
    static constexpr int KMEANS_POINTS = 10000; // Number of data points
    static constexpr int KMEANS_K = 15;         // Number of clusters
    static constexpr int KMEANS_ITERATIONS = 20; // Fixed iterations (for consistent timing)
    
    // Ray-Triangle intersection
    static constexpr int RAYTRI_TRIANGLES = 5000; // Number of triangles
    static constexpr int RAYTRI_RAYS = 5000;      // Number of rays
    
    // =====================================================================
    // NUMERICAL ANALYSIS BENCHMARKS (MML, GSL, Boost)
    // =====================================================================
    
    // Derivation (Numerical Differentiation)
    static constexpr int DERIV_POINTS = 100;    // Number of points for derivative tests
    static constexpr double DERIV_H = 1e-5;     // Step size for finite differences
    static constexpr int DERIV_DIM = 10;        // Dimension for gradient/Jacobian tests
    
    // Integration (Numerical Quadrature)
    static constexpr double INTEG_TOL = 1e-8;   // Tolerance for integration
    static constexpr int INTEG_MAX_EVALS = 10000; // Max function evaluations
    static constexpr double INTEG_A = 0.0;      // Default lower bound
    static constexpr double INTEG_B = 1.0;      // Default upper bound
    
    // ODE Solvers
    static constexpr double ODE_T0 = 0.0;       // Initial time
    static constexpr double ODE_T1 = 10.0;      // Final time
    static constexpr double ODE_TOL = 1e-6;     // Error tolerance
    static constexpr int ODE_STEPS = 1000;      // Number of time steps
    static constexpr double ODE_DT = 0.01;      // Fixed time step (for non-adaptive solvers)
    
    // Interpolation
    static constexpr int INTERP_DATA_POINTS = 50;  // Number of data points
    static constexpr int INTERP_EVAL_POINTS = 1000; // Number of evaluation queries
    static constexpr double INTERP_XMIN = -1.0;    // Domain minimum
    static constexpr double INTERP_XMAX = 1.0;     // Domain maximum
    
    // Root Finding
    static constexpr double ROOT_TOL = 1e-10;   // Convergence tolerance
    static constexpr int ROOT_MAX_ITER = 100;   // Maximum iterations
    static constexpr double ROOT_XMIN = -10.0;  // Search interval minimum
    static constexpr double ROOT_XMAX = 10.0;   // Search interval maximum
    
    // Timing parameters
    static constexpr int WARMUP_RUNS = 2;
    static constexpr int TIMED_RUNS = 5;
};

#endif // BENCHMARK_FRAMEWORK_H
