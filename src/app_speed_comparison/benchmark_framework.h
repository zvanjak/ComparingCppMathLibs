// Benchmark Framework for Library Speed Comparison
// Provides timing utilities and result formatting

#ifndef BENCHMARK_FRAMEWORK_H
#define BENCHMARK_FRAMEWORK_H

#include <iostream>
#include <iomanip>
#include <string>
#include <vector>
#include <chrono>
#include <functional>
#include <algorithm>
#include <numeric>

// =========================================================================
// TIMING UTILITIES
// =========================================================================

struct BenchmarkResult {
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
    void add_result(const std::string& library, const std::string& test, 
                    double time_ms, bool success = true, const std::string& notes = "") {
        results.push_back({library, test, time_ms, success, notes});
    }
    
    void print_results() const {
        if (results.empty()) {
            std::cout << "No benchmark results to display." << std::endl;
            return;
        }
        
        // Group by test name
        std::vector<std::string> tests;
        std::vector<std::string> libraries;
        
        for (const auto& r : results) {
            if (std::find(tests.begin(), tests.end(), r.test_name) == tests.end())
                tests.push_back(r.test_name);
            if (std::find(libraries.begin(), libraries.end(), r.library_name) == libraries.end())
                libraries.push_back(r.library_name);
        }
        
        // Print header
        const int name_width = 12;
        const int col_width = 14;
        
        std::cout << "\n" << std::string(80, '=') << std::endl;
        std::cout << "                    SPEED COMPARISON RESULTS" << std::endl;
        std::cout << std::string(80, '=') << "\n" << std::endl;
        
        // For each test, print a table row
        for (const auto& test : tests) {
            std::cout << "\n>>> " << test << " <<<\n" << std::endl;
            
            // Header row
            std::cout << std::left << std::setw(name_width) << "Library"
                      << std::right << std::setw(col_width) << "Time (ms)"
                      << std::setw(col_width) << "Speedup" << std::endl;
            std::cout << std::string(name_width + col_width * 2, '-') << std::endl;
            
            // Collect times for this test
            std::vector<std::pair<std::string, double>> test_results;
            for (const auto& r : results) {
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
            
            // Print results
            for (const auto& tr : test_results) {
                double speedup = slowest / tr.second;
                std::cout << std::left << std::setw(name_width) << tr.first
                          << std::right << std::fixed << std::setprecision(2)
                          << std::setw(col_width) << tr.second
                          << std::setw(col_width - 1) << speedup << "x" << std::endl;
            }
        }
        
        std::cout << "\n" << std::string(80, '=') << std::endl;
    }
    
    void print_summary_table() const {
        // Collect unique tests and libraries
        std::vector<std::string> tests;
        std::vector<std::string> libraries = {"MML", "Eigen", "GSL", "Boost", "Armadillo", "Blaze"};
        
        for (const auto& r : results) {
            if (std::find(tests.begin(), tests.end(), r.test_name) == tests.end())
                tests.push_back(r.test_name);
        }
        
        const int lib_width = 12;
        const int col_width = 12;
        
        std::cout << "\n" << std::string(90, '=') << std::endl;
        std::cout << "                         PERFORMANCE SUMMARY TABLE" << std::endl;
        std::cout << std::string(90, '=') << "\n" << std::endl;
        
        // Header
        std::cout << std::left << std::setw(lib_width) << "Library";
        for (const auto& test : tests) {
            // Truncate long test names
            std::string short_name = test.length() > 10 ? test.substr(0, 10) : test;
            std::cout << std::right << std::setw(col_width) << short_name;
        }
        std::cout << std::endl;
        std::cout << std::string(lib_width + col_width * tests.size(), '-') << std::endl;
        
        // Data rows
        for (const auto& lib : libraries) {
            std::cout << std::left << std::setw(lib_width) << lib;
            for (const auto& test : tests) {
                double time = -1;
                for (const auto& r : results) {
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
        
        std::cout << "\n" << std::string(90, '=') << std::endl;
    }

private:
    std::vector<BenchmarkResult> results;
};

// =========================================================================
// BENCHMARK CONFIGURATION
// =========================================================================

struct BenchmarkConfig {
    // Matrix sizes for tests (matching individual demo apps)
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
    
    // Timing parameters
    static constexpr int WARMUP_RUNS = 2;
    static constexpr int TIMED_RUNS = 5;
};

#endif // BENCHMARK_FRAMEWORK_H
