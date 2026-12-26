// Runs the benchmarks of one library: Bench_<Library> [results.csv]
// Writes the results to the CSV file if one is given, otherwise prints them.

#include <exception>
#include <iostream>

#include "bench_interface.h"

int main(int argc, char* argv[]) {
    std::cout << bench_library() << " backend: " << bench_backend() << std::endl;
    try {
        BenchmarkSuite suite;
        bench_run(suite);
        if (argc > 1) {
            if (!suite.write_csv(argv[1])) {
                std::cerr << "Cannot write " << argv[1] << std::endl;
                return 1;
            }
        } else {
            suite.print_results();
        }
    } catch (const std::exception& e) {
        std::cerr << bench_library() << " benchmarks failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
