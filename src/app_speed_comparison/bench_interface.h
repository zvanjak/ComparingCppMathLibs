// Benchmark interface
// Every library has its own program (Bench_<Library>), built from bench_main.cpp and one
// bench_<library>.cpp. The libraries must not share a program: GSL, OpenBLAS and MKL export
// the same BLAS and LAPACK names, and the linker would give all of them the same code.
#ifndef BENCH_INTERFACE_H
#define BENCH_INTERFACE_H

#include <string>

#include "benchmark_framework.h"

// Implemented by each bench_<library>.cpp
std::string bench_library();              // name used in the result tables
std::string bench_backend();              // code that does the BLAS and LAPACK work
void bench_run(BenchmarkSuite& suite);    // runs every benchmark of the library

#endif // BENCH_INTERFACE_H
