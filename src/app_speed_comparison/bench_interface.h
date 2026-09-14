// Benchmark Interface - All library benchmarks implement these functions
#ifndef BENCH_INTERFACE_H
#define BENCH_INTERFACE_H

#include "benchmark_framework.h"

// Each library implements these benchmark functions
// Returns time in milliseconds for each operation

// =========================================================================
// MML Benchmarks
// =========================================================================
void run_mml_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Eigen Benchmarks  
// =========================================================================
void run_eigen_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// GSL Benchmarks
// =========================================================================
void run_gsl_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Boost uBLAS Benchmarks
// =========================================================================
void run_boost_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Armadillo Benchmarks
// =========================================================================
void run_armadillo_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Blaze Benchmarks
// =========================================================================
void run_blaze_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Intel MKL Benchmarks
// =========================================================================
void run_mkl_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Category-Specific Benchmark Functions (ODE)
// =========================================================================
void run_mml_ode_benchmarks(BenchmarkSuite& suite);
void run_gsl_ode_benchmarks(BenchmarkSuite& suite);
void run_boost_ode_benchmarks(BenchmarkSuite& suite);

// =========================================================================
// Category-Specific Benchmark Functions (Interpolation)
// =========================================================================
void run_mml_interp_benchmarks(BenchmarkSuite& suite);
void run_gsl_interp_benchmarks(BenchmarkSuite& suite);

#endif // BENCH_INTERFACE_H
