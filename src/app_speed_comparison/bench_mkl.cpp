// Intel MKL Benchmark Implementation
#include <cmath>
#include <random>
#include <vector>

#include "bench_interface.h"
#include <mkl.h>

namespace {
	std::mt19937 gen(42);
	std::uniform_real_distribution<double> dist(-1.0, 1.0);

	std::vector<double> random_matrix(int rows, int cols) {
		std::vector<double> m(rows * cols);
		for (auto& v : m)
			v = dist(gen);
		return m;
	}

	std::vector<double> random_spd_matrix(int n) {
		// Create A, then compute A^T * A + n*I
		std::vector<double> A = random_matrix(n, n);
		std::vector<double> result(n * n, 0.0);

		// result = A^T * A
		cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, n, n, n, 1.0, A.data(), n, A.data(), n, 0.0, result.data(), n);

		// Add n to diagonal
		for (int i = 0; i < n; ++i) {
			result[i * n + i] += n;
		}
		return result;
	}

	std::vector<double> random_symmetric_matrix(int n) {
		std::vector<double> A = random_matrix(n, n);
		// Make symmetric: (A + A^T) / 2 + n*I
		for (int i = 0; i < n; ++i) {
			for (int j = i + 1; j < n; ++j) {
				double avg = (A[i * n + j] + A[j * n + i]) / 2.0;
				A[i * n + j] = avg;
				A[j * n + i] = avg;
			}
			A[i * n + i] += n;
		}
		return A;
	}

	std::vector<double> random_vector(int n) {
		std::vector<double> v(n);
		for (auto& x : v)
			x = dist(gen);
		return v;
	}
} // namespace

static void run_mkl_benchmarks(BenchmarkSuite& suite) {
	const int N = BenchmarkConfig::CHAIN_SIZE;
	const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
	const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
	const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
	const int INV_N = BenchmarkConfig::INVERSE_SIZE;
	const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
	const int EIGEN_N = BenchmarkConfig::EIGEN_SIZE;

	gen.seed(42);

	// =========================================================================
	//                        VECMAT BASIC CATEGORY
	// =========================================================================

	// Test: Matrix Addition (using vdAdd)
	{
		auto A = random_matrix(LARGE_N, LARGE_N);
		auto B = random_matrix(LARGE_N, LARGE_N);
		std::vector<double> C(LARGE_N * LARGE_N);

		double time = benchmark([&]() { vdAdd(LARGE_N * LARGE_N, A.data(), B.data(), C.data()); }, BenchmarkConfig::WARMUP_RUNS,
								BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "Add", time);
	}

	// Test: Dot Product (cblas_ddot)
	{
		const int VN = BenchmarkConfig::VEC_SIZE;
		auto a = random_vector(VN);
		auto b = random_vector(VN);
		double result;

		double time = benchmark([&]() { result = cblas_ddot(VN, a.data(), 1, b.data(), 1); }, BenchmarkConfig::WARMUP_RUNS,
								BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "DotProd", time);
	}

	// Test: Matrix Transpose (mkl_domatcopy)
	{
		auto A = random_matrix(LARGE_N, LARGE_N);
		std::vector<double> AT(LARGE_N * LARGE_N);

		double time = benchmark([&]() { mkl_domatcopy('R', 'T', LARGE_N, LARGE_N, 1.0, A.data(), LARGE_N, AT.data(), LARGE_N); },
								BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "Transpose", time);
	}

	// Test: Vector Norm (cblas_dnrm2)
	{
		const int VN = BenchmarkConfig::VEC_SIZE;
		auto v = random_vector(VN);
		double result;

		double time =
			benchmark([&]() { result = cblas_dnrm2(VN, v.data(), 1); }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "VecNorm", time);
	}

	// =========================================================================
	//                        VECMAT ADVANCED CATEGORY
	// =========================================================================

	// Test: Matrix Chain (A * B * C)
	{
		auto A = random_matrix(N, N);
		auto B = random_matrix(N, N);
		auto C = random_matrix(N, N);
		std::vector<double> temp(N * N);
		std::vector<double> result(N * N);

		double time = benchmark(
			[&]() {
				// temp = A * B
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, N, N, 1.0, A.data(), N, B.data(), N, 0.0, temp.data(), N);
				// result = temp * C
				cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, N, N, N, 1.0, temp.data(), N, C.data(), N, 0.0, result.data(), N);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "MatChain", time);
	}

	// Test: Matrix Exponential (Taylor series)
	{
		const int ME_N = BenchmarkConfig::MATEXP_SIZE;
		const int TERMS = BenchmarkConfig::MATEXP_TERMS;
		auto A_full = random_matrix(ME_N, ME_N);
		// Scale down
		cblas_dscal(ME_N * ME_N, 0.1, A_full.data(), 1);

		std::vector<double> expA(ME_N * ME_N);
		std::vector<double> term(ME_N * ME_N);
		std::vector<double> temp(ME_N * ME_N);

		double time = benchmark(
			[&]() {
				// Initialize expA and term to Identity
				std::fill(expA.begin(), expA.end(), 0.0);
				std::fill(term.begin(), term.end(), 0.0);
				for (int i = 0; i < ME_N; ++i) {
					expA[i * ME_N + i] = 1.0;
					term[i * ME_N + i] = 1.0;
				}

				for (int k = 1; k < TERMS; ++k) {
					// temp = term * A
					cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, ME_N, ME_N, ME_N, 1.0, term.data(), ME_N, A_full.data(), ME_N,
								0.0, temp.data(), ME_N);
					// term = temp / k
					cblas_dscal(ME_N * ME_N, 1.0 / k, temp.data(), 1);
					std::copy(temp.begin(), temp.end(), term.begin());
					// expA += term
					cblas_daxpy(ME_N * ME_N, 1.0, term.data(), 1, expA.data(), 1);
				}
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "MatExp", time);
	}

	// No NBody, KMeans or RayTri: MKL has no small-vector types, so they would time plain C++ loops

	// =========================================================================
	//                        LINEAR ALGEBRA CATEGORY
	// =========================================================================

	// Test: Linear Solve (Ax = b using LU)
	{
		auto A = random_matrix(SOLVE_N, SOLVE_N);
		auto b = random_vector(SOLVE_N);
		std::vector<double> A_work(SOLVE_N * SOLVE_N);
		std::vector<double> x(SOLVE_N);
		std::vector<lapack_int> ipiv(SOLVE_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				std::copy(b.begin(), b.end(), x.begin());
				LAPACKE_dgesv(LAPACK_ROW_MAJOR, SOLVE_N, 1, A_work.data(), SOLVE_N, ipiv.data(), x.data(), 1);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "LinSolve", time);
	}

	// Test: Gram Matrix (A^T * A)
	{
		auto A = random_matrix(GRAM_ROWS, GRAM_COLS);
		std::vector<double> gram(GRAM_COLS * GRAM_COLS);

		double time = benchmark(
			[&]() {
				cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, GRAM_COLS, GRAM_COLS, GRAM_ROWS, 1.0, A.data(), GRAM_COLS, A.data(),
							GRAM_COLS, 0.0, gram.data(), GRAM_COLS);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "Gram", time);
	}

	// Test: Matrix Inverse
	{
		auto A = random_matrix(INV_N, INV_N);
		std::vector<double> A_work(INV_N * INV_N);
		std::vector<lapack_int> ipiv(INV_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				LAPACKE_dgetrf(LAPACK_ROW_MAJOR, INV_N, INV_N, A_work.data(), INV_N, ipiv.data());
				LAPACKE_dgetri(LAPACK_ROW_MAJOR, INV_N, A_work.data(), INV_N, ipiv.data());
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "Inverse", time);
	}

	// Test: Cholesky Decomposition
	{
		auto A = random_spd_matrix(SOLVE_N);
		std::vector<double> L(SOLVE_N * SOLVE_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), L.begin());
				LAPACKE_dpotrf(LAPACK_ROW_MAJOR, 'U', SOLVE_N, L.data(), SOLVE_N);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "Cholesky", time);
	}

	// Test: QR Decomposition
	{
		auto A = random_matrix(SOLVE_N, SOLVE_N);
		std::vector<double> A_work(SOLVE_N * SOLVE_N);
		std::vector<double> tau(SOLVE_N);
		std::vector<double> R(SOLVE_N * SOLVE_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				LAPACKE_dgeqrf(LAPACK_ROW_MAJOR, SOLVE_N, SOLVE_N, A_work.data(), SOLVE_N, tau.data());
				for (int i = 0; i < SOLVE_N; ++i)
					std::copy(A_work.begin() + i * SOLVE_N + i, A_work.begin() + (i + 1) * SOLVE_N, R.begin() + i * SOLVE_N + i);
				LAPACKE_dorgqr(LAPACK_ROW_MAJOR, SOLVE_N, SOLVE_N, SOLVE_N, A_work.data(), SOLVE_N, tau.data());
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "QR", time);
	}

	// Test: SVD
	{
		auto A = random_matrix(SOLVE_N, SOLVE_N);
		std::vector<double> A_work(SOLVE_N * SOLVE_N);
		std::vector<double> U(SOLVE_N * SOLVE_N);
		std::vector<double> S(SOLVE_N);
		std::vector<double> Vt(SOLVE_N * SOLVE_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				LAPACKE_dgesdd(LAPACK_ROW_MAJOR, 'A', SOLVE_N, SOLVE_N, A_work.data(), SOLVE_N, S.data(), U.data(), SOLVE_N, Vt.data(),
							   SOLVE_N);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "SVD", time);
	}

	// Test: Least Squares
	{
		const int M = SOLVE_N;
		const int NN = SOLVE_N / 2;
		auto A = random_matrix(M, NN);
		auto b = random_vector(M);
		std::vector<double> A_work(M * NN);
		std::vector<double> b_work(M);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				std::copy(b.begin(), b.end(), b_work.begin());
				LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', M, NN, 1, A_work.data(), NN, b_work.data(), 1);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MKL", "LstSq", time);
	}

	// =========================================================================
	//                        EIGENVALUE CATEGORY
	// =========================================================================

	// Test: Symmetric Eigenvalues
	{
		auto A = random_symmetric_matrix(EIGEN_N);
		std::vector<double> A_work(EIGEN_N * EIGEN_N);
		std::vector<double> eigenvalues(EIGEN_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'V', 'U', EIGEN_N, A_work.data(), EIGEN_N, eigenvalues.data());
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::EIGEN, "MKL", "EigenSym", time);
	}

	// Test: General Eigenvalues
	{
		auto A = random_matrix(EIGEN_N, EIGEN_N);
		std::vector<double> A_work(EIGEN_N * EIGEN_N);
		std::vector<double> wr(EIGEN_N), wi(EIGEN_N);
		std::vector<double> vl(EIGEN_N * EIGEN_N), vr(EIGEN_N * EIGEN_N);

		double time = benchmark(
			[&]() {
				std::copy(A.begin(), A.end(), A_work.begin());
				LAPACKE_dgeev(LAPACK_ROW_MAJOR, 'N', 'V', EIGEN_N, A_work.data(), EIGEN_N, wr.data(), wi.data(), vl.data(), EIGEN_N,
							  vr.data(), EIGEN_N);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::EIGEN, "MKL", "EigenGen", time);
	}
}

static std::string mkl_backend() {
    char version[256] = {};
    mkl_get_version_string(version, static_cast<int>(sizeof(version)) - 1);
    return std::string(version) + ", " + std::to_string(mkl_get_max_threads()) + " thread(s)";
}

// Entry points for bench_main.cpp
std::string bench_library() { return "MKL"; }
std::string bench_backend() { return mkl_backend(); }
void bench_run(BenchmarkSuite& suite) {
    run_mkl_benchmarks(suite);
}
