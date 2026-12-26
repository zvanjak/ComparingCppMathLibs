// MML Benchmark Implementation
#include <cmath>
#include <random>

#include "bench_interface.h"
#include "numeric_problems.h"
#include "mml/core/Integration.h"
#include "mml/core/Derivation.h"
#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Vector/VectorTypes2D.h>
#include <mml/base/Vector/VectorTypes3D.h>
#include <mml/base/Vector/VectorTypes4D.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Function.h>
#include <mml/base/ODESystem.h>
#include <mml/base/InterpolatedFunction.h>
#include <mml/core/LinAlgEqSolvers.h>
#include <mml/algorithms/MatrixAlg/MatrixInversion.h>
#include <mml/algorithms/EigenSystemSolvers.h>
#include <mml/algorithms/RootFinding.h>
#include <mml/algorithms/ODESolvers.h>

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
		Matrix<double> AT = A.transpose();
		Matrix<double> result = AT * A;
		// Add diagonal dominance
		for (int i = 0; i < n; ++i)
			result(i, i) += n;
		return result;
	}

	Matrix<double> random_symmetric_matrix(int n) {
		Matrix<double> A = random_matrix(n, n);
		Matrix<double> result(n, n);
		for (int i = 0; i < n; ++i)
			for (int j = 0; j < n; ++j)
				result(i, j) = (A(i, j) + A(j, i)) / 2.0;
		// Add diagonal dominance for numerical stability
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
} // namespace

static void run_mml_benchmarks(BenchmarkSuite& suite) {
	const int N = BenchmarkConfig::CHAIN_SIZE;
	const int SOLVE_N = BenchmarkConfig::SOLVE_SIZE;
	const int GRAM_ROWS = BenchmarkConfig::GRAM_ROWS;
	const int GRAM_COLS = BenchmarkConfig::GRAM_COLS;
	const int INV_N = BenchmarkConfig::INVERSE_SIZE;
	const int LARGE_N = BenchmarkConfig::LARGE_SIZE;
	const int EIGEN_N = BenchmarkConfig::EIGEN_SIZE;

	// Reset RNG for reproducibility
	gen.seed(42);

	// =========================================================================
	//                        VECMAT BASIC CATEGORY
	// =========================================================================

	// Test: Matrix Addition
	{
		Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
		Matrix<double> B = random_matrix(LARGE_N, LARGE_N);
		Matrix<double> C;

		double time = benchmark([&]() { C = A + B; }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "Add", time);
	}

	// Test: Dot Product (large vectors)
	{
		const int VN = BenchmarkConfig::VEC_SIZE;
		Vector<double> a = random_vector(VN);
		Vector<double> b = random_vector(VN);
		double result;

		double time = benchmark([&]() { result = Utils::ScalarProduct(a, b); }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "DotProd", time);
	}

	// Test: Matrix Transpose
	{
		Matrix<double> A = random_matrix(LARGE_N, LARGE_N);
		Matrix<double> AT;

		double time = benchmark([&]() { AT = A.transpose(); }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "Transpose", time);
	}

	// Test: Vector Norm (L2)
	{
		const int VN = BenchmarkConfig::VEC_SIZE;
		Vector<double> v = random_vector(VN);
		double result;

		double time = benchmark([&]() { result = v.NormL2(); }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_BASIC, "MML", "VecNorm", time);
	}

	// =========================================================================
	//                        VECMAT ADVANCED CATEGORY
	// =========================================================================

	// Test: Matrix Chain Multiplication (A * B * C)
	{
		Matrix<double> A = random_matrix(N, N);
		Matrix<double> B = random_matrix(N, N);
		Matrix<double> C = random_matrix(N, N);
		Matrix<double> result;

		double time = benchmark([&]() { result = A * B * C; }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MML", "MatChain", time);
	}

	// Test: Matrix Exponential (Taylor series)
	{
		const int ME_N = BenchmarkConfig::MATEXP_SIZE;
		const int TERMS = BenchmarkConfig::MATEXP_TERMS;
		Matrix<double> A = random_matrix(ME_N, ME_N);
		for (int i = 0; i < ME_N; ++i)
			for (int j = 0; j < ME_N; ++j)
				A(i, j) *= 0.1;
		Matrix<double> expA;

		double time = benchmark(
			[&]() {
				Matrix<double> I = Matrix<double>::Identity(ME_N);
				Matrix<double> term = I;
				expA = I;
				for (int k = 1; k < TERMS; ++k) {
					term = term * A;
					for (int i = 0; i < ME_N; ++i)
						for (int j = 0; j < ME_N; ++j)
							term(i, j) /= k;
					expA = expA + term;
				}
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MML", "MatExp", time);
	}

	// Test: N-Body Gravity Simulation
	{
		const int NB = BenchmarkConfig::NBODY_PARTICLES;
		const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
		const double dt = BenchmarkConfig::NBODY_DT;
		const double G = BenchmarkConfig::NBODY_G;
		const double SOFT = BenchmarkConfig::NBODY_SOFTENING;

		// Initialize particles
		std::vector<Vec3Cart> pos(NB), vel(NB), acc(NB);
		std::vector<double> mass(NB);

		std::srand(42);
		auto rnd = []() { return (double)std::rand() / RAND_MAX; };

		for (int i = 0; i < NB; ++i) {
			double r = rnd() * 10.0;
			double theta = rnd() * 3.14159265358979;
			double phi = rnd() * 2.0 * 3.14159265358979;
			pos[i] = Vec3Cart{r * std::sin(theta) * std::cos(phi), r * std::sin(theta) * std::sin(phi), r * std::cos(theta)};
			vel[i] = Vec3Cart{(rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1, (rnd() - 0.5) * 0.1};
			mass[i] = 0.1 + rnd() * 0.9;
		}

		double time = benchmark(
			[&]() {
				// Compute initial accelerations
				for (int i = 0; i < NB; ++i) {
					acc[i] = Vec3Cart{0.0, 0.0, 0.0};
					for (int j = 0; j < NB; ++j) {
						if (i == j)
							continue;
						Vec3Cart r_ij = pos[j] - pos[i];
						double dist_sq = r_ij * r_ij + SOFT * SOFT;
						double dist_cubed = dist_sq * std::sqrt(dist_sq);
						acc[i] = acc[i] + r_ij * (G * mass[j] / dist_cubed);
					}
				}

				// Velocity Verlet integration
				for (int step = 0; step < STEPS; ++step) {
					for (int i = 0; i < NB; ++i) {
						pos[i] = pos[i] + vel[i] * dt + acc[i] * (0.5 * dt * dt);
					}

					std::vector<Vec3Cart> old_acc = acc;
					for (int i = 0; i < NB; ++i) {
						acc[i] = Vec3Cart{0.0, 0.0, 0.0};
						for (int j = 0; j < NB; ++j) {
							if (i == j)
								continue;
							Vec3Cart r_ij = pos[j] - pos[i];
							double dist_sq = r_ij * r_ij + SOFT * SOFT;
							double dist_cubed = dist_sq * std::sqrt(dist_sq);
							acc[i] = acc[i] + r_ij * (G * mass[j] / dist_cubed);
						}
					}

					for (int i = 0; i < NB; ++i) {
						vel[i] = vel[i] + (old_acc[i] + acc[i]) * (0.5 * dt);
					}
				}
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MML", "NBody", time);
	}

	// Test: K-Means Clustering
	{
		const int N = BenchmarkConfig::KMEANS_POINTS;
		const int K = BenchmarkConfig::KMEANS_K;
		const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;

		std::srand(456);
		auto rnd = []() { return (double)std::rand() / RAND_MAX; };

		// Generate points in K natural clusters
		std::vector<Vec3Cart> points(N);
		std::vector<Vec3Cart> true_centers(K);
		for (int i = 0; i < K; ++i)
			true_centers[i] = Vec3Cart{rnd() * 100.0, rnd() * 100.0, rnd() * 100.0};
		for (int i = 0; i < N; ++i) {
			int c = i % K;
			points[i] = Vec3Cart{true_centers[c].X() + (rnd() - 0.5) * 10.0, true_centers[c].Y() + (rnd() - 0.5) * 10.0,
								 true_centers[c].Z() + (rnd() - 0.5) * 10.0};
		}

		std::vector<Vec3Cart> centroids(K);
		std::vector<int> assignments(N);

		double time = benchmark(
			[&]() {
				// Initialize centroids
				for (int i = 0; i < K; ++i)
					centroids[i] = points[std::rand() % N];

				for (int iter = 0; iter < ITERS; ++iter) {
					// Assignment step
					for (int i = 0; i < N; ++i) {
						double min_dist = 1e30;
						for (int j = 0; j < K; ++j) {
							Vec3Cart diff = points[i] - centroids[j];
							double d = diff * diff;
							if (d < min_dist) {
								min_dist = d;
								assignments[i] = j;
							}
						}
					}
					// Update step
					std::vector<Vec3Cart> sums(K, Vec3Cart{0, 0, 0});
					std::vector<int> counts(K, 0);
					for (int i = 0; i < N; ++i) {
						sums[assignments[i]] = sums[assignments[i]] + points[i];
						counts[assignments[i]]++;
					}
					for (int j = 0; j < K; ++j)
						if (counts[j] > 0)
							centroids[j] = sums[j] / (double)counts[j];
				}
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MML", "KMeans", time);
	}

	// Test: Ray-Triangle Intersection (Möller-Trumbore)
	{
		const int NT = BenchmarkConfig::RAYTRI_TRIANGLES;
		const int NR = BenchmarkConfig::RAYTRI_RAYS;
		const double EPS = 1e-9;

		std::srand(789);
		auto rnd = []() { return (double)std::rand() / RAND_MAX; };

		struct Triangle {
			Vec3Cart v0, v1, v2;
		};
		struct Ray {
			Vec3Cart origin, dir;
		};

		std::vector<Triangle> tris(NT);
		for (int i = 0; i < NT; ++i) {
			Vec3Cart c{rnd() * 100 - 50, rnd() * 100 - 50, rnd() * 100 - 50};
			double s = 1.0 + rnd() * 5.0;
			tris[i].v0 = c + Vec3Cart{rnd() * s, rnd() * s, rnd() * s};
			tris[i].v1 = c + Vec3Cart{rnd() * s, rnd() * s, rnd() * s};
			tris[i].v2 = c + Vec3Cart{rnd() * s, rnd() * s, rnd() * s};
		}

		std::vector<Ray> rays(NR);
		for (int i = 0; i < NR; ++i) {
			rays[i].origin = Vec3Cart{rnd() * 200 - 100, rnd() * 200 - 100, rnd() * 200 - 100};
			Vec3Cart d{rnd() - 0.5, rnd() - 0.5, rnd() - 0.5};
			rays[i].dir = d.GetAsUnitVector();
		}

		long long hits = 0;
		double time = benchmark(
			[&]() {
				hits = 0;
				for (int r = 0; r < NR; ++r) {
					const Vec3Cart& ro = rays[r].origin;
					const Vec3Cart& rd = rays[r].dir;
					for (int t = 0; t < NT; ++t) {
						Vec3Cart e1 = tris[t].v1 - tris[t].v0;
						Vec3Cart e2 = tris[t].v2 - tris[t].v0;
						Vec3Cart h = VectorProduct(rd, e2);
						double a = e1 * h;
						if (std::abs(a) < EPS)
							continue;
						double f = 1.0 / a;
						Vec3Cart s = ro - tris[t].v0;
						double u = f * (s * h);
						if (u < 0.0 || u > 1.0)
							continue;
						Vec3Cart q = VectorProduct(s, e1);
						double v = f * (rd * q);
						if (v < 0.0 || u + v > 1.0)
							continue;
						double th = f * (e2 * q);
						if (th > EPS)
							hits++;
					}
				}
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::VECMAT_ADV, "MML", "RayTri", time);
	}

	// =========================================================================
	//                           SOLVERS CATEGORY
	// =========================================================================

	// Test: Linear System Solve (Ax = b using LU)
	{
		Matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);
		Vector<double> b = random_vector(SOLVE_N);
		Vector<double> x(SOLVE_N);

		double time = benchmark(
			[&]() {
				LUSolver<double> solver(A);
				x = solver.Solve(b);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "LinSolve", time);
	}

	// Test: Gram Matrix (A^T * A)
	{
		Matrix<double> A = random_matrix(GRAM_ROWS, GRAM_COLS);
		Matrix<double> gram;

		double time = benchmark(
			[&]() {
				Matrix<double> AT = A.transpose();
				gram = AT * A;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "Gram", time);
	}

	// Test: Matrix Inverse
	{
		Matrix<double> A = random_matrix(INV_N, INV_N);
		Matrix<double> inv;

		double time = benchmark([&]() { inv = MatrixAlg::Inverse(A); }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "Inverse", time);
	}

	// Test: Cholesky Decomposition
	{
		Matrix<double> A = random_spd_matrix(SOLVE_N);

		double time = benchmark(
			[&]() {
				CholeskySolver<double> solver(A);
				(void)solver;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "Cholesky", time);
	}

	// Test: QR Decomposition
	{
		Matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);

		double time = benchmark(
			[&]() {
				QRSolver<double> solver(A);
				Matrix<double> Q = solver.GetQ();
				Matrix<double> R = solver.GetR();
				(void)Q;
				(void)R;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "QR", time);
	}

	// Test: SVD
	{
		Matrix<double> A = random_matrix(SOLVE_N, SOLVE_N);

		double time = benchmark(
			[&]() {
				SVDecompositionSolver solver(A);
				(void)solver;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "SVD", time);
	}

	// Test: Least Squares (via QR)
	{
		const int M = SOLVE_N;
		const int NN = SOLVE_N / 2;
		Matrix<double> A = random_matrix(M, NN);
		Vector<double> b = random_vector(M);
		Vector<double> x;

		double time = benchmark(
			[&]() {
				QRSolver<double> solver(A);
				x = solver.LeastSquaresSolve(b);
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::SOLVERS, "MML", "LstSq", time);
	}

	// =========================================================================
	//                         EIGENSOLVERS CATEGORY
	// =========================================================================

	// Test: General Eigenvalue Problem (non-symmetric)
	{
		Matrix<double> A = random_matrix(EIGEN_N, EIGEN_N);
		// Scale for numerical stability
		for (int i = 0; i < EIGEN_N; ++i)
			for (int j = 0; j < EIGEN_N; ++j)
				A(i, j) *= 0.5;

		double time = benchmark(
			[&]() {
				auto result = EigenSolver::Solve(A, 1e-10, 500);
				(void)result;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::EIGEN, "MML", "EigenGen", time);
	}

	// Test: Symmetric Eigenvalue Problem (QR algorithm)
	{
		Matrix<double> A = random_symmetric_matrix(EIGEN_N);

		double time = benchmark(
			[&]() {
				auto result = SymmMatEigenSolverQR::Solve(A, 1e-10);
				(void)result;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::EIGEN, "MML", "EigenSym", time);
	}

	// =========================================================================
	//                         ROOT FINDING CATEGORY
	// =========================================================================

	// Test: Polynomial root - x^3 - x - 2 = 0  (root ≈ 1.5214)
	{
		RealFunctionFromStdFunc poly([](double x) { return x * x * x - x - 2.0; });
		const double TOL = BenchmarkConfig::ROOT_TOL;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
					auto result = RootFinding::FindRootBrent(poly, 1.0, 2.0, TOL);
					sum += result;
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ROOTFINDING, "MML", "PolyRoot", time, Problems::ROOT_POLY, Problems::ROOT_CHECK);
	}

	// Test: Transcendental root - cos(x) - x = 0  (root ≈ 0.7391)
	{
		RealFunctionFromStdFunc trans([](double x) { return std::cos(x) - x; });
		const double TOL = BenchmarkConfig::ROOT_TOL;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
					auto result = RootFinding::FindRootBrent(trans, 0.0, 1.0, TOL);
					sum += result;
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ROOTFINDING, "MML", "TransRoot", time, Problems::ROOT_TRANS, Problems::ROOT_CHECK);
	}

	// Test: Exponential root - exp(x) - 3x = 0  (root ≈ 0.6191 and 1.5121)
	{
		RealFunctionFromStdFunc expfn([](double x) { return std::exp(x) - 3.0 * x; });
		const double TOL = BenchmarkConfig::ROOT_TOL;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
					auto result = RootFinding::FindRootBrent(expfn, 0.0, 1.0, TOL);
					sum += result;
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ROOTFINDING, "MML", "ExpRoot", time, Problems::ROOT_EXP, Problems::ROOT_CHECK);
	}

	// Test: Multiple root - (x-1)^2 * (x-2) = 0  (roots at 1 and 2)
	{
		RealFunctionFromStdFunc multroot([](double x) { return (x - 1.0) * (x - 1.0) * (x - 2.0); });
		const double TOL = BenchmarkConfig::ROOT_TOL;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
					// Find root near x=2 (simple root, easier for Brent)
					auto result = RootFinding::FindRootBrent(multroot, 1.6, 2.5, TOL);
					sum += result;
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ROOTFINDING, "MML", "MultRoot", time, Problems::ROOT_MULT, Problems::ROOT_CHECK);
	}

	// Test: Newton-Raphson comparison - sin(x) = 0  (root at π)
	{
		RealFunctionFromStdFunc sinfn([](double x) { return std::sin(x); });
		RealFunctionFromStdFunc cosfn([](double x) { return std::cos(x); });
		const double TOL = BenchmarkConfig::ROOT_TOL;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ROOT_ITERATIONS; ++i) {
					auto result = RootFinding::FindRootNewton(sinfn, cosfn, 2.5, 3.5, TOL);
					sum += result;
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ROOTFINDING, "MML", "NewtonRoot", time, Problems::ROOT_PI, Problems::ROOT_CHECK);
	}

	std::cout << "  MML: Done" << std::endl;
}

// ===================================================================================
// MML ODE BENCHMARKS (separate function due to static function requirements)
// ===================================================================================

// ODE system functions for MML (static free functions, not lambdas)
namespace MmlOdeSystems {

	// Constants for ODE systems
	constexpr double GAMMA_OSC = 0.15;
	constexpr double MU_VDP = 1.0;
	constexpr double SIGMA_LORENZ = 10.0;
	constexpr double RHO_LORENZ = 28.0;
	constexpr double BETA_LORENZ = 8.0 / 3.0;
	constexpr double BETA_SIR = 0.3;
	constexpr double GAMMA_SIR = 0.1;
	constexpr double G_OVER_L = 9.81;

	// 1. Harmonic Oscillator: x'' + γx' + x = 0
	void harmonic_osc(Real t, const Vector<Real>& y, Vector<Real>& dydt) {
		(void)t;
		dydt[0] = y[1];
		dydt[1] = -y[0] - GAMMA_OSC * y[1];
	}

	// 2. Van der Pol: x'' - μ(1-x²)x' + x = 0
	void van_der_pol(Real t, const Vector<Real>& y, Vector<Real>& dydt) {
		(void)t;
		dydt[0] = y[1];
		dydt[1] = MU_VDP * (1.0 - y[0] * y[0]) * y[1] - y[0];
	}

	// 3. Lorenz System
	void lorenz(Real t, const Vector<Real>& y, Vector<Real>& dydt) {
		(void)t;
		dydt[0] = SIGMA_LORENZ * (y[1] - y[0]);
		dydt[1] = y[0] * (RHO_LORENZ - y[2]) - y[1];
		dydt[2] = y[0] * y[1] - BETA_LORENZ * y[2];
	}

	// 4. SIR Model
	void sir_model(Real t, const Vector<Real>& y, Vector<Real>& dydt) {
		(void)t;
		double S = y[0], I = y[1];
		dydt[0] = -BETA_SIR * S * I;
		dydt[1] = BETA_SIR * S * I - GAMMA_SIR * I;
		dydt[2] = GAMMA_SIR * I;
	}

	// 5. Nonlinear Pendulum
	void pendulum(Real t, const Vector<Real>& y, Vector<Real>& dydt) {
		(void)t;
		dydt[0] = y[1];
		dydt[1] = -G_OVER_L * std::sin(y[0]);
	}

} // namespace MmlOdeSystems

static void run_mml_ode_benchmarks(BenchmarkSuite& suite) {
	std::cout << "Running MML ODE benchmarks..." << std::endl;

	using namespace MmlOdeSystems;
	RungeKutta4_StepCalculator rk4;

	// 1. Harmonic Oscillator
	{
		ODESystem system(2, harmonic_osc);

		Vector<Real> y0(2);
		y0[0] = 1.0;
		y0[1] = 0.0;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ODE_ITERATIONS; ++i) {
					ODESystemFixedStepSolver solver(system, rk4);
					auto sol = solver.integrate(y0, BenchmarkConfig::ODE_T0, BenchmarkConfig::ODE_T1, BenchmarkConfig::ODE_STEPS);
					sum += sol.getXValue(BenchmarkConfig::ODE_STEPS, 0);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ODE, "MML", "HarmonicOsc", time, Problems::ODE_HARMONICOSC, Problems::ODE_CHECK);
	}

	// 2. Van der Pol Oscillator
	{
		ODESystem system(2, van_der_pol);

		Vector<Real> y0(2);
		y0[0] = 2.0;
		y0[1] = 0.0;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ODE_ITERATIONS; ++i) {
					ODESystemFixedStepSolver solver(system, rk4);
					auto sol = solver.integrate(y0, BenchmarkConfig::ODE_T0, BenchmarkConfig::ODE_T1, BenchmarkConfig::ODE_STEPS);
					sum += sol.getXValue(BenchmarkConfig::ODE_STEPS, 0);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ODE, "MML", "VanDerPol", time, Problems::ODE_VANDERPOL, Problems::ODE_CHECK);
	}

	// 3. Lorenz System
	{
		ODESystem system(3, lorenz);

		Vector<Real> y0(3);
		y0[0] = 1.0;
		y0[1] = 1.0;
		y0[2] = 1.0;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ODE_ITERATIONS; ++i) {
					ODESystemFixedStepSolver solver(system, rk4);
					auto sol = solver.integrate(y0, BenchmarkConfig::ODE_T0, BenchmarkConfig::ODE_T1, BenchmarkConfig::ODE_STEPS);
					sum += sol.getXValue(BenchmarkConfig::ODE_STEPS, 0);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ODE, "MML", "Lorenz", time, Problems::ODE_LORENZ, Problems::ODE_CHECK);
	}

	// 4. SIR Epidemic Model
	{
		ODESystem system(3, sir_model);

		Vector<Real> y0(3);
		y0[0] = 0.99;
		y0[1] = 0.01;
		y0[2] = 0.0;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ODE_ITERATIONS; ++i) {
					ODESystemFixedStepSolver solver(system, rk4);
					auto sol = solver.integrate(y0, BenchmarkConfig::ODE_T0, BenchmarkConfig::ODE_T1, BenchmarkConfig::ODE_STEPS);
					sum += sol.getXValue(BenchmarkConfig::ODE_STEPS, 0);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ODE, "MML", "SIR", time, Problems::ODE_SIR, Problems::ODE_CHECK);
	}

	// 5. Nonlinear Pendulum
	{
		ODESystem system(2, pendulum);

		Vector<Real> y0(2);
		y0[0] = 3.0;
		y0[1] = 0.0;

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				for (int i = 0; i < BenchmarkConfig::ODE_ITERATIONS; ++i) {
					ODESystemFixedStepSolver solver(system, rk4);
					auto sol = solver.integrate(y0, BenchmarkConfig::ODE_T0, BenchmarkConfig::ODE_T1, BenchmarkConfig::ODE_STEPS);
					sum += sol.getXValue(BenchmarkConfig::ODE_STEPS, 0);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_checked_result(BenchCategory::ODE, "MML", "Pendulum", time, Problems::ODE_PENDULUM, Problems::ODE_CHECK);
	}

	std::cout << "  MML ODE: Done" << std::endl;
}

// ===================================================================================
// MML INTERPOLATION BENCHMARKS
// ===================================================================================

static void run_mml_interp_benchmarks(BenchmarkSuite& suite) {
	std::cout << "Running MML Interpolation benchmarks..." << std::endl;

	const int N = BenchmarkConfig::INTERP_DATA_POINTS;
	const int QUERIES = BenchmarkConfig::INTERP_QUERY_POINTS;
	const double XMIN = BenchmarkConfig::INTERP_XMIN;
	const double XMAX = BenchmarkConfig::INTERP_XMAX;

	// Generate data points: y = sin(x)
	Vector<Real> x_data(N), y_data(N);
	for (int i = 0; i < N; ++i) {
		x_data[i] = XMIN + (XMAX - XMIN) * i / (N - 1);
		y_data[i] = std::sin(x_data[i]);
	}

	// Generate query points
	std::vector<double> query_pts(QUERIES);
	for (int i = 0; i < QUERIES; ++i) {
		query_pts[i] = XMIN + (XMAX - XMIN) * i / (QUERIES - 1);
	}

	// 1. Linear Interpolation
	{
		double time = benchmark(
			[&]() {
				double sum = 0.0;
				LinearInterpRealFunc interp(x_data, y_data, true);
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(query_pts[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "Linear", time);
	}

	// 2. Polynomial Interpolation (Lagrange/Neville) - use smaller dataset to avoid Runge
	{
		const int POLY_N = 15; // Smaller for polynomial
		Vector<Real> x_poly(POLY_N), y_poly(POLY_N);
		for (int i = 0; i < POLY_N; ++i) {
			x_poly[i] = XMIN + (XMAX - XMIN) * i / (POLY_N - 1);
			y_poly[i] = std::sin(x_poly[i]);
		}

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				PolynomInterpRealFunc interp(x_poly, y_poly, POLY_N);
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(query_pts[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "Polynomial", time);
	}

	// 3. Cubic Spline
	{
		double time = benchmark(
			[&]() {
				double sum = 0.0;
				SplineInterpRealFunc interp(x_data, y_data);
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(query_pts[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "CubicSpline", time);
	}

	// 4. Barycentric Rational (Floater-Hormann)
	{
		double time = benchmark(
			[&]() {
				double sum = 0.0;
				BarycentricRationalInterp interp(x_data, y_data, 3); // degree 3
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(query_pts[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "Barycentric", time);
	}

	// Akima spline
	{
		double time = benchmark(
			[&]() {
				double sum = 0.0;
				AkimaInterpRealFunc interp(x_data, y_data);
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(query_pts[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "Akima", time);
	}

	// 5. Runge Function Test: f(x) = 1/(1+25x^2) - notorious for oscillation
	{
		Vector<Real> x_runge(N), y_runge(N);
		for (int i = 0; i < N; ++i) {
			double t = -1.0 + 2.0 * i / (N - 1); // Range [-1, 1]
			x_runge[i] = t;
			y_runge[i] = 1.0 / (1.0 + 25.0 * t * t);
		}

		std::vector<double> runge_queries(QUERIES);
		for (int i = 0; i < QUERIES; ++i) {
			runge_queries[i] = -1.0 + 2.0 * i / (QUERIES - 1);
		}

		double time = benchmark(
			[&]() {
				double sum = 0.0;
				SplineInterpRealFunc interp(x_runge, y_runge);
				for (int i = 0; i < QUERIES; ++i) {
					sum += interp(runge_queries[i]);
				}
				return sum;
			},
			BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);

		suite.add_result(BenchCategory::INTERPOLATION, "MML", "Runge", time);
	}

	std::cout << "  MML Interpolation: Done" << std::endl;
}

// ===================================================================================
// MML INTEGRATION AND DERIVATION BENCHMARKS
// ===================================================================================

static void run_mml_calculus_benchmarks(BenchmarkSuite& suite) {
    std::cout << "Running MML Integration and Derivation benchmarks..." << std::endl;
    
    // Adaptive Gauss-Kronrod; the open Romberg rule made for endpoint singularities
    for (const auto& p : Problems::smooth_integrals) {
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += Integration::IntegrateGKAdaptive(p.f, p.a, p.b, BenchmarkConfig::INTEG_TOL, BenchmarkConfig::INTEG_TOL);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "MML", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    {
        const auto& p = Problems::singular_integral;
        double time = benchmark([&]() {
            double sum = 0.0;
            for (int i = 0; i < BenchmarkConfig::INTEG_ITERATIONS; ++i)
                sum += IntegrateLowerSingular(RealFunctionFromStdFunc(p.f), p.a, p.b, BenchmarkConfig::INTEG_TOL);
            return sum;
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::INTEGRATION, "MML", p.name, time,
                                 BenchmarkConfig::INTEG_ITERATIONS * p.exact, 1e-7);
    }
    
    // Fourth-order central differences with the default step
    {
        RealFunctionFromStdFunc f(Problems::sine);
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                return Derivation::NDer4(f, x);
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "MML", "FirstDeriv", time, Problems::first_exact(), Problems::FIRST_TOL);
    }
    {
        RealFunctionFromStdFunc f(Problems::sine);
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                return Derivation::NSecDer4(f, x);
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "MML", "SecondDeriv", time, Problems::second_exact(), Problems::SECOND_TOL);
    }
    {
        ScalarFunctionFromStdFunc<2> f([](const VectorN<Real, 2>& v) { return std::exp(-(v[0] * v[0] + v[1] * v[1])); });
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                return Derivation::NDer4Partial<2>(f, 0, VectorN<Real, 2>{Problems::partial_point(x), 1.0});
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "MML", "PartialDeriv", time, Problems::partial_exact(), Problems::FIRST_TOL);
    }
    {
        ScalarFunctionFromStdFunc<3> f([](const VectorN<Real, 3>& v) { return v[0] * v[0] + v[1] * v[1] + v[2] * v[2]; });
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                auto g = Derivation::NDer4PartialByAll<3>(f, VectorN<Real, 3>{x, Problems::GRAD_Y, Problems::GRAD_Z});
                return g[0] + g[1] + g[2];
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "MML", "Gradient", time, Problems::gradient_exact(), Problems::FIRST_TOL);
    }
    {
        VectorFunctionFromStdFunc<2> f([](const VectorN<Real, 2>& v) {
            return VectorN<Real, 2>{v[0] * v[0] + v[1], v[0] + v[1] * v[1]};
        });
        double time = benchmark([&]() {
            return Problems::sum_over_points([&](double x) {
                auto J = Derivation::CalcJacobian<2>(f, VectorN<Real, 2>{x, Problems::JAC_Y});
                return J(0, 0) + J(0, 1) + J(1, 0) + J(1, 1);
            });
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        suite.add_checked_result(BenchCategory::DERIVATION, "MML", "Jacobian", time, Problems::jacobian_exact(), Problems::FIRST_TOL);
    }
    
    std::cout << "  MML Integration and Derivation: Done" << std::endl;
}

// Entry points for bench_main.cpp
std::string bench_library() { return "MML"; }
std::string bench_backend() { return "own C++ code"; }
void bench_run(BenchmarkSuite& suite) {
    run_mml_benchmarks(suite);
    run_mml_calculus_benchmarks(suite);
    run_mml_ode_benchmarks(suite);
    run_mml_interp_benchmarks(suite);
}
