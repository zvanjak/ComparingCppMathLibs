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
        for (auto& v : m) v = dist(gen);
        return m;
    }
    
    std::vector<double> random_spd_matrix(int n) {
        // Create A, then compute A^T * A + n*I
        std::vector<double> A = random_matrix(n, n);
        std::vector<double> result(n * n, 0.0);
        
        // result = A^T * A
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans,
                    n, n, n, 1.0, A.data(), n, A.data(), n, 0.0, result.data(), n);
        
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
        for (auto& x : v) x = dist(gen);
        return v;
    }
}

void run_mkl_benchmarks(BenchmarkSuite& suite) {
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
        
        double time = benchmark([&]() {
            vdAdd(LARGE_N * LARGE_N, A.data(), B.data(), C.data());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "Add", time);
    }
    
    // Test: Dot Product (cblas_ddot)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        auto a = random_vector(VN);
        auto b = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = cblas_ddot(VN, a.data(), 1, b.data(), 1);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "DotProd", time);
    }
    
    // Test: Matrix Transpose (mkl_domatcopy)
    {
        auto A = random_matrix(LARGE_N, LARGE_N);
        std::vector<double> AT(LARGE_N * LARGE_N);
        
        double time = benchmark([&]() {
            mkl_domatcopy('R', 'T', LARGE_N, LARGE_N, 1.0, A.data(), LARGE_N, AT.data(), LARGE_N);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_BASIC, "MKL", "Transpose", time);
    }
    
    // Test: Vector Norm (cblas_dnrm2)
    {
        const int VN = BenchmarkConfig::VEC_SIZE;
        auto v = random_vector(VN);
        double result;
        
        double time = benchmark([&]() {
            result = cblas_dnrm2(VN, v.data(), 1);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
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
        
        double time = benchmark([&]() {
            // temp = A * B
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                        N, N, N, 1.0, A.data(), N, B.data(), N, 0.0, temp.data(), N);
            // result = temp * C
            cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                        N, N, N, 1.0, temp.data(), N, C.data(), N, 0.0, result.data(), N);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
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
        
        double time = benchmark([&]() {
            // Initialize expA and term to Identity
            std::fill(expA.begin(), expA.end(), 0.0);
            std::fill(term.begin(), term.end(), 0.0);
            for (int i = 0; i < ME_N; ++i) {
                expA[i * ME_N + i] = 1.0;
                term[i * ME_N + i] = 1.0;
            }
            
            for (int k = 1; k < TERMS; ++k) {
                // temp = term * A
                cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                            ME_N, ME_N, ME_N, 1.0, term.data(), ME_N, 
                            A_full.data(), ME_N, 0.0, temp.data(), ME_N);
                // term = temp / k
                cblas_dscal(ME_N * ME_N, 1.0 / k, temp.data(), 1);
                std::copy(temp.begin(), temp.end(), term.begin());
                // expA += term
                cblas_daxpy(ME_N * ME_N, 1.0, term.data(), 1, expA.data(), 1);
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "MatExp", time);
    }
    
    // Test: N-Body Gravity Simulation
    {
        const int NB = BenchmarkConfig::NBODY_PARTICLES;
        const int STEPS = BenchmarkConfig::NBODY_TIMESTEPS;
        const double dt = BenchmarkConfig::NBODY_DT;
        const double G = BenchmarkConfig::NBODY_G;
        const double SOFT = BenchmarkConfig::NBODY_SOFTENING;
        
        // Store as array of 3-vectors (x,y,z for each particle)
        std::vector<double> pos(NB * 3), vel(NB * 3), acc(NB * 3), old_acc(NB * 3);
        std::vector<double> mass(NB);
        
        std::srand(42);
        auto rnd = []() { return (double)std::rand() / RAND_MAX; };
        
        for (int i = 0; i < NB; ++i) {
            double r = rnd() * 10.0;
            double theta = rnd() * 3.14159265358979;
            double phi = rnd() * 2.0 * 3.14159265358979;
            pos[i * 3 + 0] = r * std::sin(theta) * std::cos(phi);
            pos[i * 3 + 1] = r * std::sin(theta) * std::sin(phi);
            pos[i * 3 + 2] = r * std::cos(theta);
            vel[i * 3 + 0] = (rnd() - 0.5) * 0.1;
            vel[i * 3 + 1] = (rnd() - 0.5) * 0.1;
            vel[i * 3 + 2] = (rnd() - 0.5) * 0.1;
            mass[i] = 0.1 + rnd() * 0.9;
        }
        
        double time = benchmark([&]() {
            // Compute initial accelerations
            std::fill(acc.begin(), acc.end(), 0.0);
            for (int i = 0; i < NB; ++i) {
                for (int j = 0; j < NB; ++j) {
                    if (i == j) continue;
                    double rx = pos[j * 3 + 0] - pos[i * 3 + 0];
                    double ry = pos[j * 3 + 1] - pos[i * 3 + 1];
                    double rz = pos[j * 3 + 2] - pos[i * 3 + 2];
                    double dist_sq = rx * rx + ry * ry + rz * rz + SOFT * SOFT;
                    double dist_cubed = dist_sq * std::sqrt(dist_sq);
                    double factor = G * mass[j] / dist_cubed;
                    acc[i * 3 + 0] += rx * factor;
                    acc[i * 3 + 1] += ry * factor;
                    acc[i * 3 + 2] += rz * factor;
                }
            }
            
            // Velocity Verlet integration
            for (int step = 0; step < STEPS; ++step) {
                // pos += vel * dt + 0.5 * acc * dt^2
                for (int i = 0; i < NB * 3; ++i) {
                    pos[i] += vel[i] * dt + acc[i] * (0.5 * dt * dt);
                }
                
                std::copy(acc.begin(), acc.end(), old_acc.begin());
                std::fill(acc.begin(), acc.end(), 0.0);
                
                for (int i = 0; i < NB; ++i) {
                    for (int j = 0; j < NB; ++j) {
                        if (i == j) continue;
                        double rx = pos[j * 3 + 0] - pos[i * 3 + 0];
                        double ry = pos[j * 3 + 1] - pos[i * 3 + 1];
                        double rz = pos[j * 3 + 2] - pos[i * 3 + 2];
                        double dist_sq = rx * rx + ry * ry + rz * rz + SOFT * SOFT;
                        double dist_cubed = dist_sq * std::sqrt(dist_sq);
                        double factor = G * mass[j] / dist_cubed;
                        acc[i * 3 + 0] += rx * factor;
                        acc[i * 3 + 1] += ry * factor;
                        acc[i * 3 + 2] += rz * factor;
                    }
                }
                
                // vel += 0.5 * (old_acc + acc) * dt
                for (int i = 0; i < NB * 3; ++i) {
                    vel[i] += (old_acc[i] + acc[i]) * (0.5 * dt);
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "NBody", time);
    }
    
    // Test: K-Means Clustering
    {
        const int NP = BenchmarkConfig::KMEANS_POINTS;
        const int K = BenchmarkConfig::KMEANS_K;
        const int DIMS = 3;  // 3D points
        const int ITERS = BenchmarkConfig::KMEANS_ITERATIONS;
        
        // Data points (NP x DIMS)
        std::vector<double> points(NP * DIMS);
        for (auto& v : points) v = dist(gen);
        
        // Centroids (K x DIMS)
        std::vector<double> centroids(K * DIMS);
        for (int i = 0; i < K; ++i) {
            for (int d = 0; d < DIMS; ++d) {
                centroids[i * DIMS + d] = points[i * DIMS + d];
            }
        }
        
        std::vector<int> assignments(NP);
        std::vector<double> new_centroids(K * DIMS);
        std::vector<int> counts(K);
        
        double time = benchmark([&]() {
            // Reset centroids
            for (int i = 0; i < K; ++i) {
                for (int d = 0; d < DIMS; ++d) {
                    centroids[i * DIMS + d] = points[i * DIMS + d];
                }
            }
            
            for (int iter = 0; iter < ITERS; ++iter) {
                // Assignment step
                for (int p = 0; p < NP; ++p) {
                    double best_dist = 1e30;
                    int best_k = 0;
                    for (int k = 0; k < K; ++k) {
                        double dist_sq = 0.0;
                        for (int d = 0; d < DIMS; ++d) {
                            double diff = points[p * DIMS + d] - centroids[k * DIMS + d];
                            dist_sq += diff * diff;
                        }
                        if (dist_sq < best_dist) {
                            best_dist = dist_sq;
                            best_k = k;
                        }
                    }
                    assignments[p] = best_k;
                }
                
                // Update step
                std::fill(new_centroids.begin(), new_centroids.end(), 0.0);
                std::fill(counts.begin(), counts.end(), 0);
                
                for (int p = 0; p < NP; ++p) {
                    int k = assignments[p];
                    counts[k]++;
                    for (int d = 0; d < DIMS; ++d) {
                        new_centroids[k * DIMS + d] += points[p * DIMS + d];
                    }
                }
                
                for (int k = 0; k < K; ++k) {
                    if (counts[k] > 0) {
                        for (int d = 0; d < DIMS; ++d) {
                            centroids[k * DIMS + d] = new_centroids[k * DIMS + d] / counts[k];
                        }
                    }
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "KMeans", time);
    }
    
    // Test: Ray-Triangle Intersection
    {
        const int NRAYS = BenchmarkConfig::RAYTRI_RAYS;
        const int NTRIS = BenchmarkConfig::RAYTRI_TRIANGLES;
        
        // Generate random rays and triangles
        std::vector<double> ray_origins(NRAYS * 3);
        std::vector<double> ray_dirs(NRAYS * 3);
        std::vector<double> tri_v0(NTRIS * 3);
        std::vector<double> tri_v1(NTRIS * 3);
        std::vector<double> tri_v2(NTRIS * 3);
        
        for (int i = 0; i < NRAYS * 3; ++i) {
            ray_origins[i] = dist(gen);
            ray_dirs[i] = dist(gen);
        }
        // Normalize directions
        for (int i = 0; i < NRAYS; ++i) {
            double len = std::sqrt(ray_dirs[i*3]*ray_dirs[i*3] + 
                                   ray_dirs[i*3+1]*ray_dirs[i*3+1] + 
                                   ray_dirs[i*3+2]*ray_dirs[i*3+2]);
            ray_dirs[i*3] /= len;
            ray_dirs[i*3+1] /= len;
            ray_dirs[i*3+2] /= len;
        }
        
        for (int i = 0; i < NTRIS * 3; ++i) {
            tri_v0[i] = dist(gen);
            tri_v1[i] = dist(gen);
            tri_v2[i] = dist(gen);
        }
        
        int hit_count = 0;
        const double EPSILON = 1e-9;
        
        double time = benchmark([&]() {
            hit_count = 0;
            for (int r = 0; r < NRAYS; ++r) {
                double ox = ray_origins[r*3], oy = ray_origins[r*3+1], oz = ray_origins[r*3+2];
                double dx = ray_dirs[r*3], dy = ray_dirs[r*3+1], dz = ray_dirs[r*3+2];
                
                for (int t = 0; t < NTRIS; ++t) {
                    // Möller–Trumbore intersection
                    double v0x = tri_v0[t*3], v0y = tri_v0[t*3+1], v0z = tri_v0[t*3+2];
                    double e1x = tri_v1[t*3] - v0x, e1y = tri_v1[t*3+1] - v0y, e1z = tri_v1[t*3+2] - v0z;
                    double e2x = tri_v2[t*3] - v0x, e2y = tri_v2[t*3+1] - v0y, e2z = tri_v2[t*3+2] - v0z;
                    
                    // h = d × e2
                    double hx = dy * e2z - dz * e2y;
                    double hy = dz * e2x - dx * e2z;
                    double hz = dx * e2y - dy * e2x;
                    
                    double a = e1x * hx + e1y * hy + e1z * hz;
                    if (std::abs(a) < EPSILON) continue;
                    
                    double f = 1.0 / a;
                    double sx = ox - v0x, sy = oy - v0y, sz = oz - v0z;
                    double u = f * (sx * hx + sy * hy + sz * hz);
                    if (u < 0.0 || u > 1.0) continue;
                    
                    // q = s × e1
                    double qx = sy * e1z - sz * e1y;
                    double qy = sz * e1x - sx * e1z;
                    double qz = sx * e1y - sy * e1x;
                    
                    double v = f * (dx * qx + dy * qy + dz * qz);
                    if (v < 0.0 || u + v > 1.0) continue;
                    
                    double tt = f * (e2x * qx + e2y * qy + e2z * qz);
                    if (tt > EPSILON) {
                        hit_count++;
                    }
                }
            }
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::VECMAT_ADV, "MKL", "RayTri", time);
    }
    
    // =========================================================================
    //                        LINEAR ALGEBRA CATEGORY
    // =========================================================================
    
    // Test: Linear Solve (Ax = b using LU)
    {
        auto A = random_spd_matrix(SOLVE_N);
        auto b = random_vector(SOLVE_N);
        std::vector<double> A_work(SOLVE_N * SOLVE_N);
        std::vector<double> x(SOLVE_N);
        std::vector<lapack_int> ipiv(SOLVE_N);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            std::copy(b.begin(), b.end(), x.begin());
            LAPACKE_dgesv(LAPACK_ROW_MAJOR, SOLVE_N, 1, A_work.data(), SOLVE_N, 
                          ipiv.data(), x.data(), 1);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MKL", "LinSolve", time);
    }
    
    // Test: Gram Matrix (A^T * A)
    {
        auto A = random_matrix(GRAM_ROWS, GRAM_COLS);
        std::vector<double> gram(GRAM_COLS * GRAM_COLS);
        
        double time = benchmark([&]() {
            cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans,
                        GRAM_COLS, GRAM_COLS, GRAM_ROWS,
                        1.0, A.data(), GRAM_COLS, A.data(), GRAM_COLS,
                        0.0, gram.data(), GRAM_COLS);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MKL", "Gram", time);
    }
    
    // Test: Matrix Inverse
    {
        auto A = random_spd_matrix(INV_N);
        std::vector<double> A_work(INV_N * INV_N);
        std::vector<lapack_int> ipiv(INV_N);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            LAPACKE_dgetrf(LAPACK_ROW_MAJOR, INV_N, INV_N, A_work.data(), INV_N, ipiv.data());
            LAPACKE_dgetri(LAPACK_ROW_MAJOR, INV_N, A_work.data(), INV_N, ipiv.data());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MKL", "Inverse", time);
    }
    
    // Test: Cholesky Decomposition
    {
        auto A = random_spd_matrix(SOLVE_N);
        std::vector<double> L(SOLVE_N * SOLVE_N);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), L.begin());
            LAPACKE_dpotrf(LAPACK_ROW_MAJOR, 'U', SOLVE_N, L.data(), SOLVE_N);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MKL", "Cholesky", time);
    }
    
    // Test: QR Decomposition
    {
        auto A = random_matrix(SOLVE_N, SOLVE_N);
        std::vector<double> A_work(SOLVE_N * SOLVE_N);
        std::vector<double> tau(SOLVE_N);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            LAPACKE_dgeqrf(LAPACK_ROW_MAJOR, SOLVE_N, SOLVE_N, A_work.data(), SOLVE_N, tau.data());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::SOLVERS, "MKL", "QR", time);
    }
    
    // Test: SVD
    {
        auto A = random_matrix(SOLVE_N, SOLVE_N);
        std::vector<double> A_work(SOLVE_N * SOLVE_N);
        std::vector<double> U(SOLVE_N * SOLVE_N);
        std::vector<double> S(SOLVE_N);
        std::vector<double> Vt(SOLVE_N * SOLVE_N);
        std::vector<double> superb(SOLVE_N - 1);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            LAPACKE_dgesvd(LAPACK_ROW_MAJOR, 'A', 'A', SOLVE_N, SOLVE_N,
                           A_work.data(), SOLVE_N, S.data(),
                           U.data(), SOLVE_N, Vt.data(), SOLVE_N, superb.data());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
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
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            std::copy(b.begin(), b.end(), b_work.begin());
            LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', M, NN, 1,
                          A_work.data(), NN, b_work.data(), 1);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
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
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'V', 'U', EIGEN_N, 
                          A_work.data(), EIGEN_N, eigenvalues.data());
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "MKL", "EigenSym", time);
    }
    
    // Test: General Eigenvalues
    {
        auto A = random_matrix(EIGEN_N, EIGEN_N);
        std::vector<double> A_work(EIGEN_N * EIGEN_N);
        std::vector<double> wr(EIGEN_N), wi(EIGEN_N);
        std::vector<double> vl(EIGEN_N * EIGEN_N), vr(EIGEN_N * EIGEN_N);
        
        double time = benchmark([&]() {
            std::copy(A.begin(), A.end(), A_work.begin());
            LAPACKE_dgeev(LAPACK_ROW_MAJOR, 'N', 'V', EIGEN_N,
                          A_work.data(), EIGEN_N, wr.data(), wi.data(),
                          vl.data(), EIGEN_N, vr.data(), EIGEN_N);
        }, BenchmarkConfig::WARMUP_RUNS, BenchmarkConfig::TIMED_RUNS);
        
        suite.add_result(BenchCategory::EIGEN, "MKL", "EigenGen", time);
    }
}
