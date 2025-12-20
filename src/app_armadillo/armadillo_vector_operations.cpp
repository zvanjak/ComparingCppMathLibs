// Armadillo Vector Operations Demo
// Demonstrates vector capabilities of Armadillo - MATLAB-like C++ linear algebra

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>
#include <armadillo>

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Armadillo_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;

    // Basic vectors
    arma::vec zeros_v = arma::zeros(5);
    arma::vec ones_v = arma::ones(5);
    arma::vec filled_v(5, arma::fill::value(3.14));
    arma::vec init_v = {1.0, 2.0, 3.0, 4.0, 5.0};
    
    std::cout << "Armadillo vectors (arma::vec):" << std::endl;
    std::cout << "  zeros(5):          " << zeros_v.t();
    std::cout << "  ones(5):           " << ones_v.t();
    std::cout << "  fill::value(3.14): " << filled_v.t();
    std::cout << "  initializer list:  " << init_v.t();
    
    // 3D vectors with different types
    arma::vec3 v3_a = {1.0, 0.0, 0.0};
    arma::vec3 v3_b = {0.0, 1.0, 0.0};
    arma::vec3 v3_c = {1.0, 2.0, 3.0};
    
    std::cout << "\n3D vectors (arma::vec3):" << std::endl;
    std::cout << "  v3_a = " << v3_a.t();
    std::cout << "  v3_b = " << v3_b.t();
    std::cout << "  v3_c = " << v3_c.t();
    
    // Fixed-size vectors
    arma::vec4 v4 = {1.0, 2.0, 3.0, 4.0};
    arma::vec::fixed<6> v6 = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    
    std::cout << "\nFixed-size vectors:" << std::endl;
    std::cout << "  vec4:       " << v4.t();
    std::cout << "  vec::fixed<6>: " << v6.t();
    
    // Random and range vectors
    arma::vec rand_v = arma::randu(5);
    arma::vec randn_v = arma::randn(5);
    arma::vec linspace_v = arma::linspace(0, 1, 5);
    
    std::cout << "\nSpecial vectors:" << std::endl;
    std::cout << "  randu(5):         " << rand_v.t();
    std::cout << "  randn(5):         " << randn_v.t();
    std::cout << "  linspace(0,1,5):  " << linspace_v.t();
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Armadillo_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    arma::vec3 a = {1.0, 2.0, 3.0};
    arma::vec3 b = {4.0, 5.0, 6.0};
    double k = 2.5;
    
    std::cout << "a = " << a.t();
    std::cout << "b = " << b.t();
    std::cout << "k = " << k << std::endl;
    
    std::cout << "\na + b = " << (a + b).t();
    std::cout << "a - b = " << (a - b).t();
    std::cout << "-a    = " << (-a).t();
    std::cout << "a * k = " << (a * k).t();
    std::cout << "a / k = " << (a / k).t();
    
    // Element-wise operations
    std::cout << "\na % b (element-wise mul): " << (a % b).t();
    std::cout << "a / b (element-wise div): " << (a / b).t();
    std::cout << "arma::square(a):          " << arma::square(a).t();
    std::cout << "arma::sqrt(a):            " << arma::sqrt(a).t();
}

// =========================================================================
// 3. DOT PRODUCT
// =========================================================================
void Demo_Armadillo_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product ---\n" << std::endl;
    
    arma::vec3 p = {1.0, 2.0, 3.0};
    arma::vec3 q = {4.0, -5.0, 6.0};
    
    double dot1 = arma::dot(p, q);
    double dot2 = arma::as_scalar(p.t() * q);
    
    std::cout << "p = " << p.t();
    std::cout << "q = " << q.t();
    std::cout << "\narma::dot(p, q) = " << dot1 << std::endl;
    std::cout << "p.t() * q       = " << dot2 << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT
// =========================================================================
void Demo_Armadillo_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product ---\n" << std::endl;
    
    arma::vec3 i = {1, 0, 0};
    arma::vec3 j = {0, 1, 0};
    arma::vec3 k = {0, 0, 1};
    
    arma::vec3 i_cross_j = arma::cross(i, j);
    arma::vec3 j_cross_k = arma::cross(j, k);
    arma::vec3 k_cross_i = arma::cross(k, i);
    
    std::cout << "i = " << i.t();
    std::cout << "j = " << j.t();
    std::cout << "k = " << k.t();
    std::cout << "\narma::cross(i, j) = " << i_cross_j.t() << "  (should be k)" << std::endl;
    std::cout << "arma::cross(j, k) = " << j_cross_k.t() << "  (should be i)" << std::endl;
    std::cout << "arma::cross(k, i) = " << k_cross_i.t() << "  (should be j)" << std::endl;
    
    arma::vec3 r = {1.0, 2.0, 3.0};
    arma::vec3 s = {4.0, 5.0, 6.0};
    arma::vec3 r_cross_s = arma::cross(r, s);
    
    std::cout << "\nr = " << r.t();
    std::cout << "s = " << s.t();
    std::cout << "arma::cross(r, s) = " << r_cross_s.t();
    std::cout << "Expected: [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS
// =========================================================================
void Demo_Armadillo_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    arma::vec3 w = {3.0, 4.0, 0.0};
    
    std::cout << "w = " << w.t();
    std::cout << "\narma::norm(w, 2): " << arma::norm(w, 2) << "  (expected: 5)" << std::endl;
    std::cout << "arma::norm(w, 1): " << arma::norm(w, 1) << "  (expected: 7)" << std::endl;
    std::cout << "arma::norm(w, \"inf\"): " << arma::norm(w, "inf") << "  (expected: 4)" << std::endl;
    
    arma::vec dyn_v = {1.0, -2.0, 3.0, -4.0};
    std::cout << "\nVector: " << dyn_v.t();
    std::cout << "||v||_2 = " << arma::norm(dyn_v, 2) << std::endl;
    std::cout << "||v||_1 = " << arma::norm(dyn_v, 1) << std::endl;
    std::cout << "||v||_∞ = " << arma::norm(dyn_v, "inf") << std::endl;
    std::cout << "||v||_3 = " << arma::norm(dyn_v, 3) << std::endl;
}

// =========================================================================
// 6. NORMALIZATION
// =========================================================================
void Demo_Armadillo_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    arma::vec3 to_normalize = {3.0, 4.0, 0.0};
    arma::vec3 normalized = arma::normalise(to_normalize);
    
    std::cout << "Original:   " << to_normalize.t() << "  (norm = " << arma::norm(to_normalize) << ")" << std::endl;
    std::cout << "Normalized: " << normalized.t() << "  (norm = " << arma::norm(normalized) << ")" << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_Armadillo_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    arma::vec3 vec1 = {1.0, 0.0, 0.0};
    arma::vec3 vec2 = {1.0, 1.0, 0.0};
    arma::vec3 vec3 = {0.0, 1.0, 0.0};
    
    double angle_12 = std::acos(arma::dot(vec1, vec2) / (arma::norm(vec1) * arma::norm(vec2)));
    double angle_13 = std::acos(arma::dot(vec1, vec3) / (arma::norm(vec1) * arma::norm(vec3)));
    
    std::cout << "vec1 = " << vec1.t();
    std::cout << "vec2 = " << vec2.t();
    std::cout << "vec3 = " << vec3.t();
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / arma::datum::pi) << "°" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / arma::datum::pi) << "°" << std::endl;
    
    // Projection
    arma::vec3 proj_base = {1.0, 0.0, 0.0};
    arma::vec3 proj_vec = {3.0, 4.0, 0.0};
    arma::vec3 projection = arma::dot(proj_vec, proj_base) / arma::dot(proj_base, proj_base) * proj_base;
    
    std::cout << "\nProjection of " << proj_vec.t() << "onto " << proj_base.t();
    std::cout << "proj = " << projection.t();
    
    // Distance
    arma::vec3 point1 = {1.0, 2.0, 3.0};
    arma::vec3 point2 = {4.0, 6.0, 3.0};
    double distance = arma::norm(point2 - point1);
    
    std::cout << "\nDistance from " << point1.t() << "to " << point2.t();
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_Armadillo_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    const double TOL = 1e-10;
    
    arma::vec3 orth1 = {1.0, 0.0, 0.0};
    arma::vec3 orth2 = {0.0, 1.0, 0.0};
    bool is_perp = std::abs(arma::dot(orth1, orth2)) < TOL;
    
    std::cout << "orth1 = " << orth1.t();
    std::cout << "orth2 = " << orth2.t();
    std::cout << "orth1 ⊥ orth2? " << (is_perp ? "YES" : "NO") << std::endl;
    
    arma::vec3 par1 = {1.0, 2.0, 3.0};
    arma::vec3 par2 = {2.0, 4.0, 6.0};
    bool is_par = arma::norm(arma::cross(par1, par2)) < TOL;
    
    std::cout << "\npar1 = " << par1.t();
    std::cout << "par2 = " << par2.t();
    std::cout << "par1 || par2? " << (is_par ? "YES" : "NO") << std::endl;
}

// =========================================================================
// 9. UTILITY OPERATIONS
// =========================================================================
void Demo_Armadillo_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Operations ---\n" << std::endl;
    
    arma::vec3 null_vec = arma::zeros(3);
    arma::vec3 non_null = {1.0, 0.0, 0.0};
    
    std::cout << "Null vector check:" << std::endl;
    std::cout << "  " << null_vec.t() << " is zero? " << (arma::all(null_vec == 0) ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null.t() << " is zero? " << (arma::all(non_null == 0) ? "YES" : "NO") << std::endl;
    
    // Element access
    arma::vec3 access_demo = {10.0, 20.0, 30.0};
    std::cout << "\nElement access for " << access_demo.t();
    std::cout << "  v(0) = " << access_demo(0) << std::endl;
    std::cout << "  v(1) = " << access_demo(1) << std::endl;
    std::cout << "  v(2) = " << access_demo(2) << std::endl;
    
    // Statistics
    arma::vec stats_vec = {3.0, 1.0, 4.0, 1.0, 5.0};
    std::cout << "\nStatistics for " << stats_vec.t();
    std::cout << "  min = " << arma::min(stats_vec) << std::endl;
    std::cout << "  max = " << arma::max(stats_vec) << std::endl;
    std::cout << "  mean = " << arma::mean(stats_vec) << std::endl;
    std::cout << "  stddev = " << arma::stddev(stats_vec) << std::endl;
    std::cout << "  sum = " << arma::sum(stats_vec) << std::endl;
    std::cout << "  prod = " << arma::prod(stats_vec) << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION
// =========================================================================
void Demo_Armadillo_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation ---\n" << std::endl;
    
    arma::vec3 start = {0.0, 0.0, 0.0};
    arma::vec3 end = {10.0, 20.0, 30.0};
    
    std::cout << "Start: " << start.t();
    std::cout << "End:   " << end.t();
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        arma::vec3 lerp = start + t * (end - start);
        std::cout << "  t = " << t << ": " << lerp.t();
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY SIMULATION
// =========================================================================
void Test_Armadillo_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;
    const int TIMESTEPS = 200;
    const double dt = 0.001;
    const double G = 1.0;
    const double SOFTENING = 0.01;
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    arma::mat positions(3, N);
    arma::mat velocities(3, N);
    arma::mat accelerations(3, N, arma::fill::zeros);
    arma::vec masses(N);
    
    arma::arma_rng::set_seed(42);
    
    for (int i = 0; i < N; ++i) {
        double r = arma::randu() * 10.0;
        double theta = arma::randu() * arma::datum::pi;
        double phi = arma::randu() * 2.0 * arma::datum::pi;
        
        positions(0, i) = r * std::sin(theta) * std::cos(phi);
        positions(1, i) = r * std::sin(theta) * std::sin(phi);
        positions(2, i) = r * std::cos(theta);
        
        velocities(0, i) = (arma::randu() - 0.5) * 0.1;
        velocities(1, i) = (arma::randu() - 0.5) * 0.1;
        velocities(2, i) = (arma::randu() - 0.5) * 0.1;
        
        masses(i) = 0.1 + arma::randu() * 0.9;
    }
    
    auto compute_energy = [&]() {
        double kinetic = 0.0, potential = 0.0;
        for (int i = 0; i < N; ++i) {
            double v_sq = arma::dot(velocities.col(i), velocities.col(i));
            kinetic += 0.5 * masses(i) * v_sq;
            for (int j = i + 1; j < N; ++j) {
                arma::vec3 r_ij = positions.col(j) - positions.col(i);
                double r_sq = arma::dot(r_ij, r_ij) + SOFTENING * SOFTENING;
                potential -= G * masses(i) * masses(j) / std::sqrt(r_sq);
            }
        }
        return kinetic + potential;
    };
    
    double initial_energy = compute_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Initial acceleration
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            arma::vec3 r_ij = positions.col(j) - positions.col(i);
            double r_sq = arma::dot(r_ij, r_ij) + SOFTENING * SOFTENING;
            double factor = G * masses(j) / (r_sq * std::sqrt(r_sq));
            accelerations.col(i) += factor * r_ij;
        }
    }
    
    for (int step = 0; step < TIMESTEPS; ++step) {
        positions += dt * velocities + 0.5 * dt * dt * accelerations;
        arma::mat old_acc = accelerations;
        accelerations.zeros();
        
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                arma::vec3 r_ij = positions.col(j) - positions.col(i);
                double r_sq = arma::dot(r_ij, r_ij) + SOFTENING * SOFTENING;
                double factor = G * masses(j) / (r_sq * std::sqrt(r_sq));
                accelerations.col(i) += factor * r_ij;
            }
        }
        
        velocities += 0.5 * dt * (old_acc + accelerations);
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double final_energy = compute_energy();
    double energy_drift = std::abs((final_energy - initial_energy) / initial_energy) * 100.0;
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Energy drift: " << energy_drift << "%" << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: GRAM-SCHMIDT
// =========================================================================
void Test_Armadillo_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const int DIM = 100;
    const int NUM_VECTORS = 100;
    const int ITERATIONS = 50;
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    
    arma::arma_rng::set_seed(123);
    arma::mat original = arma::randn(DIM, NUM_VECTORS);
    
    arma::mat orthonormal;
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal.reset();
        orthonormal.set_size(DIM, 0);
        
        for (int i = 0; i < NUM_VECTORS; ++i) {
            arma::vec v = original.col(i);
            
            for (arma::uword j = 0; j < orthonormal.n_cols; ++j) {
                v -= arma::dot(v, orthonormal.col(j)) * orthonormal.col(j);
            }
            
            double norm = arma::norm(v);
            if (norm > 1e-10) {
                v /= norm;
                orthonormal = arma::join_rows(orthonormal, v);
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double max_error = 0.0;
    for (arma::uword i = 0; i < orthonormal.n_cols; ++i) {
        for (arma::uword j = i + 1; j < orthonormal.n_cols; ++j) {
            max_error = std::max(max_error, std::abs(arma::dot(orthonormal.col(i), orthonormal.col(j))));
        }
    }
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Max orthogonality error: " << max_error << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS
// =========================================================================
void Test_Armadillo_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;
    const int K = 20;
    const int MAX_ITERATIONS = 100;
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    arma::arma_rng::set_seed(456);
    
    arma::mat true_centers = arma::randu(3, K) * 100.0;
    arma::mat points(3, NUM_POINTS);
    
    for (int i = 0; i < NUM_POINTS; ++i) {
        int cluster = i % K;
        points.col(i) = true_centers.col(cluster) + (arma::randu(3) - 0.5) * 10.0;
    }
    
    arma::uvec rand_idx = arma::randperm(NUM_POINTS, K);
    arma::mat centroids = points.cols(rand_idx);
    
    arma::uvec assignments(NUM_POINTS);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    int iterations = 0;
    double prev_total_dist = std::numeric_limits<double>::max();
    
    for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
        iterations++;
        double total_dist = 0.0;
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            double min_dist = std::numeric_limits<double>::max();
            arma::uword best = 0;
            for (int j = 0; j < K; ++j) {
                double dist_sq = arma::dot(points.col(i) - centroids.col(j), points.col(i) - centroids.col(j));
                if (dist_sq < min_dist) {
                    min_dist = dist_sq;
                    best = j;
                }
            }
            assignments(i) = best;
            total_dist += std::sqrt(min_dist);
        }
        
        if (std::abs(total_dist - prev_total_dist) < 1e-6) break;
        prev_total_dist = total_dist;
        
        arma::mat new_centroids(3, K, arma::fill::zeros);
        arma::uvec counts(K, arma::fill::zeros);
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            new_centroids.col(assignments(i)) += points.col(i);
            counts(assignments(i))++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts(j) > 0) {
                centroids.col(j) = new_centroids.col(j) / static_cast<double>(counts(j));
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Converged in " << iterations << " iterations" << std::endl;
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
}

// =========================================================================
// ADVANCED TEST 4: RAY-TRIANGLE INTERSECTION
// =========================================================================
void Test_Armadillo_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const double EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    
    arma::arma_rng::set_seed(789);
    
    struct Triangle { arma::vec3 v0, v1, v2; };
    std::vector<Triangle> triangles(NUM_TRIANGLES);
    
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        arma::vec3 center = arma::randu(3) * 100.0 - 50.0;
        double size = 1.0 + arma::randu() * 5.0;
        triangles[i].v0 = center + arma::randu(3) * size;
        triangles[i].v1 = center + arma::randu(3) * size;
        triangles[i].v2 = center + arma::randu(3) * size;
    }
    
    struct Ray { arma::vec3 origin, direction; };
    std::vector<Ray> rays(NUM_RAYS);
    
    for (int i = 0; i < NUM_RAYS; ++i) {
        rays[i].origin = arma::randu(3) * 200.0 - 100.0;
        rays[i].direction = arma::normalise(arma::randu(3) - 0.5);
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    double total_t = 0.0;
    
    for (int r = 0; r < NUM_RAYS; ++r) {
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            arma::vec3 edge1 = triangles[t].v1 - triangles[t].v0;
            arma::vec3 edge2 = triangles[t].v2 - triangles[t].v0;
            
            arma::vec3 h = arma::cross(rays[r].direction, edge2);
            double a = arma::dot(edge1, h);
            if (std::abs(a) < EPSILON) continue;
            
            double f = 1.0 / a;
            arma::vec3 s = rays[r].origin - triangles[t].v0;
            double u = f * arma::dot(s, h);
            if (u < 0.0 || u > 1.0) continue;
            
            arma::vec3 q = arma::cross(s, edge1);
            double v = f * arma::dot(rays[r].direction, q);
            if (v < 0.0 || u + v > 1.0) continue;
            
            double t_hit = f * arma::dot(edge2, q);
            if (t_hit > EPSILON) {
                hit_count++;
                total_t += t_hit;
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Total intersections: " << hit_count << std::endl;
}

// =========================================================================
// ADVANCED TEST 5: MONTE CARLO
// =========================================================================
void Test_Armadillo_MonteCarloIntegration()
{
    std::cout << "\n--- Advanced Test 5: Monte Carlo Integration ---\n" << std::endl;
    
    const long long NUM_SAMPLES = 50000000;
    
    std::cout << "Running Monte Carlo with " << NUM_SAMPLES << " samples..." << std::endl;
    
    arma::arma_rng::set_seed(101112);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // 2D
    long long inside_circle = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        arma::vec2 point = arma::randu(2);
        if (arma::norm(point) <= 1.0) inside_circle++;
    }
    double pi_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // 3D
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        arma::vec3 point = arma::randu(3) * 2.0 - 1.0;
        if (arma::norm(point) <= 1.0) inside_sphere++;
    }
    double sphere_vol = 8.0 * inside_sphere / NUM_SAMPLES;
    double pi_3d = sphere_vol * 3.0 / 4.0;
    
    // 4D
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        arma::vec4 point = arma::randu(4) * 2.0 - 1.0;
        if (arma::norm(point) <= 1.0) inside_4sphere++;
    }
    double hyper_vol = 16.0 * inside_4sphere / NUM_SAMPLES;
    double pi_4d = std::sqrt(2.0 * hyper_vol);
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << std::setprecision(10);
    std::cout << "π from 2D: " << pi_2d << std::endl;
    std::cout << "π from 3D: " << pi_3d << std::endl;
    std::cout << "π from 4D: " << pi_4d << std::endl;
    std::cout << "Actual π:  " << arma::datum::pi << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void armadillo_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       Armadillo Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    Demo_Armadillo_Vector_Creation();
    Demo_Armadillo_Vector_Arithmetic();
    Demo_Armadillo_Vector_DotProduct();
    Demo_Armadillo_Vector_CrossProduct();
    Demo_Armadillo_Vector_Norms();
    Demo_Armadillo_Vector_Normalization();
    Demo_Armadillo_Vector_Geometry();
    Demo_Armadillo_Vector_OrthogonalParallel();
    Demo_Armadillo_Vector_Utilities();
    Demo_Armadillo_Vector_Interpolation();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "Armadillo Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  arma::vec       - Dynamic column vector (double)" << std::endl;
    std::cout << "  arma::vec3      - Fixed 3-element vector" << std::endl;
    std::cout << "  arma::vec4      - Fixed 4-element vector" << std::endl;
    std::cout << "  arma::vec::fixed<N> - Fixed N-element vector" << std::endl;
    std::cout << "  arma::fvec      - Float vector" << std::endl;
    std::cout << "  arma::cx_vec    - Complex vector" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_Armadillo_NBody_Simulation();
    Test_Armadillo_GramSchmidt();
    Test_Armadillo_KMeansClustering();
    Test_Armadillo_RayTriangleIntersection();
    Test_Armadillo_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
