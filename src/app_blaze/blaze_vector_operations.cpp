// Blaze Vector Operations Demo
// Demonstrates vector capabilities of Blaze - High-performance math with expression templates

#define _USE_MATH_DEFINES
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>

#include <blaze/Math.h>

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Blaze_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;

    // Dynamic vectors
    blaze::DynamicVector<double> zeros_v(5, 0.0);
    blaze::DynamicVector<double> ones_v(5, 1.0);
    blaze::DynamicVector<double> filled_v(5, 3.14);
    blaze::DynamicVector<double> init_v{1.0, 2.0, 3.0, 4.0, 5.0};
    
    std::cout << "Blaze dynamic vectors (blaze::DynamicVector<double>):" << std::endl;
    std::cout << "  zeros:  " << blaze::trans(zeros_v) << std::endl;
    std::cout << "  ones:   " << blaze::trans(ones_v) << std::endl;
    std::cout << "  filled: " << blaze::trans(filled_v) << std::endl;
    std::cout << "  init:   " << blaze::trans(init_v) << std::endl;
    
    // Static 3D vectors
    blaze::StaticVector<double, 3UL> v3_a{1.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> v3_b{0.0, 1.0, 0.0};
    blaze::StaticVector<double, 3UL> v3_c{1.0, 2.0, 3.0};
    
    std::cout << "\n3D static vectors (blaze::StaticVector<double, 3>):" << std::endl;
    std::cout << "  v3_a = " << blaze::trans(v3_a) << std::endl;
    std::cout << "  v3_b = " << blaze::trans(v3_b) << std::endl;
    std::cout << "  v3_c = " << blaze::trans(v3_c) << std::endl;
    
    // Hybrid vector (stack-based up to threshold, then heap)
    blaze::HybridVector<double, 4UL> hybrid{1.0, 2.0, 3.0, 4.0};
    
    std::cout << "\nHybrid vector (blaze::HybridVector<double, 4>):" << std::endl;
    std::cout << "  hybrid = " << blaze::trans(hybrid) << std::endl;
    
    // Compressed vector (sparse)
    blaze::CompressedVector<double> sparse(10);
    sparse[2] = 5.0;
    sparse[7] = 3.0;
    
    std::cout << "\nCompressed (sparse) vector:" << std::endl;
    std::cout << "  sparse = " << blaze::trans(sparse) << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Blaze_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> a{1.0, 2.0, 3.0};
    blaze::StaticVector<double, 3UL> b{4.0, 5.0, 6.0};
    double k = 2.5;
    
    std::cout << "a = " << blaze::trans(a) << std::endl;
    std::cout << "b = " << blaze::trans(b) << std::endl;
    std::cout << "k = " << k << std::endl;
    
    blaze::StaticVector<double, 3UL> sum = a + b;
    blaze::StaticVector<double, 3UL> diff = a - b;
    blaze::StaticVector<double, 3UL> neg = -a;
    blaze::StaticVector<double, 3UL> scaled = a * k;
    blaze::StaticVector<double, 3UL> divided = a / k;
    
    std::cout << "\na + b = " << blaze::trans(sum) << std::endl;
    std::cout << "a - b = " << blaze::trans(diff) << std::endl;
    std::cout << "-a    = " << blaze::trans(neg) << std::endl;
    std::cout << "a * k = " << blaze::trans(scaled) << std::endl;
    std::cout << "a / k = " << blaze::trans(divided) << std::endl;
    
    // Element-wise operations
    blaze::StaticVector<double, 3UL> elem_mul = a * b;
    blaze::StaticVector<double, 3UL> elem_div = a / b;
    
    std::cout << "\na * b (element-wise): " << blaze::trans(elem_mul) << std::endl;
    std::cout << "a / b (element-wise): " << blaze::trans(elem_div) << std::endl;
}

// =========================================================================
// 3. DOT PRODUCT
// =========================================================================
void Demo_Blaze_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> p{1.0, 2.0, 3.0};
    blaze::StaticVector<double, 3UL> q{4.0, -5.0, 6.0};
    
    double dot1 = blaze::inner(p, q);
    double dot2 = blaze::trans(p) * q;
    
    std::cout << "p = " << blaze::trans(p) << std::endl;
    std::cout << "q = " << blaze::trans(q) << std::endl;
    std::cout << "\nblaze::inner(p, q) = " << dot1 << std::endl;
    std::cout << "trans(p) * q       = " << dot2 << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT
// =========================================================================
void Demo_Blaze_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> i{1, 0, 0};
    blaze::StaticVector<double, 3UL> j{0, 1, 0};
    blaze::StaticVector<double, 3UL> k{0, 0, 1};
    
    blaze::StaticVector<double, 3UL> i_cross_j = blaze::cross(i, j);
    blaze::StaticVector<double, 3UL> j_cross_k = blaze::cross(j, k);
    blaze::StaticVector<double, 3UL> k_cross_i = blaze::cross(k, i);
    
    std::cout << "i = " << blaze::trans(i) << std::endl;
    std::cout << "j = " << blaze::trans(j) << std::endl;
    std::cout << "k = " << blaze::trans(k) << std::endl;
    std::cout << "\nblaze::cross(i, j) = " << blaze::trans(i_cross_j) << "  (should be k)" << std::endl;
    std::cout << "blaze::cross(j, k) = " << blaze::trans(j_cross_k) << "  (should be i)" << std::endl;
    std::cout << "blaze::cross(k, i) = " << blaze::trans(k_cross_i) << "  (should be j)" << std::endl;
    
    blaze::StaticVector<double, 3UL> r{1.0, 2.0, 3.0};
    blaze::StaticVector<double, 3UL> s{4.0, 5.0, 6.0};
    blaze::StaticVector<double, 3UL> r_cross_s = blaze::cross(r, s);
    
    std::cout << "\nr = " << blaze::trans(r) << std::endl;
    std::cout << "s = " << blaze::trans(s) << std::endl;
    std::cout << "blaze::cross(r, s) = " << blaze::trans(r_cross_s) << std::endl;
    std::cout << "Expected: [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS
// =========================================================================
void Demo_Blaze_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> w{3.0, 4.0, 0.0};
    
    std::cout << "w = " << blaze::trans(w) << std::endl;
    std::cout << "\nblaze::length(w) (L2): " << blaze::length(w) << "  (expected: 5)" << std::endl;
    std::cout << "blaze::l1Norm(w):      " << blaze::l1Norm(w) << "  (expected: 7)" << std::endl;
    std::cout << "blaze::linfNorm(w):    " << blaze::linfNorm(w) << "  (expected: 4)" << std::endl;
    
    blaze::DynamicVector<double> dyn_v{1.0, -2.0, 3.0, -4.0};
    std::cout << "\nVector: " << blaze::trans(dyn_v) << std::endl;
    std::cout << "blaze::length(v) (L2) = " << blaze::length(dyn_v) << std::endl;
    std::cout << "blaze::l1Norm(v)      = " << blaze::l1Norm(dyn_v) << std::endl;
    std::cout << "blaze::linfNorm(v)    = " << blaze::linfNorm(dyn_v) << std::endl;
    std::cout << "blaze::sqrLength(v)   = " << blaze::sqrLength(dyn_v) << std::endl;
}

// =========================================================================
// 6. NORMALIZATION
// =========================================================================
void Demo_Blaze_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> to_normalize{3.0, 4.0, 0.0};
    blaze::StaticVector<double, 3UL> normalized = blaze::normalize(to_normalize);
    
    std::cout << "Original:   " << blaze::trans(to_normalize) << "  (length = " << blaze::length(to_normalize) << ")" << std::endl;
    std::cout << "Normalized: " << blaze::trans(normalized) << "  (length = " << blaze::length(normalized) << ")" << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_Blaze_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> vec1{1.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> vec2{1.0, 1.0, 0.0};
    blaze::StaticVector<double, 3UL> vec3{0.0, 1.0, 0.0};
    
    double angle_12 = std::acos(blaze::inner(vec1, vec2) / (blaze::length(vec1) * blaze::length(vec2)));
    double angle_13 = std::acos(blaze::inner(vec1, vec3) / (blaze::length(vec1) * blaze::length(vec3)));
    
    std::cout << "vec1 = " << blaze::trans(vec1) << std::endl;
    std::cout << "vec2 = " << blaze::trans(vec2) << std::endl;
    std::cout << "vec3 = " << blaze::trans(vec3) << std::endl;
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / M_PI) << "°" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / M_PI) << "°" << std::endl;
    
    // Projection
    blaze::StaticVector<double, 3UL> proj_base{1.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> proj_vec{3.0, 4.0, 0.0};
    double proj_scalar = blaze::inner(proj_vec, proj_base) / blaze::inner(proj_base, proj_base);
    blaze::StaticVector<double, 3UL> projection = proj_scalar * proj_base;
    
    std::cout << "\nProjection of " << blaze::trans(proj_vec) << "onto " << blaze::trans(proj_base);
    std::cout << "proj = " << blaze::trans(projection) << std::endl;
    
    // Distance
    blaze::StaticVector<double, 3UL> point1{1.0, 2.0, 3.0};
    blaze::StaticVector<double, 3UL> point2{4.0, 6.0, 3.0};
    double distance = blaze::length(point2 - point1);
    
    std::cout << "\nDistance from " << blaze::trans(point1) << "to " << blaze::trans(point2);
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_Blaze_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    const double TOL = 1e-10;
    
    blaze::StaticVector<double, 3UL> orth1{1.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> orth2{0.0, 1.0, 0.0};
    bool is_perp = std::abs(blaze::inner(orth1, orth2)) < TOL;
    
    std::cout << "orth1 = " << blaze::trans(orth1) << std::endl;
    std::cout << "orth2 = " << blaze::trans(orth2) << std::endl;
    std::cout << "orth1 ⊥ orth2? " << (is_perp ? "YES" : "NO") << std::endl;
    
    blaze::StaticVector<double, 3UL> par1{1.0, 2.0, 3.0};
    blaze::StaticVector<double, 3UL> par2{2.0, 4.0, 6.0};
    bool is_par = blaze::length(blaze::cross(par1, par2)) < TOL;
    
    std::cout << "\npar1 = " << blaze::trans(par1) << std::endl;
    std::cout << "par2 = " << blaze::trans(par2) << std::endl;
    std::cout << "par1 || par2? " << (is_par ? "YES" : "NO") << std::endl;
}

// =========================================================================
// 9. UTILITY OPERATIONS
// =========================================================================
void Demo_Blaze_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Operations ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> null_vec{0.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> non_null{1.0, 0.0, 0.0};
    
    std::cout << "Zero vector check:" << std::endl;
    std::cout << "  " << blaze::trans(null_vec) << " is zero? " << (blaze::isZero(null_vec) ? "YES" : "NO") << std::endl;
    std::cout << "  " << blaze::trans(non_null) << " is zero? " << (blaze::isZero(non_null) ? "YES" : "NO") << std::endl;
    
    // Element access
    blaze::StaticVector<double, 3UL> access_demo{10.0, 20.0, 30.0};
    std::cout << "\nElement access for " << blaze::trans(access_demo);
    std::cout << "  v[0] = " << access_demo[0] << std::endl;
    std::cout << "  v[1] = " << access_demo[1] << std::endl;
    std::cout << "  v[2] = " << access_demo[2] << std::endl;
    
    // Statistics
    blaze::DynamicVector<double> stats_vec{3.0, 1.0, 4.0, 1.0, 5.0};
    std::cout << "\nStatistics for " << blaze::trans(stats_vec);
    std::cout << "  min = " << blaze::min(stats_vec) << std::endl;
    std::cout << "  max = " << blaze::max(stats_vec) << std::endl;
    std::cout << "  sum = " << blaze::sum(stats_vec) << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION
// =========================================================================
void Demo_Blaze_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation ---\n" << std::endl;
    
    blaze::StaticVector<double, 3UL> start{0.0, 0.0, 0.0};
    blaze::StaticVector<double, 3UL> end{10.0, 20.0, 30.0};
    
    std::cout << "Start: " << blaze::trans(start) << std::endl;
    std::cout << "End:   " << blaze::trans(end) << std::endl;
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        blaze::StaticVector<double, 3UL> lerp = start + t * (end - start);
        std::cout << "  t = " << t << ": " << blaze::trans(lerp);
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY SIMULATION
// =========================================================================
void Test_Blaze_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;
    const int TIMESTEPS = 200;
    const double dt = 0.001;
    const double G = 1.0;
    const double SOFTENING = 0.01;
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    std::vector<blaze::StaticVector<double, 3UL>> positions(N);
    std::vector<blaze::StaticVector<double, 3UL>> velocities(N);
    std::vector<blaze::StaticVector<double, 3UL>> accelerations(N);
    std::vector<double> masses(N);
    
    std::srand(42);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    for (int i = 0; i < N; ++i) {
        double r = rand_uniform() * 10.0;
        double theta = rand_uniform() * M_PI;
        double phi = rand_uniform() * 2.0 * M_PI;
        
        positions[i] = {r * std::sin(theta) * std::cos(phi),
                        r * std::sin(theta) * std::sin(phi),
                        r * std::cos(theta)};
        
        velocities[i] = {(rand_uniform() - 0.5) * 0.1,
                         (rand_uniform() - 0.5) * 0.1,
                         (rand_uniform() - 0.5) * 0.1};
        
        accelerations[i] = {0.0, 0.0, 0.0};
        masses[i] = 0.1 + rand_uniform() * 0.9;
    }
    
    auto compute_energy = [&]() {
        double kinetic = 0.0, potential = 0.0;
        for (int i = 0; i < N; ++i) {
            double v_sq = blaze::sqrLength(velocities[i]);
            kinetic += 0.5 * masses[i] * v_sq;
            for (int j = i + 1; j < N; ++j) {
                blaze::StaticVector<double, 3UL> r_ij = positions[j] - positions[i];
                double r_sq = blaze::sqrLength(r_ij) + SOFTENING * SOFTENING;
                potential -= G * masses[i] * masses[j] / std::sqrt(r_sq);
            }
        }
        return kinetic + potential;
    };
    
    double initial_energy = compute_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Initial acceleration
    for (int i = 0; i < N; ++i) {
        accelerations[i] = {0.0, 0.0, 0.0};
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            blaze::StaticVector<double, 3UL> r_ij = positions[j] - positions[i];
            double r_sq = blaze::sqrLength(r_ij) + SOFTENING * SOFTENING;
            double factor = G * masses[j] / (r_sq * std::sqrt(r_sq));
            accelerations[i] += factor * r_ij;
        }
    }
    
    for (int step = 0; step < TIMESTEPS; ++step) {
        for (int i = 0; i < N; ++i) {
            positions[i] += dt * velocities[i] + 0.5 * dt * dt * accelerations[i];
        }
        
        std::vector<blaze::StaticVector<double, 3UL>> old_acc = accelerations;
        
        for (int i = 0; i < N; ++i) {
            accelerations[i] = {0.0, 0.0, 0.0};
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                blaze::StaticVector<double, 3UL> r_ij = positions[j] - positions[i];
                double r_sq = blaze::sqrLength(r_ij) + SOFTENING * SOFTENING;
                double factor = G * masses[j] / (r_sq * std::sqrt(r_sq));
                accelerations[i] += factor * r_ij;
            }
        }
        
        for (int i = 0; i < N; ++i) {
            velocities[i] += 0.5 * dt * (old_acc[i] + accelerations[i]);
        }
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
void Test_Blaze_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const size_t DIM = 100;
    const size_t NUM_VECTORS = 100;
    const int ITERATIONS = 50;
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    
    std::srand(123);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX - 0.5; };
    
    std::vector<blaze::DynamicVector<double>> original(NUM_VECTORS);
    for (size_t i = 0; i < NUM_VECTORS; ++i) {
        original[i].resize(DIM);
        for (size_t j = 0; j < DIM; ++j) {
            original[i][j] = rand_uniform();
        }
    }
    
    std::vector<blaze::DynamicVector<double>> orthonormal;
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal.clear();
        
        for (size_t i = 0; i < NUM_VECTORS; ++i) {
            blaze::DynamicVector<double> v = original[i];
            
            for (size_t j = 0; j < orthonormal.size(); ++j) {
                double proj = blaze::inner(v, orthonormal[j]);
                v -= proj * orthonormal[j];
            }
            
            double norm = blaze::length(v);
            if (norm > 1e-10) {
                v /= norm;
                orthonormal.push_back(v);
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double max_error = 0.0;
    for (size_t i = 0; i < orthonormal.size(); ++i) {
        for (size_t j = i + 1; j < orthonormal.size(); ++j) {
            max_error = std::max(max_error, std::abs(blaze::inner(orthonormal[i], orthonormal[j])));
        }
    }
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Max orthogonality error: " << max_error << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS
// =========================================================================
void Test_Blaze_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;
    const int K = 20;
    const int MAX_ITERATIONS = 100;
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    std::srand(456);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    std::vector<blaze::StaticVector<double, 3UL>> true_centers(K);
    for (int i = 0; i < K; ++i) {
        true_centers[i] = {rand_uniform() * 100.0, rand_uniform() * 100.0, rand_uniform() * 100.0};
    }
    
    std::vector<blaze::StaticVector<double, 3UL>> points(NUM_POINTS);
    for (int i = 0; i < NUM_POINTS; ++i) {
        int cluster = i % K;
        points[i] = {true_centers[cluster][0] + (rand_uniform() - 0.5) * 10.0,
                     true_centers[cluster][1] + (rand_uniform() - 0.5) * 10.0,
                     true_centers[cluster][2] + (rand_uniform() - 0.5) * 10.0};
    }
    
    std::vector<blaze::StaticVector<double, 3UL>> centroids(K);
    for (int i = 0; i < K; ++i) {
        centroids[i] = points[std::rand() % NUM_POINTS];
    }
    
    std::vector<int> assignments(NUM_POINTS);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    int iterations = 0;
    double prev_total_dist = std::numeric_limits<double>::max();
    
    for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
        iterations++;
        double total_dist = 0.0;
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            double min_dist = std::numeric_limits<double>::max();
            int best = 0;
            for (int j = 0; j < K; ++j) {
                double dist_sq = blaze::sqrLength(points[i] - centroids[j]);
                if (dist_sq < min_dist) {
                    min_dist = dist_sq;
                    best = j;
                }
            }
            assignments[i] = best;
            total_dist += std::sqrt(min_dist);
        }
        
        if (std::abs(total_dist - prev_total_dist) < 1e-6) break;
        prev_total_dist = total_dist;
        
        std::vector<blaze::StaticVector<double, 3UL>> new_centroids(K, blaze::StaticVector<double, 3UL>{0.0, 0.0, 0.0});
        std::vector<int> counts(K, 0);
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            new_centroids[assignments[i]] += points[i];
            counts[assignments[i]]++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts[j] > 0) {
                centroids[j] = new_centroids[j] / static_cast<double>(counts[j]);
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
void Test_Blaze_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const double EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    
    std::srand(789);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    struct Triangle { 
        blaze::StaticVector<double, 3UL> v0, v1, v2; 
    };
    std::vector<Triangle> triangles(NUM_TRIANGLES);
    
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        blaze::StaticVector<double, 3UL> center{rand_uniform() * 100.0 - 50.0,
                                                 rand_uniform() * 100.0 - 50.0,
                                                 rand_uniform() * 100.0 - 50.0};
        double size = 1.0 + rand_uniform() * 5.0;
        triangles[i].v0 = {center[0] + rand_uniform() * size, center[1] + rand_uniform() * size, center[2] + rand_uniform() * size};
        triangles[i].v1 = {center[0] + rand_uniform() * size, center[1] + rand_uniform() * size, center[2] + rand_uniform() * size};
        triangles[i].v2 = {center[0] + rand_uniform() * size, center[1] + rand_uniform() * size, center[2] + rand_uniform() * size};
    }
    
    struct Ray { 
        blaze::StaticVector<double, 3UL> origin, direction; 
    };
    std::vector<Ray> rays(NUM_RAYS);
    
    for (int i = 0; i < NUM_RAYS; ++i) {
        rays[i].origin = {rand_uniform() * 200.0 - 100.0, rand_uniform() * 200.0 - 100.0, rand_uniform() * 200.0 - 100.0};
        blaze::StaticVector<double, 3UL> dir{rand_uniform() - 0.5, rand_uniform() - 0.5, rand_uniform() - 0.5};
        rays[i].direction = blaze::normalize(dir);
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    double total_t = 0.0;
    
    for (int r = 0; r < NUM_RAYS; ++r) {
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            blaze::StaticVector<double, 3UL> edge1 = triangles[t].v1 - triangles[t].v0;
            blaze::StaticVector<double, 3UL> edge2 = triangles[t].v2 - triangles[t].v0;
            
            blaze::StaticVector<double, 3UL> h = blaze::cross(rays[r].direction, edge2);
            double a = blaze::inner(edge1, h);
            if (std::abs(a) < EPSILON) continue;
            
            double f = 1.0 / a;
            blaze::StaticVector<double, 3UL> s = rays[r].origin - triangles[t].v0;
            double u = f * blaze::inner(s, h);
            if (u < 0.0 || u > 1.0) continue;
            
            blaze::StaticVector<double, 3UL> q = blaze::cross(s, edge1);
            double v = f * blaze::inner(rays[r].direction, q);
            if (v < 0.0 || u + v > 1.0) continue;
            
            double t_hit = f * blaze::inner(edge2, q);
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
void Test_Blaze_MonteCarloIntegration()
{
    std::cout << "\n--- Advanced Test 5: Monte Carlo Integration ---\n" << std::endl;
    
    const long long NUM_SAMPLES = 50000000;
    
    std::cout << "Running Monte Carlo with " << NUM_SAMPLES << " samples..." << std::endl;
    
    std::srand(101112);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // 2D
    long long inside_circle = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        blaze::StaticVector<double, 2UL> point{rand_uniform(), rand_uniform()};
        if (blaze::length(point) <= 1.0) inside_circle++;
    }
    double pi_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // 3D
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        blaze::StaticVector<double, 3UL> point{2.0*rand_uniform()-1.0, 2.0*rand_uniform()-1.0, 2.0*rand_uniform()-1.0};
        if (blaze::length(point) <= 1.0) inside_sphere++;
    }
    double sphere_vol = 8.0 * inside_sphere / NUM_SAMPLES;
    double pi_3d = sphere_vol * 3.0 / 4.0;
    
    // 4D
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        blaze::StaticVector<double, 4UL> point{2.0*rand_uniform()-1.0, 2.0*rand_uniform()-1.0, 
                                                2.0*rand_uniform()-1.0, 2.0*rand_uniform()-1.0};
        if (blaze::length(point) <= 1.0) inside_4sphere++;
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
    std::cout << "Actual π:  " << M_PI << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void blaze_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "         Blaze Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    Demo_Blaze_Vector_Creation();
    Demo_Blaze_Vector_Arithmetic();
    Demo_Blaze_Vector_DotProduct();
    Demo_Blaze_Vector_CrossProduct();
    Demo_Blaze_Vector_Norms();
    Demo_Blaze_Vector_Normalization();
    Demo_Blaze_Vector_Geometry();
    Demo_Blaze_Vector_OrthogonalParallel();
    Demo_Blaze_Vector_Utilities();
    Demo_Blaze_Vector_Interpolation();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "Blaze Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  DynamicVector<T>      - Heap-allocated, resizable" << std::endl;
    std::cout << "  StaticVector<T,N>     - Stack-allocated, fixed size" << std::endl;
    std::cout << "  HybridVector<T,N>     - Stack up to N, then heap" << std::endl;
    std::cout << "  CompressedVector<T>   - Sparse vector" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_Blaze_NBody_Simulation();
    Test_Blaze_GramSchmidt();
    Test_Blaze_KMeansClustering();
    Test_Blaze_RayTriangleIntersection();
    Test_Blaze_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
