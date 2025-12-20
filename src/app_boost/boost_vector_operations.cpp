// Boost uBLAS Vector Operations Demo
// Demonstrates vector capabilities of Boost.uBLAS library

#define _USE_MATH_DEFINES
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>

#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/vector_proxy.hpp>
#include <boost/numeric/ublas/operation.hpp>

namespace ublas = boost::numeric::ublas;

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Boost_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Dynamic vectors
    ublas::vector<double> v_default(5);                    // uninitialized
    ublas::zero_vector<double> v_zeros(5);                 // all zeros
    ublas::scalar_vector<double> v_filled(5, 3.14);        // all 3.14
    
    ublas::vector<double> v_init(5);
    for (size_t i = 0; i < v_init.size(); ++i) v_init(i) = i + 1.0;
    
    std::cout << "Dynamic vectors (ublas::vector<double>):" << std::endl;
    std::cout << "  v_zeros:  " << v_zeros << std::endl;
    std::cout << "  v_filled: " << v_filled << std::endl;
    std::cout << "  v_init:   " << v_init << std::endl;
    
    // Bounded vectors (fixed capacity)
    ublas::bounded_vector<double, 3> v3_a;
    v3_a(0) = 1.0; v3_a(1) = 0.0; v3_a(2) = 0.0;
    ublas::bounded_vector<double, 3> v3_b;
    v3_b(0) = 0.0; v3_b(1) = 1.0; v3_b(2) = 0.0;
    
    std::cout << "\nBounded vectors (bounded_vector<double, 3>):" << std::endl;
    std::cout << "  v3_a = " << v3_a << std::endl;
    std::cout << "  v3_b = " << v3_b << std::endl;
    
    // Unit vectors
    ublas::unit_vector<double> e_x(3, 0);  // 3D, unit along axis 0
    ublas::unit_vector<double> e_y(3, 1);  // 3D, unit along axis 1
    ublas::unit_vector<double> e_z(3, 2);  // 3D, unit along axis 2
    
    std::cout << "\nUnit vectors:" << std::endl;
    std::cout << "  e_x = " << e_x << std::endl;
    std::cout << "  e_y = " << e_y << std::endl;
    std::cout << "  e_z = " << e_z << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Boost_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    ublas::vector<double> a(3), b(3);
    a(0) = 1.0; a(1) = 2.0; a(2) = 3.0;
    b(0) = 4.0; b(1) = 5.0; b(2) = 6.0;
    double k = 2.5;
    
    std::cout << "a = " << a << std::endl;
    std::cout << "b = " << b << std::endl;
    std::cout << "k = " << k << std::endl;
    
    ublas::vector<double> sum = a + b;
    ublas::vector<double> diff = a - b;
    ublas::vector<double> neg = -a;
    ublas::vector<double> scaled = a * k;
    ublas::vector<double> scaled2 = k * a;
    ublas::vector<double> divided = a / k;
    
    std::cout << "\na + b = " << sum << std::endl;
    std::cout << "a - b = " << diff << std::endl;
    std::cout << "-a    = " << neg << std::endl;
    std::cout << "a * k = " << scaled << std::endl;
    std::cout << "k * a = " << scaled2 << std::endl;
    std::cout << "a / k = " << divided << std::endl;
    
    // Compound assignment
    ublas::vector<double> compound = a;
    compound += b;
    std::cout << "\na += b: " << compound << std::endl;
    
    // Element-wise product
    ublas::vector<double> elem_prod = ublas::element_prod(a, b);
    ublas::vector<double> elem_div = ublas::element_div(a, b);
    std::cout << "\nelement_prod(a, b): " << elem_prod << std::endl;
    std::cout << "element_div(a, b):  " << elem_div << std::endl;
}

// =========================================================================
// 3. DOT PRODUCT (INNER PRODUCT)
// =========================================================================
void Demo_Boost_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product (Inner Product) ---\n" << std::endl;
    
    ublas::vector<double> p(3), q(3);
    p(0) = 1.0; p(1) = 2.0; p(2) = 3.0;
    q(0) = 4.0; q(1) = -5.0; q(2) = 6.0;
    
    // Using inner_prod
    double dot = ublas::inner_prod(p, q);
    
    std::cout << "p = " << p << std::endl;
    std::cout << "q = " << q << std::endl;
    std::cout << "\ninner_prod(p, q) = " << dot << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT (MANUAL - uBLAS doesn't have built-in)
// =========================================================================
void Demo_Boost_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product (Manual Implementation) ---\n" << std::endl;
    
    // uBLAS doesn't have built-in cross product, so we implement it
    auto cross_product = [](const ublas::vector<double>& a, const ublas::vector<double>& b) {
        ublas::vector<double> result(3);
        result(0) = a(1) * b(2) - a(2) * b(1);
        result(1) = a(2) * b(0) - a(0) * b(2);
        result(2) = a(0) * b(1) - a(1) * b(0);
        return result;
    };
    
    ublas::unit_vector<double> i(3, 0), j(3, 1), k(3, 2);
    
    // Convert unit_vector to regular vector for cross product
    ublas::vector<double> vi(i), vj(j), vk(k);
    
    ublas::vector<double> i_cross_j = cross_product(vi, vj);
    ublas::vector<double> j_cross_k = cross_product(vj, vk);
    ublas::vector<double> k_cross_i = cross_product(vk, vi);
    
    std::cout << "i = " << vi << ", j = " << vj << ", k = " << vk << std::endl;
    std::cout << "\ni × j = " << i_cross_j << "  (should be k)" << std::endl;
    std::cout << "j × k = " << j_cross_k << "  (should be i)" << std::endl;
    std::cout << "k × i = " << k_cross_i << "  (should be j)" << std::endl;
    
    ublas::vector<double> r(3), s(3);
    r(0) = 1.0; r(1) = 2.0; r(2) = 3.0;
    s(0) = 4.0; s(1) = 5.0; s(2) = 6.0;
    ublas::vector<double> r_cross_s = cross_product(r, s);
    
    std::cout << "\nr = " << r << std::endl;
    std::cout << "s = " << s << std::endl;
    std::cout << "r × s = " << r_cross_s << std::endl;
    std::cout << "Expected: [2*6-3*5, 3*4-1*6, 1*5-2*4] = [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS & MAGNITUDE
// =========================================================================
void Demo_Boost_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    ublas::vector<double> w(3);
    w(0) = 3.0; w(1) = 4.0; w(2) = 0.0;
    
    std::cout << "w = " << w << std::endl;
    std::cout << "\n||w||_2 (Euclidean/L2): " << ublas::norm_2(w) << "  (expected: 5)" << std::endl;
    std::cout << "||w||_1 (Manhattan/L1): " << ublas::norm_1(w) << "  (expected: 7)" << std::endl;
    std::cout << "||w||_∞ (Max/L∞):       " << ublas::norm_inf(w) << "  (expected: 4)" << std::endl;
    
    ublas::vector<double> dyn_v(4);
    dyn_v(0) = 1.0; dyn_v(1) = -2.0; dyn_v(2) = 3.0; dyn_v(3) = -4.0;
    std::cout << "\nDynamic vector: " << dyn_v << std::endl;
    std::cout << "||v||_2 = " << ublas::norm_2(dyn_v) << std::endl;
    std::cout << "||v||_1 = " << ublas::norm_1(dyn_v) << std::endl;
    std::cout << "||v||_∞ = " << ublas::norm_inf(dyn_v) << std::endl;
}

// =========================================================================
// 6. NORMALIZATION
// =========================================================================
void Demo_Boost_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    ublas::vector<double> to_normalize(3);
    to_normalize(0) = 3.0; to_normalize(1) = 4.0; to_normalize(2) = 0.0;
    
    double norm = ublas::norm_2(to_normalize);
    ublas::vector<double> normalized = to_normalize / norm;
    
    std::cout << "Original:   " << to_normalize << "  (norm = " << norm << ")" << std::endl;
    std::cout << "Normalized: " << normalized << "  (norm = " << ublas::norm_2(normalized) << ")" << std::endl;
    
    ublas::vector<double> v3_norm(3);
    v3_norm(0) = 1.0; v3_norm(1) = 2.0; v3_norm(2) = 2.0;
    ublas::vector<double> v3_unit = v3_norm / ublas::norm_2(v3_norm);
    
    std::cout << "\nOriginal:   " << v3_norm << "  (norm = " << ublas::norm_2(v3_norm) << ")" << std::endl;
    std::cout << "Normalized: " << v3_unit << "  (norm = " << ublas::norm_2(v3_unit) << ")" << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_Boost_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    ublas::vector<double> vec1(3), vec2(3), vec3(3);
    vec1(0) = 1.0; vec1(1) = 0.0; vec1(2) = 0.0;
    vec2(0) = 1.0; vec2(1) = 1.0; vec2(2) = 0.0;
    vec3(0) = 0.0; vec3(1) = 1.0; vec3(2) = 0.0;
    
    // Angle: cos(θ) = (a·b) / (|a||b|)
    double cos_angle_12 = ublas::inner_prod(vec1, vec2) / (ublas::norm_2(vec1) * ublas::norm_2(vec2));
    double cos_angle_13 = ublas::inner_prod(vec1, vec3) / (ublas::norm_2(vec1) * ublas::norm_2(vec3));
    double angle_12 = std::acos(cos_angle_12);
    double angle_13 = std::acos(cos_angle_13);
    
    std::cout << "vec1 = " << vec1 << std::endl;
    std::cout << "vec2 = " << vec2 << std::endl;
    std::cout << "vec3 = " << vec3 << std::endl;
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / M_PI) << "°  (expected: 45°)" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / M_PI) << "°  (expected: 90°)" << std::endl;
    
    // Projection
    ublas::vector<double> proj_base(3), proj_vec(3);
    proj_base(0) = 1.0; proj_base(1) = 0.0; proj_base(2) = 0.0;
    proj_vec(0) = 3.0; proj_vec(1) = 4.0; proj_vec(2) = 0.0;
    double proj_scalar = ublas::inner_prod(proj_vec, proj_base) / ublas::inner_prod(proj_base, proj_base);
    ublas::vector<double> projection = proj_base * proj_scalar;
    
    std::cout << "\nProjection of " << proj_vec << " onto " << proj_base << std::endl;
    std::cout << "proj = " << projection << "  (expected: [3, 0, 0])" << std::endl;
    
    // Distance
    ublas::vector<double> point1(3), point2(3);
    point1(0) = 1.0; point1(1) = 2.0; point1(2) = 3.0;
    point2(0) = 4.0; point2(1) = 6.0; point2(2) = 3.0;
    double distance = ublas::norm_2(point2 - point1);
    
    std::cout << "\nDistance from " << point1 << " to " << point2 << std::endl;
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_Boost_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    const double TOL = 1e-10;
    
    auto cross_product = [](const ublas::vector<double>& a, const ublas::vector<double>& b) {
        ublas::vector<double> result(3);
        result(0) = a(1) * b(2) - a(2) * b(1);
        result(1) = a(2) * b(0) - a(0) * b(2);
        result(2) = a(0) * b(1) - a(1) * b(0);
        return result;
    };
    
    ublas::vector<double> orth1(3), orth2(3), not_orth(3);
    orth1(0) = 1.0; orth1(1) = 0.0; orth1(2) = 0.0;
    orth2(0) = 0.0; orth2(1) = 1.0; orth2(2) = 0.0;
    not_orth(0) = 1.0; not_orth(1) = 1.0; not_orth(2) = 0.0;
    
    bool is_perp_12 = std::abs(ublas::inner_prod(orth1, orth2)) < TOL;
    bool is_perp_1n = std::abs(ublas::inner_prod(orth1, not_orth)) < TOL;
    
    std::cout << "orth1 = " << orth1 << ", orth2 = " << orth2 << std::endl;
    std::cout << "orth1 ⊥ orth2? " << (is_perp_12 ? "YES" : "NO") << std::endl;
    std::cout << "orth1 ⊥ not_orth? " << (is_perp_1n ? "YES" : "NO") << std::endl;
    
    ublas::vector<double> par1(3), par2(3), par3(3);
    par1(0) = 1.0; par1(1) = 2.0; par1(2) = 3.0;
    par2(0) = 2.0; par2(1) = 4.0; par2(2) = 6.0;
    par3(0) = 1.0; par3(1) = 2.0; par3(2) = 4.0;
    
    bool is_par_12 = ublas::norm_2(cross_product(par1, par2)) < TOL;
    bool is_par_13 = ublas::norm_2(cross_product(par1, par3)) < TOL;
    
    std::cout << "\npar1 = " << par1 << ", par2 = " << par2 << std::endl;
    std::cout << "par1 || par2? " << (is_par_12 ? "YES" : "NO") << std::endl;
    std::cout << "par1 || par3? " << (is_par_13 ? "YES" : "NO") << std::endl;
    
    // Generate perpendicular vectors
    ublas::vector<double> base_vec(3), arbitrary(3);
    base_vec(0) = 1.0; base_vec(1) = 0.0; base_vec(2) = 0.0;
    arbitrary(0) = 0.0; arbitrary(1) = 1.0; arbitrary(2) = 0.0;
    
    ublas::vector<double> perp1 = cross_product(base_vec, arbitrary);
    perp1 /= ublas::norm_2(perp1);
    ublas::vector<double> perp2 = cross_product(base_vec, perp1);
    perp2 /= ublas::norm_2(perp2);
    
    std::cout << "\nPerpendicular vectors to " << base_vec << ":" << std::endl;
    std::cout << "  perp1 = " << perp1 << std::endl;
    std::cout << "  perp2 = " << perp2 << std::endl;
    std::cout << "  Verify: base · perp1 = " << ublas::inner_prod(base_vec, perp1) << std::endl;
}

// =========================================================================
// 9. UTILITY OPERATIONS
// =========================================================================
void Demo_Boost_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Operations ---\n" << std::endl;
    
    // Null vector check
    ublas::vector<double> null_vec(3);
    null_vec(0) = 0.0; null_vec(1) = 0.0; null_vec(2) = 0.0;
    ublas::vector<double> non_null(3);
    non_null(0) = 1.0; non_null(1) = 0.0; non_null(2) = 0.0;
    
    auto is_zero = [](const ublas::vector<double>& v) {
        return ublas::norm_2(v) < 1e-10;
    };
    
    std::cout << "Null vector check:" << std::endl;
    std::cout << "  " << null_vec << " is null? " << (is_zero(null_vec) ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null << " is null? " << (is_zero(non_null) ? "YES" : "NO") << std::endl;
    
    // Approximate equality
    ublas::vector<double> eq1(3), eq2(3), eq3(3);
    eq1(0) = 1.0; eq1(1) = 2.0; eq1(2) = 3.0;
    eq2(0) = 1.0 + 1e-10; eq2(1) = 2.0; eq2(2) = 3.0;
    eq3(0) = 1.1; eq3(1) = 2.0; eq3(2) = 3.0;
    
    auto is_approx_equal = [](const ublas::vector<double>& a, const ublas::vector<double>& b, double tol = 1e-9) {
        return ublas::norm_2(a - b) < tol;
    };
    
    std::cout << "\nApproximate equality:" << std::endl;
    std::cout << "  eq1 ≈ eq2? " << (is_approx_equal(eq1, eq2) ? "YES" : "NO") << std::endl;
    std::cout << "  eq1 ≈ eq3? " << (is_approx_equal(eq1, eq3) ? "YES" : "NO") << std::endl;
    
    // Element access
    ublas::vector<double> access_demo(3);
    access_demo(0) = 10.0; access_demo(1) = 20.0; access_demo(2) = 30.0;
    std::cout << "\nElement access for " << access_demo << ":" << std::endl;
    std::cout << "  (0) = " << access_demo(0) << std::endl;
    std::cout << "  (1) = " << access_demo(1) << std::endl;
    std::cout << "  (2) = " << access_demo(2) << std::endl;
    
    // Sum
    ublas::vector<double> stats_vec(5);
    stats_vec(0) = 3.0; stats_vec(1) = 1.0; stats_vec(2) = 4.0; stats_vec(3) = 1.0; stats_vec(4) = 5.0;
    double sum = 0.0;
    for (size_t i = 0; i < stats_vec.size(); ++i) sum += stats_vec(i);
    std::cout << "\nSum of " << stats_vec << " = " << sum << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION
// =========================================================================
void Demo_Boost_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation (Lerp) ---\n" << std::endl;
    
    ublas::vector<double> start(3), end(3);
    start(0) = 0.0; start(1) = 0.0; start(2) = 0.0;
    end(0) = 10.0; end(1) = 20.0; end(2) = 30.0;
    
    std::cout << "Start: " << start << std::endl;
    std::cout << "End:   " << end << std::endl;
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        ublas::vector<double> lerp = start + (end - start) * t;
        std::cout << "  t = " << t << ": " << lerp << std::endl;
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY SIMULATION
// =========================================================================
void Test_Boost_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;
    const int TIMESTEPS = 200;
    const double dt = 0.001;
    const double G = 1.0;
    const double SOFTENING = 0.01;
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    std::vector<ublas::vector<double>> positions(N, ublas::vector<double>(3));
    std::vector<ublas::vector<double>> velocities(N, ublas::vector<double>(3));
    std::vector<double> masses(N);
    
    std::srand(42);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    for (int i = 0; i < N; ++i) {
        double r = rand_uniform() * 10.0;
        double theta = rand_uniform() * M_PI;
        double phi = rand_uniform() * 2.0 * M_PI;
        
        positions[i](0) = r * std::sin(theta) * std::cos(phi);
        positions[i](1) = r * std::sin(theta) * std::sin(phi);
        positions[i](2) = r * std::cos(theta);
        
        velocities[i](0) = (rand_uniform() - 0.5) * 0.1;
        velocities[i](1) = (rand_uniform() - 0.5) * 0.1;
        velocities[i](2) = (rand_uniform() - 0.5) * 0.1;
        
        masses[i] = 0.1 + rand_uniform() * 0.9;
    }
    
    auto compute_total_energy = [&]() {
        double kinetic = 0.0, potential = 0.0;
        for (int i = 0; i < N; ++i) {
            kinetic += 0.5 * masses[i] * ublas::inner_prod(velocities[i], velocities[i]);
            for (int j = i + 1; j < N; ++j) {
                ublas::vector<double> r_ij = positions[j] - positions[i];
                double dist = std::sqrt(ublas::inner_prod(r_ij, r_ij) + SOFTENING * SOFTENING);
                potential -= G * masses[i] * masses[j] / dist;
            }
        }
        return kinetic + potential;
    };
    
    double initial_energy = compute_total_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    std::vector<ublas::vector<double>> accelerations(N, ublas::vector<double>(3));
    
    // Initial acceleration
    for (int i = 0; i < N; ++i) {
        accelerations[i](0) = accelerations[i](1) = accelerations[i](2) = 0.0;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            ublas::vector<double> r_ij = positions[j] - positions[i];
            double dist_sq = ublas::inner_prod(r_ij, r_ij) + SOFTENING * SOFTENING;
            double dist_cubed = dist_sq * std::sqrt(dist_sq);
            accelerations[i] += r_ij * (G * masses[j] / dist_cubed);
        }
    }
    
    for (int step = 0; step < TIMESTEPS; ++step) {
        for (int i = 0; i < N; ++i) {
            positions[i] += velocities[i] * dt + accelerations[i] * (0.5 * dt * dt);
        }
        
        std::vector<ublas::vector<double>> old_acc = accelerations;
        
        for (int i = 0; i < N; ++i) {
            accelerations[i](0) = accelerations[i](1) = accelerations[i](2) = 0.0;
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                ublas::vector<double> r_ij = positions[j] - positions[i];
                double dist_sq = ublas::inner_prod(r_ij, r_ij) + SOFTENING * SOFTENING;
                double dist_cubed = dist_sq * std::sqrt(dist_sq);
                accelerations[i] += r_ij * (G * masses[j] / dist_cubed);
            }
        }
        
        for (int i = 0; i < N; ++i) {
            velocities[i] += (old_acc[i] + accelerations[i]) * (0.5 * dt);
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double final_energy = compute_total_energy();
    double energy_drift = std::abs((final_energy - initial_energy) / initial_energy) * 100.0;
    
    std::cout << "Simulation completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Total force calculations: " << (long long)N * N * TIMESTEPS << std::endl;
    std::cout << "Energy drift: " << energy_drift << "%" << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: GRAM-SCHMIDT
// =========================================================================
void Test_Boost_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const int DIM = 100;
    const int NUM_VECTORS = 100;
    const int ITERATIONS = 50;
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    
    std::srand(123);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX - 0.5; };
    
    std::vector<ublas::vector<double>> original(NUM_VECTORS, ublas::vector<double>(DIM));
    for (int i = 0; i < NUM_VECTORS; ++i) {
        for (int j = 0; j < DIM; ++j) {
            original[i](j) = rand_uniform();
        }
    }
    
    std::vector<ublas::vector<double>> orthonormal;
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal.clear();
        orthonormal.reserve(NUM_VECTORS);
        
        for (int i = 0; i < NUM_VECTORS; ++i) {
            ublas::vector<double> v = original[i];
            
            for (size_t j = 0; j < orthonormal.size(); ++j) {
                double proj = ublas::inner_prod(v, orthonormal[j]);
                v -= orthonormal[j] * proj;
            }
            
            double norm = ublas::norm_2(v);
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
            max_error = std::max(max_error, std::abs(ublas::inner_prod(orthonormal[i], orthonormal[j])));
        }
    }
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Max orthogonality error: " << max_error << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS
// =========================================================================
void Test_Boost_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;
    const int K = 20;
    const int MAX_ITERATIONS = 100;
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    std::srand(456);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    std::vector<ublas::vector<double>> points(NUM_POINTS, ublas::vector<double>(3));
    std::vector<ublas::vector<double>> true_centers(K, ublas::vector<double>(3));
    
    for (int i = 0; i < K; ++i) {
        true_centers[i](0) = rand_uniform() * 100.0;
        true_centers[i](1) = rand_uniform() * 100.0;
        true_centers[i](2) = rand_uniform() * 100.0;
    }
    
    for (int i = 0; i < NUM_POINTS; ++i) {
        int cluster = i % K;
        points[i](0) = true_centers[cluster](0) + (rand_uniform() - 0.5) * 10.0;
        points[i](1) = true_centers[cluster](1) + (rand_uniform() - 0.5) * 10.0;
        points[i](2) = true_centers[cluster](2) + (rand_uniform() - 0.5) * 10.0;
    }
    
    std::vector<ublas::vector<double>> centroids(K, ublas::vector<double>(3));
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
                ublas::vector<double> diff = points[i] - centroids[j];
                double dist_sq = ublas::inner_prod(diff, diff);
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
        
        std::vector<ublas::vector<double>> new_centroids(K, ublas::zero_vector<double>(3));
        std::vector<int> counts(K, 0);
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            new_centroids[assignments[i]] += points[i];
            counts[assignments[i]]++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts[j] > 0) {
                centroids[j] = new_centroids[j] / (double)counts[j];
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
void Test_Boost_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const double EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    
    std::srand(789);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    auto cross = [](const ublas::vector<double>& a, const ublas::vector<double>& b) {
        ublas::vector<double> r(3);
        r(0) = a(1)*b(2) - a(2)*b(1);
        r(1) = a(2)*b(0) - a(0)*b(2);
        r(2) = a(0)*b(1) - a(1)*b(0);
        return r;
    };
    
    struct Triangle { ublas::vector<double> v0, v1, v2; };
    std::vector<Triangle> triangles(NUM_TRIANGLES);
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        ublas::vector<double> center(3);
        center(0) = rand_uniform() * 100.0 - 50.0;
        center(1) = rand_uniform() * 100.0 - 50.0;
        center(2) = rand_uniform() * 100.0 - 50.0;
        double size = 1.0 + rand_uniform() * 5.0;
        
        triangles[i].v0.resize(3); triangles[i].v1.resize(3); triangles[i].v2.resize(3);
        for (int k = 0; k < 3; ++k) {
            triangles[i].v0(k) = center(k) + rand_uniform() * size;
            triangles[i].v1(k) = center(k) + rand_uniform() * size;
            triangles[i].v2(k) = center(k) + rand_uniform() * size;
        }
    }
    
    struct Ray { ublas::vector<double> origin, direction; };
    std::vector<Ray> rays(NUM_RAYS);
    for (int i = 0; i < NUM_RAYS; ++i) {
        rays[i].origin.resize(3); rays[i].direction.resize(3);
        for (int k = 0; k < 3; ++k) {
            rays[i].origin(k) = rand_uniform() * 200.0 - 100.0;
            rays[i].direction(k) = rand_uniform() - 0.5;
        }
        rays[i].direction /= ublas::norm_2(rays[i].direction);
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    double total_t = 0.0;
    
    for (int r = 0; r < NUM_RAYS; ++r) {
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            ublas::vector<double> edge1 = triangles[t].v1 - triangles[t].v0;
            ublas::vector<double> edge2 = triangles[t].v2 - triangles[t].v0;
            ublas::vector<double> h = cross(rays[r].direction, edge2);
            double a = ublas::inner_prod(edge1, h);
            if (std::abs(a) < EPSILON) continue;
            
            double f = 1.0 / a;
            ublas::vector<double> s = rays[r].origin - triangles[t].v0;
            double u = f * ublas::inner_prod(s, h);
            if (u < 0.0 || u > 1.0) continue;
            
            ublas::vector<double> q = cross(s, edge1);
            double v = f * ublas::inner_prod(rays[r].direction, q);
            if (v < 0.0 || u + v > 1.0) continue;
            
            double t_hit = f * ublas::inner_prod(edge2, q);
            if (t_hit > EPSILON) {
                hit_count++;
                total_t += t_hit;
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Total intersections found: " << hit_count << std::endl;
}

// =========================================================================
// ADVANCED TEST 5: MONTE CARLO
// =========================================================================
void Test_Boost_MonteCarloIntegration()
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
        ublas::vector<double> point(2);
        point(0) = rand_uniform(); point(1) = rand_uniform();
        if (ublas::norm_2(point) <= 1.0) inside_circle++;
    }
    double pi_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // 3D
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        ublas::vector<double> point(3);
        point(0) = 2.0*rand_uniform()-1.0;
        point(1) = 2.0*rand_uniform()-1.0;
        point(2) = 2.0*rand_uniform()-1.0;
        if (ublas::norm_2(point) <= 1.0) inside_sphere++;
    }
    double sphere_vol = 8.0 * inside_sphere / NUM_SAMPLES;
    double pi_3d = sphere_vol * 3.0 / 4.0;
    
    // 4D
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        ublas::vector<double> point(4);
        point(0) = 2.0*rand_uniform()-1.0;
        point(1) = 2.0*rand_uniform()-1.0;
        point(2) = 2.0*rand_uniform()-1.0;
        point(3) = 2.0*rand_uniform()-1.0;
        if (ublas::norm_2(point) <= 1.0) inside_4sphere++;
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
void boost_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "         Boost uBLAS Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    Demo_Boost_Vector_Creation();
    Demo_Boost_Vector_Arithmetic();
    Demo_Boost_Vector_DotProduct();
    Demo_Boost_Vector_CrossProduct();
    Demo_Boost_Vector_Norms();
    Demo_Boost_Vector_Normalization();
    Demo_Boost_Vector_Geometry();
    Demo_Boost_Vector_OrthogonalParallel();
    Demo_Boost_Vector_Utilities();
    Demo_Boost_Vector_Interpolation();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "Boost uBLAS Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  vector<T>           - Dynamic size vector" << std::endl;
    std::cout << "  bounded_vector<T,N> - Fixed capacity vector" << std::endl;
    std::cout << "  zero_vector<T>      - All zeros" << std::endl;
    std::cout << "  unit_vector<T>      - Unit basis vector" << std::endl;
    std::cout << "  scalar_vector<T>    - All same value" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_Boost_NBody_Simulation();
    Test_Boost_GramSchmidt();
    Test_Boost_KMeansClustering();
    Test_Boost_RayTriangleIntersection();
    Test_Boost_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
