// MML Vector Operations Demo
// Demonstrates vector capabilities of MML (My Math Library)

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Vector/VectorN.h>
#include <mml/base/Vector/VectorTypes2D.h>
#include <mml/base/Vector/VectorTypes3D.h>
#include <mml/base/Vector/VectorTypes4D.h>

using namespace MML;

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_MML_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Dynamic vectors (Vector<double>)
    VectorDbl v_zeros(5);                           // 5 elements, all zeros
    VectorDbl v_filled(5, 3.14);                    // 5 elements, all 3.14
    VectorDbl v_init({1.0, 2.0, 3.0, 4.0, 5.0});    // from initializer list
    
    std::cout << "Dynamic vectors (VectorDbl):" << std::endl;
    std::cout << "  v_zeros (5 zeros):   " << v_zeros << std::endl;
    std::cout << "  v_filled (5 x 3.14): " << v_filled << std::endl;
    std::cout << "  v_init (1..5):       " << v_init << std::endl;
    
    // Fixed-size vectors (VectorN<Real, N>)
    Vec3D v3_a{1.0, 0.0, 0.0};
    Vec3D v3_b{0.0, 1.0, 0.0};
    Vec3D v3_c{1.0, 2.0, 3.0};
    
    std::cout << "\nFixed-size vectors (Vec3D):" << std::endl;
    std::cout << "  v3_a = " << v3_a << std::endl;
    std::cout << "  v3_b = " << v3_b << std::endl;
    std::cout << "  v3_c = " << v3_c << std::endl;
    
    // Cartesian vectors with named components (X, Y, Z)
    Vec3Cart u{3.0, 4.0, 0.0};
    Vec3Cart v{1.0, 2.0, 2.0};
    
    std::cout << "\nCartesian vectors (Vec3Cart):" << std::endl;
    std::cout << "  u = " << u << "  (X=" << u.X() << ", Y=" << u.Y() << ", Z=" << u.Z() << ")" << std::endl;
    std::cout << "  v = " << v << "  (X=" << v.X() << ", Y=" << v.Y() << ", Z=" << v.Z() << ")" << std::endl;
    
    // Unit vectors
    Vec3D unit_x = Vec3D::UnitVector(0);
    Vec3D unit_y = Vec3D::UnitVector(1);
    Vec3D unit_z = Vec3D::UnitVector(2);
    
    std::cout << "\nUnit vectors:" << std::endl;
    std::cout << "  e_x = " << unit_x << std::endl;
    std::cout << "  e_y = " << unit_y << std::endl;
    std::cout << "  e_z = " << unit_z << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_MML_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    Vec3Cart a{1.0, 2.0, 3.0};
    Vec3Cart b{4.0, 5.0, 6.0};
    Real k = 2.5;
    
    std::cout << "a = " << a << std::endl;
    std::cout << "b = " << b << std::endl;
    std::cout << "k = " << k << std::endl;
    
    Vec3Cart sum = a + b;
    Vec3Cart diff = a - b;
    Vec3Cart neg = -a;
    Vec3Cart scaled = a * k;
    Vec3Cart scaled2 = k * a;      // commutative
    Vec3Cart divided = a / k;
    
    std::cout << "\na + b = " << sum << std::endl;
    std::cout << "a - b = " << diff << std::endl;
    std::cout << "-a    = " << neg << std::endl;
    std::cout << "a * k = " << scaled << std::endl;
    std::cout << "k * a = " << scaled2 << std::endl;
    std::cout << "a / k = " << divided << std::endl;
    
    // Compound assignment
    Vec3Cart compound = a;
    compound += b;
    std::cout << "\na += b: " << compound << std::endl;
}

// =========================================================================
// 3. DOT PRODUCT (SCALAR PRODUCT)
// =========================================================================
void Demo_MML_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product (Scalar Product) ---\n" << std::endl;
    
    Vec3Cart p{1.0, 2.0, 3.0};
    Vec3Cart q{4.0, -5.0, 6.0};
    
    // Using operator* (enabled for Cartesian vectors)
    Real dot1 = p * q;
    // Using member function
    Real dot2 = p.ScalarProduct(q);
    
    std::cout << "p = " << p << std::endl;
    std::cout << "q = " << q << std::endl;
    std::cout << "\np · q (operator*)    = " << dot1 << std::endl;
    std::cout << "p.ScalarProduct(q)   = " << dot2 << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT (VECTOR PRODUCT) - 3D only
// =========================================================================
void Demo_MML_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product (Vector Product) ---\n" << std::endl;
    
    Vec3Cart i{1.0, 0.0, 0.0};
    Vec3Cart j{0.0, 1.0, 0.0};
    Vec3Cart k{0.0, 0.0, 1.0};
    
    Vec3Cart i_cross_j = VectorProduct(i, j);
    Vec3Cart j_cross_k = VectorProduct(j, k);
    Vec3Cart k_cross_i = VectorProduct(k, i);
    
    std::cout << "i = " << i << ", j = " << j << ", k = " << k << std::endl;
    std::cout << "\ni × j = " << i_cross_j << "  (should be k)" << std::endl;
    std::cout << "j × k = " << j_cross_k << "  (should be i)" << std::endl;
    std::cout << "k × i = " << k_cross_i << "  (should be j)" << std::endl;
    
    // General cross product
    Vec3Cart r{1.0, 2.0, 3.0};
    Vec3Cart s{4.0, 5.0, 6.0};
    Vec3Cart r_cross_s = VectorProduct(r, s);
    
    std::cout << "\nr = " << r << std::endl;
    std::cout << "s = " << s << std::endl;
    std::cout << "r × s = " << r_cross_s << std::endl;
    std::cout << "Expected: [2*6-3*5, 3*4-1*6, 1*5-2*4] = [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS & MAGNITUDE
// =========================================================================
void Demo_MML_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    Vec3Cart w{3.0, 4.0, 0.0};
    
    std::cout << "w = " << w << std::endl;
    std::cout << "\n||w||_2 (Euclidean/L2): " << w.NormL2() << "  (expected: 5)" << std::endl;
    std::cout << "||w||_1 (Manhattan/L1): " << w.NormL1() << "  (expected: 7)" << std::endl;
    std::cout << "||w||_∞ (Max/L∞):       " << w.NormLInf() << "  (expected: 4)" << std::endl;
    
    // Dynamic vector norms
    VectorDbl dyn_v({1.0, -2.0, 3.0, -4.0});
    std::cout << "\nDynamic vector: " << dyn_v << std::endl;
    std::cout << "||v||_2 = " << dyn_v.NormL2() << std::endl;
    std::cout << "||v||_1 = " << dyn_v.NormL1() << std::endl;
    std::cout << "||v||_∞ = " << dyn_v.NormLInf() << std::endl;
}

// =========================================================================
// 6. NORMALIZATION (UNIT VECTORS)
// =========================================================================
void Demo_MML_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    Vec3Cart to_normalize{3.0, 4.0, 0.0};
    Vec3Cart normalized = to_normalize.Normalized();
    Vec3Cart unit_vec = to_normalize.GetAsUnitVector();
    
    std::cout << "Original:          " << to_normalize << "  (norm = " << to_normalize.NormL2() << ")" << std::endl;
    std::cout << "Normalized():      " << normalized << "  (norm = " << normalized.NormL2() << ")" << std::endl;
    std::cout << "GetAsUnitVector(): " << unit_vec << "  (norm = " << unit_vec.NormL2() << ")" << std::endl;
    
    // Fixed-size VectorN normalization
    Vec3D v3_norm{1.0, 2.0, 2.0};
    Vec3D v3_unit = v3_norm.Normalized();
    
    std::cout << "\nVec3D original:   " << v3_norm << "  (norm = " << v3_norm.NormL2() << ")" << std::endl;
    std::cout << "Vec3D normalized: " << v3_unit << "  (norm = " << v3_unit.NormL2() << ")" << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_MML_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    // Angle between vectors
    Vec3Cart vec1{1.0, 0.0, 0.0};
    Vec3Cart vec2{1.0, 1.0, 0.0};
    Vec3Cart vec3{0.0, 1.0, 0.0};
    
    Real angle_12 = vec1.AngleToVector(vec2);
    Real angle_13 = vec1.AngleToVector(vec3);
    
    std::cout << "vec1 = " << vec1 << std::endl;
    std::cout << "vec2 = " << vec2 << std::endl;
    std::cout << "vec3 = " << vec3 << std::endl;
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / Constants::PI) << "°  (expected: 45°)" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / Constants::PI) << "°  (expected: 90°)" << std::endl;
    
    // Projection: proj_u(v) = (v·u / u·u) * u
    Vec3Cart proj_base{1.0, 0.0, 0.0};
    Vec3Cart proj_vec{3.0, 4.0, 0.0};
    Real proj_scalar = proj_vec.ScalarProduct(proj_base) / proj_base.ScalarProduct(proj_base);
    Vec3Cart projection = proj_base * proj_scalar;
    
    std::cout << "\nProjection of " << proj_vec << " onto " << proj_base << std::endl;
    std::cout << "proj = " << projection << "  (expected: [3, 0, 0])" << std::endl;
    
    // Distance between two points (as vectors from origin)
    Vec3Cart point1{1.0, 2.0, 3.0};
    Vec3Cart point2{4.0, 6.0, 3.0};
    Vec3Cart diff_vec = point2 - point1;
    Real distance = diff_vec.NormL2();
    
    std::cout << "\nDistance from " << point1 << " to " << point2 << std::endl;
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_MML_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    // Orthogonality
    Vec3Cart orth1{1.0, 0.0, 0.0};
    Vec3Cart orth2{0.0, 1.0, 0.0};
    Vec3Cart not_orth{1.0, 1.0, 0.0};
    
    bool is_perp_12 = orth1.IsPerpendicularTo(orth2);
    bool is_perp_1n = orth1.IsPerpendicularTo(not_orth);
    
    std::cout << "orth1 = " << orth1 << ", orth2 = " << orth2 << std::endl;
    std::cout << "orth1 ⊥ orth2? " << (is_perp_12 ? "YES" : "NO") << std::endl;
    std::cout << "orth1 ⊥ not_orth(" << not_orth << ")? " << (is_perp_1n ? "YES" : "NO") << std::endl;
    
    // Parallelism
    Vec3Cart par1{1.0, 2.0, 3.0};
    Vec3Cart par2{2.0, 4.0, 6.0};  // parallel (scalar multiple)
    Vec3Cart par3{1.0, 2.0, 4.0};  // not parallel
    
    bool is_par_12 = par1.IsParallelTo(par2);
    bool is_par_13 = par1.IsParallelTo(par3);
    
    std::cout << "\npar1 = " << par1 << ", par2 = " << par2 << std::endl;
    std::cout << "par1 || par2? " << (is_par_12 ? "YES" : "NO") << std::endl;
    std::cout << "par1 || par3(" << par3 << ")? " << (is_par_13 ? "YES" : "NO") << std::endl;
    
    // Get perpendicular vectors
    Vec3Cart base_vec{1.0, 0.0, 0.0};
    Vec3Cart perp1, perp2;
    base_vec.GetPerpendicularVectors(perp1, perp2);
    
    std::cout << "\nPerpendicular vectors to " << base_vec << ":" << std::endl;
    std::cout << "  perp1 = " << perp1 << std::endl;
    std::cout << "  perp2 = " << perp2 << std::endl;
    std::cout << "  Verify: base · perp1 = " << base_vec.ScalarProduct(perp1) << std::endl;
    std::cout << "  Verify: base · perp2 = " << base_vec.ScalarProduct(perp2) << std::endl;
}

// =========================================================================
// 9. UTILITY CHECKS
// =========================================================================
void Demo_MML_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Checks ---\n" << std::endl;
    
    // Null vector check
    Vec3Cart null_vec{0.0, 0.0, 0.0};
    Vec3Cart non_null{1.0, 0.0, 0.0};
    
    std::cout << "Null vector check:" << std::endl;
    std::cout << "  " << null_vec << " is null? " << (null_vec.isZero() ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null << " is null? " << (non_null.isZero() ? "YES" : "NO") << std::endl;
    
    // Equality with tolerance
    Vec3Cart eq1{1.0, 2.0, 3.0};
    Vec3Cart eq2{1.0 + 1e-10, 2.0, 3.0};  // nearly equal
    Vec3Cart eq3{1.1, 2.0, 3.0};          // not equal
    
    std::cout << "\nEquality with tolerance:" << std::endl;
    std::cout << "  " << eq1 << " ≈ " << eq2 << "? " << (eq1.IsEqualTo(eq2) ? "YES" : "NO") << std::endl;
    std::cout << "  " << eq1 << " ≈ " << eq3 << "? " << (eq1.IsEqualTo(eq3) ? "YES" : "NO") << std::endl;
    
    // Element access
    Vec3Cart access_demo{10.0, 20.0, 30.0};
    std::cout << "\nElement access for " << access_demo << ":" << std::endl;
    std::cout << "  X() = " << access_demo.X() << std::endl;
    std::cout << "  Y() = " << access_demo.Y() << std::endl;
    std::cout << "  Z() = " << access_demo.Z() << std::endl;
    std::cout << "  [0] = " << access_demo[0] << std::endl;
    std::cout << "  [1] = " << access_demo[1] << std::endl;
    std::cout << "  [2] = " << access_demo[2] << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION (LERP)
// =========================================================================
void Demo_MML_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation (Lerp) ---\n" << std::endl;
    
    Vec3Cart start{0.0, 0.0, 0.0};
    Vec3Cart end{10.0, 20.0, 30.0};
    
    std::cout << "Start: " << start << std::endl;
    std::cout << "End:   " << end << std::endl;
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (Real t = 0.0; t <= 1.0; t += 0.25) {
        Vec3Cart lerp = start + (end - start) * t;
        std::cout << "  t = " << t << ": " << lerp << std::endl;
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY GRAVITATIONAL SIMULATION
// =========================================================================
// Simulates N particles under mutual gravitational attraction.
// O(N²) force computation per timestep - excellent for benchmarking.
void Test_MML_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;              // Number of particles
    const int TIMESTEPS = 200;      // Number of simulation steps
    const Real dt = 0.001;          // Time step
    const Real G = 1.0;             // Gravitational constant (normalized)
    const Real SOFTENING = 0.01;    // Softening to avoid singularities
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    // Initialize particles in a spherical distribution
    std::vector<Vec3Cart> positions(N);
    std::vector<Vec3Cart> velocities(N);
    std::vector<Real> masses(N);
    
    // Seed for reproducibility
    std::srand(42);
    auto rand_uniform = []() { return (Real)std::rand() / RAND_MAX; };
    
    for (int i = 0; i < N; ++i) {
        // Random spherical coordinates
        Real r = rand_uniform() * 10.0;
        Real theta = rand_uniform() * Constants::PI;
        Real phi = rand_uniform() * 2.0 * Constants::PI;
        
        positions[i] = Vec3Cart{
            r * std::sin(theta) * std::cos(phi),
            r * std::sin(theta) * std::sin(phi),
            r * std::cos(theta)
        };
        
        // Small initial velocities (tangential for some rotation)
        velocities[i] = Vec3Cart{
            (rand_uniform() - 0.5) * 0.1,
            (rand_uniform() - 0.5) * 0.1,
            (rand_uniform() - 0.5) * 0.1
        };
        
        masses[i] = 0.1 + rand_uniform() * 0.9;  // Mass between 0.1 and 1.0
    }
    
    // Track energy for validation
    auto compute_total_energy = [&]() {
        Real kinetic = 0.0;
        Real potential = 0.0;
        
        for (int i = 0; i < N; ++i) {
            // Kinetic energy: 0.5 * m * v²
            kinetic += 0.5 * masses[i] * (velocities[i] * velocities[i]);
            
            // Potential energy: -G * m_i * m_j / r_ij
            for (int j = i + 1; j < N; ++j) {
                Vec3Cart r_ij = positions[j] - positions[i];
                Real dist = std::sqrt(r_ij * r_ij + SOFTENING * SOFTENING);
                potential -= G * masses[i] * masses[j] / dist;
            }
        }
        return kinetic + potential;
    };
    
    Real initial_energy = compute_total_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Main simulation loop (Velocity Verlet integration)
    std::vector<Vec3Cart> accelerations(N);
    
    // Initial acceleration computation
    for (int i = 0; i < N; ++i) {
        accelerations[i] = Vec3Cart{0.0, 0.0, 0.0};
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            Vec3Cart r_ij = positions[j] - positions[i];
            Real dist_sq = r_ij * r_ij + SOFTENING * SOFTENING;
            Real dist = std::sqrt(dist_sq);
            Real dist_cubed = dist_sq * dist;
            accelerations[i] = accelerations[i] + r_ij * (G * masses[j] / dist_cubed);
        }
    }
    
    // Time evolution
    for (int step = 0; step < TIMESTEPS; ++step) {
        // Update positions: x(t+dt) = x(t) + v(t)*dt + 0.5*a(t)*dt²
        for (int i = 0; i < N; ++i) {
            positions[i] = positions[i] + velocities[i] * dt + accelerations[i] * (0.5 * dt * dt);
        }
        
        // Store old accelerations and compute new ones
        std::vector<Vec3Cart> old_accelerations = accelerations;
        
        for (int i = 0; i < N; ++i) {
            accelerations[i] = Vec3Cart{0.0, 0.0, 0.0};
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                Vec3Cart r_ij = positions[j] - positions[i];
                Real dist_sq = r_ij * r_ij + SOFTENING * SOFTENING;
                Real dist = std::sqrt(dist_sq);
                Real dist_cubed = dist_sq * dist;
                accelerations[i] = accelerations[i] + r_ij * (G * masses[j] / dist_cubed);
            }
        }
        
        // Update velocities: v(t+dt) = v(t) + 0.5*(a(t) + a(t+dt))*dt
        for (int i = 0; i < N; ++i) {
            velocities[i] = velocities[i] + (old_accelerations[i] + accelerations[i]) * (0.5 * dt);
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    Real final_energy = compute_total_energy();
    Real energy_drift = std::abs((final_energy - initial_energy) / initial_energy) * 100.0;
    
    // Compute center of mass
    Vec3Cart center_of_mass{0.0, 0.0, 0.0};
    Real total_mass = 0.0;
    for (int i = 0; i < N; ++i) {
        center_of_mass = center_of_mass + positions[i] * masses[i];
        total_mass += masses[i];
    }
    center_of_mass = center_of_mass / total_mass;
    
    std::cout << "Simulation completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Total force calculations: " << (long long)N * N * TIMESTEPS << std::endl;
    std::cout << "Initial energy: " << initial_energy << std::endl;
    std::cout << "Final energy:   " << final_energy << std::endl;
    std::cout << "Energy drift:   " << energy_drift << "%" << std::endl;
    std::cout << "Center of mass: " << center_of_mass << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: GRAM-SCHMIDT ORTHONORMALIZATION
// =========================================================================
// Orthonormalizes a large set of vectors using the modified Gram-Schmidt process.
// Tests: dot product, norms, normalization, arithmetic at scale.
void Test_MML_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const int DIM = 100;            // Vector dimension
    const int NUM_VECTORS = 100;    // Number of vectors to orthonormalize
    const int ITERATIONS = 50;      // Repeat for timing
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    std::cout << "Running " << ITERATIONS << " iterations for timing..." << std::endl;
    
    std::srand(123);
    auto rand_uniform = []() { return (Real)std::rand() / RAND_MAX - 0.5; };
    
    // Generate random vectors
    std::vector<VectorDbl> original_vectors(NUM_VECTORS);
    for (int i = 0; i < NUM_VECTORS; ++i) {
        original_vectors[i] = VectorDbl(DIM);
        for (int j = 0; j < DIM; ++j) {
            original_vectors[i][j] = rand_uniform();
        }
    }
    
    std::vector<VectorDbl> orthonormal;
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal.clear();
        orthonormal.reserve(NUM_VECTORS);
        
        for (int i = 0; i < NUM_VECTORS; ++i) {
            VectorDbl v = original_vectors[i];
            
            // Subtract projections onto all previous orthonormal vectors
            for (int j = 0; j < (int)orthonormal.size(); ++j) {
                // proj = (v · u_j) * u_j
                Real dot = 0.0;
                for (int k = 0; k < DIM; ++k) {
                    dot += v[k] * orthonormal[j][k];
                }
                for (int k = 0; k < DIM; ++k) {
                    v[k] -= dot * orthonormal[j][k];
                }
            }
            
            // Normalize
            Real norm = v.NormL2();
            if (norm > 1e-10) {
                for (int k = 0; k < DIM; ++k) {
                    v[k] /= norm;
                }
                orthonormal.push_back(v);
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    // Verify orthonormality
    Real max_dot_error = 0.0;
    Real max_norm_error = 0.0;
    
    for (int i = 0; i < (int)orthonormal.size(); ++i) {
        Real norm = orthonormal[i].NormL2();
        max_norm_error = std::max(max_norm_error, std::abs(norm - 1.0));
        
        for (int j = i + 1; j < (int)orthonormal.size(); ++j) {
            Real dot = 0.0;
            for (int k = 0; k < DIM; ++k) {
                dot += orthonormal[i][k] * orthonormal[j][k];
            }
            max_dot_error = std::max(max_dot_error, std::abs(dot));
        }
    }
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Vectors orthonormalized: " << orthonormal.size() << " / " << NUM_VECTORS << std::endl;
    std::cout << "Max orthogonality error (should be ~0): " << max_dot_error << std::endl;
    std::cout << "Max norm error (should be ~0):          " << max_norm_error << std::endl;
    std::cout << "Total dot products computed: " << (long long)ITERATIONS * NUM_VECTORS * (NUM_VECTORS - 1) / 2 * DIM << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS CLUSTERING
// =========================================================================
// Clusters many 3D points using k-means algorithm.
// Tests: distance calculations, vector averaging, iteration.
void Test_MML_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;   // Number of data points
    const int K = 20;               // Number of clusters
    const int MAX_ITERATIONS = 100; // Maximum iterations
    const Real TOLERANCE = 1e-6;    // Convergence tolerance
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    std::srand(456);
    auto rand_uniform = []() { return (Real)std::rand() / RAND_MAX; };
    
    // Generate points in K natural clusters (for testing)
    std::vector<Vec3Cart> points(NUM_POINTS);
    std::vector<Vec3Cart> true_centers(K);
    
    // Create true cluster centers
    for (int i = 0; i < K; ++i) {
        true_centers[i] = Vec3Cart{
            rand_uniform() * 100.0,
            rand_uniform() * 100.0,
            rand_uniform() * 100.0
        };
    }
    
    // Generate points around cluster centers
    for (int i = 0; i < NUM_POINTS; ++i) {
        int cluster = i % K;
        points[i] = Vec3Cart{
            true_centers[cluster].X() + (rand_uniform() - 0.5) * 10.0,
            true_centers[cluster].Y() + (rand_uniform() - 0.5) * 10.0,
            true_centers[cluster].Z() + (rand_uniform() - 0.5) * 10.0
        };
    }
    
    // Initialize centroids randomly from data points
    std::vector<Vec3Cart> centroids(K);
    for (int i = 0; i < K; ++i) {
        centroids[i] = points[std::rand() % NUM_POINTS];
    }
    
    std::vector<int> assignments(NUM_POINTS);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    int iterations = 0;
    Real prev_total_dist = std::numeric_limits<Real>::max();
    
    for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
        iterations++;
        Real total_dist = 0.0;
        
        // Assignment step: assign each point to nearest centroid
        for (int i = 0; i < NUM_POINTS; ++i) {
            Real min_dist = std::numeric_limits<Real>::max();
            int best_cluster = 0;
            
            for (int j = 0; j < K; ++j) {
                Vec3Cart diff = points[i] - centroids[j];
                Real dist_sq = diff * diff;  // Squared distance (faster)
                if (dist_sq < min_dist) {
                    min_dist = dist_sq;
                    best_cluster = j;
                }
            }
            
            assignments[i] = best_cluster;
            total_dist += std::sqrt(min_dist);
        }
        
        // Check convergence
        if (std::abs(total_dist - prev_total_dist) < TOLERANCE) {
            break;
        }
        prev_total_dist = total_dist;
        
        // Update step: compute new centroids
        std::vector<Vec3Cart> new_centroids(K, Vec3Cart{0.0, 0.0, 0.0});
        std::vector<int> counts(K, 0);
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            int cluster = assignments[i];
            new_centroids[cluster] = new_centroids[cluster] + points[i];
            counts[cluster]++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts[j] > 0) {
                centroids[j] = new_centroids[j] / (Real)counts[j];
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    // Compute final statistics
    Real total_inertia = 0.0;
    std::vector<int> cluster_sizes(K, 0);
    
    for (int i = 0; i < NUM_POINTS; ++i) {
        Vec3Cart diff = points[i] - centroids[assignments[i]];
        total_inertia += diff * diff;
        cluster_sizes[assignments[i]]++;
    }
    
    std::cout << "Converged in " << iterations << " iterations" << std::endl;
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Total inertia (sum of squared distances): " << total_inertia << std::endl;
    std::cout << "Distance calculations: " << (long long)iterations * NUM_POINTS * K << std::endl;
    
    // Show cluster sizes
    std::cout << "Cluster sizes: ";
    for (int j = 0; j < K; ++j) {
        std::cout << cluster_sizes[j] << " ";
    }
    std::cout << std::endl;
}

// =========================================================================
// ADVANCED TEST 4: RAY-TRIANGLE INTERSECTION BATCH TEST
// =========================================================================
// Tests millions of ray-triangle intersections using Möller–Trumbore algorithm.
// Tests: cross product, dot product, vector arithmetic intensively.
void Test_MML_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection (Möller-Trumbore) ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const Real EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    std::cout << "Total intersection tests: " << (long long)NUM_RAYS * NUM_TRIANGLES << std::endl;
    
    std::srand(789);
    auto rand_uniform = []() { return (Real)std::rand() / RAND_MAX; };
    
    // Generate random triangles
    struct Triangle {
        Vec3Cart v0, v1, v2;
    };
    std::vector<Triangle> triangles(NUM_TRIANGLES);
    
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        Vec3Cart center{
            rand_uniform() * 100.0 - 50.0,
            rand_uniform() * 100.0 - 50.0,
            rand_uniform() * 100.0 - 50.0
        };
        Real size = 1.0 + rand_uniform() * 5.0;
        
        triangles[i].v0 = center + Vec3Cart{rand_uniform() * size, rand_uniform() * size, rand_uniform() * size};
        triangles[i].v1 = center + Vec3Cart{rand_uniform() * size, rand_uniform() * size, rand_uniform() * size};
        triangles[i].v2 = center + Vec3Cart{rand_uniform() * size, rand_uniform() * size, rand_uniform() * size};
    }
    
    // Generate random rays
    struct Ray {
        Vec3Cart origin;
        Vec3Cart direction;
    };
    std::vector<Ray> rays(NUM_RAYS);
    
    for (int i = 0; i < NUM_RAYS; ++i) {
        rays[i].origin = Vec3Cart{
            rand_uniform() * 200.0 - 100.0,
            rand_uniform() * 200.0 - 100.0,
            rand_uniform() * 200.0 - 100.0
        };
        Vec3Cart dir{
            rand_uniform() - 0.5,
            rand_uniform() - 0.5,
            rand_uniform() - 0.5
        };
        rays[i].direction = dir.GetAsUnitVector();
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    Real total_t = 0.0;  // Sum of hit distances (to prevent optimization)
    
    // Möller–Trumbore intersection algorithm
    for (int r = 0; r < NUM_RAYS; ++r) {
        const Vec3Cart& ray_origin = rays[r].origin;
        const Vec3Cart& ray_dir = rays[r].direction;
        
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            const Vec3Cart& v0 = triangles[t].v0;
            const Vec3Cart& v1 = triangles[t].v1;
            const Vec3Cart& v2 = triangles[t].v2;
            
            // Edge vectors
            Vec3Cart edge1 = v1 - v0;
            Vec3Cart edge2 = v2 - v0;
            
            // Begin calculating determinant
            Vec3Cart h = VectorProduct(ray_dir, edge2);
            Real a = edge1 * h;  // dot product
            
            // Ray is parallel to triangle
            if (std::abs(a) < EPSILON) continue;
            
            Real f = 1.0 / a;
            Vec3Cart s = ray_origin - v0;
            Real u = f * (s * h);
            
            // Check u bounds
            if (u < 0.0 || u > 1.0) continue;
            
            Vec3Cart q = VectorProduct(s, edge1);
            Real v = f * (ray_dir * q);
            
            // Check v bounds and u+v <= 1
            if (v < 0.0 || u + v > 1.0) continue;
            
            // Compute t (distance along ray)
            Real t_hit = f * (edge2 * q);
            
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
    std::cout << "Hit rate: " << (100.0 * hit_count / ((long long)NUM_RAYS * NUM_TRIANGLES)) << "%" << std::endl;
    std::cout << "Average hit distance: " << (hit_count > 0 ? total_t / hit_count : 0.0) << std::endl;
    std::cout << "Cross products computed: " << (long long)NUM_RAYS * NUM_TRIANGLES * 2 << std::endl;
    std::cout << "Dot products computed: " << (long long)NUM_RAYS * NUM_TRIANGLES * 5 << std::endl;
}

// =========================================================================
// ADVANCED TEST 5: MONTE CARLO SPHERE VOLUME & PI ESTIMATION
// =========================================================================
// Uses random vectors to estimate volumes and π through Monte Carlo integration.
// Tests: norms, random vector generation, geometric tests at massive scale.
void Test_MML_MonteCarloIntegration()
{
    std::cout << "\n--- Advanced Test 5: Monte Carlo Integration ---\n" << std::endl;
    
    const long long NUM_SAMPLES = 50000000;  // 50 million samples
    
    std::cout << "Running Monte Carlo integration with " << NUM_SAMPLES << " samples..." << std::endl;
    
    std::srand(101112);
    auto rand_uniform = []() { return (Real)std::rand() / RAND_MAX; };
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Test 1: Estimate π using unit circle (2D)
    long long inside_circle = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vec2Cart point{rand_uniform(), rand_uniform()};
        if (point.NormL2() <= 1.0) {
            inside_circle++;
        }
    }
    Real pi_estimate_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // Test 2: Estimate sphere volume (4/3 π for unit sphere) using 3D
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vec3Cart point{
            2.0 * rand_uniform() - 1.0,
            2.0 * rand_uniform() - 1.0,
            2.0 * rand_uniform() - 1.0
        };
        if (point.NormL2() <= 1.0) {
            inside_sphere++;
        }
    }
    // Volume of unit sphere = (inside/total) * volume of bounding cube (2³ = 8)
    Real sphere_volume = 8.0 * inside_sphere / NUM_SAMPLES;
    Real pi_from_sphere = sphere_volume * 3.0 / 4.0;
    
    // Test 3: Estimate volume of 4D hypersphere (π²/2 for unit 4-sphere)
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vec4D point{
            2.0 * rand_uniform() - 1.0,
            2.0 * rand_uniform() - 1.0,
            2.0 * rand_uniform() - 1.0,
            2.0 * rand_uniform() - 1.0
        };
        if (point.NormL2() <= 1.0) {
            inside_4sphere++;
        }
    }
    Real hypersphere_volume = 16.0 * inside_4sphere / NUM_SAMPLES;  // Bounding hypercube is 2⁴ = 16
    // V_4 = π²/2 * r⁴, so π² = 2 * V_4 for unit sphere
    Real pi_sq_estimate = 2.0 * hypersphere_volume;
    Real pi_from_4sphere = std::sqrt(pi_sq_estimate);
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << std::endl;
    
    std::cout << "π estimation from 2D circle:     " << std::setprecision(10) << pi_estimate_2d << std::endl;
    std::cout << "π estimation from 3D sphere:     " << pi_from_sphere << std::endl;
    std::cout << "π estimation from 4D hypersphere:" << pi_from_4sphere << std::endl;
    std::cout << "Actual π:                        " << Constants::PI << std::endl;
    std::cout << std::endl;
    
    std::cout << "Estimated unit sphere volume:    " << sphere_volume << std::endl;
    std::cout << "Actual unit sphere volume (4π/3):" << (4.0 * Constants::PI / 3.0) << std::endl;
    std::cout << std::endl;
    
    std::cout << "Estimated 4D hypersphere volume: " << hypersphere_volume << std::endl;
    std::cout << "Actual 4D hypersphere (π²/2):    " << (Constants::PI * Constants::PI / 2.0) << std::endl;
    std::cout << std::endl;
    
    std::cout << "Total norm calculations: " << 3 * NUM_SAMPLES << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void mml_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "           MML Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    // Basic demonstrations (quick)
    Demo_MML_Vector_Creation();
    Demo_MML_Vector_Arithmetic();
    Demo_MML_Vector_DotProduct();
    Demo_MML_Vector_CrossProduct();
    Demo_MML_Vector_Norms();
    Demo_MML_Vector_Normalization();
    Demo_MML_Vector_Geometry();
    Demo_MML_Vector_OrthogonalParallel();
    Demo_MML_Vector_Utilities();
    Demo_MML_Vector_Interpolation();

    // Summary of basic operations
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "MML Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  Vector<T>     - Dynamic size, heap allocated" << std::endl;
    std::cout << "  VectorN<T,N>  - Fixed size, stack allocated" << std::endl;
    std::cout << "  Vec2Cart      - 2D Cartesian with X(), Y()" << std::endl;
    std::cout << "  Vec3Cart      - 3D Cartesian with X(), Y(), Z()" << std::endl;
    std::cout << "  Vec2Polar     - 2D Polar with R(), Phi()" << std::endl;
    std::cout << "  Vec3Spherical - 3D Spherical with R(), Theta(), Phi()" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    // Advanced computational tests (intensive)
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_MML_NBody_Simulation();
    Test_MML_GramSchmidt();
    Test_MML_KMeansClustering();
    Test_MML_RayTriangleIntersection();
    Test_MML_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
