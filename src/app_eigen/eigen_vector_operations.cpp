// Eigen Vector Operations Demo
// Demonstrates vector capabilities of Eigen library

#define _USE_MATH_DEFINES  // Required for M_PI on Windows - must be before any includes
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>

#include <Eigen/Dense>
#include <Eigen/Geometry>

using namespace Eigen;

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Eigen_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Dynamic vectors (VectorXd)
    VectorXd v_zeros = VectorXd::Zero(5);           // 5 elements, all zeros
    VectorXd v_ones = VectorXd::Ones(5);            // 5 elements, all ones
    VectorXd v_const = VectorXd::Constant(5, 3.14); // 5 elements, all 3.14
    VectorXd v_init(5);
    v_init << 1.0, 2.0, 3.0, 4.0, 5.0;              // comma initialization
    
    std::cout << "Dynamic vectors (VectorXd):" << std::endl;
    std::cout << "  v_zeros:  " << v_zeros.transpose() << std::endl;
    std::cout << "  v_ones:   " << v_ones.transpose() << std::endl;
    std::cout << "  v_const:  " << v_const.transpose() << std::endl;
    std::cout << "  v_init:   " << v_init.transpose() << std::endl;
    
    // Fixed-size vectors (Vector3d, Vector4d)
    Vector3d v3_a(1.0, 0.0, 0.0);
    Vector3d v3_b(0.0, 1.0, 0.0);
    Vector3d v3_c(1.0, 2.0, 3.0);
    
    std::cout << "\nFixed-size vectors (Vector3d):" << std::endl;
    std::cout << "  v3_a = " << v3_a.transpose() << std::endl;
    std::cout << "  v3_b = " << v3_b.transpose() << std::endl;
    std::cout << "  v3_c = " << v3_c.transpose() << std::endl;
    
    // Unit vectors
    Vector3d unit_x = Vector3d::UnitX();
    Vector3d unit_y = Vector3d::UnitY();
    Vector3d unit_z = Vector3d::UnitZ();
    
    std::cout << "\nUnit vectors:" << std::endl;
    std::cout << "  e_x = " << unit_x.transpose() << std::endl;
    std::cout << "  e_y = " << unit_y.transpose() << std::endl;
    std::cout << "  e_z = " << unit_z.transpose() << std::endl;
    
    // Random vectors
    Vector3d v_random = Vector3d::Random();
    std::cout << "\nRandom vector: " << v_random.transpose() << std::endl;
    
    // LinSpaced for sequences
    VectorXd v_linspace = VectorXd::LinSpaced(5, 0.0, 1.0);
    std::cout << "LinSpaced(5, 0, 1): " << v_linspace.transpose() << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Eigen_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    Vector3d a(1.0, 2.0, 3.0);
    Vector3d b(4.0, 5.0, 6.0);
    double k = 2.5;
    
    std::cout << "a = " << a.transpose() << std::endl;
    std::cout << "b = " << b.transpose() << std::endl;
    std::cout << "k = " << k << std::endl;
    
    Vector3d sum = a + b;
    Vector3d diff = a - b;
    Vector3d neg = -a;
    Vector3d scaled = a * k;
    Vector3d scaled2 = k * a;      // commutative
    Vector3d divided = a / k;
    
    std::cout << "\na + b = " << sum.transpose() << std::endl;
    std::cout << "a - b = " << diff.transpose() << std::endl;
    std::cout << "-a    = " << neg.transpose() << std::endl;
    std::cout << "a * k = " << scaled.transpose() << std::endl;
    std::cout << "k * a = " << scaled2.transpose() << std::endl;
    std::cout << "a / k = " << divided.transpose() << std::endl;
    
    // Compound assignment
    Vector3d compound = a;
    compound += b;
    std::cout << "\na += b: " << compound.transpose() << std::endl;
    
    // Coefficient-wise operations
    Vector3d cwise_prod = a.cwiseProduct(b);
    Vector3d cwise_quot = a.cwiseQuotient(b);
    std::cout << "\na .* b (cwiseProduct): " << cwise_prod.transpose() << std::endl;
    std::cout << "a ./ b (cwiseQuotient): " << cwise_quot.transpose() << std::endl;
}

// =========================================================================
// 3. DOT PRODUCT (SCALAR PRODUCT)
// =========================================================================
void Demo_Eigen_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product (Scalar Product) ---\n" << std::endl;
    
    Vector3d p(1.0, 2.0, 3.0);
    Vector3d q(4.0, -5.0, 6.0);
    
    // Using .dot() method
    double dot1 = p.dot(q);
    // Using transpose multiplication (row * column)
    double dot2 = (p.transpose() * q)(0, 0);
    
    std::cout << "p = " << p.transpose() << std::endl;
    std::cout << "q = " << q.transpose() << std::endl;
    std::cout << "\np.dot(q)           = " << dot1 << std::endl;
    std::cout << "p.transpose() * q  = " << dot2 << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT (VECTOR PRODUCT) - 3D only
// =========================================================================
void Demo_Eigen_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product (Vector Product) ---\n" << std::endl;
    
    Vector3d i = Vector3d::UnitX();
    Vector3d j = Vector3d::UnitY();
    Vector3d k = Vector3d::UnitZ();
    
    Vector3d i_cross_j = i.cross(j);
    Vector3d j_cross_k = j.cross(k);
    Vector3d k_cross_i = k.cross(i);
    
    std::cout << "i = " << i.transpose() << ", j = " << j.transpose() << ", k = " << k.transpose() << std::endl;
    std::cout << "\ni × j = " << i_cross_j.transpose() << "  (should be k)" << std::endl;
    std::cout << "j × k = " << j_cross_k.transpose() << "  (should be i)" << std::endl;
    std::cout << "k × i = " << k_cross_i.transpose() << "  (should be j)" << std::endl;
    
    // General cross product
    Vector3d r(1.0, 2.0, 3.0);
    Vector3d s(4.0, 5.0, 6.0);
    Vector3d r_cross_s = r.cross(s);
    
    std::cout << "\nr = " << r.transpose() << std::endl;
    std::cout << "s = " << s.transpose() << std::endl;
    std::cout << "r × s = " << r_cross_s.transpose() << std::endl;
    std::cout << "Expected: [2*6-3*5, 3*4-1*6, 1*5-2*4] = [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS & MAGNITUDE
// =========================================================================
void Demo_Eigen_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    Vector3d w(3.0, 4.0, 0.0);
    
    std::cout << "w = " << w.transpose() << std::endl;
    std::cout << "\n||w||_2 (Euclidean/L2): " << w.norm() << "  (expected: 5)" << std::endl;
    std::cout << "||w||_2 squared:        " << w.squaredNorm() << "  (expected: 25)" << std::endl;
    std::cout << "||w||_1 (Manhattan/L1): " << w.lpNorm<1>() << "  (expected: 7)" << std::endl;
    std::cout << "||w||_∞ (Max/L∞):       " << w.lpNorm<Infinity>() << "  (expected: 4)" << std::endl;
    
    // Dynamic vector norms
    VectorXd dyn_v(4);
    dyn_v << 1.0, -2.0, 3.0, -4.0;
    std::cout << "\nDynamic vector: " << dyn_v.transpose() << std::endl;
    std::cout << "||v||_2 = " << dyn_v.norm() << std::endl;
    std::cout << "||v||_1 = " << dyn_v.lpNorm<1>() << std::endl;
    std::cout << "||v||_∞ = " << dyn_v.lpNorm<Infinity>() << std::endl;
    
    // Other norms
    std::cout << "||v||_3 = " << dyn_v.lpNorm<3>() << std::endl;
}

// =========================================================================
// 6. NORMALIZATION (UNIT VECTORS)
// =========================================================================
void Demo_Eigen_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    Vector3d to_normalize(3.0, 4.0, 0.0);
    Vector3d normalized = to_normalize.normalized();
    
    std::cout << "Original:     " << to_normalize.transpose() << "  (norm = " << to_normalize.norm() << ")" << std::endl;
    std::cout << "normalized(): " << normalized.transpose() << "  (norm = " << normalized.norm() << ")" << std::endl;
    
    // In-place normalization
    Vector3d to_normalize_inplace(1.0, 2.0, 2.0);
    std::cout << "\nBefore normalize(): " << to_normalize_inplace.transpose() << "  (norm = " << to_normalize_inplace.norm() << ")" << std::endl;
    to_normalize_inplace.normalize();  // modifies in place
    std::cout << "After normalize():  " << to_normalize_inplace.transpose() << "  (norm = " << to_normalize_inplace.norm() << ")" << std::endl;
    
    // stableNormalized for numerical stability
    Vector3d small_vec(1e-200, 2e-200, 2e-200);
    std::cout << "\nSmall vector: " << small_vec.transpose() << std::endl;
    std::cout << "stableNormalized(): " << small_vec.stableNormalized().transpose() << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_Eigen_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    // Angle between vectors using dot product: cos(θ) = (a·b) / (|a||b|)
    Vector3d vec1(1.0, 0.0, 0.0);
    Vector3d vec2(1.0, 1.0, 0.0);
    Vector3d vec3(0.0, 1.0, 0.0);
    
    double cos_angle_12 = vec1.normalized().dot(vec2.normalized());
    double cos_angle_13 = vec1.normalized().dot(vec3.normalized());
    double angle_12 = std::acos(cos_angle_12);
    double angle_13 = std::acos(cos_angle_13);
    
    std::cout << "vec1 = " << vec1.transpose() << std::endl;
    std::cout << "vec2 = " << vec2.transpose() << std::endl;
    std::cout << "vec3 = " << vec3.transpose() << std::endl;
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / M_PI) << "°  (expected: 45°)" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / M_PI) << "°  (expected: 90°)" << std::endl;
    
    // Projection: proj_u(v) = (v·u / u·u) * u
    Vector3d proj_base(1.0, 0.0, 0.0);
    Vector3d proj_vec(3.0, 4.0, 0.0);
    Vector3d projection = (proj_vec.dot(proj_base) / proj_base.squaredNorm()) * proj_base;
    
    std::cout << "\nProjection of " << proj_vec.transpose() << " onto " << proj_base.transpose() << std::endl;
    std::cout << "proj = " << projection.transpose() << "  (expected: [3, 0, 0])" << std::endl;
    
    // Distance between two points
    Vector3d point1(1.0, 2.0, 3.0);
    Vector3d point2(4.0, 6.0, 3.0);
    double distance = (point2 - point1).norm();
    
    std::cout << "\nDistance from " << point1.transpose() << " to " << point2.transpose() << std::endl;
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_Eigen_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    const double TOL = 1e-10;
    
    // Orthogonality: dot product == 0
    Vector3d orth1(1.0, 0.0, 0.0);
    Vector3d orth2(0.0, 1.0, 0.0);
    Vector3d not_orth(1.0, 1.0, 0.0);
    
    bool is_perp_12 = std::abs(orth1.dot(orth2)) < TOL;
    bool is_perp_1n = std::abs(orth1.dot(not_orth)) < TOL;
    
    std::cout << "orth1 = " << orth1.transpose() << ", orth2 = " << orth2.transpose() << std::endl;
    std::cout << "orth1 ⊥ orth2? " << (is_perp_12 ? "YES" : "NO") << " (dot = " << orth1.dot(orth2) << ")" << std::endl;
    std::cout << "orth1 ⊥ not_orth? " << (is_perp_1n ? "YES" : "NO") << " (dot = " << orth1.dot(not_orth) << ")" << std::endl;
    
    // Parallelism: cross product == 0 (or normalized dot == ±1)
    Vector3d par1(1.0, 2.0, 3.0);
    Vector3d par2(2.0, 4.0, 6.0);  // parallel (scalar multiple)
    Vector3d par3(1.0, 2.0, 4.0);  // not parallel
    
    bool is_par_12 = par1.cross(par2).norm() < TOL;
    bool is_par_13 = par1.cross(par3).norm() < TOL;
    
    std::cout << "\npar1 = " << par1.transpose() << ", par2 = " << par2.transpose() << std::endl;
    std::cout << "par1 || par2? " << (is_par_12 ? "YES" : "NO") << " (cross norm = " << par1.cross(par2).norm() << ")" << std::endl;
    std::cout << "par1 || par3? " << (is_par_13 ? "YES" : "NO") << " (cross norm = " << par1.cross(par3).norm() << ")" << std::endl;
    
    // Generate perpendicular vectors using cross product
    Vector3d base_vec(1.0, 0.0, 0.0);
    Vector3d arbitrary(0.0, 1.0, 0.0);
    Vector3d perp1 = base_vec.cross(arbitrary).normalized();
    Vector3d perp2 = base_vec.cross(perp1).normalized();
    
    std::cout << "\nPerpendicular vectors to " << base_vec.transpose() << ":" << std::endl;
    std::cout << "  perp1 = " << perp1.transpose() << std::endl;
    std::cout << "  perp2 = " << perp2.transpose() << std::endl;
    std::cout << "  Verify: base · perp1 = " << base_vec.dot(perp1) << std::endl;
    std::cout << "  Verify: base · perp2 = " << base_vec.dot(perp2) << std::endl;
}

// =========================================================================
// 9. UTILITY OPERATIONS
// =========================================================================
void Demo_Eigen_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Operations ---\n" << std::endl;
    
    // Null vector check
    Vector3d null_vec = Vector3d::Zero();
    Vector3d non_null(1.0, 0.0, 0.0);
    
    std::cout << "Null vector check:" << std::endl;
    std::cout << "  " << null_vec.transpose() << " is null? " << (null_vec.isZero() ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null.transpose() << " is null? " << (non_null.isZero() ? "YES" : "NO") << std::endl;
    
    // Approximate equality
    Vector3d eq1(1.0, 2.0, 3.0);
    Vector3d eq2(1.0 + 1e-10, 2.0, 3.0);  // nearly equal
    Vector3d eq3(1.1, 2.0, 3.0);          // not equal
    
    std::cout << "\nApproximate equality:" << std::endl;
    std::cout << "  " << eq1.transpose() << " ≈ " << eq2.transpose() << "? " << (eq1.isApprox(eq2) ? "YES" : "NO") << std::endl;
    std::cout << "  " << eq1.transpose() << " ≈ " << eq3.transpose() << "? " << (eq1.isApprox(eq3) ? "YES" : "NO") << std::endl;
    
    // Element access
    Vector3d access_demo(10.0, 20.0, 30.0);
    std::cout << "\nElement access for " << access_demo.transpose() << ":" << std::endl;
    std::cout << "  x() = " << access_demo.x() << std::endl;
    std::cout << "  y() = " << access_demo.y() << std::endl;
    std::cout << "  z() = " << access_demo.z() << std::endl;
    std::cout << "  [0] = " << access_demo[0] << std::endl;
    std::cout << "  (1) = " << access_demo(1) << std::endl;
    
    // Min, max, sum, mean
    VectorXd stats_vec(5);
    stats_vec << 3.0, 1.0, 4.0, 1.0, 5.0;
    std::cout << "\nStatistics for " << stats_vec.transpose() << ":" << std::endl;
    std::cout << "  min  = " << stats_vec.minCoeff() << std::endl;
    std::cout << "  max  = " << stats_vec.maxCoeff() << std::endl;
    std::cout << "  sum  = " << stats_vec.sum() << std::endl;
    std::cout << "  mean = " << stats_vec.mean() << std::endl;
    std::cout << "  prod = " << stats_vec.prod() << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION (LERP)
// =========================================================================
void Demo_Eigen_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation (Lerp) ---\n" << std::endl;
    
    Vector3d start(0.0, 0.0, 0.0);
    Vector3d end(10.0, 20.0, 30.0);
    
    std::cout << "Start: " << start.transpose() << std::endl;
    std::cout << "End:   " << end.transpose() << std::endl;
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        Vector3d lerp = start + (end - start) * t;
        // Alternative: lerp = (1-t) * start + t * end;
        std::cout << "  t = " << t << ": " << lerp.transpose() << std::endl;
    }
    
    // Spherical linear interpolation (slerp) using Quaternion
    std::cout << "\nSpherical interpolation (quaternion slerp):" << std::endl;
    Quaterniond q1 = Quaterniond::Identity();
    Quaterniond q2(AngleAxisd(M_PI/2, Vector3d::UnitZ()));  // 90° around Z
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        Quaterniond q_interp = q1.slerp(t, q2);
        Vector3d axis;
        double angle;
        AngleAxisd aa(q_interp);
        std::cout << "  t = " << t << ": angle = " << (aa.angle() * 180.0 / M_PI) << "°" << std::endl;
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY GRAVITATIONAL SIMULATION
// =========================================================================
void Test_Eigen_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;
    const int TIMESTEPS = 200;
    const double dt = 0.001;
    const double G = 1.0;
    const double SOFTENING = 0.01;
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    // Use Eigen's Matrix to store all positions/velocities as columns
    Matrix3Xd positions(3, N);
    Matrix3Xd velocities(3, N);
    VectorXd masses(N);
    
    std::srand(42);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    for (int i = 0; i < N; ++i) {
        double r = rand_uniform() * 10.0;
        double theta = rand_uniform() * M_PI;
        double phi = rand_uniform() * 2.0 * M_PI;
        
        positions.col(i) = Vector3d(
            r * std::sin(theta) * std::cos(phi),
            r * std::sin(theta) * std::sin(phi),
            r * std::cos(theta)
        );
        
        velocities.col(i) = Vector3d(
            (rand_uniform() - 0.5) * 0.1,
            (rand_uniform() - 0.5) * 0.1,
            (rand_uniform() - 0.5) * 0.1
        );
        
        masses(i) = 0.1 + rand_uniform() * 0.9;
    }
    
    auto compute_total_energy = [&]() {
        double kinetic = 0.0;
        double potential = 0.0;
        
        for (int i = 0; i < N; ++i) {
            kinetic += 0.5 * masses(i) * velocities.col(i).squaredNorm();
            for (int j = i + 1; j < N; ++j) {
                double dist = std::sqrt((positions.col(j) - positions.col(i)).squaredNorm() + SOFTENING * SOFTENING);
                potential -= G * masses(i) * masses(j) / dist;
            }
        }
        return kinetic + potential;
    };
    
    double initial_energy = compute_total_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    Matrix3Xd accelerations = Matrix3Xd::Zero(3, N);
    
    // Initial acceleration
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            Vector3d r_ij = positions.col(j) - positions.col(i);
            double dist_sq = r_ij.squaredNorm() + SOFTENING * SOFTENING;
            double dist_cubed = dist_sq * std::sqrt(dist_sq);
            accelerations.col(i) += r_ij * (G * masses(j) / dist_cubed);
        }
    }
    
    for (int step = 0; step < TIMESTEPS; ++step) {
        positions += velocities * dt + accelerations * (0.5 * dt * dt);
        
        Matrix3Xd old_accelerations = accelerations;
        accelerations.setZero();
        
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                Vector3d r_ij = positions.col(j) - positions.col(i);
                double dist_sq = r_ij.squaredNorm() + SOFTENING * SOFTENING;
                double dist_cubed = dist_sq * std::sqrt(dist_sq);
                accelerations.col(i) += r_ij * (G * masses(j) / dist_cubed);
            }
        }
        
        velocities += (old_accelerations + accelerations) * (0.5 * dt);
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double final_energy = compute_total_energy();
    double energy_drift = std::abs((final_energy - initial_energy) / initial_energy) * 100.0;
    
    Vector3d center_of_mass = (positions.array().rowwise() * masses.transpose().array()).rowwise().sum() / masses.sum();
    
    std::cout << "Simulation completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Total force calculations: " << (long long)N * N * TIMESTEPS << std::endl;
    std::cout << "Initial energy: " << initial_energy << std::endl;
    std::cout << "Final energy:   " << final_energy << std::endl;
    std::cout << "Energy drift:   " << energy_drift << "%" << std::endl;
    std::cout << "Center of mass: " << center_of_mass.transpose() << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: GRAM-SCHMIDT ORTHONORMALIZATION
// =========================================================================
void Test_Eigen_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const int DIM = 100;
    const int NUM_VECTORS = 100;
    const int ITERATIONS = 50;
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    std::cout << "Running " << ITERATIONS << " iterations for timing..." << std::endl;
    
    std::srand(123);
    
    // Store vectors as columns of a matrix
    MatrixXd original = MatrixXd::Random(DIM, NUM_VECTORS);
    MatrixXd orthonormal(DIM, NUM_VECTORS);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal = original;
        
        for (int i = 0; i < NUM_VECTORS; ++i) {
            // Subtract projections onto all previous orthonormal vectors
            for (int j = 0; j < i; ++j) {
                double proj = orthonormal.col(i).dot(orthonormal.col(j));
                orthonormal.col(i) -= proj * orthonormal.col(j);
            }
            // Normalize
            double norm = orthonormal.col(i).norm();
            if (norm > 1e-10) {
                orthonormal.col(i) /= norm;
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    // Verify orthonormality
    MatrixXd gram = orthonormal.transpose() * orthonormal;
    double max_off_diag = (gram - MatrixXd::Identity(NUM_VECTORS, NUM_VECTORS)).cwiseAbs().maxCoeff();
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Max orthonormality error: " << max_off_diag << std::endl;
    std::cout << "Total dot products computed: " << (long long)ITERATIONS * NUM_VECTORS * (NUM_VECTORS - 1) / 2 * DIM << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS CLUSTERING
// =========================================================================
void Test_Eigen_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;
    const int K = 20;
    const int MAX_ITERATIONS = 100;
    const double TOLERANCE = 1e-6;
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    std::srand(456);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    // Store points as columns
    Matrix3Xd points(3, NUM_POINTS);
    Matrix3Xd true_centers(3, K);
    
    for (int i = 0; i < K; ++i) {
        true_centers.col(i) = Vector3d(rand_uniform() * 100.0, rand_uniform() * 100.0, rand_uniform() * 100.0);
    }
    
    for (int i = 0; i < NUM_POINTS; ++i) {
        int cluster = i % K;
        points.col(i) = true_centers.col(cluster) + Vector3d(
            (rand_uniform() - 0.5) * 10.0,
            (rand_uniform() - 0.5) * 10.0,
            (rand_uniform() - 0.5) * 10.0
        );
    }
    
    Matrix3Xd centroids(3, K);
    for (int i = 0; i < K; ++i) {
        centroids.col(i) = points.col(std::rand() % NUM_POINTS);
    }
    
    VectorXi assignments(NUM_POINTS);
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    int iterations = 0;
    double prev_total_dist = std::numeric_limits<double>::max();
    
    for (int iter = 0; iter < MAX_ITERATIONS; ++iter) {
        iterations++;
        double total_dist = 0.0;
        
        // Assignment step
        for (int i = 0; i < NUM_POINTS; ++i) {
            double min_dist = std::numeric_limits<double>::max();
            int best_cluster = 0;
            
            for (int j = 0; j < K; ++j) {
                double dist_sq = (points.col(i) - centroids.col(j)).squaredNorm();
                if (dist_sq < min_dist) {
                    min_dist = dist_sq;
                    best_cluster = j;
                }
            }
            
            assignments(i) = best_cluster;
            total_dist += std::sqrt(min_dist);
        }
        
        if (std::abs(total_dist - prev_total_dist) < TOLERANCE) break;
        prev_total_dist = total_dist;
        
        // Update step
        Matrix3Xd new_centroids = Matrix3Xd::Zero(3, K);
        VectorXi counts = VectorXi::Zero(K);
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            new_centroids.col(assignments(i)) += points.col(i);
            counts(assignments(i))++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts(j) > 0) {
                centroids.col(j) = new_centroids.col(j) / counts(j);
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double total_inertia = 0.0;
    VectorXi cluster_sizes = VectorXi::Zero(K);
    for (int i = 0; i < NUM_POINTS; ++i) {
        total_inertia += (points.col(i) - centroids.col(assignments(i))).squaredNorm();
        cluster_sizes(assignments(i))++;
    }
    
    std::cout << "Converged in " << iterations << " iterations" << std::endl;
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Total inertia: " << total_inertia << std::endl;
    std::cout << "Distance calculations: " << (long long)iterations * NUM_POINTS * K << std::endl;
    std::cout << "Cluster sizes: " << cluster_sizes.transpose() << std::endl;
}

// =========================================================================
// ADVANCED TEST 4: RAY-TRIANGLE INTERSECTION
// =========================================================================
void Test_Eigen_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection (Möller-Trumbore) ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const double EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    std::cout << "Total intersection tests: " << (long long)NUM_RAYS * NUM_TRIANGLES << std::endl;
    
    std::srand(789);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    // Store triangles as 3x3 matrices (each column is a vertex)
    std::vector<Matrix3d> triangles(NUM_TRIANGLES);
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        Vector3d center(rand_uniform() * 100.0 - 50.0, rand_uniform() * 100.0 - 50.0, rand_uniform() * 100.0 - 50.0);
        double size = 1.0 + rand_uniform() * 5.0;
        triangles[i].col(0) = center + Vector3d(rand_uniform() * size, rand_uniform() * size, rand_uniform() * size);
        triangles[i].col(1) = center + Vector3d(rand_uniform() * size, rand_uniform() * size, rand_uniform() * size);
        triangles[i].col(2) = center + Vector3d(rand_uniform() * size, rand_uniform() * size, rand_uniform() * size);
    }
    
    // Store rays as pairs of vectors
    std::vector<std::pair<Vector3d, Vector3d>> rays(NUM_RAYS);
    for (int i = 0; i < NUM_RAYS; ++i) {
        rays[i].first = Vector3d(rand_uniform() * 200.0 - 100.0, rand_uniform() * 200.0 - 100.0, rand_uniform() * 200.0 - 100.0);
        rays[i].second = Vector3d(rand_uniform() - 0.5, rand_uniform() - 0.5, rand_uniform() - 0.5).normalized();
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    double total_t = 0.0;
    
    for (int r = 0; r < NUM_RAYS; ++r) {
        const Vector3d& ray_origin = rays[r].first;
        const Vector3d& ray_dir = rays[r].second;
        
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            const Vector3d& v0 = triangles[t].col(0);
            const Vector3d& v1 = triangles[t].col(1);
            const Vector3d& v2 = triangles[t].col(2);
            
            Vector3d edge1 = v1 - v0;
            Vector3d edge2 = v2 - v0;
            
            Vector3d h = ray_dir.cross(edge2);
            double a = edge1.dot(h);
            
            if (std::abs(a) < EPSILON) continue;
            
            double f = 1.0 / a;
            Vector3d s = ray_origin - v0;
            double u = f * s.dot(h);
            
            if (u < 0.0 || u > 1.0) continue;
            
            Vector3d q = s.cross(edge1);
            double v = f * ray_dir.dot(q);
            
            if (v < 0.0 || u + v > 1.0) continue;
            
            double t_hit = f * edge2.dot(q);
            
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
}

// =========================================================================
// ADVANCED TEST 5: MONTE CARLO INTEGRATION
// =========================================================================
void Test_Eigen_MonteCarloIntegration()
{
    std::cout << "\n--- Advanced Test 5: Monte Carlo Integration ---\n" << std::endl;
    
    const long long NUM_SAMPLES = 50000000;
    
    std::cout << "Running Monte Carlo integration with " << NUM_SAMPLES << " samples..." << std::endl;
    
    std::srand(101112);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // 2D circle
    long long inside_circle = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vector2d point(rand_uniform(), rand_uniform());
        if (point.norm() <= 1.0) inside_circle++;
    }
    double pi_estimate_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // 3D sphere
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vector3d point(2.0 * rand_uniform() - 1.0, 2.0 * rand_uniform() - 1.0, 2.0 * rand_uniform() - 1.0);
        if (point.norm() <= 1.0) inside_sphere++;
    }
    double sphere_volume = 8.0 * inside_sphere / NUM_SAMPLES;
    double pi_from_sphere = sphere_volume * 3.0 / 4.0;
    
    // 4D hypersphere
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        Vector4d point(2.0 * rand_uniform() - 1.0, 2.0 * rand_uniform() - 1.0, 2.0 * rand_uniform() - 1.0, 2.0 * rand_uniform() - 1.0);
        if (point.norm() <= 1.0) inside_4sphere++;
    }
    double hypersphere_volume = 16.0 * inside_4sphere / NUM_SAMPLES;
    double pi_from_4sphere = std::sqrt(2.0 * hypersphere_volume);
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << std::endl;
    std::cout << std::setprecision(10);
    std::cout << "π estimation from 2D circle:     " << pi_estimate_2d << std::endl;
    std::cout << "π estimation from 3D sphere:     " << pi_from_sphere << std::endl;
    std::cout << "π estimation from 4D hypersphere:" << pi_from_4sphere << std::endl;
    std::cout << "Actual π:                        " << M_PI << std::endl;
    std::cout << std::endl;
    std::cout << "Estimated unit sphere volume:    " << sphere_volume << std::endl;
    std::cout << "Actual unit sphere volume (4π/3):" << (4.0 * M_PI / 3.0) << std::endl;
    std::cout << std::endl;
    std::cout << "Total norm calculations: " << 3 * NUM_SAMPLES << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void eigen_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "           Eigen Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    // Basic demonstrations
    Demo_Eigen_Vector_Creation();
    Demo_Eigen_Vector_Arithmetic();
    Demo_Eigen_Vector_DotProduct();
    Demo_Eigen_Vector_CrossProduct();
    Demo_Eigen_Vector_Norms();
    Demo_Eigen_Vector_Normalization();
    Demo_Eigen_Vector_Geometry();
    Demo_Eigen_Vector_OrthogonalParallel();
    Demo_Eigen_Vector_Utilities();
    Demo_Eigen_Vector_Interpolation();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "Eigen Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  VectorXd       - Dynamic size double vector" << std::endl;
    std::cout << "  VectorXf       - Dynamic size float vector" << std::endl;
    std::cout << "  Vector2d/3d/4d - Fixed size 2/3/4D double" << std::endl;
    std::cout << "  RowVectorXd    - Dynamic size row vector" << std::endl;
    std::cout << "  Matrix3Xd      - 3 rows, dynamic columns" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    // Advanced computational tests
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_Eigen_NBody_Simulation();
    Test_Eigen_GramSchmidt();
    Test_Eigen_KMeansClustering();
    Test_Eigen_RayTriangleIntersection();
    Test_Eigen_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
