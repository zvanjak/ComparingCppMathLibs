// GSL Vector Operations Demo
// Demonstrates vector capabilities of GNU Scientific Library

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <limits>

#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_math.h>

// Helper RAII wrapper for GSL vectors
class GSLVector {
public:
    gsl_vector* v;
    
    GSLVector(size_t n) : v(gsl_vector_alloc(n)) {}
    GSLVector(size_t n, double val) : v(gsl_vector_alloc(n)) { gsl_vector_set_all(v, val); }
    GSLVector(const GSLVector& other) : v(gsl_vector_alloc(other.v->size)) {
        gsl_vector_memcpy(v, other.v);
    }
    GSLVector& operator=(const GSLVector& other) {
        if (this != &other) {
            if (v->size != other.v->size) {
                gsl_vector_free(v);
                v = gsl_vector_alloc(other.v->size);
            }
            gsl_vector_memcpy(v, other.v);
        }
        return *this;
    }
    ~GSLVector() { gsl_vector_free(v); }
    
    size_t size() const { return v->size; }
    double& operator[](size_t i) { return *gsl_vector_ptr(v, i); }
    double operator[](size_t i) const { return gsl_vector_get(v, i); }
    
    void set(size_t i, double val) { gsl_vector_set(v, i, val); }
    double get(size_t i) const { return gsl_vector_get(v, i); }
    
    void print(std::ostream& os) const {
        os << "[";
        for (size_t i = 0; i < v->size; ++i) {
            if (i > 0) os << ", ";
            os << gsl_vector_get(v, i);
        }
        os << "]";
    }
};

std::ostream& operator<<(std::ostream& os, const GSLVector& vec) {
    vec.print(os);
    return os;
}

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_GSL_Vector_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Allocate and set to zero
    gsl_vector* v_zeros = gsl_vector_calloc(5);
    
    // Allocate and fill with constant
    gsl_vector* v_filled = gsl_vector_alloc(5);
    gsl_vector_set_all(v_filled, 3.14);
    
    // Initialize element by element
    gsl_vector* v_init = gsl_vector_alloc(5);
    for (size_t i = 0; i < 5; ++i) {
        gsl_vector_set(v_init, i, i + 1.0);
    }
    
    std::cout << "GSL vectors (gsl_vector*):" << std::endl;
    std::cout << "  v_zeros:  "; GSLVector(5).print(std::cout); std::cout << std::endl;
    std::cout << "  v_filled: ";
    for (size_t i = 0; i < 5; ++i) std::cout << gsl_vector_get(v_filled, i) << " ";
    std::cout << std::endl;
    std::cout << "  v_init:   ";
    for (size_t i = 0; i < 5; ++i) std::cout << gsl_vector_get(v_init, i) << " ";
    std::cout << std::endl;
    
    // 3D vectors using wrapper
    GSLVector v3_a(3), v3_b(3), v3_c(3);
    v3_a[0] = 1.0; v3_a[1] = 0.0; v3_a[2] = 0.0;
    v3_b[0] = 0.0; v3_b[1] = 1.0; v3_b[2] = 0.0;
    v3_c[0] = 1.0; v3_c[1] = 2.0; v3_c[2] = 3.0;
    
    std::cout << "\n3D vectors:" << std::endl;
    std::cout << "  v3_a = " << v3_a << std::endl;
    std::cout << "  v3_b = " << v3_b << std::endl;
    std::cout << "  v3_c = " << v3_c << std::endl;
    
    // Basis vector
    gsl_vector* e_x = gsl_vector_calloc(3);
    gsl_vector_set_basis(e_x, 0);
    gsl_vector* e_y = gsl_vector_calloc(3);
    gsl_vector_set_basis(e_y, 1);
    gsl_vector* e_z = gsl_vector_calloc(3);
    gsl_vector_set_basis(e_z, 2);
    
    std::cout << "\nUnit vectors (using gsl_vector_set_basis):" << std::endl;
    std::cout << "  e_x = [" << gsl_vector_get(e_x, 0) << ", " << gsl_vector_get(e_x, 1) << ", " << gsl_vector_get(e_x, 2) << "]" << std::endl;
    std::cout << "  e_y = [" << gsl_vector_get(e_y, 0) << ", " << gsl_vector_get(e_y, 1) << ", " << gsl_vector_get(e_y, 2) << "]" << std::endl;
    std::cout << "  e_z = [" << gsl_vector_get(e_z, 0) << ", " << gsl_vector_get(e_z, 1) << ", " << gsl_vector_get(e_z, 2) << "]" << std::endl;
    
    gsl_vector_free(v_zeros);
    gsl_vector_free(v_filled);
    gsl_vector_free(v_init);
    gsl_vector_free(e_x);
    gsl_vector_free(e_y);
    gsl_vector_free(e_z);
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_GSL_Vector_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    GSLVector a(3), b(3);
    a[0] = 1.0; a[1] = 2.0; a[2] = 3.0;
    b[0] = 4.0; b[1] = 5.0; b[2] = 6.0;
    double k = 2.5;
    
    std::cout << "a = " << a << std::endl;
    std::cout << "b = " << b << std::endl;
    std::cout << "k = " << k << std::endl;
    
    // Addition: a + b
    GSLVector sum = a;
    gsl_vector_add(sum.v, b.v);
    
    // Subtraction: a - b
    GSLVector diff = a;
    gsl_vector_sub(diff.v, b.v);
    
    // Negation: -a
    GSLVector neg = a;
    gsl_vector_scale(neg.v, -1.0);
    
    // Scaling: a * k
    GSLVector scaled = a;
    gsl_vector_scale(scaled.v, k);
    
    // Division: a / k
    GSLVector divided = a;
    gsl_vector_scale(divided.v, 1.0 / k);
    
    std::cout << "\na + b = " << sum << std::endl;
    std::cout << "a - b = " << diff << std::endl;
    std::cout << "-a    = " << neg << std::endl;
    std::cout << "a * k = " << scaled << std::endl;
    std::cout << "a / k = " << divided << std::endl;
    
    // Element-wise multiplication
    GSLVector elem_mul = a;
    gsl_vector_mul(elem_mul.v, b.v);
    
    // Element-wise division
    GSLVector elem_div = a;
    gsl_vector_div(elem_div.v, b.v);
    
    std::cout << "\nelement_mul(a, b): " << elem_mul << std::endl;
    std::cout << "element_div(a, b): " << elem_div << std::endl;
}

// =========================================================================
// 3. DOT PRODUCT
// =========================================================================
void Demo_GSL_Vector_DotProduct()
{
    std::cout << "\n--- 3. Dot Product ---\n" << std::endl;
    
    GSLVector p(3), q(3);
    p[0] = 1.0; p[1] = 2.0; p[2] = 3.0;
    q[0] = 4.0; q[1] = -5.0; q[2] = 6.0;
    
    double dot;
    gsl_blas_ddot(p.v, q.v, &dot);
    
    std::cout << "p = " << p << std::endl;
    std::cout << "q = " << q << std::endl;
    std::cout << "\ngsl_blas_ddot(p, q) = " << dot << std::endl;
    std::cout << "Expected: 1*4 + 2*(-5) + 3*6 = " << (1*4 + 2*(-5) + 3*6) << std::endl;
}

// =========================================================================
// 4. CROSS PRODUCT (MANUAL)
// =========================================================================
void Demo_GSL_Vector_CrossProduct()
{
    std::cout << "\n--- 4. Cross Product (Manual) ---\n" << std::endl;
    
    auto cross_product = [](const GSLVector& a, const GSLVector& b) {
        GSLVector result(3);
        result[0] = a[1] * b[2] - a[2] * b[1];
        result[1] = a[2] * b[0] - a[0] * b[2];
        result[2] = a[0] * b[1] - a[1] * b[0];
        return result;
    };
    
    GSLVector i(3), j(3), k(3);
    i[0] = 1; i[1] = 0; i[2] = 0;
    j[0] = 0; j[1] = 1; j[2] = 0;
    k[0] = 0; k[1] = 0; k[2] = 1;
    
    GSLVector i_cross_j = cross_product(i, j);
    GSLVector j_cross_k = cross_product(j, k);
    GSLVector k_cross_i = cross_product(k, i);
    
    std::cout << "i = " << i << ", j = " << j << ", k = " << k << std::endl;
    std::cout << "\ni × j = " << i_cross_j << "  (should be k)" << std::endl;
    std::cout << "j × k = " << j_cross_k << "  (should be i)" << std::endl;
    std::cout << "k × i = " << k_cross_i << "  (should be j)" << std::endl;
    
    GSLVector r(3), s(3);
    r[0] = 1.0; r[1] = 2.0; r[2] = 3.0;
    s[0] = 4.0; s[1] = 5.0; s[2] = 6.0;
    GSLVector r_cross_s = cross_product(r, s);
    
    std::cout << "\nr = " << r << std::endl;
    std::cout << "s = " << s << std::endl;
    std::cout << "r × s = " << r_cross_s << std::endl;
    std::cout << "Expected: [-3, 6, -3]" << std::endl;
}

// =========================================================================
// 5. NORMS
// =========================================================================
void Demo_GSL_Vector_Norms()
{
    std::cout << "\n--- 5. Norms & Magnitude ---\n" << std::endl;
    
    GSLVector w(3);
    w[0] = 3.0; w[1] = 4.0; w[2] = 0.0;
    
    std::cout << "w = " << w << std::endl;
    std::cout << "\n||w||_2 (gsl_blas_dnrm2): " << gsl_blas_dnrm2(w.v) << "  (expected: 5)" << std::endl;
    std::cout << "||w||_1 (gsl_blas_dasum): " << gsl_blas_dasum(w.v) << "  (expected: 7)" << std::endl;
    std::cout << "||w||_∞ (gsl_vector_max): " << gsl_vector_max(w.v) << "  (expected: 4)" << std::endl;
    
    GSLVector dyn_v(4);
    dyn_v[0] = 1.0; dyn_v[1] = -2.0; dyn_v[2] = 3.0; dyn_v[3] = -4.0;
    std::cout << "\nVector: " << dyn_v << std::endl;
    std::cout << "||v||_2 = " << gsl_blas_dnrm2(dyn_v.v) << std::endl;
    std::cout << "||v||_1 = " << gsl_blas_dasum(dyn_v.v) << std::endl;
    
    // Find max absolute value manually for L-infinity
    double max_abs = 0;
    for (size_t i = 0; i < dyn_v.size(); ++i) {
        max_abs = std::max(max_abs, std::abs(dyn_v[i]));
    }
    std::cout << "||v||_∞ = " << max_abs << std::endl;
}

// =========================================================================
// 6. NORMALIZATION
// =========================================================================
void Demo_GSL_Vector_Normalization()
{
    std::cout << "\n--- 6. Normalization ---\n" << std::endl;
    
    GSLVector to_normalize(3);
    to_normalize[0] = 3.0; to_normalize[1] = 4.0; to_normalize[2] = 0.0;
    
    double norm = gsl_blas_dnrm2(to_normalize.v);
    GSLVector normalized = to_normalize;
    gsl_vector_scale(normalized.v, 1.0 / norm);
    
    std::cout << "Original:   " << to_normalize << "  (norm = " << norm << ")" << std::endl;
    std::cout << "Normalized: " << normalized << "  (norm = " << gsl_blas_dnrm2(normalized.v) << ")" << std::endl;
}

// =========================================================================
// 7. GEOMETRIC OPERATIONS
// =========================================================================
void Demo_GSL_Vector_Geometry()
{
    std::cout << "\n--- 7. Geometric Operations ---\n" << std::endl;
    
    GSLVector vec1(3), vec2(3), vec3(3);
    vec1[0] = 1.0; vec1[1] = 0.0; vec1[2] = 0.0;
    vec2[0] = 1.0; vec2[1] = 1.0; vec2[2] = 0.0;
    vec3[0] = 0.0; vec3[1] = 1.0; vec3[2] = 0.0;
    
    double dot12, dot13;
    gsl_blas_ddot(vec1.v, vec2.v, &dot12);
    gsl_blas_ddot(vec1.v, vec3.v, &dot13);
    
    double norm1 = gsl_blas_dnrm2(vec1.v);
    double norm2 = gsl_blas_dnrm2(vec2.v);
    double norm3 = gsl_blas_dnrm2(vec3.v);
    
    double angle_12 = std::acos(dot12 / (norm1 * norm2));
    double angle_13 = std::acos(dot13 / (norm1 * norm3));
    
    std::cout << "vec1 = " << vec1 << std::endl;
    std::cout << "vec2 = " << vec2 << std::endl;
    std::cout << "vec3 = " << vec3 << std::endl;
    std::cout << "\nAngle(vec1, vec2) = " << angle_12 << " rad = " << (angle_12 * 180.0 / M_PI) << "°" << std::endl;
    std::cout << "Angle(vec1, vec3) = " << angle_13 << " rad = " << (angle_13 * 180.0 / M_PI) << "°" << std::endl;
    
    // Projection
    GSLVector proj_base(3), proj_vec(3);
    proj_base[0] = 1.0; proj_base[1] = 0.0; proj_base[2] = 0.0;
    proj_vec[0] = 3.0; proj_vec[1] = 4.0; proj_vec[2] = 0.0;
    
    double dot_vb, dot_bb;
    gsl_blas_ddot(proj_vec.v, proj_base.v, &dot_vb);
    gsl_blas_ddot(proj_base.v, proj_base.v, &dot_bb);
    
    GSLVector projection = proj_base;
    gsl_vector_scale(projection.v, dot_vb / dot_bb);
    
    std::cout << "\nProjection of " << proj_vec << " onto " << proj_base << std::endl;
    std::cout << "proj = " << projection << std::endl;
    
    // Distance
    GSLVector point1(3), point2(3);
    point1[0] = 1.0; point1[1] = 2.0; point1[2] = 3.0;
    point2[0] = 4.0; point2[1] = 6.0; point2[2] = 3.0;
    
    GSLVector diff = point2;
    gsl_vector_sub(diff.v, point1.v);
    double distance = gsl_blas_dnrm2(diff.v);
    
    std::cout << "\nDistance from " << point1 << " to " << point2 << std::endl;
    std::cout << "distance = " << distance << "  (expected: 5)" << std::endl;
}

// =========================================================================
// 8. ORTHOGONALITY & PARALLELISM
// =========================================================================
void Demo_GSL_Vector_OrthogonalParallel()
{
    std::cout << "\n--- 8. Orthogonality & Parallelism ---\n" << std::endl;
    
    const double TOL = 1e-10;
    
    auto cross_product = [](const GSLVector& a, const GSLVector& b) {
        GSLVector result(3);
        result[0] = a[1] * b[2] - a[2] * b[1];
        result[1] = a[2] * b[0] - a[0] * b[2];
        result[2] = a[0] * b[1] - a[1] * b[0];
        return result;
    };
    
    GSLVector orth1(3), orth2(3);
    orth1[0] = 1.0; orth1[1] = 0.0; orth1[2] = 0.0;
    orth2[0] = 0.0; orth2[1] = 1.0; orth2[2] = 0.0;
    
    double dot12;
    gsl_blas_ddot(orth1.v, orth2.v, &dot12);
    bool is_perp = std::abs(dot12) < TOL;
    
    std::cout << "orth1 = " << orth1 << ", orth2 = " << orth2 << std::endl;
    std::cout << "orth1 ⊥ orth2? " << (is_perp ? "YES" : "NO") << std::endl;
    
    GSLVector par1(3), par2(3);
    par1[0] = 1.0; par1[1] = 2.0; par1[2] = 3.0;
    par2[0] = 2.0; par2[1] = 4.0; par2[2] = 6.0;
    
    GSLVector cross = cross_product(par1, par2);
    bool is_par = gsl_blas_dnrm2(cross.v) < TOL;
    
    std::cout << "\npar1 = " << par1 << ", par2 = " << par2 << std::endl;
    std::cout << "par1 || par2? " << (is_par ? "YES" : "NO") << std::endl;
}

// =========================================================================
// 9. UTILITY OPERATIONS
// =========================================================================
void Demo_GSL_Vector_Utilities()
{
    std::cout << "\n--- 9. Utility Operations ---\n" << std::endl;
    
    GSLVector null_vec(3, 0.0);
    GSLVector non_null(3);
    non_null[0] = 1.0; non_null[1] = 0.0; non_null[2] = 0.0;
    
    std::cout << "Null vector check:" << std::endl;
    std::cout << "  " << null_vec << " is null? " << (gsl_vector_isnull(null_vec.v) ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null << " is null? " << (gsl_vector_isnull(non_null.v) ? "YES" : "NO") << std::endl;
    
    // Element access
    GSLVector access_demo(3);
    access_demo[0] = 10.0; access_demo[1] = 20.0; access_demo[2] = 30.0;
    std::cout << "\nElement access for " << access_demo << ":" << std::endl;
    std::cout << "  gsl_vector_get(v, 0) = " << gsl_vector_get(access_demo.v, 0) << std::endl;
    std::cout << "  gsl_vector_get(v, 1) = " << gsl_vector_get(access_demo.v, 1) << std::endl;
    std::cout << "  gsl_vector_get(v, 2) = " << gsl_vector_get(access_demo.v, 2) << std::endl;
    
    // Min/Max
    GSLVector stats_vec(5);
    stats_vec[0] = 3.0; stats_vec[1] = 1.0; stats_vec[2] = 4.0; stats_vec[3] = 1.0; stats_vec[4] = 5.0;
    std::cout << "\nStatistics for " << stats_vec << ":" << std::endl;
    std::cout << "  min = " << gsl_vector_min(stats_vec.v) << std::endl;
    std::cout << "  max = " << gsl_vector_max(stats_vec.v) << std::endl;
}

// =========================================================================
// 10. LINEAR INTERPOLATION
// =========================================================================
void Demo_GSL_Vector_Interpolation()
{
    std::cout << "\n--- 10. Linear Interpolation ---\n" << std::endl;
    
    GSLVector start(3), end(3);
    start[0] = 0.0; start[1] = 0.0; start[2] = 0.0;
    end[0] = 10.0; end[1] = 20.0; end[2] = 30.0;
    
    std::cout << "Start: " << start << std::endl;
    std::cout << "End:   " << end << std::endl;
    std::cout << "\nLinear interpolation:" << std::endl;
    
    for (double t = 0.0; t <= 1.0; t += 0.25) {
        GSLVector lerp(3);
        for (size_t i = 0; i < 3; ++i) {
            lerp[i] = start[i] + (end[i] - start[i]) * t;
        }
        std::cout << "  t = " << t << ": " << lerp << std::endl;
    }
}

// =========================================================================
// ADVANCED TEST 1: N-BODY SIMULATION
// =========================================================================
void Test_GSL_NBody_Simulation()
{
    std::cout << "\n--- Advanced Test 1: N-Body Gravitational Simulation ---\n" << std::endl;
    
    const int N = 500;
    const int TIMESTEPS = 200;
    const double dt = 0.001;
    const double G = 1.0;
    const double SOFTENING = 0.01;
    
    std::cout << "Simulating " << N << " particles for " << TIMESTEPS << " timesteps..." << std::endl;
    
    std::vector<GSLVector> positions, velocities, accelerations;
    std::vector<double> masses(N);
    
    for (int i = 0; i < N; ++i) {
        positions.push_back(GSLVector(3));
        velocities.push_back(GSLVector(3));
        accelerations.push_back(GSLVector(3, 0.0));
    }
    
    std::srand(42);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    for (int i = 0; i < N; ++i) {
        double r = rand_uniform() * 10.0;
        double theta = rand_uniform() * M_PI;
        double phi = rand_uniform() * 2.0 * M_PI;
        
        positions[i][0] = r * std::sin(theta) * std::cos(phi);
        positions[i][1] = r * std::sin(theta) * std::sin(phi);
        positions[i][2] = r * std::cos(theta);
        
        velocities[i][0] = (rand_uniform() - 0.5) * 0.1;
        velocities[i][1] = (rand_uniform() - 0.5) * 0.1;
        velocities[i][2] = (rand_uniform() - 0.5) * 0.1;
        
        masses[i] = 0.1 + rand_uniform() * 0.9;
    }
    
    auto compute_energy = [&]() {
        double kinetic = 0.0, potential = 0.0;
        for (int i = 0; i < N; ++i) {
            double v_sq;
            gsl_blas_ddot(velocities[i].v, velocities[i].v, &v_sq);
            kinetic += 0.5 * masses[i] * v_sq;
            for (int j = i + 1; j < N; ++j) {
                GSLVector r_ij = positions[j];
                gsl_vector_sub(r_ij.v, positions[i].v);
                double r_sq;
                gsl_blas_ddot(r_ij.v, r_ij.v, &r_sq);
                potential -= G * masses[i] * masses[j] / std::sqrt(r_sq + SOFTENING * SOFTENING);
            }
        }
        return kinetic + potential;
    };
    
    double initial_energy = compute_energy();
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    // Initial acceleration
    for (int i = 0; i < N; ++i) {
        gsl_vector_set_zero(accelerations[i].v);
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            GSLVector r_ij = positions[j];
            gsl_vector_sub(r_ij.v, positions[i].v);
            double r_sq;
            gsl_blas_ddot(r_ij.v, r_ij.v, &r_sq);
            r_sq += SOFTENING * SOFTENING;
            double factor = G * masses[j] / (r_sq * std::sqrt(r_sq));
            gsl_blas_daxpy(factor, r_ij.v, accelerations[i].v);
        }
    }
    
    for (int step = 0; step < TIMESTEPS; ++step) {
        // Update positions
        for (int i = 0; i < N; ++i) {
            gsl_blas_daxpy(dt, velocities[i].v, positions[i].v);
            gsl_blas_daxpy(0.5 * dt * dt, accelerations[i].v, positions[i].v);
        }
        
        std::vector<GSLVector> old_acc;
        for (int i = 0; i < N; ++i) {
            old_acc.push_back(accelerations[i]);
        }
        
        // Compute new acceleration
        for (int i = 0; i < N; ++i) {
            gsl_vector_set_zero(accelerations[i].v);
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                GSLVector r_ij = positions[j];
                gsl_vector_sub(r_ij.v, positions[i].v);
                double r_sq;
                gsl_blas_ddot(r_ij.v, r_ij.v, &r_sq);
                r_sq += SOFTENING * SOFTENING;
                double factor = G * masses[j] / (r_sq * std::sqrt(r_sq));
                gsl_blas_daxpy(factor, r_ij.v, accelerations[i].v);
            }
        }
        
        // Update velocities
        for (int i = 0; i < N; ++i) {
            gsl_blas_daxpy(0.5 * dt, old_acc[i].v, velocities[i].v);
            gsl_blas_daxpy(0.5 * dt, accelerations[i].v, velocities[i].v);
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
void Test_GSL_GramSchmidt()
{
    std::cout << "\n--- Advanced Test 2: Gram-Schmidt Orthonormalization ---\n" << std::endl;
    
    const int DIM = 100;
    const int NUM_VECTORS = 100;
    const int ITERATIONS = 50;
    
    std::cout << "Orthonormalizing " << NUM_VECTORS << " vectors of dimension " << DIM << std::endl;
    
    std::srand(123);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX - 0.5; };
    
    std::vector<GSLVector> original;
    for (int i = 0; i < NUM_VECTORS; ++i) {
        original.push_back(GSLVector(DIM));
        for (int j = 0; j < DIM; ++j) {
            original[i][j] = rand_uniform();
        }
    }
    
    std::vector<GSLVector> orthonormal;
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        orthonormal.clear();
        
        for (int i = 0; i < NUM_VECTORS; ++i) {
            GSLVector v = original[i];
            
            for (size_t j = 0; j < orthonormal.size(); ++j) {
                double proj;
                gsl_blas_ddot(v.v, orthonormal[j].v, &proj);
                gsl_blas_daxpy(-proj, orthonormal[j].v, v.v);
            }
            
            double norm = gsl_blas_dnrm2(v.v);
            if (norm > 1e-10) {
                gsl_vector_scale(v.v, 1.0 / norm);
                orthonormal.push_back(v);
            }
        }
    }
    
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);
    
    double max_error = 0.0;
    for (size_t i = 0; i < orthonormal.size(); ++i) {
        for (size_t j = i + 1; j < orthonormal.size(); ++j) {
            double dot;
            gsl_blas_ddot(orthonormal[i].v, orthonormal[j].v, &dot);
            max_error = std::max(max_error, std::abs(dot));
        }
    }
    
    std::cout << "Completed in " << duration.count() << " ms" << std::endl;
    std::cout << "Max orthogonality error: " << max_error << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: K-MEANS
// =========================================================================
void Test_GSL_KMeansClustering()
{
    std::cout << "\n--- Advanced Test 3: K-Means Clustering ---\n" << std::endl;
    
    const int NUM_POINTS = 50000;
    const int K = 20;
    const int MAX_ITERATIONS = 100;
    
    std::cout << "Clustering " << NUM_POINTS << " points into " << K << " clusters..." << std::endl;
    
    std::srand(456);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    std::vector<GSLVector> points, centroids;
    std::vector<GSLVector> true_centers;
    
    for (int i = 0; i < K; ++i) {
        true_centers.push_back(GSLVector(3));
        true_centers[i][0] = rand_uniform() * 100.0;
        true_centers[i][1] = rand_uniform() * 100.0;
        true_centers[i][2] = rand_uniform() * 100.0;
    }
    
    for (int i = 0; i < NUM_POINTS; ++i) {
        points.push_back(GSLVector(3));
        int cluster = i % K;
        points[i][0] = true_centers[cluster][0] + (rand_uniform() - 0.5) * 10.0;
        points[i][1] = true_centers[cluster][1] + (rand_uniform() - 0.5) * 10.0;
        points[i][2] = true_centers[cluster][2] + (rand_uniform() - 0.5) * 10.0;
    }
    
    for (int i = 0; i < K; ++i) {
        centroids.push_back(points[std::rand() % NUM_POINTS]);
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
                GSLVector diff = points[i];
                gsl_vector_sub(diff.v, centroids[j].v);
                double dist_sq;
                gsl_blas_ddot(diff.v, diff.v, &dist_sq);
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
        
        std::vector<GSLVector> new_centroids;
        std::vector<int> counts(K, 0);
        for (int j = 0; j < K; ++j) {
            new_centroids.push_back(GSLVector(3, 0.0));
        }
        
        for (int i = 0; i < NUM_POINTS; ++i) {
            gsl_vector_add(new_centroids[assignments[i]].v, points[i].v);
            counts[assignments[i]]++;
        }
        
        for (int j = 0; j < K; ++j) {
            if (counts[j] > 0) {
                gsl_vector_scale(new_centroids[j].v, 1.0 / counts[j]);
                centroids[j] = new_centroids[j];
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
void Test_GSL_RayTriangleIntersection()
{
    std::cout << "\n--- Advanced Test 4: Ray-Triangle Intersection ---\n" << std::endl;
    
    const int NUM_TRIANGLES = 10000;
    const int NUM_RAYS = 10000;
    const double EPSILON = 1e-9;
    
    std::cout << "Testing " << NUM_RAYS << " rays against " << NUM_TRIANGLES << " triangles..." << std::endl;
    
    std::srand(789);
    auto rand_uniform = []() { return (double)std::rand() / RAND_MAX; };
    
    auto cross = [](const GSLVector& a, const GSLVector& b) {
        GSLVector r(3);
        r[0] = a[1]*b[2] - a[2]*b[1];
        r[1] = a[2]*b[0] - a[0]*b[2];
        r[2] = a[0]*b[1] - a[1]*b[0];
        return r;
    };
    
    struct Triangle { GSLVector v0, v1, v2; Triangle() : v0(3), v1(3), v2(3) {} };
    std::vector<Triangle> triangles(NUM_TRIANGLES);
    
    for (int i = 0; i < NUM_TRIANGLES; ++i) {
        GSLVector center(3);
        center[0] = rand_uniform() * 100.0 - 50.0;
        center[1] = rand_uniform() * 100.0 - 50.0;
        center[2] = rand_uniform() * 100.0 - 50.0;
        double size = 1.0 + rand_uniform() * 5.0;
        
        for (int k = 0; k < 3; ++k) {
            triangles[i].v0[k] = center[k] + rand_uniform() * size;
            triangles[i].v1[k] = center[k] + rand_uniform() * size;
            triangles[i].v2[k] = center[k] + rand_uniform() * size;
        }
    }
    
    struct Ray { GSLVector origin, direction; Ray() : origin(3), direction(3) {} };
    std::vector<Ray> rays(NUM_RAYS);
    
    for (int i = 0; i < NUM_RAYS; ++i) {
        for (int k = 0; k < 3; ++k) {
            rays[i].origin[k] = rand_uniform() * 200.0 - 100.0;
            rays[i].direction[k] = rand_uniform() - 0.5;
        }
        double norm = gsl_blas_dnrm2(rays[i].direction.v);
        gsl_vector_scale(rays[i].direction.v, 1.0 / norm);
    }
    
    auto start_time = std::chrono::high_resolution_clock::now();
    
    long long hit_count = 0;
    double total_t = 0.0;
    
    for (int r = 0; r < NUM_RAYS; ++r) {
        for (int t = 0; t < NUM_TRIANGLES; ++t) {
            GSLVector edge1 = triangles[t].v1;
            gsl_vector_sub(edge1.v, triangles[t].v0.v);
            GSLVector edge2 = triangles[t].v2;
            gsl_vector_sub(edge2.v, triangles[t].v0.v);
            
            GSLVector h = cross(rays[r].direction, edge2);
            double a;
            gsl_blas_ddot(edge1.v, h.v, &a);
            if (std::abs(a) < EPSILON) continue;
            
            double f = 1.0 / a;
            GSLVector s = rays[r].origin;
            gsl_vector_sub(s.v, triangles[t].v0.v);
            double u;
            gsl_blas_ddot(s.v, h.v, &u);
            u *= f;
            if (u < 0.0 || u > 1.0) continue;
            
            GSLVector q = cross(s, edge1);
            double v;
            gsl_blas_ddot(rays[r].direction.v, q.v, &v);
            v *= f;
            if (v < 0.0 || u + v > 1.0) continue;
            
            double t_hit;
            gsl_blas_ddot(edge2.v, q.v, &t_hit);
            t_hit *= f;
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
void Test_GSL_MonteCarloIntegration()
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
        GSLVector point(2);
        point[0] = rand_uniform(); point[1] = rand_uniform();
        if (gsl_blas_dnrm2(point.v) <= 1.0) inside_circle++;
    }
    double pi_2d = 4.0 * inside_circle / NUM_SAMPLES;
    
    // 3D
    long long inside_sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        GSLVector point(3);
        point[0] = 2.0*rand_uniform()-1.0;
        point[1] = 2.0*rand_uniform()-1.0;
        point[2] = 2.0*rand_uniform()-1.0;
        if (gsl_blas_dnrm2(point.v) <= 1.0) inside_sphere++;
    }
    double sphere_vol = 8.0 * inside_sphere / NUM_SAMPLES;
    double pi_3d = sphere_vol * 3.0 / 4.0;
    
    // 4D
    long long inside_4sphere = 0;
    for (long long i = 0; i < NUM_SAMPLES; ++i) {
        GSLVector point(4);
        point[0] = 2.0*rand_uniform()-1.0;
        point[1] = 2.0*rand_uniform()-1.0;
        point[2] = 2.0*rand_uniform()-1.0;
        point[3] = 2.0*rand_uniform()-1.0;
        if (gsl_blas_dnrm2(point.v) <= 1.0) inside_4sphere++;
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
void gsl_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "           GSL Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    Demo_GSL_Vector_Creation();
    Demo_GSL_Vector_Arithmetic();
    Demo_GSL_Vector_DotProduct();
    Demo_GSL_Vector_CrossProduct();
    Demo_GSL_Vector_Norms();
    Demo_GSL_Vector_Normalization();
    Demo_GSL_Vector_Geometry();
    Demo_GSL_Vector_OrthogonalParallel();
    Demo_GSL_Vector_Utilities();
    Demo_GSL_Vector_Interpolation();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "GSL Vector Types Summary:" << std::endl;
    std::cout << std::string(60, '-') << std::endl;
    std::cout << "  gsl_vector*         - C-style double vector" << std::endl;
    std::cout << "  gsl_vector_float*   - C-style float vector" << std::endl;
    std::cout << "  gsl_vector_complex* - Complex vector" << std::endl;
    std::cout << "  gsl_blas_*          - BLAS operations" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << std::string(60, '=') << std::endl;

    Test_GSL_NBody_Simulation();
    Test_GSL_GramSchmidt();
    Test_GSL_KMeansClustering();
    Test_GSL_RayTriangleIntersection();
    Test_GSL_MonteCarloIntegration();

    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
}
