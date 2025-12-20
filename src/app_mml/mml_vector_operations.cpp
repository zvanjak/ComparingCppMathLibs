// MML Vector Operations Demo
// Demonstrates vector capabilities of MML (My Math Library)

#include <iostream>
#include <iomanip>
#include <cmath>

#include "MMLBase.h"
#include "base/Vector.h"
#include "base/VectorN.h"
#include "base/VectorTypes.h"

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
    Vec3D unit_x = Vec3D::GetUnitVector(0);
    Vec3D unit_y = Vec3D::GetUnitVector(1);
    Vec3D unit_z = Vec3D::GetUnitVector(2);
    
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
    std::cout << "  " << null_vec << " is null? " << (null_vec.IsNullVec() ? "YES" : "NO") << std::endl;
    std::cout << "  " << non_null << " is null? " << (non_null.IsNullVec() ? "YES" : "NO") << std::endl;
    
    // Equality with tolerance
    Vec3Cart eq1{1.0, 2.0, 3.0};
    Vec3Cart eq2{1.0 + 1e-10, 2.0, 3.0};  // nearly equal
    Vec3Cart eq3{1.1, 2.0, 3.0};          // not equal
    
    std::cout << "\nEquality with tolerance:" << std::endl;
    std::cout << "  " << eq1 << " ≈ " << eq2 << "? " << (eq1.IsEqual(eq2) ? "YES" : "NO") << std::endl;
    std::cout << "  " << eq1 << " ≈ " << eq3 << "? " << (eq1.IsEqual(eq3) ? "YES" : "NO") << std::endl;
    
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
// MAIN ENTRY POINT
// =========================================================================
void mml_vector_operations()
{
    std::cout << "\n" << std::string(60, '=') << std::endl;
    std::cout << "           MML Vector Operations Demo" << std::endl;
    std::cout << std::string(60, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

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

    // Summary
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
}
