// Boost uBLAS Matrix Operations Demo
// Demonstrates matrix capabilities of Boost.uBLAS library

#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>

#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/matrix_proxy.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/triangular.hpp>
#include <boost/numeric/ublas/operation.hpp>

namespace ublas = boost::numeric::ublas;

// Helper to print matrices nicely
template<typename M>
void print_matrix(const M& mat, const std::string& name, int width = 10)
{
    std::cout << name << " (" << mat.size1() << "x" << mat.size2() << "):" << std::endl;
    for (size_t i = 0; i < mat.size1(); ++i) {
        std::cout << "  ";
        for (size_t j = 0; j < mat.size2(); ++j)
            std::cout << std::fixed << std::setprecision(4) << std::setw(width) << mat(i, j);
        std::cout << std::endl;
    }
}

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Boost_Matrix_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Dynamic matrices
    ublas::matrix<double> m_uninit(3, 3);                    // uninitialized
    ublas::zero_matrix<double> m_zeros(3, 3);                // all zeros
    ublas::scalar_matrix<double> m_filled(3, 3, 5.0);        // all 5.0
    ublas::identity_matrix<double> m_identity(3);            // identity
    
    // Manual initialization
    ublas::matrix<double> m_init(3, 3);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            m_init(i, j) = i * 3 + j + 1;  // 1-9
    
    print_matrix(ublas::matrix<double>(m_zeros), "Zero matrix");
    print_matrix(ublas::matrix<double>(m_filled), "Scalar matrix (5.0)");
    print_matrix(ublas::matrix<double>(m_identity), "Identity matrix");
    print_matrix(m_init, "Manual init (1-9)");
    
    // Bounded matrix (fixed size at compile time)
    ublas::bounded_matrix<double, 2, 2> m_bounded;
    m_bounded(0, 0) = 1; m_bounded(0, 1) = 2;
    m_bounded(1, 0) = 3; m_bounded(1, 1) = 4;
    print_matrix(m_bounded, "Bounded 2x2");
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Boost_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    ublas::matrix<double> A(3, 3), B(3, 3);
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            A(i, j) = i * 3 + j + 1;  // 1-9
            B(i, j) = 9 - (i * 3 + j);  // 9-1
        }
    }
    
    print_matrix(A, "A");
    print_matrix(B, "B");
    
    ublas::matrix<double> sum = A + B;
    ublas::matrix<double> diff = A - B;
    ublas::matrix<double> scaled = 2.0 * A;
    ublas::matrix<double> negated = -A;
    
    print_matrix(sum, "A + B");
    print_matrix(diff, "A - B");
    print_matrix(scaled, "2 * A");
    print_matrix(negated, "-A");
}

// =========================================================================
// 3. MATRIX MULTIPLICATION
// =========================================================================
void Demo_Boost_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication ---\n" << std::endl;
    
    ublas::matrix<double> A(2, 3), B(3, 2);
    A(0, 0) = 1; A(0, 1) = 2; A(0, 2) = 3;
    A(1, 0) = 4; A(1, 1) = 5; A(1, 2) = 6;
    
    B(0, 0) = 7; B(0, 1) = 8;
    B(1, 0) = 9; B(1, 1) = 10;
    B(2, 0) = 11; B(2, 1) = 12;
    
    print_matrix(A, "A");
    print_matrix(B, "B");
    
    // prod() for matrix multiplication
    ublas::matrix<double> C = ublas::prod(A, B);
    print_matrix(C, "A * B");
    
    // Matrix-vector multiplication
    ublas::vector<double> v(3);
    v(0) = 1; v(1) = 2; v(2) = 3;
    ublas::vector<double> Av = ublas::prod(A, v);
    std::cout << "A * v = " << Av << std::endl;
    
    // Element-wise product
    ublas::matrix<double> D(2, 3), E(2, 3);
    for (size_t i = 0; i < 2; ++i)
        for (size_t j = 0; j < 3; ++j) {
            D(i, j) = i * 3 + j + 1;
            E(i, j) = 2.0;
        }
    ublas::matrix<double> elem = ublas::element_prod(D, E);
    print_matrix(elem, "element_prod(D, 2's)");
}

// =========================================================================
// 4. TRANSPOSE
// =========================================================================
void Demo_Boost_Matrix_Transpose()
{
    std::cout << "\n--- 4. Transpose ---\n" << std::endl;
    
    ublas::matrix<double> A(2, 3);
    A(0, 0) = 1; A(0, 1) = 2; A(0, 2) = 3;
    A(1, 0) = 4; A(1, 1) = 5; A(1, 2) = 6;
    
    print_matrix(A, "Original A");
    
    // trans() returns a transpose view (not a copy)
    auto At_view = ublas::trans(A);
    std::cout << "trans(A) view = " << At_view << std::endl;
    
    // For actual transpose matrix, copy the view
    ublas::matrix<double> At(At_view);
    print_matrix(At, "Transpose A^T");
}

// =========================================================================
// 5. MATRIX INVERSE (via LU)
// =========================================================================
void Demo_Boost_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse (LU) ---\n" << std::endl;
    
    ublas::matrix<double> A(3, 3);
    A(0, 0) = 2; A(0, 1) = 1; A(0, 2) = 1;
    A(1, 0) = 1; A(1, 1) = 3; A(1, 2) = 2;
    A(2, 0) = 1; A(2, 1) = 0; A(2, 2) = 2;
    
    print_matrix(A, "Original A");
    
    // LU factorization with pivoting
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(A.size1());
    
    int singular = ublas::lu_factorize(LU, pm);
    if (singular == 0) {
        ublas::matrix<double> Ainv = ublas::identity_matrix<double>(A.size1());
        ublas::lu_substitute(LU, pm, Ainv);
        print_matrix(Ainv, "A^(-1)");
        
        // Verify: A * A^(-1) should be identity
        ublas::matrix<double> verify = ublas::prod(A, Ainv);
        print_matrix(verify, "Verify: A * A^(-1)");
    } else {
        std::cout << "Matrix is singular!" << std::endl;
    }
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_Boost_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    // Symmetric matrix
    ublas::matrix<double> sym(3, 3);
    sym(0, 0) = 1; sym(0, 1) = 2; sym(0, 2) = 3;
    sym(1, 0) = 2; sym(1, 1) = 5; sym(1, 2) = 6;
    sym(2, 0) = 3; sym(2, 1) = 6; sym(2, 2) = 9;
    
    print_matrix(sym, "Symmetric matrix");
    
    // Check symmetry manually
    bool is_symmetric = true;
    for (size_t i = 0; i < 3 && is_symmetric; ++i)
        for (size_t j = i + 1; j < 3; ++j)
            if (sym(i, j) != sym(j, i))
                is_symmetric = false;
    std::cout << "Is symmetric: " << (is_symmetric ? "YES" : "NO") << std::endl;
    
    // Frobenius norm (manual)
    double frobenius = 0.0;
    for (size_t i = 0; i < sym.size1(); ++i)
        for (size_t j = 0; j < sym.size2(); ++j)
            frobenius += sym(i, j) * sym(i, j);
    frobenius = std::sqrt(frobenius);
    std::cout << "Frobenius norm: " << frobenius << std::endl;
    
    // Size info
    std::cout << "Size: " << sym.size1() << " x " << sym.size2() << std::endl;
}

// =========================================================================
// 7. SUBMATRICES & VIEWS (Proxies)
// =========================================================================
void Demo_Boost_Matrix_Views()
{
    std::cout << "\n--- 7. Submatrices & Views ---\n" << std::endl;
    
    ublas::matrix<double> A(4, 4);
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j)
            A(i, j) = i * 4 + j + 1;
    
    print_matrix(A, "Original A");
    
    // Submatrix view (range-based)
    ublas::matrix_range<ublas::matrix<double>> sub(A, 
        ublas::range(1, 3), ublas::range(1, 3));
    std::cout << "Submatrix(1:3, 1:3) = " << sub << std::endl;
    
    // Row/column views
    ublas::matrix_row<ublas::matrix<double>> row1(A, 1);
    std::cout << "Row 1 = " << row1 << std::endl;
    
    ublas::matrix_column<ublas::matrix<double>> col2(A, 2);
    std::cout << "Col 2 = " << col2 << std::endl;
    
    // Modify through view (affects original)
    sub(0, 0) = 999;
    print_matrix(A, "A after sub(0,0)=999");
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_Boost_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    ublas::matrix<double> A(3, 3);
    A(0, 0) = 2; A(0, 1) = 1; A(0, 2) = -1;
    A(1, 0) = -3; A(1, 1) = -1; A(1, 2) = 2;
    A(2, 0) = -2; A(2, 1) = 1; A(2, 2) = 2;
    
    ublas::vector<double> b(3);
    b(0) = 8; b(1) = -11; b(2) = -3;
    
    print_matrix(A, "A");
    std::cout << "b = " << b << std::endl;
    
    // Solve via LU
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(3);
    ublas::lu_factorize(LU, pm);
    
    ublas::vector<double> x(b);
    ublas::lu_substitute(LU, pm, x);
    
    std::cout << "\nSolution x = " << x << std::endl;
    
    // Verify
    ublas::vector<double> verify = ublas::prod(A, x);
    std::cout << "Verification A*x = " << verify << std::endl;
}

// =========================================================================
// 9. LU DECOMPOSITION
// =========================================================================
void Demo_Boost_Matrix_LU()
{
    std::cout << "\n--- 9. LU Decomposition ---\n" << std::endl;
    
    ublas::matrix<double> A(3, 3);
    A(0, 0) = 4; A(0, 1) = 12; A(0, 2) = -16;
    A(1, 0) = 12; A(1, 1) = 37; A(1, 2) = -43;
    A(2, 0) = -16; A(2, 1) = -43; A(2, 2) = 98;
    
    print_matrix(A, "Matrix A");
    
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(3);
    ublas::lu_factorize(LU, pm);
    
    print_matrix(LU, "LU combined (L below, U on/above diagonal)");
    
    // Compute determinant from LU (product of diagonal * sign)
    double det = 1.0;
    for (size_t i = 0; i < 3; ++i)
        det *= LU(i, i);
    // Adjust for permutation parity
    int swaps = 0;
    for (size_t i = 0; i < 3; ++i)
        if (pm(i) != i) ++swaps;
    if (swaps % 2 != 0) det = -det;
    
    std::cout << "Determinant: " << det << std::endl;
}

// =========================================================================
// 10. REDUCTIONS
// =========================================================================
void Demo_Boost_Matrix_Reductions()
{
    std::cout << "\n--- 10. Reductions ---\n" << std::endl;
    
    ublas::matrix<double> A(3, 3);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            A(i, j) = i * 3 + j + 1;
    
    print_matrix(A, "Matrix A");
    
    // Sum, min, max (manual - uBLAS doesn't have direct functions)
    double sum = 0.0, min_val = A(0, 0), max_val = A(0, 0);
    size_t min_i = 0, min_j = 0, max_i = 0, max_j = 0;
    
    for (size_t i = 0; i < A.size1(); ++i) {
        for (size_t j = 0; j < A.size2(); ++j) {
            sum += A(i, j);
            if (A(i, j) < min_val) { min_val = A(i, j); min_i = i; min_j = j; }
            if (A(i, j) > max_val) { max_val = A(i, j); max_i = i; max_j = j; }
        }
    }
    
    std::cout << "Sum: " << sum << std::endl;
    std::cout << "Min: " << min_val << " at (" << min_i << ", " << min_j << ")" << std::endl;
    std::cout << "Max: " << max_val << " at (" << max_i << ", " << max_j << ")" << std::endl;
}

// =========================================================================
//                      ADVANCED COMPUTATIONAL TESTS
// =========================================================================

void Advanced_Boost_MatrixChainMultiply()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    const size_t N = 200;
    
    ublas::matrix<double> A(N, N), B(N, N), C(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = (double)rand() / RAND_MAX;
            B(i, j) = (double)rand() / RAND_MAX;
            C(i, j) = (double)rand() / RAND_MAX;
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> AB = ublas::prod(A, B);
    ublas::matrix<double> ABC = ublas::prod(AB, C);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 chain (A*B)*C: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << ABC(0, 0) << std::endl;
}

void Advanced_Boost_LinearSystemSolve()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System ---\n" << std::endl;
    const size_t N = 300;
    
    ublas::matrix<double> A(N, N);
    ublas::vector<double> b(N);
    
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX;
        b(i) = (double)rand() / RAND_MAX;
    }
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(N);
    ublas::lu_factorize(LU, pm);
    ublas::vector<double> x(b);
    ublas::lu_substitute(LU, pm, x);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 LU solve: " << duration << " ms" << std::endl;
    std::cout << "x[0]: " << x(0) << std::endl;
}

void Advanced_Boost_GramMatrix()
{
    std::cout << "\n--- Advanced Test 3: Gram Matrix Computation ---\n" << std::endl;
    const size_t M = 500, N = 100;
    
    ublas::matrix<double> A(M, N);
    for (size_t i = 0; i < M; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> AtA = ublas::prod(ublas::trans(A), A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x100 Gram (A'*A): " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << AtA(0, 0) << std::endl;
}

void Advanced_Boost_MatrixInverse()
{
    std::cout << "\n--- Advanced Test 4: Matrix Inverse ---\n" << std::endl;
    const size_t N = 200;
    
    ublas::matrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(N);
    ublas::lu_factorize(LU, pm);
    ublas::matrix<double> Ainv = ublas::identity_matrix<double>(N);
    ublas::lu_substitute(LU, pm, Ainv);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 inverse: " << duration << " ms" << std::endl;
    std::cout << "Ainv[0,0]: " << Ainv(0, 0) << std::endl;
}

void Advanced_Boost_Determinant()
{
    std::cout << "\n--- Advanced Test 5: Determinant ---\n" << std::endl;
    const size_t N = 300;
    
    ublas::matrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> LU(A);
    ublas::permutation_matrix<size_t> pm(N);
    ublas::lu_factorize(LU, pm);
    
    double det = 1.0;
    for (size_t i = 0; i < N; ++i)
        det *= LU(i, i);
    int swaps = 0;
    for (size_t i = 0; i < N; ++i)
        if (pm(i) != i) ++swaps;
    if (swaps % 2 != 0) det = -det;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 determinant: " << duration << " ms" << std::endl;
    std::cout << "det(A): " << det << std::endl;
}

void Advanced_Boost_ElementWise()
{
    std::cout << "\n--- Advanced Test 6: Element-wise Operations ---\n" << std::endl;
    const size_t N = 500;
    
    ublas::matrix<double> A(N, N), B(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = (double)rand() / RAND_MAX + 1.0;
            B(i, j) = (double)rand() / RAND_MAX + 1.0;
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> result = ublas::element_prod(A, B);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x500 element-wise multiply: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

void Advanced_Boost_Scaling()
{
    std::cout << "\n--- Advanced Test 7: Matrix Scaling ---\n" << std::endl;
    const size_t N = 500;
    
    ublas::matrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> scaled = 3.14159 * A;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 scalar multiply: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << scaled(0, 0) << std::endl;
}

void Advanced_Boost_Transpose()
{
    std::cout << "\n--- Advanced Test 8: Large Transpose ---\n" << std::endl;
    const size_t N = 500;
    
    ublas::matrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> At(ublas::trans(A));
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 transpose: " << duration << " us" << std::endl;
    std::cout << "Verify At[1,0] == A[0,1]: " << (At(1, 0) == A(0, 1) ? "YES" : "NO") << std::endl;
}

void Advanced_Boost_Norms()
{
    std::cout << "\n--- Advanced Test 9: Matrix Norm ---\n" << std::endl;
    const size_t N = 500;
    
    ublas::matrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (double)rand() / RAND_MAX;
    
    auto start = std::chrono::high_resolution_clock::now();
    double frobenius = 0.0;
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            frobenius += A(i, j) * A(i, j);
    frobenius = std::sqrt(frobenius);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 Frobenius norm: " << duration << " us" << std::endl;
    std::cout << "||A||_F: " << frobenius << std::endl;
}

void Advanced_Boost_MatrixAddition()
{
    std::cout << "\n--- Advanced Test 10: Large Matrix Addition ---\n" << std::endl;
    const size_t N = 500;
    
    ublas::matrix<double> A(N, N), B(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = (double)rand() / RAND_MAX;
            B(i, j) = (double)rand() / RAND_MAX;
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    ublas::matrix<double> result = A + B;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 addition: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void boost_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Boost uBLAS Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Demo_Boost_Matrix_Creation();
    Demo_Boost_Matrix_Arithmetic();
    Demo_Boost_Matrix_Multiplication();
    Demo_Boost_Matrix_Transpose();
    Demo_Boost_Matrix_Inverse();
    Demo_Boost_Matrix_Properties();
    Demo_Boost_Matrix_Views();
    Demo_Boost_Matrix_LinearSystems();
    Demo_Boost_Matrix_LU();
    Demo_Boost_Matrix_Reductions();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Advanced Computational Tests" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    Advanced_Boost_MatrixChainMultiply();
    Advanced_Boost_LinearSystemSolve();
    Advanced_Boost_GramMatrix();
    Advanced_Boost_MatrixInverse();
    Advanced_Boost_Determinant();
    Advanced_Boost_ElementWise();
    Advanced_Boost_Scaling();
    Advanced_Boost_Transpose();
    Advanced_Boost_Norms();
    Advanced_Boost_MatrixAddition();
    
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Boost uBLAS Matrix Operations Complete" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
}
