// Blaze Matrix Operations Demo
// Demonstrates matrix capabilities of Blaze - High-performance math with expression templates

#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <random>

#include <blaze/Math.h>

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Blaze_Matrix_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Dynamic matrices
    blaze::DynamicMatrix<double> zeros_m(3, 3, 0.0);
    blaze::DynamicMatrix<double> ones_m(3, 3, 1.0);
    blaze::DynamicMatrix<double> filled_m(3, 3, 5.0);
    blaze::IdentityMatrix<double> eye_m(3);
    
    std::cout << "zeros(3,3):\n" << zeros_m << std::endl;
    std::cout << "ones(3,3):\n" << ones_m << std::endl;
    std::cout << "fill(5.0):\n" << filled_m << std::endl;
    std::cout << "eye(3):\n" << eye_m << std::endl;
    
    // Initializer list
    blaze::DynamicMatrix<double> init_m{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    std::cout << "Initializer list (1-9):\n" << init_m << std::endl;
    
    // Static matrices (fixed size at compile time)
    blaze::StaticMatrix<double, 2UL, 2UL> m22{{1, 2}, {3, 4}};
    std::cout << "Static 2x2:\n" << m22 << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Blaze_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    blaze::DynamicMatrix<double> B{{9, 8, 7}, {6, 5, 4}, {3, 2, 1}};
    
    std::cout << "A:\n" << A << std::endl;
    std::cout << "B:\n" << B << std::endl;
    
    blaze::DynamicMatrix<double> sum = A + B;
    blaze::DynamicMatrix<double> diff = A - B;
    blaze::DynamicMatrix<double> scaled = 2.0 * A;
    blaze::DynamicMatrix<double> negated = -A;
    
    std::cout << "A + B:\n" << sum << std::endl;
    std::cout << "A - B:\n" << diff << std::endl;
    std::cout << "2 * A:\n" << scaled << std::endl;
    std::cout << "-A:\n" << negated << std::endl;
}

// =========================================================================
// 3. MATRIX MULTIPLICATION
// =========================================================================
void Demo_Blaze_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{1, 2, 3}, {4, 5, 6}};  // 2x3
    blaze::DynamicMatrix<double> B{{7, 8}, {9, 10}, {11, 12}};  // 3x2
    
    std::cout << "A (2x3):\n" << A << std::endl;
    std::cout << "B (3x2):\n" << B << std::endl;
    
    blaze::DynamicMatrix<double> C = A * B;
    std::cout << "A * B:\n" << C << std::endl;
    
    // Matrix-vector multiplication
    blaze::DynamicVector<double> v{1, 2, 3};
    blaze::DynamicVector<double> Av = A * v;
    std::cout << "A * v: " << blaze::trans(Av) << std::endl;
    
    // Element-wise product (Schur product)
    blaze::DynamicMatrix<double> D{{1, 2, 3}, {4, 5, 6}};
    blaze::DynamicMatrix<double> E{{2, 2, 2}, {2, 2, 2}};
    blaze::DynamicMatrix<double> schur = D % E;  // element-wise multiply
    std::cout << "D % E (Schur product):\n" << schur << std::endl;
}

// =========================================================================
// 4. TRANSPOSE
// =========================================================================
void Demo_Blaze_Matrix_Transpose()
{
    std::cout << "\n--- 4. Transpose ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{1, 2, 3}, {4, 5, 6}};
    
    std::cout << "Original A:\n" << A << std::endl;
    std::cout << "trans(A):\n" << blaze::trans(A) << std::endl;
    
    // Explicit transpose copy
    blaze::DynamicMatrix<double> At = blaze::trans(A);
    std::cout << "At (copy):\n" << At << std::endl;
}

// =========================================================================
// 5. MATRIX INVERSE
// =========================================================================
void Demo_Blaze_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{2, 1, 1}, {1, 3, 2}, {1, 0, 2}};
    
    std::cout << "A:\n" << A << std::endl;
    
    // Inverse via LU decomposition
    blaze::DynamicMatrix<double> Ainv = blaze::inv(A);
    std::cout << "inv(A):\n" << Ainv << std::endl;
    
    // Verify
    blaze::DynamicMatrix<double> verify = A * Ainv;
    std::cout << "Verify A * inv(A):\n" << verify << std::endl;
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_Blaze_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> sym{{1, 2, 3}, {2, 5, 6}, {3, 6, 9}};
    
    std::cout << "Symmetric matrix:\n" << sym << std::endl;
    
    // Check symmetry
    bool is_symmetric = blaze::isSymmetric(sym);
    std::cout << "Is symmetric: " << (is_symmetric ? "YES" : "NO") << std::endl;
    
    // Norms
    std::cout << "\nMatrix norms:" << std::endl;
    std::cout << "  Frobenius: " << blaze::norm(sym) << std::endl;
    std::cout << "  1-norm:    " << blaze::l1Norm(sym) << std::endl;
    std::cout << "  Inf-norm:  " << blaze::linfNorm(sym) << std::endl;
    
    // Determinant and trace
    std::cout << "\nMatrix properties:" << std::endl;
    std::cout << "  Determinant: " << blaze::det(sym) << std::endl;
    std::cout << "  Trace:       " << blaze::trace(sym) << std::endl;
    std::cout << "  Size:        " << sym.rows() << " x " << sym.columns() << std::endl;
}

// =========================================================================
// 7. SUBMATRICES & VIEWS
// =========================================================================
void Demo_Blaze_Matrix_Views()
{
    std::cout << "\n--- 7. Submatrices & Views ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A(4, 4);
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j)
            A(i, j) = i * 4 + j + 1;
    
    std::cout << "Original A:\n" << A << std::endl;
    
    // Submatrix view
    auto sub = blaze::submatrix(A, 1, 1, 2, 2);  // start row, start col, rows, cols
    std::cout << "submatrix(A, 1, 1, 2, 2):\n" << sub << std::endl;
    
    // Row/column views
    auto row1 = blaze::row(A, 1);
    std::cout << "row(A, 1): " << row1 << std::endl;
    
    auto col2 = blaze::column(A, 2);
    std::cout << "column(A, 2): " << blaze::trans(col2) << std::endl;
    
    // Diagonal view
    auto diag = blaze::diagonal(A);
    std::cout << "diagonal(A): " << diag << std::endl;
    
    // Modify through view
    sub(0, 0) = 999;
    std::cout << "After sub(0,0)=999:\n" << A << std::endl;
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_Blaze_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    blaze::DynamicVector<double> b{8, -11, -3};
    
    std::cout << "A:\n" << A << std::endl;
    std::cout << "b: " << blaze::trans(b) << std::endl;
    
    // Solve via LU
    blaze::DynamicVector<double> x = blaze::solve(A, b);
    std::cout << "\nSolution x = solve(A, b): " << blaze::trans(x) << std::endl;
    
    // Verify
    blaze::DynamicVector<double> verify = A * x;
    std::cout << "Verification A*x: " << blaze::trans(verify) << std::endl;
    
    double residual = blaze::norm(A * x - b);
    std::cout << "Residual ||A*x - b||: " << residual << std::endl;
}

// =========================================================================
// 9. DECOMPOSITIONS
// =========================================================================
void Demo_Blaze_Matrix_Decompositions()
{
    std::cout << "\n--- 9. Decompositions ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{4, 12, -16}, {12, 37, -43}, {-16, -43, 98}};
    std::cout << "Matrix A:\n" << A << std::endl;
    
    // LU decomposition (4 params: A, L, U, P)
    blaze::DynamicMatrix<double> L, U, P;
    blaze::lu(A, L, U, P);
    std::cout << "LU decomposition:" << std::endl;
    std::cout << "L:\n" << L << std::endl;
    std::cout << "U:\n" << U << std::endl;
    
    // Cholesky (2 params: input, output)
    blaze::DynamicMatrix<double> R;
    blaze::llh(A, R);  // lower triangular Cholesky
    std::cout << "Cholesky L (A = L*L'):\n" << R << std::endl;
    
    // Determinant
    std::cout << "Determinant: " << blaze::det(A) << std::endl;
}

// =========================================================================
// 10. REDUCTIONS
// =========================================================================
void Demo_Blaze_Matrix_Reductions()
{
    std::cout << "\n--- 10. Reductions ---\n" << std::endl;
    
    blaze::DynamicMatrix<double> A{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    
    std::cout << "Matrix A:\n" << A << std::endl;
    
    // Global reductions
    std::cout << "sum(A):  " << blaze::sum(A) << std::endl;
    std::cout << "mean(A): " << blaze::mean(A) << std::endl;
    std::cout << "min(A):  " << blaze::min(A) << std::endl;
    std::cout << "max(A):  " << blaze::max(A) << std::endl;
    
    // Row/column-wise - need to use explicit reduce
    std::cout << "\nRow sums: [";
    for (size_t i = 0; i < A.rows(); ++i)
        std::cout << blaze::sum(blaze::row(A, i)) << (i < A.rows()-1 ? ", " : "");
    std::cout << "]" << std::endl;
    
    std::cout << "Col sums: [";
    for (size_t j = 0; j < A.columns(); ++j)
        std::cout << blaze::sum(blaze::column(A, j)) << (j < A.columns()-1 ? ", " : "");
    std::cout << "]" << std::endl;
}

// =========================================================================
//                      ADVANCED COMPUTATIONAL TESTS
// =========================================================================

void Advanced_Blaze_MatrixChainMultiply()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    const size_t N = 200;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N), B(N, N), C(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = dis(gen);
            B(i, j) = dis(gen);
            C(i, j) = dis(gen);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> ABC = A * B * C;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 chain A*B*C: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << ABC(0, 0) << std::endl;
}

void Advanced_Blaze_LinearSystemSolve()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System ---\n" << std::endl;
    const size_t N = 300;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    blaze::DynamicVector<double> b(N);
    
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + dis(gen) : dis(gen);
        b[i] = dis(gen);
    }
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicVector<double> x = blaze::solve(A, b);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 solve: " << duration << " ms" << std::endl;
    std::cout << "x[0]: " << x[0] << std::endl;
}

void Advanced_Blaze_GramMatrix()
{
    std::cout << "\n--- Advanced Test 3: Gram Matrix Computation ---\n" << std::endl;
    const size_t M = 500, N = 100;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(M, N);
    for (size_t i = 0; i < M; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> AtA = blaze::trans(A) * A;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x100 Gram (A'*A): " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << AtA(0, 0) << std::endl;
}

void Advanced_Blaze_MatrixInverse()
{
    std::cout << "\n--- Advanced Test 4: Matrix Inverse ---\n" << std::endl;
    const size_t N = 200;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + dis(gen) : dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> Ainv = blaze::inv(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 inverse: " << duration << " ms" << std::endl;
    std::cout << "Ainv[0,0]: " << Ainv(0, 0) << std::endl;
}

void Advanced_Blaze_Determinant()
{
    std::cout << "\n--- Advanced Test 5: Determinant ---\n" << std::endl;
    const size_t N = 300;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = (i == j) ? 10.0 + dis(gen) : dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    double det = blaze::det(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 determinant: " << duration << " ms" << std::endl;
    std::cout << "det(A): " << det << std::endl;
}

void Advanced_Blaze_ElementWise()
{
    std::cout << "\n--- Advanced Test 6: Element-wise Operations ---\n" << std::endl;
    const size_t N = 500;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(1.0, 2.0);
    
    blaze::DynamicMatrix<double> A(N, N), B(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = dis(gen);
            B(i, j) = dis(gen);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> result = A % B;  // Schur product
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x500 element-wise multiply: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

void Advanced_Blaze_Scaling()
{
    std::cout << "\n--- Advanced Test 7: Matrix Scaling ---\n" << std::endl;
    const size_t N = 500;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> scaled = 3.14159 * A;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 scalar multiply: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << scaled(0, 0) << std::endl;
}

void Advanced_Blaze_Transpose()
{
    std::cout << "\n--- Advanced Test 8: Large Transpose ---\n" << std::endl;
    const size_t N = 500;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> At = blaze::trans(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 transpose: " << duration << " us" << std::endl;
    std::cout << "Verify At[1,0] == A[0,1]: " << (At(1, 0) == A(0, 1) ? "YES" : "NO") << std::endl;
}

void Advanced_Blaze_Norms()
{
    std::cout << "\n--- Advanced Test 9: Matrix Norm ---\n" << std::endl;
    const size_t N = 500;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            A(i, j) = dis(gen);
    
    auto start = std::chrono::high_resolution_clock::now();
    double frobenius = blaze::norm(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 Frobenius norm: " << duration << " us" << std::endl;
    std::cout << "||A||_F: " << frobenius << std::endl;
}

void Advanced_Blaze_MatrixAddition()
{
    std::cout << "\n--- Advanced Test 10: Large Matrix Addition ---\n" << std::endl;
    const size_t N = 500;
    
    std::mt19937 gen(42);
    std::uniform_real_distribution<> dis(0.0, 1.0);
    
    blaze::DynamicMatrix<double> A(N, N), B(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            A(i, j) = dis(gen);
            B(i, j) = dis(gen);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    blaze::DynamicMatrix<double> result = A + B;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 addition: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void blaze_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Blaze Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Demo_Blaze_Matrix_Creation();
    Demo_Blaze_Matrix_Arithmetic();
    Demo_Blaze_Matrix_Multiplication();
    Demo_Blaze_Matrix_Transpose();
    Demo_Blaze_Matrix_Inverse();
    Demo_Blaze_Matrix_Properties();
    Demo_Blaze_Matrix_Views();
    Demo_Blaze_Matrix_LinearSystems();
    Demo_Blaze_Matrix_Decompositions();
    Demo_Blaze_Matrix_Reductions();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Advanced Computational Tests" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    Advanced_Blaze_MatrixChainMultiply();
    Advanced_Blaze_LinearSystemSolve();
    Advanced_Blaze_GramMatrix();
    Advanced_Blaze_MatrixInverse();
    Advanced_Blaze_Determinant();
    Advanced_Blaze_ElementWise();
    Advanced_Blaze_Scaling();
    Advanced_Blaze_Transpose();
    Advanced_Blaze_Norms();
    Advanced_Blaze_MatrixAddition();
    
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Blaze Matrix Operations Complete" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
}
