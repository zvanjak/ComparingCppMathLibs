// Armadillo Matrix Operations Demo
// Demonstrates matrix capabilities of Armadillo - MATLAB-like C++ linear algebra

#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <armadillo>

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Armadillo_Matrix_Creation()
{
    std::cout << "\n--- 1. Creation & Initialization ---\n" << std::endl;
    
    // Basic matrices
    arma::mat zeros_m = arma::zeros(3, 3);
    arma::mat ones_m = arma::ones(3, 3);
    arma::mat eye_m = arma::eye(3, 3);
    arma::mat filled_m(3, 3, arma::fill::value(5.0));
    arma::mat rand_m = arma::randu(3, 3);  // uniform [0,1]
    arma::mat randn_m = arma::randn(3, 3);  // normal N(0,1)
    
    std::cout << "zeros(3,3):\n" << zeros_m << std::endl;
    std::cout << "ones(3,3):\n" << ones_m << std::endl;
    std::cout << "eye(3,3):\n" << eye_m << std::endl;
    std::cout << "fill::value(5.0):\n" << filled_m << std::endl;
    
    // Initializer list (row-major)
    arma::mat init_m = {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    std::cout << "Initializer list (1-9):\n" << init_m << std::endl;
    
    // Fixed size matrices
    arma::mat22 m22;
    m22 << 1 << 2 << arma::endr << 3 << 4;
    std::cout << "Fixed 2x2 (arma::mat22):\n" << m22 << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Armadillo_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    arma::mat A = {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    arma::mat B = {{9, 8, 7}, {6, 5, 4}, {3, 2, 1}};
    
    std::cout << "A:\n" << A << std::endl;
    std::cout << "B:\n" << B << std::endl;
    
    std::cout << "A + B:\n" << (A + B) << std::endl;
    std::cout << "A - B:\n" << (A - B) << std::endl;
    std::cout << "2 * A:\n" << (2.0 * A) << std::endl;
    std::cout << "-A:\n" << (-A) << std::endl;
    
    // Element-wise operations
    std::cout << "A % B (element-wise mult):\n" << (A % B) << std::endl;
    std::cout << "A / B (element-wise div):\n" << (A / B) << std::endl;
}

// =========================================================================
// 3. MATRIX MULTIPLICATION
// =========================================================================
void Demo_Armadillo_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication ---\n" << std::endl;
    
    arma::mat A = {{1, 2, 3}, {4, 5, 6}};  // 2x3
    arma::mat B = {{7, 8}, {9, 10}, {11, 12}};  // 3x2
    
    std::cout << "A (2x3):\n" << A << std::endl;
    std::cout << "B (3x2):\n" << B << std::endl;
    std::cout << "A * B (2x2):\n" << (A * B) << std::endl;
    
    // Matrix-vector multiplication
    arma::vec v = {1, 2, 3};
    std::cout << "A * v:\n" << (A * v) << std::endl;
    
    // Outer product
    arma::vec u = {1, 2};
    arma::vec w = {3, 4, 5};
    std::cout << "Outer product u * w.t():\n" << (u * w.t()) << std::endl;
}

// =========================================================================
// 4. TRANSPOSE
// =========================================================================
void Demo_Armadillo_Matrix_Transpose()
{
    std::cout << "\n--- 4. Transpose ---\n" << std::endl;
    
    arma::mat A = {{1, 2, 3}, {4, 5, 6}};
    
    std::cout << "Original A:\n" << A << std::endl;
    std::cout << "A.t() (transpose):\n" << A.t() << std::endl;
    std::cout << "trans(A):\n" << arma::trans(A) << std::endl;
    
    // Complex matrix - conjugate transpose
    arma::cx_mat C = {{arma::cx_double(1, 2), arma::cx_double(3, 4)}, 
                      {arma::cx_double(5, 6), arma::cx_double(7, 8)}};
    std::cout << "Complex C:\n" << C << std::endl;
    std::cout << "C.t() (conjugate transpose):\n" << C.t() << std::endl;
}

// =========================================================================
// 5. MATRIX INVERSE
// =========================================================================
void Demo_Armadillo_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse ---\n" << std::endl;
    
    arma::mat A = {{2, 1, 1}, {1, 3, 2}, {1, 0, 2}};
    
    std::cout << "A:\n" << A << std::endl;
    
    // Standard inverse
    arma::mat Ainv = arma::inv(A);
    std::cout << "inv(A):\n" << Ainv << std::endl;
    
    // Verify
    std::cout << "Verify A * inv(A):\n" << (A * Ainv) << std::endl;
    
    // Pseudo-inverse for non-square/singular
    arma::mat B = {{1, 2}, {3, 4}, {5, 6}};  // 3x2
    arma::mat Bpinv = arma::pinv(B);
    std::cout << "B (3x2):\n" << B << std::endl;
    std::cout << "pinv(B) (2x3):\n" << Bpinv << std::endl;
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_Armadillo_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    arma::mat sym = {{1, 2, 3}, {2, 5, 6}, {3, 6, 9}};
    
    std::cout << "Symmetric matrix:\n" << sym << std::endl;
    std::cout << "Is symmetric: " << (arma::approx_equal(sym, sym.t(), "absdiff", 1e-10) ? "YES" : "NO") << std::endl;
    
    // Norms
    std::cout << "\nMatrix norms:" << std::endl;
    std::cout << "  Frobenius: " << arma::norm(sym, "fro") << std::endl;
    std::cout << "  1-norm:    " << arma::norm(sym, 1) << std::endl;
    std::cout << "  Inf-norm:  " << arma::norm(sym, "inf") << std::endl;
    
    // Properties
    std::cout << "\nMatrix properties:" << std::endl;
    std::cout << "  Determinant: " << arma::det(sym) << std::endl;
    std::cout << "  Trace:       " << arma::trace(sym) << std::endl;
    std::cout << "  Rank:        " << arma::rank(sym) << std::endl;
    std::cout << "  Size:        " << sym.n_rows << " x " << sym.n_cols << std::endl;
}

// =========================================================================
// 7. SUBMATRICES & VIEWS
// =========================================================================
void Demo_Armadillo_Matrix_Views()
{
    std::cout << "\n--- 7. Submatrices & Views ---\n" << std::endl;
    
    arma::mat A = arma::reshape(arma::linspace(1, 16, 16), 4, 4);
    
    std::cout << "Original A:\n" << A << std::endl;
    
    // Submatrix (MATLAB-like indexing)
    std::cout << "A(1:2, 1:2) submatrix:\n" << A.submat(1, 1, 2, 2) << std::endl;
    
    // Rows and columns
    std::cout << "A.row(1):\n" << A.row(1) << std::endl;
    std::cout << "A.col(2):\n" << A.col(2) << std::endl;
    
    // Diagonal
    std::cout << "A.diag():\n" << A.diag().t() << std::endl;
    
    // Head/tail rows/cols
    std::cout << "A.head_rows(2):\n" << A.head_rows(2) << std::endl;
    std::cout << "A.tail_cols(2):\n" << A.tail_cols(2) << std::endl;
    
    // Modify through subview
    A.submat(0, 0, 1, 1).fill(999);
    std::cout << "After A.submat(0:1,0:1)=999:\n" << A << std::endl;
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_Armadillo_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    arma::mat A = {{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}};
    arma::vec b = {8, -11, -3};
    
    std::cout << "A:\n" << A << std::endl;
    std::cout << "b: " << b.t() << std::endl;
    
    // solve() uses LU for square, QR for overdetermined
    arma::vec x = arma::solve(A, b);
    std::cout << "\nSolution x = solve(A,b): " << x.t() << std::endl;
    
    // Verify
    std::cout << "Verification A*x: " << (A * x).t() << std::endl;
    std::cout << "Residual ||A*x - b||: " << arma::norm(A * x - b) << std::endl;
    
    // Least squares for overdetermined
    arma::mat C = {{1, 1}, {2, 1}, {3, 1}};
    arma::vec d = {1.1, 1.9, 3.0};
    arma::vec y = arma::solve(C, d);  // least squares
    std::cout << "\nLeast squares (overdetermined):" << std::endl;
    std::cout << "Solution: " << y.t() << std::endl;
}

// =========================================================================
// 9. DECOMPOSITIONS
// =========================================================================
void Demo_Armadillo_Matrix_Decompositions()
{
    std::cout << "\n--- 9. Decompositions ---\n" << std::endl;
    
    arma::mat A = {{4, 12, -16}, {12, 37, -43}, {-16, -43, 98}};
    std::cout << "Matrix A:\n" << A << std::endl;
    
    // LU decomposition
    arma::mat L, U, P;
    arma::lu(L, U, P, A);
    std::cout << "LU decomposition:" << std::endl;
    std::cout << "L:\n" << L << std::endl;
    std::cout << "U:\n" << U << std::endl;
    
    // Cholesky (for positive definite)
    arma::mat R = arma::chol(A);
    std::cout << "Cholesky R (A = R.t() * R):\n" << R << std::endl;
    
    // QR decomposition
    arma::mat Q, R_qr;
    arma::qr(Q, R_qr, A);
    std::cout << "QR decomposition:" << std::endl;
    std::cout << "Q:\n" << Q << std::endl;
    
    // SVD
    arma::vec s;
    arma::mat U_svd, V;
    arma::svd(U_svd, s, V, A);
    std::cout << "SVD singular values: " << s.t() << std::endl;
    
    // Determinant
    std::cout << "Determinant: " << arma::det(A) << std::endl;
}

// =========================================================================
// 10. REDUCTIONS
// =========================================================================
void Demo_Armadillo_Matrix_Reductions()
{
    std::cout << "\n--- 10. Reductions ---\n" << std::endl;
    
    arma::mat A = {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    
    std::cout << "Matrix A:\n" << A << std::endl;
    
    // Global reductions
    std::cout << "accu(A) (sum all): " << arma::accu(A) << std::endl;
    std::cout << "mean(A) (overall): " << arma::mean(arma::mean(A)) << std::endl;
    std::cout << "min(A):            " << A.min() << std::endl;
    std::cout << "max(A):            " << A.max() << std::endl;
    
    // Row/column-wise
    std::cout << "\nsum(A, 0) (col sums): " << arma::sum(A, 0);
    std::cout << "sum(A, 1) (row sums): " << arma::sum(A, 1).t();
    std::cout << "mean(A, 0) (col means): " << arma::mean(A, 0);
    std::cout << "mean(A, 1) (row means): " << arma::mean(A, 1).t();
    
    // Index of min/max
    arma::uword i_min = A.index_min();
    arma::uword i_max = A.index_max();
    std::cout << "\nmin at linear index " << i_min << " (row " << i_min % A.n_rows 
              << ", col " << i_min / A.n_rows << ")" << std::endl;
    std::cout << "max at linear index " << i_max << " (row " << i_max % A.n_rows 
              << ", col " << i_max / A.n_rows << ")" << std::endl;
}

// =========================================================================
//                      ADVANCED COMPUTATIONAL TESTS
// =========================================================================

void Advanced_Armadillo_MatrixChainMultiply()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    const int N = 200;
    
    arma::mat A = arma::randu(N, N);
    arma::mat B = arma::randu(N, N);
    arma::mat C = arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat ABC = A * B * C;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 chain A*B*C: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << ABC(0, 0) << std::endl;
}

void Advanced_Armadillo_LinearSystemSolve()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System ---\n" << std::endl;
    const int N = 300;
    
    arma::mat A = 10.0 * arma::eye(N, N) + arma::randu(N, N);
    arma::vec b = arma::randu(N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::vec x = arma::solve(A, b);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 solve: " << duration << " ms" << std::endl;
    std::cout << "x[0]: " << x(0) << std::endl;
}

void Advanced_Armadillo_GramMatrix()
{
    std::cout << "\n--- Advanced Test 3: Gram Matrix Computation ---\n" << std::endl;
    const int M = 500, N = 100;
    
    arma::mat A = arma::randu(M, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat AtA = A.t() * A;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x100 Gram (A'*A): " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << AtA(0, 0) << std::endl;
}

void Advanced_Armadillo_MatrixInverse()
{
    std::cout << "\n--- Advanced Test 4: Matrix Inverse ---\n" << std::endl;
    const int N = 200;
    
    arma::mat A = 10.0 * arma::eye(N, N) + arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat Ainv = arma::inv(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 inverse: " << duration << " ms" << std::endl;
    std::cout << "Ainv[0,0]: " << Ainv(0, 0) << std::endl;
}

void Advanced_Armadillo_Determinant()
{
    std::cout << "\n--- Advanced Test 5: Determinant ---\n" << std::endl;
    const int N = 300;
    
    arma::mat A = 10.0 * arma::eye(N, N) + arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    double det = arma::det(A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 determinant: " << duration << " ms" << std::endl;
    std::cout << "det(A): " << det << std::endl;
}

void Advanced_Armadillo_ElementWise()
{
    std::cout << "\n--- Advanced Test 6: Element-wise Operations ---\n" << std::endl;
    const int N = 500;
    
    arma::mat A = arma::randu(N, N) + 1.0;
    arma::mat B = arma::randu(N, N) + 1.0;
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat result = A % B;  // element-wise multiply
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x500 element-wise multiply: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

void Advanced_Armadillo_Scaling()
{
    std::cout << "\n--- Advanced Test 7: Matrix Scaling ---\n" << std::endl;
    const int N = 500;
    
    arma::mat A = arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat scaled = 3.14159 * A;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 scalar multiply: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << scaled(0, 0) << std::endl;
}

void Advanced_Armadillo_Transpose()
{
    std::cout << "\n--- Advanced Test 8: Large Transpose ---\n" << std::endl;
    const int N = 500;
    
    arma::mat A = arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat At = A.t();
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 transpose: " << duration << " us" << std::endl;
    std::cout << "Verify At[1,0] == A[0,1]: " << (At(1, 0) == A(0, 1) ? "YES" : "NO") << std::endl;
}

void Advanced_Armadillo_Norms()
{
    std::cout << "\n--- Advanced Test 9: Matrix Norm ---\n" << std::endl;
    const int N = 500;
    
    arma::mat A = arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    double frobenius = arma::norm(A, "fro");
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 Frobenius norm: " << duration << " us" << std::endl;
    std::cout << "||A||_F: " << frobenius << std::endl;
}

void Advanced_Armadillo_MatrixAddition()
{
    std::cout << "\n--- Advanced Test 10: Large Matrix Addition ---\n" << std::endl;
    const int N = 500;
    
    arma::mat A = arma::randu(N, N);
    arma::mat B = arma::randu(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat result = A + B;
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 addition: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << result(0, 0) << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void armadillo_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Armadillo Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Demo_Armadillo_Matrix_Creation();
    Demo_Armadillo_Matrix_Arithmetic();
    Demo_Armadillo_Matrix_Multiplication();
    Demo_Armadillo_Matrix_Transpose();
    Demo_Armadillo_Matrix_Inverse();
    Demo_Armadillo_Matrix_Properties();
    Demo_Armadillo_Matrix_Views();
    Demo_Armadillo_Matrix_LinearSystems();
    Demo_Armadillo_Matrix_Decompositions();
    Demo_Armadillo_Matrix_Reductions();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Advanced Computational Tests" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    Advanced_Armadillo_MatrixChainMultiply();
    Advanced_Armadillo_LinearSystemSolve();
    Advanced_Armadillo_GramMatrix();
    Advanced_Armadillo_MatrixInverse();
    Advanced_Armadillo_Determinant();
    Advanced_Armadillo_ElementWise();
    Advanced_Armadillo_Scaling();
    Advanced_Armadillo_Transpose();
    Advanced_Armadillo_Norms();
    Advanced_Armadillo_MatrixAddition();
    
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Armadillo Matrix Operations Complete" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
}
