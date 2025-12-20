// Eigen Matrix Operations Demo
// Demonstrates matrix capabilities of Eigen library
// Expression templates should show significant performance advantages

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <random>
#include <numeric>
#include <algorithm>

#include <Eigen/Dense>
#include <Eigen/LU>
#include <Eigen/Cholesky>

using namespace Eigen;

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_Eigen_Matrix_Creation()
{
    std::cout << "\n--- 1. Matrix Creation & Initialization ---\n" << std::endl;

    // Dynamic matrices
    MatrixXd zeros = MatrixXd::Zero(3, 3);
    MatrixXd ones = MatrixXd::Ones(3, 3);
    MatrixXd constant = MatrixXd::Constant(3, 3, 3.14);
    MatrixXd identity = MatrixXd::Identity(3, 3);
    MatrixXd random = MatrixXd::Random(3, 3);
    
    std::cout << "Dynamic matrices (MatrixXd):" << std::endl;
    std::cout << "  Zero(3,3):\n" << zeros << "\n" << std::endl;
    std::cout << "  Ones(3,3):\n" << ones << "\n" << std::endl;
    std::cout << "  Constant(3,3, 3.14):\n" << constant << "\n" << std::endl;
    std::cout << "  Identity(3,3):\n" << identity << "\n" << std::endl;
    
    // Comma initializer
    Matrix3d init;
    init << 1, 2, 3,
            4, 5, 6,
            7, 8, 9;
    std::cout << "  Comma initialization:\n" << init << "\n" << std::endl;

    // Fixed-size matrices (compile-time dimensions)
    Matrix3d mat3x3_fixed;
    mat3x3_fixed << 1, 2, 3, 4, 5, 6, 7, 8, 9;
    
    Matrix<double, 2, 4> mat2x4_fixed;
    mat2x4_fixed << 1, 2, 3, 4, 5, 6, 7, 8;
    
    std::cout << "Fixed-size matrices:" << std::endl;
    std::cout << "  Matrix3d:\n" << mat3x3_fixed << "\n" << std::endl;
    std::cout << "  Matrix<double, 2, 4>:\n" << mat2x4_fixed << "\n" << std::endl;
    
    // Diagonal matrix
    Vector4d diag_vals(1, 2, 3, 4);
    MatrixXd diag_mat = diag_vals.asDiagonal();
    std::cout << "  Diagonal matrix from vector [1,2,3,4]:\n" << diag_mat << "\n" << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_Eigen_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    Matrix3d A, B;
    A << 1, 2, 3, 4, 5, 6, 7, 8, 9;
    B << 9, 8, 7, 6, 5, 4, 3, 2, 1;
    double k = 2.0;
    
    std::cout << "A =\n" << A << std::endl;
    std::cout << "\nB =\n" << B << std::endl;
    std::cout << "\nk = " << k << std::endl;
    
    std::cout << "\nA + B =\n" << (A + B) << std::endl;
    std::cout << "\nA - B =\n" << (A - B) << std::endl;
    std::cout << "\n-A =\n" << (-A) << std::endl;
    std::cout << "\nA * k =\n" << (A * k) << std::endl;
    std::cout << "\nA / k =\n" << (A / k) << std::endl;
    
    // Coefficient-wise operations
    std::cout << "\nA.cwiseProduct(B) (element-wise mult) =\n" << A.cwiseProduct(B) << std::endl;
    std::cout << "\nA.cwiseQuotient(B) (element-wise div) =\n" << A.cwiseQuotient(B) << std::endl;
}

// =========================================================================
// 3. MATRIX MULTIPLICATION
// =========================================================================
void Demo_Eigen_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication ---\n" << std::endl;
    
    Matrix<double, 2, 3> A;
    Matrix<double, 3, 2> B;
    A << 1, 2, 3, 4, 5, 6;
    B << 7, 8, 9, 10, 11, 12;
    
    std::cout << "A (2x3) =\n" << A << std::endl;
    std::cout << "\nB (3x2) =\n" << B << std::endl;
    
    Matrix2d C = A * B;
    std::cout << "\nA * B (2x2) =\n" << C << std::endl;
    
    // Matrix-Vector multiplication
    Matrix3d M;
    M << 1, 2, 3, 0, 1, 4, 5, 6, 0;
    Vector3d v(1, 2, 3);
    Vector3d result = M * v;
    
    std::cout << "\nMatrix-Vector multiplication:" << std::endl;
    std::cout << "M =\n" << M << std::endl;
    std::cout << "\nv = [" << v.transpose() << "]" << std::endl;
    std::cout << "M * v = [" << result.transpose() << "]" << std::endl;
}

// =========================================================================
// 4. TRANSPOSE & TRACE
// =========================================================================
void Demo_Eigen_Matrix_TransposeTrace()
{
    std::cout << "\n--- 4. Transpose & Trace ---\n" << std::endl;
    
    Matrix<double, 3, 4> A;
    A << 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12;
    
    std::cout << "A (3x4) =\n" << A << std::endl;
    std::cout << "\nA^T (4x3) =\n" << A.transpose() << std::endl;
    
    // Trace (square matrix only)
    Matrix3d sq;
    sq << 1, 2, 3, 4, 5, 6, 7, 8, 9;
    std::cout << "\n\nSquare matrix:\n" << sq << std::endl;
    std::cout << "\nTrace = " << sq.trace() << " (expected: 1+5+9 = 15)" << std::endl;
}

// =========================================================================
// 5. MATRIX INVERSE
// =========================================================================
void Demo_Eigen_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse ---\n" << std::endl;
    
    Matrix3d A;
    A << 1, 2, 3, 0, 1, 4, 5, 6, 0;
    
    std::cout << "A =\n" << A << std::endl;
    
    Matrix3d A_inv = A.inverse();
    std::cout << "\nA^(-1) =\n" << A_inv << std::endl;
    
    // Verify: A * A^(-1) should be identity
    Matrix3d I = A * A_inv;
    std::cout << "\nA * A^(-1) (should be identity) =\n" << I << std::endl;
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_Eigen_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    // Symmetric matrix
    Matrix3d sym;
    sym << 1, 2, 3, 2, 4, 5, 3, 5, 6;
    std::cout << "Symmetric matrix:\n" << sym << std::endl;
    std::cout << "\nIsSymmetric (A == A^T): " << (sym.isApprox(sym.transpose()) ? "YES" : "NO") << std::endl;
    
    // Check if diagonal
    Matrix3d diag = Vector3d(1, 2, 3).asDiagonal();
    std::cout << "\nDiagonal matrix:\n" << diag << std::endl;
    std::cout << "IsDiagonal: " << (diag.isDiagonal() ? "YES" : "NO") << std::endl;
    
    // Identity check
    Matrix3d unit = Matrix3d::Identity();
    std::cout << "\nIdentity matrix isIdentity: " << (unit.isIdentity() ? "YES" : "NO") << std::endl;
    
    // Matrix norms
    Matrix2d norm_test;
    norm_test << 1, -2, 3, -4;
    std::cout << "\nMatrix for norm calculation:\n" << norm_test << std::endl;
    std::cout << "\n  norm() (Frobenius):  " << norm_test.norm() << std::endl;
    std::cout << "  lpNorm<1>():         " << norm_test.lpNorm<1>() << std::endl;
    std::cout << "  lpNorm<Infinity>():  " << norm_test.lpNorm<Infinity>() << std::endl;
}

// =========================================================================
// 7. SUBMATRICES & VIEWS (BLOCKS)
// =========================================================================
void Demo_Eigen_Matrix_BlocksViews()
{
    std::cout << "\n--- 7. Submatrices & Block Operations ---\n" << std::endl;
    
    Matrix4d A;
    A << 1, 2, 3, 4,
         5, 6, 7, 8,
         9, 10, 11, 12,
         13, 14, 15, 16;
    
    std::cout << "Original matrix A:\n" << A << std::endl;
    
    // Extract block (submatrix)
    std::cout << "\nBlock(1,1, 2,2) (2x2 starting at row 1, col 1):\n" << A.block(1, 1, 2, 2) << std::endl;
    
    // Get rows/columns
    std::cout << "\nRow 1: " << A.row(1) << std::endl;
    std::cout << "Col 2: " << A.col(2).transpose() << std::endl;
    
    // Top-left, top-right, bottom-left, bottom-right corners
    std::cout << "\ntopLeftCorner(2,2):\n" << A.topLeftCorner(2, 2) << std::endl;
    std::cout << "\nbottomRightCorner(2,2):\n" << A.bottomRightCorner(2, 2) << std::endl;
    
    // Upper and Lower triangular
    Matrix3d sq;
    sq << 1, 2, 3, 4, 5, 6, 7, 8, 9;
    std::cout << "\nSquare matrix:\n" << sq << std::endl;
    // Note: triangularView returns a view that doesn't have direct ostream operator
    Matrix3d lower_tri = sq.triangularView<Lower>();
    Matrix3d upper_tri = sq.triangularView<Upper>();
    std::cout << "\nLower triangular (triangularView<Lower>()):\n" << lower_tri << std::endl;
    std::cout << "\nUpper triangular (triangularView<Upper>()):\n" << upper_tri << std::endl;
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_Eigen_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    // Solve Ax = b
    Matrix3d A;
    A << 2, 1, -1, -3, -1, 2, -2, 1, 2;
    Vector3d b(8, -11, -3);
    
    std::cout << "System: Ax = b" << std::endl;
    std::cout << "A =\n" << A << std::endl;
    std::cout << "\nb = [" << b.transpose() << "]" << std::endl;
    
    // Multiple solver options in Eigen
    Vector3d x_colPivHouseholder = A.colPivHouseholderQr().solve(b);
    Vector3d x_partialPivLu = A.partialPivLu().solve(b);
    Vector3d x_fullPivLu = A.fullPivLu().solve(b);
    
    std::cout << "\nSolutions:" << std::endl;
    std::cout << "  colPivHouseholderQr: [" << x_colPivHouseholder.transpose() << "]" << std::endl;
    std::cout << "  partialPivLu:        [" << x_partialPivLu.transpose() << "]" << std::endl;
    std::cout << "  fullPivLu:           [" << x_fullPivLu.transpose() << "]" << std::endl;
    
    // Verify
    Vector3d verify = A * x_partialPivLu;
    std::cout << "\nVerification A*x = [" << verify.transpose() << "]" << std::endl;
}

// =========================================================================
// 9. DECOMPOSITIONS
// =========================================================================
void Demo_Eigen_Matrix_Decompositions()
{
    std::cout << "\n--- 9. Matrix Decompositions ---\n" << std::endl;
    
    Matrix3d A;
    A << 4, 12, -16, 12, 37, -43, -16, -43, 98;  // Symmetric positive definite
    
    std::cout << "Matrix A (symmetric positive definite):\n" << A << std::endl;
    
    // LU Decomposition
    PartialPivLU<Matrix3d> lu(A);
    std::cout << "\n--- LU Decomposition ---" << std::endl;
    // Note: triangularView doesn't have direct ostream operator, so we convert to matrix
    Matrix3d L_lu = Matrix3d::Identity();
    L_lu.triangularView<StrictlyLower>() = lu.matrixLU();
    std::cout << "L (reconstructed):\n" << L_lu << std::endl;
    Matrix3d U_lu = lu.matrixLU().triangularView<Upper>();
    std::cout << "U:\n" << U_lu << std::endl;
    
    // Cholesky Decomposition (for symmetric positive definite)
    LLT<Matrix3d> chol(A);
    std::cout << "\n--- Cholesky Decomposition (A = LL^T) ---" << std::endl;
    Matrix3d L_chol = chol.matrixL();  // Convert to matrix for printing
    std::cout << "L:\n" << L_chol << std::endl;
    std::cout << "L*L^T:\n" << (L_chol * L_chol.transpose()) << std::endl;
    
    // QR Decomposition
    Matrix3d B;
    B << 1, 2, 3, 4, 5, 6, 7, 8, 10;
    HouseholderQR<Matrix3d> qr(B);
    std::cout << "\n--- QR Decomposition of B ---" << std::endl;
    std::cout << "B:\n" << B << std::endl;
    Matrix3d Q = qr.householderQ();
    Matrix3d R = qr.matrixQR().triangularView<Upper>();
    std::cout << "Q:\n" << Q << std::endl;
    std::cout << "R:\n" << R << std::endl;
}

// =========================================================================
// 10. REDUCTIONS & VISITORS
// =========================================================================
void Demo_Eigen_Matrix_Reductions()
{
    std::cout << "\n--- 10. Reductions & Visitors ---\n" << std::endl;
    
    Matrix3d A;
    A << 1, 2, 3, 4, 5, 6, 7, 8, 9;
    
    std::cout << "Matrix A:\n" << A << std::endl;
    
    // Reductions
    std::cout << "\nReductions:" << std::endl;
    std::cout << "  sum():     " << A.sum() << std::endl;
    std::cout << "  prod():    " << A.prod() << std::endl;
    std::cout << "  mean():    " << A.mean() << std::endl;
    std::cout << "  minCoeff():" << A.minCoeff() << std::endl;
    std::cout << "  maxCoeff():" << A.maxCoeff() << std::endl;
    
    // Partial reductions
    std::cout << "\nColumn-wise sum: " << A.colwise().sum() << std::endl;
    std::cout << "Row-wise sum:    " << A.rowwise().sum().transpose() << std::endl;
    
    // Find location of min/max
    Index maxRow, maxCol;
    double maxVal = A.maxCoeff(&maxRow, &maxCol);
    std::cout << "\nMax element: " << maxVal << " at (" << maxRow << ", " << maxCol << ")" << std::endl;
    
    // Apply functions element-wise
    std::cout << "\nA.array().square():\n" << A.array().square() << std::endl;
}

// =========================================================================
// ADVANCED TEST 1: MATRIX CHAIN MULTIPLICATION (Expression Template Showcase)
// =========================================================================
void Test_Eigen_MatrixChain()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    std::cout << "Eigen's expression templates optimize this automatically!\n" << std::endl;
    
    const int N = 200;
    const int ITERATIONS = 50;
    
    std::cout << "Computing (A * B * C * D + E * F) * G for " << N << "x" << N << " matrices" << std::endl;
    std::cout << "Iterations: " << ITERATIONS << std::endl;
    
    // Initialize matrices with random values
    MatrixXd A = MatrixXd::Random(N, N);
    MatrixXd B = MatrixXd::Random(N, N);
    MatrixXd C = MatrixXd::Random(N, N);
    MatrixXd D = MatrixXd::Random(N, N);
    MatrixXd E = MatrixXd::Random(N, N);
    MatrixXd F = MatrixXd::Random(N, N);
    MatrixXd G = MatrixXd::Random(N, N);
    
    MatrixXd result(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Eigen's expression templates fuse these operations
        result.noalias() = (A * B * C * D + E * F) * G;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result[0][0]: " << result(0, 0) << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: LARGE LINEAR SYSTEM SOLVE
// =========================================================================
void Test_Eigen_LargeLinearSystem()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System Solve ---\n" << std::endl;
    
    const int N = 500;
    const int NUM_SYSTEMS = 10;
    
    std::cout << "Solving " << NUM_SYSTEMS << " linear systems of size " << N << "x" << N << std::endl;
    
    std::mt19937 rng(123);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    // Create diagonally dominant matrix
    MatrixXd A = MatrixXd::Random(N, N);
    for (int i = 0; i < N; ++i) {
        A(i, i) = A.row(i).cwiseAbs().sum() + 1.0;
    }
    
    VectorXd b = VectorXd::Random(N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_residual = 0.0;
    
    for (int sys = 0; sys < NUM_SYSTEMS; ++sys) {
        VectorXd x = A.partialPivLu().solve(b);
        
        // Compute residual
        double residual = (A * x - b).norm();
        total_residual += residual;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average residual: " << (total_residual / NUM_SYSTEMS) << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: MATRIX POWER & POLYNOMIAL EVALUATION
// =========================================================================
void Test_Eigen_MatrixPower()
{
    std::cout << "\n--- Advanced Test 3: Matrix Power & Polynomial Evaluation ---\n" << std::endl;
    
    const int N = 150;
    const int MAX_POWER = 10;
    const int ITERATIONS = 20;
    
    std::cout << "Computing matrix polynomial p(A) = sum(c_i * A^i)" << std::endl;
    std::cout << "Matrix size: " << N << "x" << N << std::endl;
    
    // Use a matrix with small spectral radius
    MatrixXd A = MatrixXd::Random(N, N) / N;
    A.diagonal().array() += 0.5;
    
    // Polynomial coefficients
    std::vector<double> coeffs(MAX_POWER + 1);
    for (int i = 0; i <= MAX_POWER; ++i) coeffs[i] = 1.0 / (i + 1);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    MatrixXd result(N, N);
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Horner's method
        result = MatrixXd::Constant(N, N, coeffs[MAX_POWER]);
        
        for (int k = MAX_POWER - 1; k >= 0; --k) {
            result = A * result;
            result.diagonal().array() += coeffs[k];
        }
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result trace: " << result.trace() << std::endl;
}

// =========================================================================
// ADVANCED TEST 4: ITERATIVE REFINEMENT
// =========================================================================
void Test_Eigen_IterativeRefinement()
{
    std::cout << "\n--- Advanced Test 4: Iterative Refinement ---\n" << std::endl;
    
    const int N = 300;
    const int MAX_ITER = 5;
    const int NUM_SYSTEMS = 5;
    
    std::cout << "Solving " << N << "x" << N << " systems with iterative refinement" << std::endl;
    
    // Create matrix
    MatrixXd A = MatrixXd::Random(N, N);
    A.diagonal().array() += 5.0;
    
    // Create exact solution and compute b
    VectorXd x_exact = VectorXd::Random(N);
    VectorXd b = A * x_exact;
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_initial_error = 0.0;
    double total_final_error = 0.0;
    
    PartialPivLU<MatrixXd> lu(A);
    
    for (int sys = 0; sys < NUM_SYSTEMS; ++sys) {
        VectorXd x = lu.solve(b);
        
        total_initial_error += (x - x_exact).norm();
        
        // Iterative refinement
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            VectorXd r = b - A * x;
            VectorXd delta = lu.solve(r);
            x += delta;
        }
        
        total_final_error += (x - x_exact).norm();
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average initial error: " << (total_initial_error / NUM_SYSTEMS) << std::endl;
    std::cout << "Average final error:   " << (total_final_error / NUM_SYSTEMS) << std::endl;
}

// =========================================================================
// ADVANCED TEST 5: GRAM MATRIX (A^T * A)
// =========================================================================
void Test_Eigen_GramMatrix()
{
    std::cout << "\n--- Advanced Test 5: Gram Matrix Computation (A^T * A) ---\n" << std::endl;
    
    const int M = 500;
    const int N = 200;
    const int ITERATIONS = 20;
    
    std::cout << "Computing G = A^T * A for " << M << "x" << N << " matrix A" << std::endl;
    std::cout << "Result is " << N << "x" << N << " symmetric positive semi-definite matrix" << std::endl;
    
    MatrixXd A = MatrixXd::Random(M, N);
    MatrixXd G(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Eigen can optimize A^T * A without explicit transpose
        G.noalias() = A.transpose() * A;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    bool is_symmetric = G.isApprox(G.transpose());
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result is symmetric: " << (is_symmetric ? "YES" : "NO") << std::endl;
    std::cout << "Trace(G): " << G.trace() << std::endl;
}

// =========================================================================
// ADVANCED TEST 6: BLOCK MATRIX MULTIPLICATION
// =========================================================================
void Test_Eigen_BlockMultiplication()
{
    std::cout << "\n--- Advanced Test 6: Block Matrix Operations ---\n" << std::endl;
    
    const int N = 256;
    const int BLOCK = 64;
    const int ITERATIONS = 10;
    
    std::cout << "Block matrix multiplication " << N << "x" << N << " with block size " << BLOCK << std::endl;
    
    MatrixXd A = MatrixXd::Random(N, N);
    MatrixXd B = MatrixXd::Random(N, N);
    MatrixXd C(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Eigen handles blocking internally with optimized BLAS
        C.noalias() = A * B;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "C[0][0] = " << C(0, 0) << std::endl;
}

// =========================================================================
// ADVANCED TEST 7: MATRIX EXPONENTIAL APPROXIMATION
// =========================================================================
void Test_Eigen_MatrixExponential()
{
    std::cout << "\n--- Advanced Test 7: Matrix Exponential (Taylor Series) ---\n" << std::endl;
    
    const int N = 100;
    const int TERMS = 15;
    const int ITERATIONS = 30;
    
    std::cout << "Computing exp(A) using " << TERMS << " Taylor series terms" << std::endl;
    std::cout << "Matrix size: " << N << "x" << N << std::endl;
    
    MatrixXd A = MatrixXd::Random(N, N) * 0.1;
    MatrixXd expA(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        expA = MatrixXd::Identity(N, N);
        MatrixXd term = MatrixXd::Identity(N, N);
        
        for (int k = 1; k <= TERMS; ++k) {
            term = term * A / static_cast<double>(k);
            expA += term;
        }
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Trace(exp(A)): " << expA.trace() << std::endl;
}

// =========================================================================
// ADVANCED TEST 8: COVARIANCE MATRIX
// =========================================================================
void Test_Eigen_CovarianceMatrix()
{
    std::cout << "\n--- Advanced Test 8: Covariance Matrix Computation ---\n" << std::endl;
    
    const int N = 10000;
    const int D = 50;
    const int ITERATIONS = 20;
    
    std::cout << "Computing " << D << "x" << D << " covariance matrix from " << N << " samples" << std::endl;
    
    std::mt19937 rng(192021);
    std::normal_distribution<double> dist(0.0, 1.0);
    
    MatrixXd X(N, D);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < D; ++j)
            X(i, j) = dist(rng) * (j + 1);
    
    MatrixXd Cov(D, D);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Center data
        VectorXd mean = X.colwise().mean();
        MatrixXd X_centered = X.rowwise() - mean.transpose();
        
        // Compute covariance
        Cov.noalias() = (X_centered.transpose() * X_centered) / (N - 1);
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Trace(Cov): " << Cov.trace() << std::endl;
    std::cout << "Cov is symmetric: " << (Cov.isApprox(Cov.transpose()) ? "YES" : "NO") << std::endl;
}

// =========================================================================
// ADVANCED TEST 9: POWER ITERATION
// =========================================================================
void Test_Eigen_PowerIteration()
{
    std::cout << "\n--- Advanced Test 9: Power Iteration (Dominant Eigenvalue) ---\n" << std::endl;
    
    const int N = 300;
    const int MAX_ITER = 100;
    const int NUM_MATRICES = 10;
    const double TOL = 1e-10;
    
    std::cout << "Finding dominant eigenvalue of " << NUM_MATRICES << " matrices of size " << N << "x" << N << std::endl;
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_eigenvalue = 0.0;
    int total_iterations = 0;
    
    for (int m = 0; m < NUM_MATRICES; ++m) {
        // Create symmetric positive definite matrix
        MatrixXd A = MatrixXd::Random(N, N);
        A = (A + A.transpose()) / 2.0;
        A.diagonal().array() += N;
        
        VectorXd v = VectorXd::Random(N);
        v.normalize();
        
        double eigenvalue = 0.0;
        
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            total_iterations++;
            
            VectorXd v_new = A * v;
            double new_eigenvalue = v.dot(v_new);
            
            v_new.normalize();
            
            if (std::abs(new_eigenvalue - eigenvalue) < TOL) {
                eigenvalue = new_eigenvalue;
                break;
            }
            
            eigenvalue = new_eigenvalue;
            v = v_new;
        }
        
        total_eigenvalue += eigenvalue;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average dominant eigenvalue: " << (total_eigenvalue / NUM_MATRICES) << std::endl;
    std::cout << "Average iterations to converge: " << (total_iterations / NUM_MATRICES) << std::endl;
}

// =========================================================================
// ADVANCED TEST 10: SYLVESTER EQUATION
// =========================================================================
void Test_Eigen_SylvesterEquation()
{
    std::cout << "\n--- Advanced Test 10: Sylvester-like Matrix Equation ---\n" << std::endl;
    
    const int N = 100;
    const int MAX_ITER = 50;
    const int NUM_EQUATIONS = 10;
    const double DAMPING = 0.5;
    
    std::cout << "Solving " << NUM_EQUATIONS << " Sylvester equations AX + XB = C" << std::endl;
    std::cout << "Matrix size: " << N << "x" << N << std::endl;
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_residual = 0.0;
    
    for (int eq = 0; eq < NUM_EQUATIONS; ++eq) {
        MatrixXd A = MatrixXd::Random(N, N);
        MatrixXd B = MatrixXd::Random(N, N);
        MatrixXd C = MatrixXd::Random(N, N);
        
        A.diagonal().array() += 2.0 * N;
        B.diagonal().array() += 2.0 * N;
        
        MatrixXd X = MatrixXd::Zero(N, N);
        
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            MatrixXd residual = C - A * X - X * B;
            X += residual * DAMPING;
        }
        
        total_residual += (A * X + X * B - C).norm();
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average residual norm: " << (total_residual / NUM_EQUATIONS) << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void eigen_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Eigen Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    // Basic demos
    Demo_Eigen_Matrix_Creation();
    Demo_Eigen_Matrix_Arithmetic();
    Demo_Eigen_Matrix_Multiplication();
    Demo_Eigen_Matrix_TransposeTrace();
    Demo_Eigen_Matrix_Inverse();
    Demo_Eigen_Matrix_Properties();
    Demo_Eigen_Matrix_BlocksViews();
    Demo_Eigen_Matrix_LinearSystems();
    Demo_Eigen_Matrix_Decompositions();
    Demo_Eigen_Matrix_Reductions();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "Eigen Matrix Types Summary:" << std::endl;
    std::cout << std::string(70, '-') << std::endl;
    std::cout << "  MatrixXd         - Dynamic double matrix (heap)" << std::endl;
    std::cout << "  MatrixXf         - Dynamic float matrix (heap)" << std::endl;
    std::cout << "  Matrix3d         - Fixed 3x3 double (stack)" << std::endl;
    std::cout << "  Matrix4f         - Fixed 4x4 float (stack)" << std::endl;
    std::cout << "  Matrix<T,R,C>    - Custom fixed-size matrix" << std::endl;
    std::cout << "  VectorXd         - Dynamic column vector" << std::endl;
    std::cout << "  RowVectorXd      - Dynamic row vector" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << "   (Expression templates should show speedups here)" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Test_Eigen_MatrixChain();
    Test_Eigen_LargeLinearSystem();
    Test_Eigen_MatrixPower();
    Test_Eigen_IterativeRefinement();
    Test_Eigen_GramMatrix();
    Test_Eigen_BlockMultiplication();
    Test_Eigen_MatrixExponential();
    Test_Eigen_CovarianceMatrix();
    Test_Eigen_PowerIteration();
    Test_Eigen_SylvesterEquation();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
}
