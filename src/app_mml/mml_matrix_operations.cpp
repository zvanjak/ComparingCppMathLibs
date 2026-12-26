// MML Matrix Operations Demo
// Demonstrates matrix capabilities of My Math Library (MML)
// Focus on computationally intensive algorithms that highlight expression template advantages

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <chrono>
#include <random>
#include <numeric>
#include <algorithm>

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Vector/VectorN.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Matrix/MatrixNM.h>
#include <mml/core/LinAlgEqSolvers.h>
#include <mml/algorithms/MatrixAlg.h>

using namespace MML;

// Helper to print matrix with custom width/precision
template<typename T>
void PrintMatrix(const Matrix<T>& mat, std::ostream& os, int width = 10, int precision = 4)
{
    mat.Print(os, width, precision);
}

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_MML_Matrix_Creation()
{
    std::cout << "\n--- 1. Matrix Creation & Initialization ---\n" << std::endl;

    // Dynamic matrices
    Matrix<double> zeros(3, 3);                       // Zero-initialized
    Matrix<double> filled(3, 3, 3.14);                // Fill with value
    Matrix<double> unit = Matrix<double>::Identity(3);
    
    // Initializer list
    Matrix<double> init(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9});
    
    // From vector of vectors
    Matrix<double> from_vec(std::vector<std::vector<double>>{
        {1.0, 2.0, 3.0},
        {4.0, 5.0, 6.0},
        {7.0, 8.0, 9.0}
    });
    
    std::cout << "Dynamic matrices (Matrix<double>):" << std::endl;
    std::cout << "  zeros(3,3):" << std::endl;
    PrintMatrix(zeros, std::cout, 8, 2);
    std::cout << std::endl;
    
    std::cout << "\n  filled(3,3, 3.14):" << std::endl;
    PrintMatrix(filled, std::cout, 8, 2);
    std::cout << std::endl;
    
    std::cout << "\n  unit matrix:" << std::endl;
    PrintMatrix(unit, std::cout, 8, 2);
    std::cout << std::endl;
    
    std::cout << "\n  init (from initializer_list):" << std::endl;
    PrintMatrix(init, std::cout, 8, 2);
    std::cout << std::endl;

    // Fixed-size matrices (compile-time dimensions)
    MatrixNM<double, 3, 3> mat3x3_fixed{
        {1.0, 2.0, 3.0},
        {4.0, 5.0, 6.0},
        {7.0, 8.0, 9.0}
    };
    MatrixNM<double, 2, 4> mat2x4_fixed{
        {1, 2, 3, 4},
        {5, 6, 7, 8}
    };
    
    std::cout << "\nFixed-size matrices (MatrixNM):" << std::endl;
    std::cout << "  MatrixNM<double, 3, 3>:" << std::endl;
    for (int i = 0; i < 3; ++i) {
        std::cout << "    [";
        for (int j = 0; j < 3; ++j)
            std::cout << std::fixed << std::setprecision(2) << std::setw(6) << mat3x3_fixed(i, j);
        std::cout << " ]" << std::endl;
    }
    
    // Diagonal matrix
    Vector<double> diag_vals{1.0, 2.0, 3.0, 4.0};
    Matrix<double> diag_mat = Matrix<double>::Diagonal(diag_vals);
    std::cout << "\n  Diagonal matrix from vector [1,2,3,4]:" << std::endl;
    PrintMatrix(diag_mat, std::cout, 8, 2);
    std::cout << std::endl;
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_MML_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    Matrix<double> A(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9});
    Matrix<double> B(3, 3, {9, 8, 7, 6, 5, 4, 3, 2, 1});
    double k = 2.0;
    
    std::cout << "A = " << std::endl;
    PrintMatrix(A, std::cout, 8, 2);
    std::cout << "\nB = " << std::endl;
    PrintMatrix(B, std::cout, 8, 2);
    std::cout << "\nk = " << k << std::endl;
    
    Matrix<double> sum = A + B;
    Matrix<double> diff = A - B;
    Matrix<double> neg = -A;
    Matrix<double> scaled = A * k;
    Matrix<double> divided = A / k;
    
    std::cout << "\nA + B = " << std::endl;
    PrintMatrix(sum, std::cout, 8, 2);
    std::cout << "\nA - B = " << std::endl;
    PrintMatrix(diff, std::cout, 8, 2);
    std::cout << "\n-A = " << std::endl;
    PrintMatrix(neg, std::cout, 8, 2);
    std::cout << "\nA * k = " << std::endl;
    PrintMatrix(scaled, std::cout, 8, 2);
    std::cout << "\nA / k = " << std::endl;
    PrintMatrix(divided, std::cout, 8, 2);
    std::cout << std::endl;
}

// =========================================================================
// 3. MATRIX MULTIPLICATION
// =========================================================================
void Demo_MML_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication ---\n" << std::endl;
    
    Matrix<double> A(2, 3, {1, 2, 3, 4, 5, 6});
    Matrix<double> B(3, 2, {7, 8, 9, 10, 11, 12});
    
    std::cout << "A (2x3) = " << std::endl;
    PrintMatrix(A, std::cout, 8, 2);
    std::cout << "\nB (3x2) = " << std::endl;
    PrintMatrix(B, std::cout, 8, 2);
    
    Matrix<double> C = A * B;
    std::cout << "\nA * B (2x2) = " << std::endl;
    PrintMatrix(C, std::cout, 8, 2);
    std::cout << std::endl;
    
    // Matrix-Vector multiplication
    Matrix<double> M(3, 3, {1, 2, 3, 0, 1, 4, 5, 6, 0});
    Vector<double> v{1, 2, 3};
    Vector<double> result = M * v;
    
    std::cout << "\nMatrix-Vector multiplication:" << std::endl;
    std::cout << "M = " << std::endl;
    PrintMatrix(M, std::cout, 8, 2);
    std::cout << "\nv = [" << v[0] << ", " << v[1] << ", " << v[2] << "]" << std::endl;
    std::cout << "M * v = [" << result[0] << ", " << result[1] << ", " << result[2] << "]" << std::endl;
}

// =========================================================================
// 4. TRANSPOSE & TRACE
// =========================================================================
void Demo_MML_Matrix_TransposeTrace()
{
    std::cout << "\n--- 4. Transpose & Trace ---\n" << std::endl;
    
    Matrix<double> A(3, 4, {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12});
    
    std::cout << "A (3x4) = " << std::endl;
    PrintMatrix(A, std::cout, 8, 2);
    
    Matrix<double> At = A.transpose();
    std::cout << "\nA^T (4x3) = " << std::endl;
    PrintMatrix(At, std::cout, 8, 2);
    
    // Trace (square matrix only)
    Matrix<double> sq(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9});
    std::cout << "\n\nSquare matrix:" << std::endl;
    PrintMatrix(sq, std::cout, 8, 2);
    std::cout << "\nTrace = " << sq.trace() << " (expected: 1+5+9 = 15)" << std::endl;
}

// =========================================================================
// 5. MATRIX INVERSE
// =========================================================================
void Demo_MML_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse ---\n" << std::endl;
    
    Matrix<double> A(3, 3, {1, 2, 3, 0, 1, 4, 5, 6, 0});
    
    std::cout << "A = " << std::endl;
    PrintMatrix(A, std::cout, 10, 4);
    
    Matrix<double> A_inv = MatrixAlg::Inverse(A);
    std::cout << "\nA^(-1) = " << std::endl;
    PrintMatrix(A_inv, std::cout, 10, 4);
    
    // Verify: A * A^(-1) should be identity
    Matrix<double> I = A * A_inv;
    std::cout << "\nA * A^(-1) (should be identity) = " << std::endl;
    PrintMatrix(I, std::cout, 10, 4);
    std::cout << std::endl;
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_MML_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    // Symmetric matrix
    Matrix<double> sym(3, 3, {1, 2, 3, 2, 4, 5, 3, 5, 6});
    std::cout << "Symmetric matrix:" << std::endl;
    PrintMatrix(sym, std::cout, 8, 2);
    std::cout << "\nIsSymmetric: " << (MatrixAlg::IsSymmetric(sym) ? "YES" : "NO") << std::endl;
    
    // Diagonal dominant matrix
    Matrix<double> diag_dom(3, 3, {10, 1, 1, 2, 12, 1, 1, 1, 15});
    std::cout << "\nDiagonally dominant matrix:" << std::endl;
    PrintMatrix(diag_dom, std::cout, 8, 2);
    std::cout << "\nIsDiagDominant: " << (MatrixAlg::IsDiagonallyDominant(diag_dom) ? "YES" : "NO") << std::endl;
    
    // Unit matrix check
    Matrix<double> unit = Matrix<double>::Identity(3);
    std::cout << "\nUnit matrix IsUnit: " << (unit.isIdentity() ? "YES" : "NO") << std::endl;
    
    // Matrix norms
    Matrix<double> norm_test(2, 2, {1, -2, 3, -4});
    std::cout << "\nMatrix for norm calculation:" << std::endl;
    PrintMatrix(norm_test, std::cout, 8, 2);
    std::cout << "\n  NormL1:   " << MatrixAlg::OneNorm(norm_test) << std::endl;
    std::cout << "  NormL2:   " << MatrixAlg::FrobeniusNorm(norm_test) << std::endl;
    std::cout << "  NormLInf: " << MatrixAlg::InfinityNorm(norm_test) << std::endl;
}

// =========================================================================
// 7. SUBMATRICES & VIEWS
// =========================================================================
void Demo_MML_Matrix_SubmatricesViews()
{
    std::cout << "\n--- 7. Submatrices & Views ---\n" << std::endl;
    
    Matrix<double> A(4, 4, {
        1, 2, 3, 4,
        5, 6, 7, 8,
        9, 10, 11, 12,
        13, 14, 15, 16
    });
    
    std::cout << "Original matrix A:" << std::endl;
    PrintMatrix(A, std::cout, 6, 0);
    
    // Extract submatrix
    Matrix<double> sub = A.GetSubmatrix(1, 1, 2, 2);
    std::cout << "\nSubmatrix (rows 1-2, cols 1-2):" << std::endl;
    PrintMatrix(sub, std::cout, 6, 0);
    
    // Get rows/columns as vectors
    Vector<double> row1 = A.VectorFromRow(1);
    Vector<double> col2 = A.VectorFromColumn(2);
    std::cout << "\nRow 1: [";
    for (int i = 0; i < row1.size(); ++i) std::cout << (i > 0 ? ", " : "") << row1[i];
    std::cout << "]" << std::endl;
    std::cout << "Col 2: [";
    for (int i = 0; i < col2.size(); ++i) std::cout << (i > 0 ? ", " : "") << col2[i];
    std::cout << "]" << std::endl;
    
    // Upper and Lower triangular
    Matrix<double> sq(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9});
    std::cout << "\nSquare matrix:" << std::endl;
    PrintMatrix(sq, std::cout, 6, 0);
    std::cout << "\nLower triangular:" << std::endl;
    PrintMatrix(sq.GetLower(), std::cout, 6, 0);
    std::cout << "\nUpper triangular:" << std::endl;
    PrintMatrix(sq.GetUpper(), std::cout, 6, 0);
    std::cout << std::endl;
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_MML_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    // Solve Ax = b using Gauss-Jordan
    Matrix<double> A(3, 3, {2, 1, -1, -3, -1, 2, -2, 1, 2});
    Vector<double> b{8, -11, -3};
    
    std::cout << "System: Ax = b" << std::endl;
    std::cout << "A = " << std::endl;
    PrintMatrix(A, std::cout, 8, 2);
    std::cout << "\nb = [" << b[0] << ", " << b[1] << ", " << b[2] << "]" << std::endl;
    
    // Make copies for solving
    Matrix<double> A_copy = A;
    Vector<double> x = GaussJordanSolver<double>::Solve(A_copy, b);
    
    std::cout << "\nSolution x = [" << x[0] << ", " << x[1] << ", " << x[2] << "]" << std::endl;
    
    // Verify
    Vector<double> verify = A * x;
    std::cout << "Verification A*x = [" << verify[0] << ", " << verify[1] << ", " << verify[2] << "]" << std::endl;
}

// =========================================================================
// 9. LU DECOMPOSITION
// =========================================================================
void Demo_MML_Matrix_LUDecomposition()
{
    std::cout << "\n--- 9. LU Decomposition ---\n" << std::endl;
    
    Matrix<double> A(3, 3, {2, -1, 0, -1, 2, -1, 0, -1, 2});
    
    std::cout << "Matrix A (tridiagonal):" << std::endl;
    PrintMatrix(A, std::cout, 8, 2);
    
    // Get L and U manually (simplified for demo - MML has LU solver internally)
    Matrix<double> L = A.GetLower();
    Matrix<double> U = A.GetUpper();
    
    std::cout << "\nLower triangular part:" << std::endl;
    PrintMatrix(L, std::cout, 8, 2);
    std::cout << "\nUpper triangular part:" << std::endl;
    PrintMatrix(U, std::cout, 8, 2);
    std::cout << std::endl;
}

// =========================================================================
// 10. ITERATORS & ALGORITHMS
// =========================================================================
void Demo_MML_Matrix_Iterators()
{
    std::cout << "\n--- 10. Iterators & STL Algorithms ---\n" << std::endl;
    
    Matrix<double> A(3, 3, {1, 2, 3, 4, 5, 6, 7, 8, 9});
    
    std::cout << "Original matrix:" << std::endl;
    PrintMatrix(A, std::cout, 6, 0);
    
    // Sum all elements using STL
    double sum = std::accumulate(A.begin(), A.end(), 0.0);
    std::cout << "\nSum of all elements (using iterators): " << sum << std::endl;
    
    // Find max element
    auto max_it = std::max_element(A.begin(), A.end());
    std::cout << "Max element: " << *max_it << std::endl;
    
    // Count elements > 5
    int count = std::count_if(A.begin(), A.end(), [](double x) { return x > 5; });
    std::cout << "Elements > 5: " << count << std::endl;
    
    // Transform - square all elements (create new matrix)
    Matrix<double> squared(3, 3);
    std::transform(A.begin(), A.end(), squared.begin(), [](double x) { return x * x; });
    std::cout << "\nSquared matrix:" << std::endl;
    PrintMatrix(squared, std::cout, 6, 0);
    std::cout << std::endl;
}

// =========================================================================
// ADVANCED TEST 1: MATRIX CHAIN MULTIPLICATION (Expression Template Showcase)
// =========================================================================
void Test_MML_MatrixChain()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    std::cout << "This test highlights where expression templates shine!\n" << std::endl;
    
    // Without expression templates, each intermediate result creates a temporary
    // Expression templates (Eigen, Blaze) can fuse operations and avoid temporaries
    
    const int N = 200;
    const int ITERATIONS = 50;
    
    std::cout << "Computing (A * B * C * D + E * F) * G for " << N << "x" << N << " matrices" << std::endl;
    std::cout << "Iterations: " << ITERATIONS << std::endl;
    
    // Initialize matrices with random values
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    auto fill_matrix = [&](Matrix<double>& M) {
        for (int i = 0; i < M.rows(); ++i)
            for (int j = 0; j < M.cols(); ++j)
                M[i][j] = dist(rng);
    };
    
    Matrix<double> A(N, N), B(N, N), C(N, N), D(N, N), E(N, N), F(N, N), G(N, N);
    fill_matrix(A); fill_matrix(B); fill_matrix(C); fill_matrix(D);
    fill_matrix(E); fill_matrix(F); fill_matrix(G);
    
    Matrix<double> result(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Traditional approach: creates temporaries at each step
        Matrix<double> AB = A * B;      // temp 1
        Matrix<double> ABC = AB * C;    // temp 2
        Matrix<double> ABCD = ABC * D;  // temp 3
        Matrix<double> EF = E * F;      // temp 4
        Matrix<double> sum = ABCD + EF; // temp 5
        result = sum * G;               // temp 6
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result[0][0]: " << result[0][0] << std::endl;
    std::cout << "\nNote: Libraries with expression templates can optimize this chain" << std::endl;
    std::cout << "by fusing operations and reducing temporary allocations." << std::endl;
}

// =========================================================================
// ADVANCED TEST 2: LARGE LINEAR SYSTEM SOLVE
// =========================================================================
void Test_MML_LargeLinearSystem()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System Solve ---\n" << std::endl;
    
    const int N = 500;
    const int NUM_SYSTEMS = 10;
    
    std::cout << "Solving " << NUM_SYSTEMS << " linear systems of size " << N << "x" << N << std::endl;
    
    std::mt19937 rng(123);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    // Create diagonally dominant matrix (ensures solvability)
    Matrix<double> A(N, N);
    for (int i = 0; i < N; ++i) {
        double row_sum = 0.0;
        for (int j = 0; j < N; ++j) {
            if (i != j) {
                A[i][j] = dist(rng);
                row_sum += std::abs(A[i][j]);
            }
        }
        A[i][i] = row_sum + 1.0 + std::abs(dist(rng)); // Ensure diagonal dominance
    }
    
    Vector<double> b(N);
    for (int i = 0; i < N; ++i) b[i] = dist(rng);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_residual = 0.0;
    
    for (int sys = 0; sys < NUM_SYSTEMS; ++sys) {
        Matrix<double> A_copy = A;
        Vector<double> x = GaussJordanSolver<double>::Solve(A_copy, b);
        
        // Compute residual ||Ax - b||
        Vector<double> Ax = A * x;
        double residual = 0.0;
        for (int i = 0; i < N; ++i) {
            double diff = Ax[i] - b[i];
            residual += diff * diff;
        }
        total_residual += std::sqrt(residual);
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average residual: " << (total_residual / NUM_SYSTEMS) << std::endl;
}

// =========================================================================
// ADVANCED TEST 3: MATRIX POWER & POLYNOMIAL EVALUATION
// =========================================================================
void Test_MML_MatrixPower()
{
    std::cout << "\n--- Advanced Test 3: Matrix Power & Polynomial Evaluation ---\n" << std::endl;
    
    // Compute A^n and evaluate matrix polynomial p(A) = c0*I + c1*A + c2*A^2 + ... + cn*A^n
    // Expression templates can optimize this significantly
    
    const int N = 150;
    const int MAX_POWER = 10;
    const int ITERATIONS = 20;
    
    std::cout << "Computing matrix powers up to A^" << MAX_POWER << " for " << N << "x" << N << " matrix" << std::endl;
    std::cout << "Then evaluating polynomial p(A) = sum(c_i * A^i)" << std::endl;
    
    std::mt19937 rng(456);
    std::uniform_real_distribution<double> dist(-0.5, 0.5);
    
    // Use a matrix with small spectral radius to avoid overflow
    Matrix<double> A(N, N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            A[i][j] = dist(rng) / N; // Scale down to keep spectral radius < 1
        }
        A[i][i] += 0.5; // Add to diagonal
    }
    
    // Polynomial coefficients
    std::vector<double> coeffs(MAX_POWER + 1);
    for (int i = 0; i <= MAX_POWER; ++i) coeffs[i] = 1.0 / (i + 1);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    Matrix<double> result(N, N);
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Horner's method: p(A) = c0 + A*(c1 + A*(c2 + ... + A*cn))
        result = Matrix<double>(N, N, coeffs[MAX_POWER]);
        
        for (int k = MAX_POWER - 1; k >= 0; --k) {
            result = A * result;
            // Add c_k * I
            for (int i = 0; i < N; ++i) result[i][i] += coeffs[k];
        }
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result trace: " << result.trace() << std::endl;
}

// =========================================================================
// ADVANCED TEST 4: ITERATIVE REFINEMENT (Ax = b with residual correction)
// =========================================================================
void Test_MML_IterativeRefinement()
{
    std::cout << "\n--- Advanced Test 4: Iterative Refinement ---\n" << std::endl;
    
    // Solve Ax = b, then iteratively improve using residual
    // r = b - Ax, solve A*delta = r, x = x + delta
    
    const int N = 300;
    const int MAX_ITER = 5;
    const int NUM_SYSTEMS = 5;
    
    std::cout << "Solving " << N << "x" << N << " systems with iterative refinement" << std::endl;
    
    std::mt19937 rng(789);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    // Create ill-conditioned matrix
    Matrix<double> A(N, N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            A[i][j] = dist(rng);
        }
        A[i][i] += 5.0; // Make diagonally dominant
    }
    
    // Create exact solution and compute b
    Vector<double> x_exact(N);
    for (int i = 0; i < N; ++i) x_exact[i] = dist(rng);
    Vector<double> b = A * x_exact;
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_initial_error = 0.0;
    double total_final_error = 0.0;
    
    for (int sys = 0; sys < NUM_SYSTEMS; ++sys) {
        // Initial solve
        Matrix<double> A_work = A;
        Vector<double> x = GaussJordanSolver<double>::Solve(A_work, b);
        
        // Compute initial error
        double initial_error = 0.0;
        for (int i = 0; i < N; ++i) {
            double diff = x[i] - x_exact[i];
            initial_error += diff * diff;
        }
        total_initial_error += std::sqrt(initial_error);
        
        // Iterative refinement
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            // Compute residual r = b - Ax
            Vector<double> Ax = A * x;
            Vector<double> r(N);
            for (int i = 0; i < N; ++i) r[i] = b[i] - Ax[i];
            
            // Solve A*delta = r
            A_work = A;
            Vector<double> delta = GaussJordanSolver<double>::Solve(A_work, r);
            
            // Update x = x + delta
            for (int i = 0; i < N; ++i) x[i] += delta[i];
        }
        
        // Compute final error
        double final_error = 0.0;
        for (int i = 0; i < N; ++i) {
            double diff = x[i] - x_exact[i];
            final_error += diff * diff;
        }
        total_final_error += std::sqrt(final_error);
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average initial error: " << (total_initial_error / NUM_SYSTEMS) << std::endl;
    std::cout << "Average final error:   " << (total_final_error / NUM_SYSTEMS) << std::endl;
}

// =========================================================================
// ADVANCED TEST 5: GRAM MATRIX & CHOLESKY-LIKE COMPUTATION
// =========================================================================
void Test_MML_GramMatrix()
{
    std::cout << "\n--- Advanced Test 5: Gram Matrix Computation (A^T * A) ---\n" << std::endl;
    
    // Computing G = A^T * A is common in least squares, covariance matrices, etc.
    // Expression templates excel here: can compute without forming explicit transpose
    
    const int M = 500;  // rows
    const int N = 200;  // cols
    const int ITERATIONS = 20;
    
    std::cout << "Computing G = A^T * A for " << M << "x" << N << " matrix A" << std::endl;
    std::cout << "Result is " << N << "x" << N << " symmetric positive semi-definite matrix" << std::endl;
    
    std::mt19937 rng(101112);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Matrix<double> A(M, N);
    for (int i = 0; i < M; ++i)
        for (int j = 0; j < N; ++j)
            A[i][j] = dist(rng);
    
    Matrix<double> G(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Traditional: form transpose then multiply
        Matrix<double> At = A.transpose();
        G = At * A;
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    // Verify symmetry
    bool is_symmetric = MatrixAlg::IsSymmetric(G);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Result is symmetric: " << (is_symmetric ? "YES" : "NO") << std::endl;
    std::cout << "Trace(G): " << G.trace() << std::endl;
    std::cout << "\nNote: Expression template libraries can compute A^T*A directly" << std::endl;
    std::cout << "without forming the explicit transpose, halving memory bandwidth." << std::endl;
}

// =========================================================================
// ADVANCED TEST 6: STRASSEN-STYLE RECURSIVE BLOCK MULTIPLICATION
// =========================================================================
void Test_MML_BlockMultiplication()
{
    std::cout << "\n--- Advanced Test 6: Block Matrix Operations ---\n" << std::endl;
    
    // Block matrix operations are memory-intensive and benefit from
    // expression template optimizations and cache-aware algorithms
    
    const int N = 256;  // Power of 2 for easy blocking
    const int BLOCK = 64;
    const int ITERATIONS = 10;
    
    std::cout << "Block matrix multiplication " << N << "x" << N << " with block size " << BLOCK << std::endl;
    
    std::mt19937 rng(131415);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    Matrix<double> A(N, N), B(N, N), C(N, N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            A[i][j] = dist(rng);
            B[i][j] = dist(rng);
        }
    }
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Zero out result
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                C[i][j] = 0.0;
        
        // Block multiplication
        for (int ii = 0; ii < N; ii += BLOCK) {
            for (int jj = 0; jj < N; jj += BLOCK) {
                for (int kk = 0; kk < N; kk += BLOCK) {
                    // Multiply blocks
                    for (int i = ii; i < std::min(ii + BLOCK, N); ++i) {
                        for (int j = jj; j < std::min(jj + BLOCK, N); ++j) {
                            double sum = C[i][j];
                            for (int k = kk; k < std::min(kk + BLOCK, N); ++k) {
                                sum += A[i][k] * B[k][j];
                            }
                            C[i][j] = sum;
                        }
                    }
                }
            }
        }
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "C[0][0] = " << C[0][0] << std::endl;
}

// =========================================================================
// ADVANCED TEST 7: MATRIX EXPONENTIAL APPROXIMATION
// =========================================================================
void Test_MML_MatrixExponential()
{
    std::cout << "\n--- Advanced Test 7: Matrix Exponential (Taylor Series) ---\n" << std::endl;
    
    // exp(A) = I + A + A^2/2! + A^3/3! + ...
    // Heavy on matrix arithmetic - showcases expression template benefits
    
    const int N = 100;
    const int TERMS = 15;
    const int ITERATIONS = 30;
    
    std::cout << "Computing exp(A) using " << TERMS << " Taylor series terms" << std::endl;
    std::cout << "Matrix size: " << N << "x" << N << std::endl;
    
    std::mt19937 rng(161718);
    std::uniform_real_distribution<double> dist(-0.1, 0.1);
    
    // Small matrix to ensure convergence
    Matrix<double> A(N, N);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            A[i][j] = dist(rng);
        }
    }
    
    Matrix<double> expA(N, N);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Initialize exp(A) = I
        expA = Matrix<double>::Identity(N);
        
        // Term = A^k / k!
        Matrix<double> term = Matrix<double>::Identity(N);
        
        for (int k = 1; k <= TERMS; ++k) {
            term = term * A;
            term = term / static_cast<double>(k);
            expA = expA + term;
        }
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Trace(exp(A)): " << expA.trace() << std::endl;
}

// =========================================================================
// ADVANCED TEST 8: COVARIANCE MATRIX FROM DATA
// =========================================================================
void Test_MML_CovarianceMatrix()
{
    std::cout << "\n--- Advanced Test 8: Covariance Matrix Computation ---\n" << std::endl;
    
    // Given N samples of D-dimensional data, compute DxD covariance matrix
    // Cov = (1/(N-1)) * (X - mean)^T * (X - mean)
    
    const int N = 10000;  // samples
    const int D = 50;     // dimensions
    const int ITERATIONS = 20;
    
    std::cout << "Computing " << D << "x" << D << " covariance matrix from " << N << " samples" << std::endl;
    
    std::mt19937 rng(192021);
    std::normal_distribution<double> dist(0.0, 1.0);
    
    // Generate data matrix (N x D)
    Matrix<double> X(N, D);
    for (int i = 0; i < N; ++i)
        for (int j = 0; j < D; ++j)
            X[i][j] = dist(rng) * (j + 1); // Different variances per dimension
    
    Matrix<double> Cov(D, D);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    for (int iter = 0; iter < ITERATIONS; ++iter) {
        // Compute mean vector
        Vector<double> mean(D, 0.0);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < D; ++j)
                mean[j] += X[i][j];
        for (int j = 0; j < D; ++j)
            mean[j] /= N;
        
        // Center data
        Matrix<double> X_centered(N, D);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < D; ++j)
                X_centered[i][j] = X[i][j] - mean[j];
        
        // Compute covariance: Cov = X_centered^T * X_centered / (N-1)
        Matrix<double> Xt = X_centered.transpose();
        Cov = Xt * X_centered;
        Cov = Cov / static_cast<double>(N - 1);
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Trace(Cov): " << Cov.trace() << std::endl;
    std::cout << "Cov is symmetric: " << (MatrixAlg::IsSymmetric(Cov) ? "YES" : "NO") << std::endl;
}

// =========================================================================
// ADVANCED TEST 9: POWER ITERATION FOR DOMINANT EIGENVALUE
// =========================================================================
void Test_MML_PowerIteration()
{
    std::cout << "\n--- Advanced Test 9: Power Iteration (Dominant Eigenvalue) ---\n" << std::endl;
    
    const int N = 300;
    const int MAX_ITER = 100;
    const int NUM_MATRICES = 10;
    const double TOL = 1e-10;
    
    std::cout << "Finding dominant eigenvalue of " << NUM_MATRICES << " matrices of size " << N << "x" << N << std::endl;
    
    std::mt19937 rng(222324);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_eigenvalue = 0.0;
    int total_iterations = 0;
    
    for (int m = 0; m < NUM_MATRICES; ++m) {
        // Create symmetric matrix (guaranteed real eigenvalues)
        Matrix<double> A(N, N);
        for (int i = 0; i < N; ++i) {
            for (int j = i; j < N; ++j) {
                double val = dist(rng);
                A[i][j] = val;
                A[j][i] = val;
            }
            A[i][i] += N; // Make positive definite
        }
        
        // Power iteration
        Vector<double> v(N);
        for (int i = 0; i < N; ++i) v[i] = dist(rng);
        
        // Normalize
        double norm = 0.0;
        for (int i = 0; i < N; ++i) norm += v[i] * v[i];
        norm = std::sqrt(norm);
        for (int i = 0; i < N; ++i) v[i] /= norm;
        
        double eigenvalue = 0.0;
        
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            total_iterations++;
            
            // v_new = A * v
            Vector<double> v_new = A * v;
            
            // Compute eigenvalue estimate (Rayleigh quotient)
            double num = 0.0, denom = 0.0;
            for (int i = 0; i < N; ++i) {
                num += v[i] * v_new[i];
                denom += v[i] * v[i];
            }
            double new_eigenvalue = num / denom;
            
            // Normalize v_new
            norm = 0.0;
            for (int i = 0; i < N; ++i) norm += v_new[i] * v_new[i];
            norm = std::sqrt(norm);
            for (int i = 0; i < N; ++i) v_new[i] /= norm;
            
            // Check convergence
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
// ADVANCED TEST 10: SYLVESTER EQUATION SOLVER (AX + XB = C)
// =========================================================================
void Test_MML_SylvesterEquation()
{
    std::cout << "\n--- Advanced Test 10: Sylvester-like Matrix Equation ---\n" << std::endl;
    
    // Solve AX + XB = C using iterative method
    // This appears in control theory, signal processing
    
    const int N = 100;
    const int MAX_ITER = 50;
    const int NUM_EQUATIONS = 10;
    const double DAMPING = 0.5;
    
    std::cout << "Solving " << NUM_EQUATIONS << " Sylvester equations AX + XB = C" << std::endl;
    std::cout << "Matrix size: " << N << "x" << N << std::endl;
    
    std::mt19937 rng(252627);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    
    auto start = std::chrono::high_resolution_clock::now();
    
    double total_residual = 0.0;
    
    for (int eq = 0; eq < NUM_EQUATIONS; ++eq) {
        // Create matrices A, B, C
        Matrix<double> A(N, N), B(N, N), C(N, N);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                A[i][j] = dist(rng);
                B[i][j] = dist(rng);
                C[i][j] = dist(rng);
            }
            // Make diagonally dominant for convergence
            A[i][i] += 2.0 * N;
            B[i][i] += 2.0 * N;
        }
        
        // Initialize X = 0
        Matrix<double> X(N, N, 0.0);
        
        // Fixed-point iteration: X_new = (C - X*B) * A^{-1}
        // Simplified: use damped iteration X_new = X + damping * (C - AX - XB)
        
        for (int iter = 0; iter < MAX_ITER; ++iter) {
            Matrix<double> AX = A * X;
            Matrix<double> XB = X * B;
            Matrix<double> residual = C - AX - XB;
            
            // Update
            X = X + residual * DAMPING;
        }
        
        // Compute final residual ||AX + XB - C||_F
        Matrix<double> AX = A * X;
        Matrix<double> XB = X * B;
        Matrix<double> diff = AX + XB - C;
        total_residual += MatrixAlg::FrobeniusNorm(diff);
    }
    
    auto end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    
    std::cout << "Time: " << duration.count() << " ms" << std::endl;
    std::cout << "Average residual norm: " << (total_residual / NUM_EQUATIONS) << std::endl;
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void mml_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              MML Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);

    // Basic demos
    Demo_MML_Matrix_Creation();
    Demo_MML_Matrix_Arithmetic();
    Demo_MML_Matrix_Multiplication();
    Demo_MML_Matrix_TransposeTrace();
    Demo_MML_Matrix_Inverse();
    Demo_MML_Matrix_Properties();
    Demo_MML_Matrix_SubmatricesViews();
    Demo_MML_Matrix_LinearSystems();
    Demo_MML_Matrix_LUDecomposition();
    Demo_MML_Matrix_Iterators();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "MML Matrix Types Summary:" << std::endl;
    std::cout << std::string(70, '-') << std::endl;
    std::cout << "  Matrix<T>          - Dynamic heap-allocated matrix" << std::endl;
    std::cout << "  MatrixNM<T,N,M>    - Fixed-size stack-allocated matrix" << std::endl;
    std::cout << "  MatrixSym<T>       - Symmetric matrix (stores only upper/lower)" << std::endl;
    std::cout << "  MatrixTriDiag<T>   - Tridiagonal matrix" << std::endl;
    std::cout << "  MatrixBandDiag<T>  - Banded diagonal matrix" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "       ADVANCED COMPUTATIONAL TESTS" << std::endl;
    std::cout << "   (Designed to highlight expression template advantages)" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Test_MML_MatrixChain();
    Test_MML_LargeLinearSystem();
    Test_MML_MatrixPower();
    Test_MML_IterativeRefinement();
    Test_MML_GramMatrix();
    Test_MML_BlockMultiplication();
    Test_MML_MatrixExponential();
    Test_MML_CovarianceMatrix();
    Test_MML_PowerIteration();
    Test_MML_SylvesterEquation();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "       ALL TESTS COMPLETED" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    std::cout << "\n" << std::string(70, '-') << std::endl;
    std::cout << "Performance Notes for Library Comparison:" << std::endl;
    std::cout << std::string(70, '-') << std::endl;
    std::cout << "These tests are designed to show where expression templates excel:" << std::endl;
    std::cout << "  1. Matrix chains (A*B*C*D) - avoid intermediate temporaries" << std::endl;
    std::cout << "  2. A^T*A computation - no explicit transpose needed" << std::endl;
    std::cout << "  3. Polynomial evaluation - fused multiply-add operations" << std::endl;
    std::cout << "  4. Large-scale iterative methods - memory bandwidth optimization" << std::endl;
    std::cout << "\nLibraries with expression templates (Eigen, Blaze, Armadillo) should" << std::endl;
    std::cout << "show significant speedups on these benchmarks compared to MML." << std::endl;
    std::cout << std::string(70, '-') << std::endl;
}
