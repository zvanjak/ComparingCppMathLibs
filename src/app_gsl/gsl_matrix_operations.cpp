// GSL Matrix Operations Demo
// Demonstrates matrix capabilities of GNU Scientific Library

#include <iostream>
#include <iomanip>
#include <cmath>
#include <chrono>
#include <random>

#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_permutation.h>

// Helper to print matrix
void print_gsl_matrix(const gsl_matrix* m, const char* name, int width = 10, int prec = 4)
{
    std::cout << name << " (" << m->size1 << "x" << m->size2 << "):\n";
    for (size_t i = 0; i < m->size1; ++i) {
        for (size_t j = 0; j < m->size2; ++j) {
            std::cout << std::setw(width) << std::fixed << std::setprecision(prec) 
                      << gsl_matrix_get(m, i, j);
        }
        std::cout << "\n";
    }
    std::cout << std::endl;
}

// =========================================================================
// 1. CREATION & INITIALIZATION
// =========================================================================
void Demo_GSL_Matrix_Creation()
{
    std::cout << "\n--- 1. Matrix Creation & Initialization ---\n" << std::endl;

    // Allocate and set to zero
    gsl_matrix* zeros = gsl_matrix_calloc(3, 3);
    print_gsl_matrix(zeros, "Zero matrix (calloc)");
    
    // Allocate and fill with constant
    gsl_matrix* ones = gsl_matrix_alloc(3, 3);
    gsl_matrix_set_all(ones, 1.0);
    print_gsl_matrix(ones, "Ones matrix (set_all)");
    
    // Identity matrix
    gsl_matrix* identity = gsl_matrix_alloc(3, 3);
    gsl_matrix_set_identity(identity);
    print_gsl_matrix(identity, "Identity matrix");
    
    // Manual initialization
    gsl_matrix* manual = gsl_matrix_alloc(3, 3);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            gsl_matrix_set(manual, i, j, i * 3 + j + 1);
    print_gsl_matrix(manual, "Manual init (1-9)");
    
    // Cleanup
    gsl_matrix_free(zeros);
    gsl_matrix_free(ones);
    gsl_matrix_free(identity);
    gsl_matrix_free(manual);
}

// =========================================================================
// 2. BASIC ARITHMETIC
// =========================================================================
void Demo_GSL_Matrix_Arithmetic()
{
    std::cout << "\n--- 2. Basic Arithmetic ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 3);
    gsl_matrix* B = gsl_matrix_alloc(3, 3);
    
    // Initialize A = [1..9], B = [9..1]
    for (size_t i = 0; i < 3; ++i) {
        for (size_t j = 0; j < 3; ++j) {
            gsl_matrix_set(A, i, j, i * 3 + j + 1);
            gsl_matrix_set(B, i, j, 9 - (i * 3 + j));
        }
    }
    
    print_gsl_matrix(A, "A");
    print_gsl_matrix(B, "B");
    
    // A + B
    gsl_matrix* sum = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(sum, A);
    gsl_matrix_add(sum, B);
    print_gsl_matrix(sum, "A + B");
    
    // A - B
    gsl_matrix* diff = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(diff, A);
    gsl_matrix_sub(diff, B);
    print_gsl_matrix(diff, "A - B");
    
    // A * 2.0 (scalar)
    gsl_matrix* scaled = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(scaled, A);
    gsl_matrix_scale(scaled, 2.0);
    print_gsl_matrix(scaled, "A * 2.0");
    
    // Element-wise multiplication
    gsl_matrix* elem_mult = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(elem_mult, A);
    gsl_matrix_mul_elements(elem_mult, B);
    print_gsl_matrix(elem_mult, "A .* B (element-wise)");
    
    gsl_matrix_free(A);
    gsl_matrix_free(B);
    gsl_matrix_free(sum);
    gsl_matrix_free(diff);
    gsl_matrix_free(scaled);
    gsl_matrix_free(elem_mult);
}

// =========================================================================
// 3. MATRIX MULTIPLICATION (BLAS)
// =========================================================================
void Demo_GSL_Matrix_Multiplication()
{
    std::cout << "\n--- 3. Matrix Multiplication (BLAS) ---\n" << std::endl;
    
    // A (2x3) * B (3x2) = C (2x2)
    gsl_matrix* A = gsl_matrix_alloc(2, 3);
    gsl_matrix* B = gsl_matrix_alloc(3, 2);
    gsl_matrix* C = gsl_matrix_calloc(2, 2);
    
    double a_data[] = {1, 2, 3, 4, 5, 6};
    double b_data[] = {7, 8, 9, 10, 11, 12};
    
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(A, i, j, a_data[i * 3 + j]);
    
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 2; ++j)
            gsl_matrix_set(B, i, j, b_data[i * 2 + j]);
    
    print_gsl_matrix(A, "A (2x3)");
    print_gsl_matrix(B, "B (3x2)");
    
    // C = 1.0 * A * B + 0.0 * C
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A, B, 0.0, C);
    print_gsl_matrix(C, "C = A * B (2x2)");
    
    // Matrix-vector multiplication
    gsl_matrix* M = gsl_matrix_alloc(3, 3);
    double m_data[] = {1, 2, 3, 0, 1, 4, 5, 6, 0};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(M, i, j, m_data[i * 3 + j]);
    
    gsl_vector* v = gsl_vector_alloc(3);
    gsl_vector_set(v, 0, 1); gsl_vector_set(v, 1, 2); gsl_vector_set(v, 2, 3);
    
    gsl_vector* result = gsl_vector_calloc(3);
    gsl_blas_dgemv(CblasNoTrans, 1.0, M, v, 0.0, result);
    
    std::cout << "Matrix-vector: M * v = [";
    for (size_t i = 0; i < 3; ++i)
        std::cout << gsl_vector_get(result, i) << (i < 2 ? ", " : "");
    std::cout << "]" << std::endl;
    
    gsl_matrix_free(A);
    gsl_matrix_free(B);
    gsl_matrix_free(C);
    gsl_matrix_free(M);
    gsl_vector_free(v);
    gsl_vector_free(result);
}

// =========================================================================
// 4. TRANSPOSE
// =========================================================================
void Demo_GSL_Matrix_Transpose()
{
    std::cout << "\n--- 4. Transpose ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 4);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 4; ++j)
            gsl_matrix_set(A, i, j, i * 4 + j + 1);
    
    print_gsl_matrix(A, "A (3x4)");
    
    gsl_matrix* AT = gsl_matrix_alloc(4, 3);
    gsl_matrix_transpose_memcpy(AT, A);
    print_gsl_matrix(AT, "A^T (4x3)");
    
    // In-place transpose for square matrix
    gsl_matrix* sq = gsl_matrix_alloc(3, 3);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            gsl_matrix_set(sq, i, j, i * 3 + j + 1);
    
    print_gsl_matrix(sq, "Square matrix");
    gsl_matrix_transpose(sq);
    print_gsl_matrix(sq, "After in-place transpose");
    
    // Trace
    double trace = 0.0;
    for (size_t i = 0; i < 3; ++i)
        trace += gsl_matrix_get(sq, i, i);
    std::cout << "Trace = " << trace << " (expected: 1+5+9 = 15)" << std::endl;
    
    gsl_matrix_free(A);
    gsl_matrix_free(AT);
    gsl_matrix_free(sq);
}

// =========================================================================
// 5. MATRIX INVERSE (LU decomposition)
// =========================================================================
void Demo_GSL_Matrix_Inverse()
{
    std::cout << "\n--- 5. Matrix Inverse ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 3);
    double data[] = {1, 2, 3, 0, 1, 4, 5, 6, 0};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(A, i, j, data[i * 3 + j]);
    
    print_gsl_matrix(A, "A");
    
    // LU decomposition
    gsl_matrix* LU = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(3);
    int signum;
    gsl_linalg_LU_decomp(LU, p, &signum);
    
    // Inverse
    gsl_matrix* A_inv = gsl_matrix_alloc(3, 3);
    gsl_linalg_LU_invert(LU, p, A_inv);
    print_gsl_matrix(A_inv, "A^(-1)");
    
    // Verify: A * A^(-1) = I
    gsl_matrix* I = gsl_matrix_calloc(3, 3);
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A, A_inv, 0.0, I);
    print_gsl_matrix(I, "A * A^(-1) (should be identity)");
    
    gsl_matrix_free(A);
    gsl_matrix_free(LU);
    gsl_matrix_free(A_inv);
    gsl_matrix_free(I);
    gsl_permutation_free(p);
}

// =========================================================================
// 6. MATRIX PROPERTIES
// =========================================================================
void Demo_GSL_Matrix_Properties()
{
    std::cout << "\n--- 6. Matrix Properties ---\n" << std::endl;
    
    // Check symmetry
    gsl_matrix* sym = gsl_matrix_alloc(3, 3);
    double sym_data[] = {1, 2, 3, 2, 4, 5, 3, 5, 6};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(sym, i, j, sym_data[i * 3 + j]);
    
    print_gsl_matrix(sym, "Symmetric matrix");
    
    bool is_symmetric = true;
    for (size_t i = 0; i < 3 && is_symmetric; ++i)
        for (size_t j = i + 1; j < 3; ++j)
            if (gsl_matrix_get(sym, i, j) != gsl_matrix_get(sym, j, i))
                is_symmetric = false;
    std::cout << "Is symmetric: " << (is_symmetric ? "YES" : "NO") << std::endl;
    
    // Matrix norms (manual - GSL doesn't have direct norm functions)
    double frobenius = 0.0, max_abs = 0.0;
    for (size_t i = 0; i < sym->size1; ++i) {
        for (size_t j = 0; j < sym->size2; ++j) {
            double val = gsl_matrix_get(sym, i, j);
            frobenius += val * val;
            if (std::abs(val) > max_abs) max_abs = std::abs(val);
        }
    }
    std::cout << "Frobenius norm: " << std::sqrt(frobenius) << std::endl;
    std::cout << "Max element:    " << max_abs << std::endl;
    
    gsl_matrix_free(sym);
}

// =========================================================================
// 7. SUBMATRICES & VIEWS
// =========================================================================
void Demo_GSL_Matrix_Views()
{
    std::cout << "\n--- 7. Submatrices & Views ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(4, 4);
    for (size_t i = 0; i < 4; ++i)
        for (size_t j = 0; j < 4; ++j)
            gsl_matrix_set(A, i, j, i * 4 + j + 1);
    
    print_gsl_matrix(A, "Original matrix A");
    
    // Submatrix view (2x2 starting at row 1, col 1)
    gsl_matrix_view sub = gsl_matrix_submatrix(A, 1, 1, 2, 2);
    print_gsl_matrix(&sub.matrix, "Submatrix(1,1, 2x2)");
    
    // Row/column views
    gsl_vector_view row1 = gsl_matrix_row(A, 1);
    std::cout << "Row 1: [";
    for (size_t i = 0; i < 4; ++i)
        std::cout << gsl_vector_get(&row1.vector, i) << (i < 3 ? ", " : "");
    std::cout << "]" << std::endl;
    
    gsl_vector_view col2 = gsl_matrix_column(A, 2);
    std::cout << "Col 2: [";
    for (size_t i = 0; i < 4; ++i)
        std::cout << gsl_vector_get(&col2.vector, i) << (i < 3 ? ", " : "");
    std::cout << "]" << std::endl;
    
    // Diagonal view
    gsl_vector_view diag = gsl_matrix_diagonal(A);
    std::cout << "Diagonal: [";
    for (size_t i = 0; i < 4; ++i)
        std::cout << gsl_vector_get(&diag.vector, i) << (i < 3 ? ", " : "");
    std::cout << "]" << std::endl;
    
    gsl_matrix_free(A);
}

// =========================================================================
// 8. LINEAR SYSTEM SOLVING
// =========================================================================
void Demo_GSL_Matrix_LinearSystems()
{
    std::cout << "\n--- 8. Linear System Solving ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 3);
    double a_data[] = {2, 1, -1, -3, -1, 2, -2, 1, 2};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(A, i, j, a_data[i * 3 + j]);
    
    gsl_vector* b = gsl_vector_alloc(3);
    gsl_vector_set(b, 0, 8); gsl_vector_set(b, 1, -11); gsl_vector_set(b, 2, -3);
    
    print_gsl_matrix(A, "A");
    std::cout << "b = [" << gsl_vector_get(b, 0) << ", " << gsl_vector_get(b, 1) 
              << ", " << gsl_vector_get(b, 2) << "]" << std::endl;
    
    // LU solve
    gsl_matrix* LU = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(3);
    int s;
    gsl_linalg_LU_decomp(LU, p, &s);
    
    gsl_vector* x = gsl_vector_alloc(3);
    gsl_linalg_LU_solve(LU, p, b, x);
    
    std::cout << "\nSolution x = [" << gsl_vector_get(x, 0) << ", " 
              << gsl_vector_get(x, 1) << ", " << gsl_vector_get(x, 2) << "]" << std::endl;
    
    // Verify
    gsl_vector* verify = gsl_vector_calloc(3);
    gsl_blas_dgemv(CblasNoTrans, 1.0, A, x, 0.0, verify);
    std::cout << "Verification A*x = [" << gsl_vector_get(verify, 0) << ", "
              << gsl_vector_get(verify, 1) << ", " << gsl_vector_get(verify, 2) << "]" << std::endl;
    
    gsl_matrix_free(A);
    gsl_matrix_free(LU);
    gsl_vector_free(b);
    gsl_vector_free(x);
    gsl_vector_free(verify);
    gsl_permutation_free(p);
}

// =========================================================================
// 9. LU DECOMPOSITION
// =========================================================================
void Demo_GSL_Matrix_LU()
{
    std::cout << "\n--- 9. LU Decomposition ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 3);
    double data[] = {4, 12, -16, 12, 37, -43, -16, -43, 98};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            gsl_matrix_set(A, i, j, data[i * 3 + j]);
    
    print_gsl_matrix(A, "Matrix A");
    
    gsl_matrix* LU = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(3);
    int signum;
    gsl_linalg_LU_decomp(LU, p, &signum);
    
    std::cout << "LU combined matrix (L below diagonal, U on/above):\n";
    print_gsl_matrix(LU, "LU");
    
    double det = gsl_linalg_LU_det(LU, signum);
    std::cout << "Determinant: " << det << std::endl;
    
    gsl_matrix_free(A);
    gsl_matrix_free(LU);
    gsl_permutation_free(p);
}

// =========================================================================
// 10. REDUCTIONS
// =========================================================================
void Demo_GSL_Matrix_Reductions()
{
    std::cout << "\n--- 10. Reductions ---\n" << std::endl;
    
    gsl_matrix* A = gsl_matrix_alloc(3, 3);
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j)
            gsl_matrix_set(A, i, j, i * 3 + j + 1);
    
    print_gsl_matrix(A, "Matrix A");
    
    // Sum all elements (manual)
    double sum = 0.0;
    for (size_t i = 0; i < A->size1; ++i)
        for (size_t j = 0; j < A->size2; ++j)
            sum += gsl_matrix_get(A, i, j);
    
    std::cout << "Sum: " << sum << std::endl;
    std::cout << "Min: " << gsl_matrix_min(A) << std::endl;
    std::cout << "Max: " << gsl_matrix_max(A) << std::endl;
    
    // Find min/max indices
    size_t imin, jmin, imax, jmax;
    gsl_matrix_min_index(A, &imin, &jmin);
    gsl_matrix_max_index(A, &imax, &jmax);
    std::cout << "Min at (" << imin << ", " << jmin << ")" << std::endl;
    std::cout << "Max at (" << imax << ", " << jmax << ")" << std::endl;
    
    gsl_matrix_free(A);
}

// =========================================================================
//                      ADVANCED COMPUTATIONAL TESTS
// =========================================================================

void Advanced_GSL_MatrixChainMultiply()
{
    std::cout << "\n--- Advanced Test 1: Matrix Chain Multiplication ---\n" << std::endl;
    const int N = 200;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_matrix* B = gsl_matrix_alloc(N, N);
    gsl_matrix* C = gsl_matrix_alloc(N, N);
    gsl_matrix* AB = gsl_matrix_alloc(N, N);
    gsl_matrix* ABC = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
            gsl_matrix_set(B, i, j, (double)rand() / RAND_MAX);
            gsl_matrix_set(C, i, j, (double)rand() / RAND_MAX);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, A, B, 0.0, AB);
    gsl_blas_dgemm(CblasNoTrans, CblasNoTrans, 1.0, AB, C, 0.0, ABC);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 chain (A*B)*C: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << gsl_matrix_get(ABC, 0, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(B); gsl_matrix_free(C);
    gsl_matrix_free(AB); gsl_matrix_free(ABC);
}

void Advanced_GSL_LinearSystemSolve()
{
    std::cout << "\n--- Advanced Test 2: Large Linear System ---\n" << std::endl;
    const int N = 300;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_vector* b = gsl_vector_alloc(N);
    gsl_vector* x = gsl_vector_alloc(N);
    
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX);
        gsl_vector_set(b, i, (double)rand() / RAND_MAX);
    }
    
    gsl_matrix* LU = gsl_matrix_alloc(N, N);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(N);
    int s;
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_linalg_LU_decomp(LU, p, &s);
    gsl_linalg_LU_solve(LU, p, b, x);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 LU solve: " << duration << " ms" << std::endl;
    std::cout << "x[0]: " << gsl_vector_get(x, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(LU);
    gsl_vector_free(b); gsl_vector_free(x);
    gsl_permutation_free(p);
}

void Advanced_GSL_GramMatrix()
{
    std::cout << "\n--- Advanced Test 3: Gram Matrix Computation ---\n" << std::endl;
    const int M = 500, N = 100;
    
    gsl_matrix* A = gsl_matrix_alloc(M, N);
    gsl_matrix* AtA = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < M; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_blas_dgemm(CblasTrans, CblasNoTrans, 1.0, A, A, 0.0, AtA);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x100 Gram (A'*A): " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << gsl_matrix_get(AtA, 0, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(AtA);
}

void Advanced_GSL_MatrixInverse()
{
    std::cout << "\n--- Advanced Test 4: Matrix Inverse ---\n" << std::endl;
    const int N = 200;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_matrix* Ainv = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX);
    
    gsl_matrix* LU = gsl_matrix_alloc(N, N);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(N);
    int s;
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_linalg_LU_decomp(LU, p, &s);
    gsl_linalg_LU_invert(LU, p, Ainv);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "200x200 inverse: " << duration << " ms" << std::endl;
    std::cout << "Ainv[0,0]: " << gsl_matrix_get(Ainv, 0, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(Ainv); gsl_matrix_free(LU);
    gsl_permutation_free(p);
}

void Advanced_GSL_Determinant()
{
    std::cout << "\n--- Advanced Test 5: Determinant ---\n" << std::endl;
    const int N = 300;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (i == j) ? 10.0 + (double)rand() / RAND_MAX : (double)rand() / RAND_MAX);
    
    gsl_matrix* LU = gsl_matrix_alloc(N, N);
    gsl_matrix_memcpy(LU, A);
    gsl_permutation* p = gsl_permutation_alloc(N);
    int s;
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_linalg_LU_decomp(LU, p, &s);
    double det = gsl_linalg_LU_det(LU, s);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "300x300 determinant: " << duration << " ms" << std::endl;
    std::cout << "det(A): " << det << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(LU);
    gsl_permutation_free(p);
}

void Advanced_GSL_ElementWise()
{
    std::cout << "\n--- Advanced Test 6: Element-wise Operations ---\n" << std::endl;
    const int N = 500;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_matrix* B = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX + 1.0);
            gsl_matrix_set(B, i, j, (double)rand() / RAND_MAX + 1.0);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_matrix_mul_elements(A, B);  // A = A .* B
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
    std::cout << "500x500 element-wise multiply: " << duration << " ms" << std::endl;
    std::cout << "Result[0,0]: " << gsl_matrix_get(A, 0, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(B);
}

void Advanced_GSL_Scaling()
{
    std::cout << "\n--- Advanced Test 7: Matrix Scaling ---\n" << std::endl;
    const int N = 500;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_matrix_scale(A, 3.14159);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 scalar multiply: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << gsl_matrix_get(A, 0, 0) << std::endl;
    
    gsl_matrix_free(A);
}

void Advanced_GSL_Transpose()
{
    std::cout << "\n--- Advanced Test 8: Large Transpose ---\n" << std::endl;
    const int N = 500;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_matrix* At = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_matrix_transpose_memcpy(At, A);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 transpose: " << duration << " us" << std::endl;
    std::cout << "Verify At[1,0] == A[0,1]: " << (gsl_matrix_get(At,1,0) == gsl_matrix_get(A,0,1) ? "YES" : "NO") << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(At);
}

void Advanced_GSL_Norms()
{
    std::cout << "\n--- Advanced Test 9: Matrix Norm ---\n" << std::endl;
    const int N = 500;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
    
    auto start = std::chrono::high_resolution_clock::now();
    double frobenius = 0.0;
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            double val = gsl_matrix_get(A, i, j);
            frobenius += val * val;
        }
    frobenius = std::sqrt(frobenius);
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 Frobenius norm: " << duration << " us" << std::endl;
    std::cout << "||A||_F: " << frobenius << std::endl;
    
    gsl_matrix_free(A);
}

void Advanced_GSL_MatrixAddition()
{
    std::cout << "\n--- Advanced Test 10: Large Matrix Addition ---\n" << std::endl;
    const int N = 500;
    
    gsl_matrix* A = gsl_matrix_alloc(N, N);
    gsl_matrix* B = gsl_matrix_alloc(N, N);
    
    for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j) {
            gsl_matrix_set(A, i, j, (double)rand() / RAND_MAX);
            gsl_matrix_set(B, i, j, (double)rand() / RAND_MAX);
        }
    
    auto start = std::chrono::high_resolution_clock::now();
    gsl_matrix_add(A, B);  // A += B
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    std::cout << "500x500 addition: " << duration << " us" << std::endl;
    std::cout << "Result[0,0]: " << gsl_matrix_get(A, 0, 0) << std::endl;
    
    gsl_matrix_free(A); gsl_matrix_free(B);
}

// =========================================================================
// MAIN ENTRY POINT
// =========================================================================
void gsl_matrix_operations()
{
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              GSL Matrix Operations Demo" << std::endl;
    std::cout << std::string(70, '=') << std::endl;

    Demo_GSL_Matrix_Creation();
    Demo_GSL_Matrix_Arithmetic();
    Demo_GSL_Matrix_Multiplication();
    Demo_GSL_Matrix_Transpose();
    Demo_GSL_Matrix_Inverse();
    Demo_GSL_Matrix_Properties();
    Demo_GSL_Matrix_Views();
    Demo_GSL_Matrix_LinearSystems();
    Demo_GSL_Matrix_LU();
    Demo_GSL_Matrix_Reductions();

    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              Advanced Computational Tests" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
    
    Advanced_GSL_MatrixChainMultiply();
    Advanced_GSL_LinearSystemSolve();
    Advanced_GSL_GramMatrix();
    Advanced_GSL_MatrixInverse();
    Advanced_GSL_Determinant();
    Advanced_GSL_ElementWise();
    Advanced_GSL_Scaling();
    Advanced_GSL_Transpose();
    Advanced_GSL_Norms();
    Advanced_GSL_MatrixAddition();
    
    std::cout << "\n" << std::string(70, '=') << std::endl;
    std::cout << "              GSL Matrix Operations Complete" << std::endl;
    std::cout << std::string(70, '=') << std::endl;
}
