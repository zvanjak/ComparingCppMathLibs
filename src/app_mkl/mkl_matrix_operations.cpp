#include <iostream>
#include <iomanip>
#include <vector>
#include <mkl.h>

void print_matrix(const char* name, const std::vector<double>& mat, int rows, int cols)
{
    std::cout << name << ":\n";
    for (int i = 0; i < rows; i++) {
        std::cout << "  ";
        for (int j = 0; j < cols; j++) {
            std::cout << std::setw(10) << std::fixed << std::setprecision(4) << mat[i * cols + j];
        }
        std::cout << std::endl;
    }
}

void mkl_matrix_operations()
{
    std::cout << "\n========== MKL Matrix Operations ==========\n" << std::endl;

    // 3x3 matrices stored in row-major order
    const int n = 3;
    
    // Matrix A
    std::vector<double> A = {
        1.0, 2.0, 3.0,
        4.0, 5.0, 6.0,
        7.0, 8.0, 9.0
    };

    // Matrix B
    std::vector<double> B = {
        9.0, 8.0, 7.0,
        6.0, 5.0, 4.0,
        3.0, 2.0, 1.0
    };

    print_matrix("Matrix A", A, n, n);
    print_matrix("Matrix B", B, n, n);

    // BLAS Level 3: Matrix multiplication C = A * B
    std::vector<double> C(n * n, 0.0);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                n, n, n,           // M, N, K
                1.0,               // alpha
                A.data(), n,       // A, lda
                B.data(), n,       // B, ldb
                0.0,               // beta
                C.data(), n);      // C, ldc

    print_matrix("\nC = A * B (dgemm)", C, n, n);

    // BLAS Level 3: C = alpha*A*B + beta*C
    std::vector<double> D = {
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0,
        0.0, 0.0, 1.0
    };
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans,
                n, n, n,
                2.0,               // alpha = 2
                A.data(), n,
                B.data(), n,
                1.0,               // beta = 1
                D.data(), n);      // D = 2*A*B + D

    print_matrix("\nD = 2*A*B + I (dgemm with alpha/beta)", D, n, n);

    // BLAS Level 2: Matrix-vector multiplication y = A*x
    std::vector<double> x = {1.0, 2.0, 3.0};
    std::vector<double> y(n, 0.0);
    
    cblas_dgemv(CblasRowMajor, CblasNoTrans,
                n, n,              // M, N
                1.0,               // alpha
                A.data(), n,       // A, lda
                x.data(), 1,       // x, incx
                0.0,               // beta
                y.data(), 1);      // y, incy

    std::cout << "\ny = A * x (dgemv):\n  x = [1, 2, 3]\n  y = [";
    for (int i = 0; i < n; i++) {
        std::cout << y[i];
        if (i < n-1) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    // Symmetric matrix operations
    std::cout << "\n--- Symmetric Matrix Operations ---\n";
    
    std::vector<double> S = {
        4.0, 2.0, 1.0,
        2.0, 5.0, 3.0,
        1.0, 3.0, 6.0
    };
    print_matrix("Symmetric matrix S", S, n, n);

    // Symmetric matrix-vector multiply
    std::vector<double> sy(n, 0.0);
    cblas_dsymv(CblasRowMajor, CblasUpper,
                n,                 // N
                1.0,               // alpha
                S.data(), n,       // A, lda
                x.data(), 1,       // x, incx
                0.0,               // beta
                sy.data(), 1);     // y, incy

    std::cout << "S * x (dsymv): [";
    for (int i = 0; i < n; i++) {
        std::cout << sy[i];
        if (i < n-1) std::cout << ", ";
    }
    std::cout << "]" << std::endl;

    // Matrix transpose using mkl_domatcopy
    std::cout << "\n--- Matrix Transpose ---\n";
    std::vector<double> At(n * n);
    mkl_domatcopy('R', 'T', n, n, 1.0, A.data(), n, At.data(), n);
    print_matrix("A^T (transposed)", At, n, n);
}
