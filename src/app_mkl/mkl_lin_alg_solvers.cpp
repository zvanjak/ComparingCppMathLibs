#include <iostream>
#include <iomanip>
#include <vector>
#include <mkl.h>

void print_matrix_lapack(const char* name, const std::vector<double>& mat, int rows, int cols)
{
    std::cout << name << ":\n";
    for (int i = 0; i < rows; i++) {
        std::cout << "  ";
        for (int j = 0; j < cols; j++) {
            std::cout << std::setw(12) << std::fixed << std::setprecision(6) << mat[i * cols + j];
        }
        std::cout << std::endl;
    }
}

void Demo_MKL_LinAlgSolvers()
{
    std::cout << "\n========== MKL Linear Algebra Solvers ==========\n" << std::endl;

    // Solve Ax = b using LU decomposition (dgesv)
    std::cout << "--- Solving Ax = b using LU decomposition (dgesv) ---\n";
    {
        const int n = 3;
        const int nrhs = 1;
        
        // Matrix A (will be overwritten with LU factors)
        std::vector<double> A = {
            6.0,  1.0,  1.0,
            1.0,  7.0,  1.0,
            1.0,  1.0,  8.0
        };
        
        // Right-hand side b (will be overwritten with solution)
        std::vector<double> b = {9.0, 10.0, 11.0};
        
        std::vector<lapack_int> ipiv(n);
        
        std::cout << "Matrix A:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        std::cout << "b = [9, 10, 11]\n";
        
        lapack_int info = LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, nrhs,
                                        A.data(), n, ipiv.data(),
                                        b.data(), nrhs);
        
        if (info == 0) {
            std::cout << "Solution x = [";
            for (int i = 0; i < n; i++) {
                std::cout << std::fixed << std::setprecision(6) << b[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
        } else {
            std::cout << "dgesv failed with info = " << info << std::endl;
        }
    }

    // Solve symmetric positive definite system using Cholesky (dposv)
    std::cout << "\n--- Solving SPD system using Cholesky (dposv) ---\n";
    {
        const int n = 3;
        const int nrhs = 1;
        
        // Symmetric positive definite matrix
        std::vector<double> A = {
            4.0, 2.0, 1.0,
            2.0, 5.0, 2.0,
            1.0, 2.0, 6.0
        };
        
        std::vector<double> b = {1.0, 2.0, 3.0};
        
        std::cout << "SPD Matrix A:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        std::cout << "b = [1, 2, 3]\n";
        
        lapack_int info = LAPACKE_dposv(LAPACK_ROW_MAJOR, 'U', n, nrhs,
                                        A.data(), n, b.data(), nrhs);
        
        if (info == 0) {
            std::cout << "Solution x = [";
            for (int i = 0; i < n; i++) {
                std::cout << std::fixed << std::setprecision(6) << b[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
        } else {
            std::cout << "dposv failed with info = " << info << std::endl;
        }
    }

    // LU Decomposition (dgetrf)
    std::cout << "\n--- LU Decomposition (dgetrf) ---\n";
    {
        const int n = 3;
        
        std::vector<double> A = {
            2.0, 1.0, 1.0,
            4.0, 3.0, 3.0,
            8.0, 7.0, 9.0
        };
        
        std::vector<lapack_int> ipiv(n);
        
        std::cout << "Original matrix:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        
        lapack_int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, A.data(), n, ipiv.data());
        
        if (info == 0) {
            std::cout << "LU factored matrix (L\\U combined):\n";
            for (int i = 0; i < n; i++) {
                std::cout << "  ";
                for (int j = 0; j < n; j++)
                    std::cout << std::setw(12) << std::fixed << std::setprecision(6) << A[i*n + j];
                std::cout << std::endl;
            }
            std::cout << "Pivot indices: [";
            for (int i = 0; i < n; i++) {
                std::cout << ipiv[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
        }
    }

    // Matrix inversion
    std::cout << "\n--- Matrix Inversion (dgetrf + dgetri) ---\n";
    {
        const int n = 3;
        
        std::vector<double> A = {
            1.0, 2.0, 3.0,
            0.0, 1.0, 4.0,
            5.0, 6.0, 0.0
        };
        
        std::vector<lapack_int> ipiv(n);
        
        std::cout << "Original matrix:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        
        // First, LU decomposition
        lapack_int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, A.data(), n, ipiv.data());
        
        if (info == 0) {
            // Then, compute inverse
            info = LAPACKE_dgetri(LAPACK_ROW_MAJOR, n, A.data(), n, ipiv.data());
            
            if (info == 0) {
                std::cout << "Inverse matrix:\n";
                for (int i = 0; i < n; i++) {
                    std::cout << "  ";
                    for (int j = 0; j < n; j++)
                        std::cout << std::setw(12) << std::fixed << std::setprecision(6) << A[i*n + j];
                    std::cout << std::endl;
                }
            }
        }
    }

    // Least squares solution (dgels)
    std::cout << "\n--- Least Squares Solution (dgels) ---\n";
    {
        const int m = 4;  // rows
        const int n = 2;  // columns
        const int nrhs = 1;
        
        // Overdetermined system: more equations than unknowns
        std::vector<double> A = {
            1.0, 1.0,
            1.0, 2.0,
            1.0, 3.0,
            1.0, 4.0
        };
        
        std::vector<double> b = {6.0, 5.0, 7.0, 10.0};
        
        std::cout << "Overdetermined system (4 equations, 2 unknowns):\n";
        std::cout << "A:\n";
        for (int i = 0; i < m; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        std::cout << "b = [6, 5, 7, 10]\n";
        
        lapack_int info = LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', m, n, nrhs,
                                        A.data(), n, b.data(), nrhs);
        
        if (info == 0) {
            std::cout << "Least squares solution x = [";
            for (int i = 0; i < n; i++) {
                std::cout << std::fixed << std::setprecision(6) << b[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
        }
    }
}
