#include <iostream>
#include <iomanip>
#include <vector>
#include <complex>
#include <mkl.h>

void Demo_MKL_EigenSolvers()
{
    std::cout << "\n========== MKL Eigenvalue Solvers ==========\n" << std::endl;

    // Symmetric eigenvalue problem (dsyev)
    std::cout << "--- Symmetric Eigenvalues (dsyev) ---\n";
    {
        const int n = 3;
        
        // Symmetric matrix
        std::vector<double> A = {
            4.0, 1.0, 1.0,
            1.0, 3.0, 2.0,
            1.0, 2.0, 5.0
        };
        
        std::vector<double> eigenvalues(n);
        
        std::cout << "Symmetric matrix A:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        
        // 'V' = compute eigenvectors, 'U' = upper triangle
        lapack_int info = LAPACKE_dsyev(LAPACK_ROW_MAJOR, 'V', 'U', n, A.data(), n, eigenvalues.data());
        
        if (info == 0) {
            std::cout << "\nEigenvalues: [";
            for (int i = 0; i < n; i++) {
                std::cout << std::fixed << std::setprecision(6) << eigenvalues[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
            
            std::cout << "\nEigenvectors (columns):\n";
            for (int i = 0; i < n; i++) {
                std::cout << "  ";
                for (int j = 0; j < n; j++)
                    std::cout << std::setw(12) << std::fixed << std::setprecision(6) << A[i*n + j];
                std::cout << std::endl;
            }
        } else {
            std::cout << "dsyev failed with info = " << info << std::endl;
        }
    }

    // General eigenvalue problem (dgeev)
    std::cout << "\n--- General Eigenvalues (dgeev) ---\n";
    {
        const int n = 3;
        
        // Non-symmetric matrix
        std::vector<double> A = {
            0.0,  1.0,  0.0,
            0.0,  0.0,  1.0,
           -1.0, -3.0, -3.0
        };
        
        std::vector<double> A_copy = A;  // dgeev modifies input
        std::vector<double> wr(n), wi(n);  // Real and imaginary parts of eigenvalues
        std::vector<double> vl(n*n), vr(n*n);  // Left and right eigenvectors
        
        std::cout << "Non-symmetric matrix A:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A_copy[i*n + j];
            std::cout << std::endl;
        }
        
        lapack_int info = LAPACKE_dgeev(LAPACK_ROW_MAJOR, 'N', 'V', n,
                                        A.data(), n,
                                        wr.data(), wi.data(),
                                        vl.data(), n,
                                        vr.data(), n);
        
        if (info == 0) {
            std::cout << "\nEigenvalues:\n";
            for (int i = 0; i < n; i++) {
                std::cout << "  λ" << i+1 << " = " << std::fixed << std::setprecision(6) << wr[i];
                if (std::abs(wi[i]) > 1e-10) {
                    std::cout << " + " << wi[i] << "i";
                }
                std::cout << std::endl;
            }
        } else {
            std::cout << "dgeev failed with info = " << info << std::endl;
        }
    }

    // Singular Value Decomposition (dgesvd)
    std::cout << "\n--- Singular Value Decomposition (dgesvd) ---\n";
    {
        const int m = 3;
        const int n = 3;
        const int min_mn = (m < n) ? m : n;
        
        std::vector<double> A = {
            1.0, 0.0, 1.0,
            0.0, 1.0, 1.0,
            1.0, 1.0, 0.0
        };
        
        std::vector<double> A_copy = A;
        std::vector<double> s(min_mn);      // Singular values
        std::vector<double> u(m * m);       // Left singular vectors
        std::vector<double> vt(n * n);      // Right singular vectors (transposed)
        std::vector<double> superb(min_mn - 1);
        
        std::cout << "Matrix A:\n";
        for (int i = 0; i < m; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A_copy[i*n + j];
            std::cout << std::endl;
        }
        
        lapack_int info = LAPACKE_dgesvd(LAPACK_ROW_MAJOR, 'A', 'A', m, n,
                                         A.data(), n,
                                         s.data(),
                                         u.data(), m,
                                         vt.data(), n,
                                         superb.data());
        
        if (info == 0) {
            std::cout << "\nSingular values: [";
            for (int i = 0; i < min_mn; i++) {
                std::cout << std::fixed << std::setprecision(6) << s[i];
                if (i < min_mn-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
            
            std::cout << "\nU (left singular vectors):\n";
            for (int i = 0; i < m; i++) {
                std::cout << "  ";
                for (int j = 0; j < m; j++)
                    std::cout << std::setw(12) << std::fixed << std::setprecision(6) << u[i*m + j];
                std::cout << std::endl;
            }
            
            std::cout << "\nV^T (right singular vectors transposed):\n";
            for (int i = 0; i < n; i++) {
                std::cout << "  ";
                for (int j = 0; j < n; j++)
                    std::cout << std::setw(12) << std::fixed << std::setprecision(6) << vt[i*n + j];
                std::cout << std::endl;
            }
        } else {
            std::cout << "dgesvd failed with info = " << info << std::endl;
        }
    }

    // Generalized symmetric eigenvalue problem (dsygv)
    std::cout << "\n--- Generalized Symmetric Eigenvalues (dsygv) ---\n";
    std::cout << "Solving: A*x = λ*B*x\n";
    {
        const int n = 3;
        
        // Symmetric matrix A
        std::vector<double> A = {
            5.0, 1.0, 1.0,
            1.0, 6.0, 1.0,
            1.0, 1.0, 7.0
        };
        
        // Symmetric positive definite matrix B
        std::vector<double> B = {
            2.0, 0.0, 0.0,
            0.0, 3.0, 0.0,
            0.0, 0.0, 4.0
        };
        
        std::vector<double> eigenvalues(n);
        
        std::cout << "Matrix A:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << A[i*n + j];
            std::cout << std::endl;
        }
        
        std::cout << "Matrix B:\n";
        for (int i = 0; i < n; i++) {
            std::cout << "  ";
            for (int j = 0; j < n; j++)
                std::cout << std::setw(8) << B[i*n + j];
            std::cout << std::endl;
        }
        
        // itype=1: A*x = lambda*B*x
        lapack_int info = LAPACKE_dsygv(LAPACK_ROW_MAJOR, 1, 'V', 'U', n,
                                        A.data(), n, B.data(), n, eigenvalues.data());
        
        if (info == 0) {
            std::cout << "\nGeneralized eigenvalues: [";
            for (int i = 0; i < n; i++) {
                std::cout << std::fixed << std::setprecision(6) << eigenvalues[i];
                if (i < n-1) std::cout << ", ";
            }
            std::cout << "]" << std::endl;
        } else {
            std::cout << "dsygv failed with info = " << info << std::endl;
        }
    }
}
