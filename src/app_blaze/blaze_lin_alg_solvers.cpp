/**
 * @file blaze_lin_alg_solvers.cpp
 * @brief Demonstrates Blaze linear algebra solvers
 * 
 * Blaze is a high-performance math library using expression templates.
 * For solving Ax=b, Blaze provides LU, QR, and other decompositions.
 */

#include <iostream>
#include <iomanip>
#include <cmath>

#include <blaze/Math.h>

#include "../../converters/convert_blaze.h"

void Demo_Blaze_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Blaze Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test data using converter
    blaze::DynamicMatrix<double> A = TestData::Convert::Mat3x3::matrix();
    blaze::DynamicVector<double> b = TestData::Convert::Mat3x3::rhs0();
    blaze::DynamicVector<double> expected = TestData::Convert::Mat3x3::rhs0_solution();

    std::cout << "Matrix A:\n" << A << "\n\n";
    std::cout << "Right-hand side b: " << blaze::trans(b) << "\n";
    std::cout << "Expected solution: " << blaze::trans(expected) << "\n\n";

    // Method 1: LU decomposition with partial pivoting
    std::cout << "--- LU Decomposition (with pivoting) ---\n";
    {
        blaze::DynamicMatrix<double> LU = A;  // Copy for in-place decomposition
        blaze::DynamicVector<double> x = b;   // Will hold solution
        
        // Perform LU decomposition with partial pivoting
        // Using manual Gaussian elimination since Blaze doesn't have a direct solve
        const size_t n = A.rows();
        std::vector<size_t> pivot(n);
        
        // LU factorization with partial pivoting
        for (size_t k = 0; k < n; ++k) {
            // Find pivot
            size_t maxRow = k;
            double maxVal = std::abs(LU(k, k));
            for (size_t i = k + 1; i < n; ++i) {
                if (std::abs(LU(i, k)) > maxVal) {
                    maxVal = std::abs(LU(i, k));
                    maxRow = i;
                }
            }
            pivot[k] = maxRow;
            
            // Swap rows
            if (maxRow != k) {
                for (size_t j = 0; j < n; ++j) {
                    std::swap(LU(k, j), LU(maxRow, j));
                }
                std::swap(x[k], x[maxRow]);
            }
            
            // Elimination
            for (size_t i = k + 1; i < n; ++i) {
                LU(i, k) /= LU(k, k);
                for (size_t j = k + 1; j < n; ++j) {
                    LU(i, j) -= LU(i, k) * LU(k, j);
                }
                x[i] -= LU(i, k) * x[k];
            }
        }
        
        // Back substitution
        for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
            for (size_t j = i + 1; j < n; ++j) {
                x[i] -= LU(i, j) * x[j];
            }
            x[i] /= LU(i, i);
        }
        
        std::cout << "Solution x: " << blaze::trans(x) << "\n";
        
        blaze::DynamicVector<double> residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << blaze::length(residual) << "\n\n";
    }

    // Method 2: Direct matrix inversion
    std::cout << "--- Direct Matrix Inversion ---\n";
    {
        blaze::DynamicMatrix<double> A_inv(3UL, 3UL);
        
        // Compute inverse using adjugate method for 3x3
        double det = A(0,0)*(A(1,1)*A(2,2) - A(1,2)*A(2,1))
                   - A(0,1)*(A(1,0)*A(2,2) - A(1,2)*A(2,0))
                   + A(0,2)*(A(1,0)*A(2,1) - A(1,1)*A(2,0));
        
        std::cout << "Determinant: " << det << "\n";
        
        if (std::abs(det) > 1e-15) {
            A_inv(0,0) = (A(1,1)*A(2,2) - A(1,2)*A(2,1)) / det;
            A_inv(0,1) = (A(0,2)*A(2,1) - A(0,1)*A(2,2)) / det;
            A_inv(0,2) = (A(0,1)*A(1,2) - A(0,2)*A(1,1)) / det;
            A_inv(1,0) = (A(1,2)*A(2,0) - A(1,0)*A(2,2)) / det;
            A_inv(1,1) = (A(0,0)*A(2,2) - A(0,2)*A(2,0)) / det;
            A_inv(1,2) = (A(0,2)*A(1,0) - A(0,0)*A(1,2)) / det;
            A_inv(2,0) = (A(1,0)*A(2,1) - A(1,1)*A(2,0)) / det;
            A_inv(2,1) = (A(0,1)*A(2,0) - A(0,0)*A(2,1)) / det;
            A_inv(2,2) = (A(0,0)*A(1,1) - A(0,1)*A(1,0)) / det;
            
            blaze::DynamicVector<double> x = A_inv * b;
            
            std::cout << "A^(-1):\n" << A_inv << "\n";
            std::cout << "Solution x: " << blaze::trans(x) << "\n";
            
            blaze::DynamicVector<double> residual = A * x - b;
            std::cout << "Residual ||Ax - b||: " << blaze::length(residual) << "\n\n";
        }
    }

    // Method 3: Using Blaze's llh() for symmetric positive definite matrices
    std::cout << "--- Cholesky-like approach (for SPD matrix) ---\n";
    {
        // Create SPD matrix: B = A'A
        blaze::DynamicMatrix<double> B = blaze::trans(A) * A;
        blaze::DynamicVector<double> b_spd = blaze::trans(A) * b;
        
        std::cout << "SPD matrix B = A'A:\n" << B << "\n";
        
        // Manual Cholesky decomposition for 3x3
        blaze::DynamicMatrix<double> L(3UL, 3UL, 0.0);
        
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                double sum = 0.0;
                if (i == j) {
                    for (size_t k = 0; k < j; ++k) {
                        sum += L(j, k) * L(j, k);
                    }
                    L(j, j) = std::sqrt(B(j, j) - sum);
                } else {
                    for (size_t k = 0; k < j; ++k) {
                        sum += L(i, k) * L(j, k);
                    }
                    L(i, j) = (B(i, j) - sum) / L(j, j);
                }
            }
        }
        
        std::cout << "Cholesky factor L:\n" << L << "\n";
        
        // Forward substitution: Ly = b
        blaze::DynamicVector<double> y(3UL);
        for (size_t i = 0; i < 3; ++i) {
            double sum = 0.0;
            for (size_t j = 0; j < i; ++j) {
                sum += L(i, j) * y[j];
            }
            y[i] = (b_spd[i] - sum) / L(i, i);
        }
        
        // Back substitution: L'x = y
        blaze::DynamicVector<double> x(3UL);
        for (int i = 2; i >= 0; --i) {
            double sum = 0.0;
            for (size_t j = i + 1; j < 3; ++j) {
                sum += L(j, i) * x[j];
            }
            x[i] = (y[i] - sum) / L(i, i);
        }
        
        std::cout << "Solution x: " << blaze::trans(x) << "\n";
        
        blaze::DynamicVector<double> residual = B * x - b_spd;
        std::cout << "Residual ||Bx - b||: " << blaze::length(residual) << "\n";
    }

    std::cout << "\n=============================================================\n\n";
}
