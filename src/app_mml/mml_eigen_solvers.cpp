/**
 * @file mml_eigen_solvers.cpp
 * @brief Demonstrates MML eigenvalue/eigenvector solvers
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include <complex>

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/algorithms/EigenSystemSolvers.h>

#include "../../converters/convert_mml.h"

using namespace MML;

void Demo_MML_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "MML Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix using converter
    Matrix<Real> A = TestData::Convert::Mat3x3::matrix();
    Vector<Complex> expected_eigenvalues = TestData::Convert::Mat3x3::eigen_values();

    std::cout << "Matrix A:\n";
    A.Print(std::cout);
    std::cout << "\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (int i = 0; i < expected_eigenvalues.size(); ++i) {
        std::cout << "  lambda" << i+1 << " = " << expected_eigenvalues[i].real();
        if (std::abs(expected_eigenvalues[i].imag()) > 1e-10) {
            std::cout << " + " << expected_eigenvalues[i].imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: General EigenSolver (for non-symmetric matrices)
    std::cout << "--- General EigenSolver (QR Algorithm) ---\n";
    {
        try {
            auto result = EigenSolver::Solve(A, 1e-12, 1000);
            
            if (result.converged) {
                std::cout << "Converged in " << result.iterations << " iterations\n";
                std::cout << "Computed eigenvalues:\n";
                
                for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
                    const auto& ev = result.eigenvalues[i];
                    std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                              << ev.real;
                    if (ev.isComplex()) {
                        std::cout << " + " << ev.imag << "i";
                    }
                    std::cout << "\n";
                }
                
                std::cout << "\nEigenvectors (columns):\n";
                result.eigenvectors.Print(std::cout);
                
                // Verify: A*v = lambda*v for real eigenvalues
                std::cout << "\nVerification (residuals ||A*v - lambda*v||):\n";
                for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
                    if (!result.eigenvalues[i].isComplex()) {
                        Vector<Real> v(3);
                        for (int j = 0; j < 3; ++j) {
                            v[j] = result.eigenvectors(j, i);
                        }
                        Vector<Real> Av = A * v;
                        Real lambda = result.eigenvalues[i].real;
                        
                        Real residual = 0.0;
                        for (int j = 0; j < 3; ++j) {
                            Real diff = Av[j] - lambda * v[j];
                            residual += diff * diff;
                        }
                        residual = std::sqrt(residual);
                        std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
                    }
                }
            } else {
                std::cout << "Did not converge after " << result.iterations << " iterations\n";
            }
        } catch (const std::exception& e) {
            std::cout << "EigenSolver error: " << e.what() << "\n";
        }
    }
    
    std::cout << "\n";

    // Method 2: Symmetric matrix eigensolver (Jacobi method)
    // Create a symmetric matrix from A: B = A + A^T
    std::cout << "--- Symmetric EigenSolver (Jacobi) ---\n";
    std::cout << "Using symmetric matrix B = (A + A^T)/2\n";
    {
        try {
            // Create symmetric matrix
            Matrix<Real> B(3, 3);
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    B(i, j) = (A(i, j) + A(j, i)) / 2.0;
                }
            }
            
            std::cout << "Symmetric matrix B:\n";
            B.Print(std::cout);
            std::cout << "\n";
            
            auto result = SymmMatEigenSolverJacobi::Solve(B, 1e-12);
            
            std::cout << "Converged in " << result.iterations << " sweeps\n";
            std::cout << "Computed eigenvalues:\n";
            for (int i = 0; i < result.eigenvalues.size(); ++i) {
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << result.eigenvalues[i] << "\n";
            }
            
            std::cout << "\nEigenvectors (columns):\n";
            result.eigenvectors.Print(std::cout);
            
            // Verify: B*v = lambda*v
            std::cout << "\nVerification (residuals ||B*v - lambda*v||):\n";
            for (int i = 0; i < result.eigenvalues.size(); ++i) {
                Vector<Real> v(3);
                for (int j = 0; j < 3; ++j) {
                    v[j] = result.eigenvectors(j, i);
                }
                Vector<Real> Bv = B * v;
                Real lambda = result.eigenvalues[i];
                
                Real residual = 0.0;
                for (int j = 0; j < 3; ++j) {
                    Real diff = Bv[j] - lambda * v[j];
                    residual += diff * diff;
                }
                residual = std::sqrt(residual);
                std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
            }
        } catch (const std::exception& e) {
            std::cout << "Jacobi solver error: " << e.what() << "\n";
        }
    }

    std::cout << "\n=============================================================\n\n";
}