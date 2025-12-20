/**
 * @file eigen_eigen_solvers.cpp
 * @brief Demonstrates Eigen library eigenvalue/eigenvector solvers
 */

#include <iostream>
#include <iomanip>
#include <complex>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "../../converters/convert_eigen.h"

void Demo_Eigen_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Eigen Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix using converter
    Eigen::MatrixXd A = TestData::Convert::Mat3x3::matrix();
    Eigen::VectorXcd expected_eigenvalues = TestData::Convert::Mat3x3::eigen_values();

    std::cout << "Matrix A:\n" << A << "\n\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (int i = 0; i < expected_eigenvalues.size(); ++i) {
        std::cout << "  lambda" << i+1 << " = " << expected_eigenvalues(i).real();
        if (std::abs(expected_eigenvalues(i).imag()) > 1e-10) {
            std::cout << " + " << expected_eigenvalues(i).imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: EigenSolver (for general non-symmetric matrices)
    std::cout << "--- EigenSolver (General matrices) ---\n";
    {
        Eigen::EigenSolver<Eigen::MatrixXd> solver(A);
        
        if (solver.info() == Eigen::Success) {
            std::cout << "Computed eigenvalues:\n";
            Eigen::VectorXcd eigenvalues = solver.eigenvalues();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << eigenvalues(i).real();
                if (std::abs(eigenvalues(i).imag()) > 1e-10) {
                    std::cout << " + " << eigenvalues(i).imag() << "i";
                }
                std::cout << "\n";
            }
            
            std::cout << "\nEigenvectors (columns, complex):\n" << solver.eigenvectors() << "\n";
            
            // Verify: A*v = lambda*v
            std::cout << "\nVerification (residuals ||A*v - lambda*v||):\n";
            Eigen::MatrixXcd V = solver.eigenvectors();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                Eigen::VectorXcd v = V.col(i);
                Eigen::VectorXcd Av = A.cast<std::complex<double>>() * v;
                std::complex<double> lambda = eigenvalues(i);
                double residual = (Av - lambda * v).norm();
                std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
            }
        } else {
            std::cout << "EigenSolver failed!\n";
        }
    }
    
    std::cout << "\n";

    // Method 2: SelfAdjointEigenSolver (for symmetric matrices - faster)
    std::cout << "--- SelfAdjointEigenSolver (Symmetric matrices) ---\n";
    std::cout << "Using symmetric matrix B = (A + A^T)/2\n";
    {
        // Create symmetric matrix
        Eigen::MatrixXd B = (A + A.transpose()) / 2.0;
        std::cout << "Symmetric matrix B:\n" << B << "\n\n";
        
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(B);
        
        if (solver.info() == Eigen::Success) {
            std::cout << "Computed eigenvalues (sorted ascending):\n";
            Eigen::VectorXd eigenvalues = solver.eigenvalues();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << eigenvalues(i) << "\n";
            }
            
            std::cout << "\nEigenvectors (columns):\n" << solver.eigenvectors() << "\n";
            
            // Verify: B*v = lambda*v
            std::cout << "\nVerification (residuals ||B*v - lambda*v||):\n";
            Eigen::MatrixXd V = solver.eigenvectors();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                Eigen::VectorXd v = V.col(i);
                Eigen::VectorXd Bv = B * v;
                double lambda = eigenvalues(i);
                double residual = (Bv - lambda * v).norm();
                std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
            }
        } else {
            std::cout << "SelfAdjointEigenSolver failed!\n";
        }
    }

    std::cout << "\n";

    // Method 3: ComplexEigenSolver (for complex matrices)
    std::cout << "--- ComplexEigenSolver (Complex matrices) ---\n";
    {
        Eigen::MatrixXcd Ac = A.cast<std::complex<double>>();
        Eigen::ComplexEigenSolver<Eigen::MatrixXcd> solver(Ac);
        
        if (solver.info() == Eigen::Success) {
            std::cout << "Computed eigenvalues:\n";
            Eigen::VectorXcd eigenvalues = solver.eigenvalues();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << eigenvalues(i).real();
                if (std::abs(eigenvalues(i).imag()) > 1e-10) {
                    std::cout << " + " << eigenvalues(i).imag() << "i";
                }
                std::cout << "\n";
            }
            
            // Verify: A*v = lambda*v
            std::cout << "\nVerification (residuals ||A*v - lambda*v||):\n";
            Eigen::MatrixXcd V = solver.eigenvectors();
            for (int i = 0; i < eigenvalues.size(); ++i) {
                Eigen::VectorXcd v = V.col(i);
                Eigen::VectorXcd Av = Ac * v;
                std::complex<double> lambda = eigenvalues(i);
                double residual = (Av - lambda * v).norm();
                std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
            }
        } else {
            std::cout << "ComplexEigenSolver failed!\n";
        }
    }

    std::cout << "\n=============================================================\n\n";
}
