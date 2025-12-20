/**
 * @file armadillo_eigen_solvers.cpp
 * @brief Demonstrates Armadillo eigenvalue/eigenvector solvers
 * 
 * Armadillo provides:
 * - eig_gen(): General (non-symmetric) eigenvalue problem
 * - eig_sym(): Symmetric eigenvalue problem (faster, real eigenvalues)
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include <complex>

#include <armadillo>

#include "../../converters/convert_armadillo.h"

void Demo_Armadillo_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Armadillo Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix using converter
    arma::mat A = TestData::Convert::Mat3x3::matrix();
    arma::cx_vec expected_eigenvalues = TestData::Convert::Mat3x3::eigen_values();

    std::cout << "Matrix A:\n" << A << "\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (size_t i = 0; i < expected_eigenvalues.n_elem; ++i) {
        std::cout << "  lambda" << i+1 << " = " << expected_eigenvalues(i).real();
        if (std::abs(expected_eigenvalues(i).imag()) > 1e-10) {
            std::cout << " + " << expected_eigenvalues(i).imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: eig_gen - General eigenvalue solver (handles complex eigenvalues)
    std::cout << "--- eig_gen (General eigenvalue solver) ---\n";
    {
        arma::cx_vec eigenvalues;
        arma::cx_mat eigenvectors;
        
        arma::eig_gen(eigenvalues, eigenvectors, A);
        
        std::cout << "Computed eigenvalues:\n";
        for (size_t i = 0; i < eigenvalues.n_elem; ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                      << eigenvalues(i).real();
            if (std::abs(eigenvalues(i).imag()) > 1e-10) {
                std::cout << " + " << eigenvalues(i).imag() << "i";
            }
            std::cout << "\n";
        }
        
        std::cout << "\nEigenvectors (columns, complex):\n" << eigenvectors << "\n";
        
        // Verify: A*v = lambda*v
        std::cout << "Verification (residuals ||A*v - lambda*v||):\n";
        arma::cx_mat A_complex = arma::conv_to<arma::cx_mat>::from(A);
        for (size_t i = 0; i < eigenvalues.n_elem; ++i) {
            arma::cx_vec v = eigenvectors.col(i);
            arma::cx_vec Av = A_complex * v;
            arma::cx_vec lambda_v = eigenvalues(i) * v;
            double residual = arma::norm(Av - lambda_v);
            std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
        }
    }
    
    std::cout << "\n";

    // Method 2: eig_sym - Symmetric eigenvalue solver (faster, real eigenvalues)
    std::cout << "--- eig_sym (Symmetric eigenvalue solver) ---\n";
    std::cout << "Using symmetric matrix B = (A + A')/2\n";
    {
        // Create symmetric matrix
        arma::mat B = (A + A.t()) / 2.0;
        std::cout << "Symmetric matrix B:\n" << B << "\n";
        
        arma::vec eigenvalues;
        arma::mat eigenvectors;
        
        arma::eig_sym(eigenvalues, eigenvectors, B);
        
        std::cout << "Computed eigenvalues (sorted ascending):\n";
        for (size_t i = 0; i < eigenvalues.n_elem; ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                      << eigenvalues(i) << "\n";
        }
        
        std::cout << "\nEigenvectors (columns):\n" << eigenvectors << "\n";
        
        // Verify: B*v = lambda*v
        std::cout << "Verification (residuals ||B*v - lambda*v||):\n";
        for (size_t i = 0; i < eigenvalues.n_elem; ++i) {
            arma::vec v = eigenvectors.col(i);
            arma::vec Bv = B * v;
            arma::vec lambda_v = eigenvalues(i) * v;
            double residual = arma::norm(Bv - lambda_v);
            std::cout << "  lambda" << i+1 << ": " << std::scientific << residual << "\n";
        }
    }
    
    std::cout << "\n";

    // Method 3: eig_gen with eigenvalues only (faster if eigenvectors not needed)
    std::cout << "--- eig_gen (Eigenvalues only) ---\n";
    {
        arma::cx_vec eigenvalues = arma::eig_gen(A);
        
        std::cout << "Computed eigenvalues:\n";
        for (size_t i = 0; i < eigenvalues.n_elem; ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                      << eigenvalues(i).real();
            if (std::abs(eigenvalues(i).imag()) > 1e-10) {
                std::cout << " + " << eigenvalues(i).imag() << "i";
            }
            std::cout << "\n";
        }
    }

    std::cout << "\n=============================================================\n\n";
}
