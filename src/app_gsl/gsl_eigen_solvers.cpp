/**
 * @file gsl_eigen_solvers.cpp
 * @brief Demonstrates GSL eigenvalue/eigenvector solvers
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include <complex>

#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>

#include "../../converters/convert_gsl.h"
#include "../../data/test_matrices_data.h"

using namespace TestData::Convert;

void Demo_GSL_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "GSL Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    const size_t n = 3;
    
    // Get test matrix using converter
    GSLMatrixPtr A = Mat3x3::matrix();
    
    std::cout << "Matrix A:\n";
    for (size_t i = 0; i < n; ++i) {
        std::cout << "  [";
        for (size_t j = 0; j < n; ++j) {
            std::cout << std::setw(12) << gsl_matrix_get(A.get(), i, j);
            if (j < n-1) std::cout << ", ";
        }
        std::cout << "]\n";
    }
    std::cout << "\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (size_t i = 0; i < n; ++i) {
        const auto& ev = TestData::Mat3x3::eigen_values[i];
        std::cout << "  lambda" << i+1 << " = " << ev.real();
        if (std::abs(ev.imag()) > 1e-10) {
            std::cout << " + " << ev.imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: Non-symmetric eigenvalue solver (complex eigenvalues)
    std::cout << "--- Non-symmetric EigenSolver (gsl_eigen_nonsymmv) ---\n";
    {
        // Allocate workspace and output vectors
        gsl_eigen_nonsymmv_workspace* w = gsl_eigen_nonsymmv_alloc(n);
        gsl_vector_complex* eval = gsl_vector_complex_alloc(n);
        gsl_matrix_complex* evec = gsl_matrix_complex_alloc(n, n);
        
        // Copy matrix (gsl_eigen_nonsymmv destroys input)
        gsl_matrix* A_copy = gsl_matrix_alloc(n, n);
        gsl_matrix_memcpy(A_copy, A.get());
        
        // Compute eigenvalues and eigenvectors
        int status = gsl_eigen_nonsymmv(A_copy, eval, evec, w);
        
        if (status == GSL_SUCCESS) {
            // Sort by eigenvalue magnitude (descending)
            gsl_eigen_nonsymmv_sort(eval, evec, GSL_EIGEN_SORT_ABS_DESC);
            
            std::cout << "Computed eigenvalues:\n";
            for (size_t i = 0; i < n; ++i) {
                gsl_complex ev = gsl_vector_complex_get(eval, i);
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << GSL_REAL(ev);
                if (std::abs(GSL_IMAG(ev)) > 1e-10) {
                    std::cout << " + " << GSL_IMAG(ev) << "i";
                }
                std::cout << "\n";
            }
            
            std::cout << "\nEigenvectors (columns, complex):\n";
            for (size_t i = 0; i < n; ++i) {
                std::cout << "  [";
                for (size_t j = 0; j < n; ++j) {
                    gsl_complex v = gsl_matrix_complex_get(evec, i, j);
                    std::cout << "(" << std::setprecision(4) << GSL_REAL(v) << "," << GSL_IMAG(v) << ")";
                    if (j < n-1) std::cout << ", ";
                }
                std::cout << "]\n";
            }
            
            // Verify: A*v = lambda*v
            std::cout << "\nVerification (residuals ||A*v - lambda*v||):\n";
            for (size_t k = 0; k < n; ++k) {
                gsl_complex lambda = gsl_vector_complex_get(eval, k);
                
                // Compute residual ||A*v - lambda*v||
                double residual_sq = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    gsl_complex Av_i = gsl_complex_rect(0, 0);
                    for (size_t j = 0; j < n; ++j) {
                        gsl_complex v_j = gsl_matrix_complex_get(evec, j, k);
                        double a_ij = gsl_matrix_get(A.get(), i, j);
                        Av_i = gsl_complex_add(Av_i, gsl_complex_mul_real(v_j, a_ij));
                    }
                    gsl_complex v_i = gsl_matrix_complex_get(evec, i, k);
                    gsl_complex lambda_v_i = gsl_complex_mul(lambda, v_i);
                    gsl_complex diff = gsl_complex_sub(Av_i, lambda_v_i);
                    residual_sq += GSL_REAL(diff)*GSL_REAL(diff) + GSL_IMAG(diff)*GSL_IMAG(diff);
                }
                std::cout << "  lambda" << k+1 << ": " << std::scientific << std::sqrt(residual_sq) << "\n";
            }
        } else {
            std::cout << "gsl_eigen_nonsymmv failed with status " << status << "\n";
        }
        
        // Cleanup
        gsl_matrix_free(A_copy);
        gsl_vector_complex_free(eval);
        gsl_matrix_complex_free(evec);
        gsl_eigen_nonsymmv_free(w);
    }
    
    std::cout << "\n";

    // Method 2: Symmetric eigenvalue solver (real eigenvalues, faster)
    std::cout << "--- Symmetric EigenSolver (gsl_eigen_symmv) ---\n";
    std::cout << "Using symmetric matrix B = (A + A^T)/2\n";
    {
        // Create symmetric matrix B = (A + A^T) / 2
        gsl_matrix* B = gsl_matrix_alloc(n, n);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                double val = (gsl_matrix_get(A.get(), i, j) + gsl_matrix_get(A.get(), j, i)) / 2.0;
                gsl_matrix_set(B, i, j, val);
            }
        }
        
        std::cout << "Symmetric matrix B:\n";
        for (size_t i = 0; i < n; ++i) {
            std::cout << "  [";
            for (size_t j = 0; j < n; ++j) {
                std::cout << std::setw(12) << std::fixed << std::setprecision(6) 
                          << gsl_matrix_get(B, i, j);
                if (j < n-1) std::cout << ", ";
            }
            std::cout << "]\n";
        }
        std::cout << "\n";
        
        // Allocate workspace and output
        gsl_eigen_symmv_workspace* w = gsl_eigen_symmv_alloc(n);
        gsl_vector* eval = gsl_vector_alloc(n);
        gsl_matrix* evec = gsl_matrix_alloc(n, n);
        
        // Compute eigenvalues and eigenvectors
        int status = gsl_eigen_symmv(B, eval, evec, w);
        
        if (status == GSL_SUCCESS) {
            // Sort by eigenvalue (descending)
            gsl_eigen_symmv_sort(eval, evec, GSL_EIGEN_SORT_VAL_DESC);
            
            std::cout << "Computed eigenvalues:\n";
            for (size_t i = 0; i < n; ++i) {
                std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                          << gsl_vector_get(eval, i) << "\n";
            }
            
            std::cout << "\nEigenvectors (columns):\n";
            for (size_t i = 0; i < n; ++i) {
                std::cout << "  [";
                for (size_t j = 0; j < n; ++j) {
                    std::cout << std::setw(12) << std::setprecision(6) 
                              << gsl_matrix_get(evec, i, j);
                    if (j < n-1) std::cout << ", ";
                }
                std::cout << "]\n";
            }
            
            // Verify: B*v = lambda*v (reload B since it was destroyed)
            gsl_matrix* B2 = gsl_matrix_alloc(n, n);
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = 0; j < n; ++j) {
                    double val = (gsl_matrix_get(A.get(), i, j) + gsl_matrix_get(A.get(), j, i)) / 2.0;
                    gsl_matrix_set(B2, i, j, val);
                }
            }
            
            std::cout << "\nVerification (residuals ||B*v - lambda*v||):\n";
            for (size_t k = 0; k < n; ++k) {
                double lambda = gsl_vector_get(eval, k);
                
                double residual_sq = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    double Bv_i = 0.0;
                    for (size_t j = 0; j < n; ++j) {
                        Bv_i += gsl_matrix_get(B2, i, j) * gsl_matrix_get(evec, j, k);
                    }
                    double v_i = gsl_matrix_get(evec, i, k);
                    double diff = Bv_i - lambda * v_i;
                    residual_sq += diff * diff;
                }
                std::cout << "  lambda" << k+1 << ": " << std::scientific << std::sqrt(residual_sq) << "\n";
            }
            
            gsl_matrix_free(B2);
        } else {
            std::cout << "gsl_eigen_symmv failed with status " << status << "\n";
        }
        
        // Cleanup
        gsl_matrix_free(B);
        gsl_vector_free(eval);
        gsl_matrix_free(evec);
        gsl_eigen_symmv_free(w);
    }

    std::cout << "\n=============================================================\n\n";
}
