/**
 * @file boost_eigen_solvers.cpp
 * @brief Demonstrates eigenvalue/eigenvector computation with Boost
 * 
 * Note: Boost.uBLAS doesn't have a built-in eigensolver.
 * This file demonstrates:
 * 1. A simple Power Iteration method for finding dominant eigenvalue
 * 2. QR Algorithm implementation for all eigenvalues
 * 
 * For production use, consider using Boost bindings to LAPACK or
 * a dedicated linear algebra library like Eigen.
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>

#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/io.hpp>
#include <boost/numeric/ublas/lu.hpp>

#include "../../converters/convert_boost.h"
#include "../../data/test_matrices_data.h"

namespace ublas = boost::numeric::ublas;

// Helper: Vector norm
double vectorNorm(const ublas::vector<double>& v) {
    double sum = 0.0;
    for (size_t i = 0; i < v.size(); ++i) {
        sum += v(i) * v(i);
    }
    return std::sqrt(sum);
}

// Helper: Normalize vector in-place
void normalizeVector(ublas::vector<double>& v) {
    double norm = vectorNorm(v);
    if (norm > 1e-15) {
        for (size_t i = 0; i < v.size(); ++i) {
            v(i) /= norm;
        }
    }
}

// Helper: Matrix-vector multiplication
ublas::vector<double> matVecMult(const ublas::matrix<double>& A, const ublas::vector<double>& v) {
    ublas::vector<double> result(A.size1(), 0.0);
    for (size_t i = 0; i < A.size1(); ++i) {
        for (size_t j = 0; j < A.size2(); ++j) {
            result(i) += A(i, j) * v(j);
        }
    }
    return result;
}

// Power Iteration: Find dominant eigenvalue and eigenvector
struct PowerIterationResult {
    double eigenvalue;
    ublas::vector<double> eigenvector;
    int iterations;
    bool converged;
};

PowerIterationResult powerIteration(const ublas::matrix<double>& A, int maxIter = 1000, double tol = 1e-10) {
    size_t n = A.size1();
    PowerIterationResult result;
    result.eigenvector = ublas::vector<double>(n);
    
    // Initial guess: [1, 1, ..., 1]
    ublas::vector<double> v(n);
    for (size_t i = 0; i < n; ++i) v(i) = 1.0;
    normalizeVector(v);
    
    double lambda_old = 0.0;
    result.converged = false;
    
    for (int iter = 0; iter < maxIter; ++iter) {
        // w = A * v
        ublas::vector<double> w = matVecMult(A, v);
        
        // Rayleigh quotient: lambda = v^T * A * v / (v^T * v)
        double lambda = 0.0;
        for (size_t i = 0; i < n; ++i) {
            lambda += v(i) * w(i);
        }
        
        // Normalize w
        normalizeVector(w);
        v = w;
        
        // Check convergence
        if (std::abs(lambda - lambda_old) < tol) {
            result.eigenvalue = lambda;
            result.eigenvector = v;
            result.iterations = iter + 1;
            result.converged = true;
            return result;
        }
        
        lambda_old = lambda;
    }
    
    result.eigenvalue = lambda_old;
    result.eigenvector = v;
    result.iterations = maxIter;
    return result;
}

// QR decomposition using Gram-Schmidt
void qrDecomposition(const ublas::matrix<double>& A, ublas::matrix<double>& Q, ublas::matrix<double>& R) {
    size_t n = A.size1();
    Q = ublas::zero_matrix<double>(n, n);
    R = ublas::zero_matrix<double>(n, n);
    
    for (size_t j = 0; j < n; ++j) {
        // Get column j of A
        ublas::vector<double> v(n);
        for (size_t i = 0; i < n; ++i) {
            v(i) = A(i, j);
        }
        
        // Orthogonalize against previous columns
        for (size_t k = 0; k < j; ++k) {
            // Get column k of Q
            ublas::vector<double> qk(n);
            for (size_t i = 0; i < n; ++i) {
                qk(i) = Q(i, k);
            }
            
            // R(k,j) = qk^T * v
            double r_kj = 0.0;
            for (size_t i = 0; i < n; ++i) {
                r_kj += qk(i) * v(i);
            }
            R(k, j) = r_kj;
            
            // v = v - R(k,j) * qk
            for (size_t i = 0; i < n; ++i) {
                v(i) -= r_kj * qk(i);
            }
        }
        
        // R(j,j) = ||v||
        R(j, j) = vectorNorm(v);
        
        // Q column j = v / ||v||
        if (R(j, j) > 1e-15) {
            for (size_t i = 0; i < n; ++i) {
                Q(i, j) = v(i) / R(j, j);
            }
        }
    }
}

// Simple QR Algorithm for eigenvalues (no shifts, for demonstration)
struct QRAlgorithmResult {
    std::vector<double> eigenvalues;  // Real parts (may miss complex pairs)
    int iterations;
    bool converged;
};

QRAlgorithmResult qrAlgorithm(const ublas::matrix<double>& A, int maxIter = 100, double tol = 1e-10) {
    size_t n = A.size1();
    QRAlgorithmResult result;
    result.converged = false;
    
    ublas::matrix<double> Ak = A;
    ublas::matrix<double> Q(n, n), R(n, n);
    
    for (int iter = 0; iter < maxIter; ++iter) {
        // QR decomposition: Ak = Q * R
        qrDecomposition(Ak, Q, R);
        
        // Next iteration: Ak+1 = R * Q
        Ak = ublas::prod(R, Q);
        
        // Check if off-diagonal elements are small enough
        double maxOffDiag = 0.0;
        for (size_t i = 1; i < n; ++i) {
            for (size_t j = 0; j < i; ++j) {
                maxOffDiag = std::max(maxOffDiag, std::abs(Ak(i, j)));
            }
        }
        
        if (maxOffDiag < tol) {
            result.converged = true;
            result.iterations = iter + 1;
            break;
        }
        
        result.iterations = iter + 1;
    }
    
    // Extract eigenvalues from diagonal (for real eigenvalues)
    // Note: This simple version doesn't handle 2x2 blocks for complex eigenvalues
    for (size_t i = 0; i < n; ++i) {
        result.eigenvalues.push_back(Ak(i, i));
    }
    
    // Check for 2x2 blocks (complex eigenvalue pairs)
    // This is a simplified check - look at subdiagonal
    for (size_t i = 0; i < n - 1; ++i) {
        if (std::abs(Ak(i+1, i)) > tol) {
            // Found a 2x2 block - compute complex eigenvalues
            double a = Ak(i, i), b = Ak(i, i+1);
            double c = Ak(i+1, i), d = Ak(i+1, i+1);
            double trace = a + d;
            double det = a*d - b*c;
            double disc = trace*trace - 4*det;
            
            if (disc < 0) {
                // Complex eigenvalues
                double real_part = trace / 2.0;
                double imag_part = std::sqrt(-disc) / 2.0;
                result.eigenvalues[i] = real_part;  // Store real part
                result.eigenvalues[i+1] = real_part;
                std::cout << "  (Complex pair detected: " << real_part << " +/- " << imag_part << "i)\n";
            }
        }
    }
    
    return result;
}

void Demo_Boost_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Boost Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    std::cout << "Note: Boost.uBLAS doesn't have built-in eigensolvers.\n";
    std::cout << "Demonstrating custom implementations:\n\n";

    // Get test matrix using converter
    ublas::matrix<double> A = TestData::Convert::Mat3x3::matrix();
    ublas::vector<std::complex<double>> expected = TestData::Convert::Mat3x3::eigen_values();

    std::cout << "Matrix A:\n" << A << "\n\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (size_t i = 0; i < expected.size(); ++i) {
        std::cout << "  lambda" << i+1 << " = " << expected(i).real();
        if (std::abs(expected(i).imag()) > 1e-10) {
            std::cout << " + " << expected(i).imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: Power Iteration (dominant eigenvalue only)
    std::cout << "--- Power Iteration (Dominant eigenvalue only) ---\n";
    {
        auto result = powerIteration(A);
        
        if (result.converged) {
            std::cout << "Converged in " << result.iterations << " iterations\n";
            std::cout << "Dominant eigenvalue: " << std::fixed << std::setprecision(10) 
                      << result.eigenvalue << "\n";
            std::cout << "Eigenvector: [";
            for (size_t i = 0; i < result.eigenvector.size(); ++i) {
                std::cout << std::setprecision(6) << result.eigenvector(i);
                if (i < result.eigenvector.size() - 1) std::cout << ", ";
            }
            std::cout << "]\n";
            
            // Verify: A*v = lambda*v
            ublas::vector<double> Av = matVecMult(A, result.eigenvector);
            double residual = 0.0;
            for (size_t i = 0; i < Av.size(); ++i) {
                double diff = Av(i) - result.eigenvalue * result.eigenvector(i);
                residual += diff * diff;
            }
            residual = std::sqrt(residual);
            std::cout << "Verification residual ||A*v - lambda*v||: " << std::scientific << residual << "\n";
        } else {
            std::cout << "Did not converge after " << result.iterations << " iterations\n";
        }
    }
    
    std::cout << "\n";

    // Method 2: Basic QR Algorithm
    std::cout << "--- QR Algorithm (All eigenvalues) ---\n";
    {
        auto result = qrAlgorithm(A, 200, 1e-10);
        
        std::cout << (result.converged ? "Converged" : "Did not fully converge") 
                  << " in " << result.iterations << " iterations\n";
        std::cout << "Computed eigenvalues (real parts for complex):\n";
        for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                      << result.eigenvalues[i] << "\n";
        }
    }
    
    std::cout << "\n";

    // Method 3: Symmetric matrix (simpler case)
    std::cout << "--- QR Algorithm for Symmetric Matrix ---\n";
    std::cout << "Using symmetric matrix B = (A + A^T)/2\n";
    {
        // Create symmetric matrix
        ublas::matrix<double> B(3, 3);
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                B(i, j) = (A(i, j) + A(j, i)) / 2.0;
            }
        }
        std::cout << "Symmetric matrix B:\n" << B << "\n\n";
        
        auto result = qrAlgorithm(B, 200, 1e-12);
        
        std::cout << (result.converged ? "Converged" : "Did not fully converge") 
                  << " in " << result.iterations << " iterations\n";
        std::cout << "Computed eigenvalues:\n";
        
        // Sort eigenvalues
        std::sort(result.eigenvalues.begin(), result.eigenvalues.end(), std::greater<double>());
        
        for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10) 
                      << result.eigenvalues[i] << "\n";
        }
    }

    std::cout << "\n=============================================================\n\n";
}
