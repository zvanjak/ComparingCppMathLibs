/**
 * @file blaze_eigen_solvers.cpp
 * @brief Demonstrates Blaze eigenvalue/eigenvector computation
 * 
 * Note: Blaze's eigen() function requires LAPACK.
 * Without LAPACK, we implement custom Power Iteration and QR Algorithm.
 * 
 * For production use with eigenvalues, link Blaze with LAPACK/MKL.
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>

#include <blaze/Math.h>

#include "../../converters/convert_blaze.h"

// Power Iteration for dominant eigenvalue
struct PowerIterationResult {
    double eigenvalue;
    blaze::DynamicVector<double> eigenvector;
    int iterations;
    bool converged;
};

PowerIterationResult powerIteration(const blaze::DynamicMatrix<double>& A, 
                                     int maxIter = 1000, double tol = 1e-10) {
    size_t n = A.rows();
    PowerIterationResult result;
    result.eigenvector.resize(n);
    
    // Initial guess
    blaze::DynamicVector<double> v(n, 1.0);
    v /= blaze::length(v);
    
    double lambda_old = 0.0;
    result.converged = false;
    
    for (int iter = 0; iter < maxIter; ++iter) {
        // w = A * v
        blaze::DynamicVector<double> w = A * v;
        
        // Rayleigh quotient
        double lambda = blaze::trans(v) * w;
        
        // Normalize
        w /= blaze::length(w);
        v = w;
        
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
void qrDecomposition(const blaze::DynamicMatrix<double>& A,
                     blaze::DynamicMatrix<double>& Q,
                     blaze::DynamicMatrix<double>& R) {
    size_t n = A.rows();
    Q.resize(n, n);
    R.resize(n, n);
    reset(Q);
    reset(R);
    
    for (size_t j = 0; j < n; ++j) {
        blaze::DynamicVector<double> v(n);
        for (size_t i = 0; i < n; ++i) {
            v[i] = A(i, j);
        }
        
        for (size_t k = 0; k < j; ++k) {
            blaze::DynamicVector<double> qk(n);
            for (size_t i = 0; i < n; ++i) {
                qk[i] = Q(i, k);
            }
            
            R(k, j) = blaze::trans(qk) * v;
            v -= R(k, j) * qk;
        }
        
        R(j, j) = blaze::length(v);
        if (R(j, j) > 1e-15) {
            for (size_t i = 0; i < n; ++i) {
                Q(i, j) = v[i] / R(j, j);
            }
        }
    }
}

// QR Algorithm for all eigenvalues
struct QRAlgorithmResult {
    std::vector<double> eigenvalues;
    int iterations;
    bool converged;
};

QRAlgorithmResult qrAlgorithm(const blaze::DynamicMatrix<double>& A, 
                               int maxIter = 200, double tol = 1e-10) {
    size_t n = A.rows();
    QRAlgorithmResult result;
    result.converged = false;
    
    blaze::DynamicMatrix<double> Ak = A;
    blaze::DynamicMatrix<double> Q(n, n), R(n, n);
    
    for (int iter = 0; iter < maxIter; ++iter) {
        qrDecomposition(Ak, Q, R);
        Ak = R * Q;
        
        // Check convergence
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
    
    // Extract eigenvalues
    for (size_t i = 0; i < n; ++i) {
        result.eigenvalues.push_back(Ak(i, i));
    }
    
    // Check for 2x2 blocks (complex eigenvalues)
    for (size_t i = 0; i < n - 1; ++i) {
        if (std::abs(Ak(i+1, i)) > tol) {
            double a = Ak(i, i), b = Ak(i, i+1);
            double c = Ak(i+1, i), d = Ak(i+1, i+1);
            double trace = a + d;
            double det = a*d - b*c;
            double disc = trace*trace - 4*det;
            
            if (disc < 0) {
                double real_part = trace / 2.0;
                double imag_part = std::sqrt(-disc) / 2.0;
                result.eigenvalues[i] = real_part;
                result.eigenvalues[i+1] = real_part;
                std::cout << "  (Complex pair: " << real_part << " +/- " << imag_part << "i)\n";
            }
        }
    }
    
    return result;
}

void Demo_Blaze_EigenSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Blaze Eigenvalue/Eigenvector Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    std::cout << "Note: Blaze's eigen() requires LAPACK. Using custom implementations.\n\n";

    // Get test matrix
    blaze::DynamicMatrix<double> A = TestData::Convert::Mat3x3::matrix();
    blaze::DynamicVector<std::complex<double>> expected = TestData::Convert::Mat3x3::eigen_values();

    std::cout << "Matrix A:\n" << A << "\n\n";
    
    std::cout << "Expected eigenvalues:\n";
    for (size_t i = 0; i < expected.size(); ++i) {
        std::cout << "  lambda" << i+1 << " = " << expected[i].real();
        if (std::abs(expected[i].imag()) > 1e-10) {
            std::cout << " + " << expected[i].imag() << "i";
        }
        std::cout << "\n";
    }
    std::cout << "\n";

    // Method 1: Power Iteration
    std::cout << "--- Power Iteration (Dominant eigenvalue) ---\n";
    {
        auto result = powerIteration(A);
        
        if (result.converged) {
            std::cout << "Converged in " << result.iterations << " iterations\n";
            std::cout << "Dominant eigenvalue: " << std::fixed << std::setprecision(10) 
                      << result.eigenvalue << "\n";
            std::cout << "Eigenvector: " << blaze::trans(result.eigenvector) << "\n";
            
            // Verify
            blaze::DynamicVector<double> Av = A * result.eigenvector;
            blaze::DynamicVector<double> lambda_v = result.eigenvalue * result.eigenvector;
            double residual = blaze::length(Av - lambda_v);
            std::cout << "Residual ||A*v - lambda*v||: " << std::scientific << residual << "\n";
        } else {
            std::cout << "Did not converge\n";
        }
    }
    
    std::cout << "\n";

    // Method 2: QR Algorithm
    std::cout << "--- QR Algorithm (All eigenvalues) ---\n";
    {
        auto result = qrAlgorithm(A, 200, 1e-10);
        
        std::cout << (result.converged ? "Converged" : "Did not fully converge")
                  << " in " << result.iterations << " iterations\n";
        std::cout << "Computed eigenvalues:\n";
        for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10)
                      << result.eigenvalues[i] << "\n";
        }
    }
    
    std::cout << "\n";

    // Method 3: Symmetric matrix
    std::cout << "--- QR Algorithm for Symmetric Matrix ---\n";
    std::cout << "Using symmetric matrix B = (A + A')/2\n";
    {
        blaze::DynamicMatrix<double> B = (A + blaze::trans(A)) / 2.0;
        std::cout << "Symmetric matrix B:\n" << B << "\n\n";
        
        auto result = qrAlgorithm(B, 200, 1e-12);
        
        std::cout << (result.converged ? "Converged" : "Did not fully converge")
                  << " in " << result.iterations << " iterations\n";
        
        std::sort(result.eigenvalues.begin(), result.eigenvalues.end(), std::greater<double>());
        
        std::cout << "Computed eigenvalues:\n";
        for (size_t i = 0; i < result.eigenvalues.size(); ++i) {
            std::cout << "  lambda" << i+1 << " = " << std::fixed << std::setprecision(10)
                      << result.eigenvalues[i] << "\n";
        }
    }

    std::cout << "\n=============================================================\n\n";
}
