/**
 * @file boost_lin_alg_solvers.cpp
 * @brief Demonstrates Boost.uBLAS linear algebra solvers for Ax = b
 * 
 * Note: Boost.uBLAS provides matrix/vector containers but limited built-in solvers.
 * For full linear algebra, it's typically combined with external libraries (LAPACK bindings)
 * or uses the lu_factorize/lu_substitute functions from uBLAS.
 */

#include <iostream>
#include <iomanip>

#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>
#include <boost/numeric/ublas/lu.hpp>
#include <boost/numeric/ublas/io.hpp>

#include "../../converters/convert_boost.h"

namespace ublas = boost::numeric::ublas;

// Compute vector L2 norm
double vector_norm(const ublas::vector<double>& v) {
    double sum = 0.0;
    for (size_t i = 0; i < v.size(); i++) {
        sum += v(i) * v(i);
    }
    return std::sqrt(sum);
}

// Compute residual ||Ax - b||
double compute_residual(const ublas::matrix<double>& A, 
                        const ublas::vector<double>& x, 
                        const ublas::vector<double>& b) {
    ublas::vector<double> Ax = ublas::prod(A, x);
    ublas::vector<double> residual = Ax - b;
    return vector_norm(residual);
}

void Demo_Boost_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Boost.uBLAS Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix and vectors using converter
    ublas::matrix<double> A = TestData::Convert::Mat3x3::matrix();
    ublas::vector<double> b = TestData::Convert::Mat3x3::rhs0();
    ublas::vector<double> expected = TestData::Convert::Mat3x3::rhs0_solution();

    std::cout << "Matrix A:\n" << A << "\n\n";
    std::cout << "Right-hand side b: " << b << "\n\n";
    std::cout << "Expected solution: " << expected << "\n\n";

    const size_t n = 3;

    // Method 1: LU Decomposition with partial pivoting
    std::cout << "--- LU Decomposition (lu_factorize + lu_substitute) ---\n";
    {
        // Make a copy since lu_factorize modifies the matrix in-place
        ublas::matrix<double> A_copy(A);
        ublas::vector<double> x(b);
        
        // Permutation matrix for pivoting
        ublas::permutation_matrix<size_t> pm(n);
        
        // LU factorization with partial pivoting
        int result = ublas::lu_factorize(A_copy, pm);
        
        if (result == 0) {
            // Solve using back-substitution
            ublas::lu_substitute(A_copy, pm, x);
            
            std::cout << "Solution x: " << x << "\n";
            std::cout << "Residual ||Ax - b||: " << compute_residual(A, x, b) << "\n\n";
        } else {
            std::cout << "LU factorization failed (singular matrix)\n\n";
        }
    }

    // Method 2: Using matrix inverse (less efficient, for demonstration)
    std::cout << "--- Matrix Inversion Method ---\n";
    {
        // Compute inverse via LU
        ublas::matrix<double> A_copy(A);
        ublas::permutation_matrix<size_t> pm(n);
        
        int result = ublas::lu_factorize(A_copy, pm);
        
        if (result == 0) {
            ublas::matrix<double> A_inv = ublas::identity_matrix<double>(n);
            ublas::lu_substitute(A_copy, pm, A_inv);
            
            // x = A^(-1) * b
            ublas::vector<double> x = ublas::prod(A_inv, b);
            
            std::cout << "Solution x: " << x << "\n";
            std::cout << "Residual ||Ax - b||: " << compute_residual(A, x, b) << "\n\n";
        } else {
            std::cout << "Matrix inversion failed (singular matrix)\n\n";
        }
    }

    std::cout << "Note: For production use, consider Boost bindings to LAPACK\n";
    std::cout << "for more robust and efficient linear algebra routines.\n\n";
    std::cout << "=============================================================\n\n";
}