/**
 * @file mml_lin_alg_solvers.cpp
 * @brief Demonstrates MML linear algebra solvers for Ax = b
 */

#include <iostream>
#include <iomanip>

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/core/LinAlgEqSolvers.h>

#include "../../converters/convert_mml.h"

using namespace MML;

void Demo_MML_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "MML Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix and vectors using converter
    Matrix<Real> A = TestData::Convert::Mat3x3::matrix();
    Vector<Real> b = TestData::Convert::Mat3x3::rhs0();
    Vector<Real> expected = TestData::Convert::Mat3x3::rhs0_solution();

    std::cout << "Matrix A:\n";
    A.Print(std::cout);
    std::cout << "\nRight-hand side b: ";
    for (int i = 0; i < b.size(); ++i) std::cout << b[i] << " ";
    std::cout << "\nExpected solution: ";
    for (int i = 0; i < expected.size(); ++i) std::cout << expected[i] << " ";
    std::cout << "\n\n";

    // Method 1: LU Decomposition (using LUSolver class)
    std::cout << "--- LU Decomposition ---\n";
    {
        try {
            LUSolver<Real> solver(A);
            Vector<Real> x = solver.Solve(b);
            
            std::cout << "Solution x: ";
            for (int i = 0; i < x.size(); ++i) std::cout << x[i] << " ";
            std::cout << "\n";
            
            // Verify: compute residual
            Vector<Real> Ax = A * x;
            Real residual = 0.0;
            for (int i = 0; i < b.size(); ++i) {
                residual += (Ax[i] - b[i]) * (Ax[i] - b[i]);
            }
            residual = std::sqrt(residual);
            std::cout << "Residual ||Ax - b||: " << residual << "\n\n";
        } catch (const std::exception& e) {
            std::cout << "LU Solver error: " << e.what() << "\n\n";
        }
    }

    // Method 2: Gauss-Jordan Elimination
    std::cout << "--- Gauss-Jordan Elimination ---\n";
    {
        try {
            Vector<Real> x = GaussJordanSolver<Real>::Solve(A, b);
            
            std::cout << "Solution x: ";
            for (int i = 0; i < x.size(); ++i) std::cout << x[i] << " ";
            std::cout << "\n";
            
            // Verify: compute residual
            Vector<Real> Ax = A * x;
            Real residual = 0.0;
            for (int i = 0; i < b.size(); ++i) {
                residual += (Ax[i] - b[i]) * (Ax[i] - b[i]);
            }
            residual = std::sqrt(residual);
            std::cout << "Residual ||Ax - b||: " << residual << "\n\n";
        } catch (const std::exception& e) {
            std::cout << "Gauss-Jordan error: " << e.what() << "\n\n";
        }
    }

    std::cout << "=============================================================\n\n";
}