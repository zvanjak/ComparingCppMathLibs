/**
 * @file eigen_lin_alg_solvers.cpp
 * @brief Demonstrates Eigen linear algebra solvers for Ax = b
 */

#include <iostream>
#include <iomanip>

#include <Eigen/Dense>

#include "../../converters/convert_eigen.h"

void Demo_Eigen_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Eigen Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix and vectors using converter
    Eigen::MatrixXd A = TestData::Convert::Mat3x3::matrix();
    Eigen::VectorXd b = TestData::Convert::Mat3x3::rhs0();
    Eigen::VectorXd expected = TestData::Convert::Mat3x3::rhs0_solution();

    std::cout << "Matrix A:\n" << A << "\n\n";
    std::cout << "Right-hand side b:\n" << b.transpose() << "\n\n";
    std::cout << "Expected solution:\n" << expected.transpose() << "\n\n";

    // Method 1: PartialPivLU (fast, general matrices)
    std::cout << "--- Partial Pivot LU Decomposition ---\n";
    {
        Eigen::VectorXd x = A.partialPivLu().solve(b);
        std::cout << "Solution x: " << x.transpose() << "\n";
        std::cout << "Residual ||Ax - b||: " << (A * x - b).norm() << "\n\n";
    }

    // Method 2: FullPivLU (more stable, handles rank-deficient)
    std::cout << "--- Full Pivot LU Decomposition ---\n";
    {
        Eigen::FullPivLU<Eigen::MatrixXd> lu(A);
        Eigen::VectorXd x = lu.solve(b);
        std::cout << "Solution x: " << x.transpose() << "\n";
        std::cout << "Matrix rank: " << lu.rank() << "\n";
        std::cout << "Residual ||Ax - b||: " << (A * x - b).norm() << "\n\n";
    }

    // Method 3: HouseholderQR
    std::cout << "--- Householder QR Decomposition ---\n";
    {
        Eigen::VectorXd x = A.householderQr().solve(b);
        std::cout << "Solution x: " << x.transpose() << "\n";
        std::cout << "Residual ||Ax - b||: " << (A * x - b).norm() << "\n\n";
    }

    // Method 4: ColPivHouseholderQR (column pivoting, more stable)
    std::cout << "--- Column Pivot Householder QR ---\n";
    {
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(A);
        Eigen::VectorXd x = qr.solve(b);
        std::cout << "Solution x: " << x.transpose() << "\n";
        std::cout << "Matrix rank: " << qr.rank() << "\n";
        std::cout << "Residual ||Ax - b||: " << (A * x - b).norm() << "\n\n";
    }

    // Method 5: LDLT (for symmetric positive/negative definite - demo only)
    std::cout << "--- Direct Inverse (for comparison) ---\n";
    {
        Eigen::VectorXd x = A.inverse() * b;
        std::cout << "Solution x: " << x.transpose() << "\n";
        std::cout << "Residual ||Ax - b||: " << (A * x - b).norm() << "\n\n";
    }

    std::cout << "=============================================================\n\n";
}