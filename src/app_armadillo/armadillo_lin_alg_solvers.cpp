/**
 * @file armadillo_lin_alg_solvers.cpp
 * @brief Demonstrates Armadillo linear algebra solvers
 * 
 * Armadillo provides MATLAB-like syntax for linear algebra operations.
 * Key functions: solve(), lu(), qr(), inv()
 */

#include <iostream>
#include <iomanip>
#include <cmath>

#include <armadillo>

#include "../../converters/convert_armadillo.h"

void Demo_Armadillo_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "Armadillo Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test data using converter
    arma::mat A = TestData::Convert::Mat3x3::matrix();
    arma::vec b = TestData::Convert::Mat3x3::rhs0();
    arma::vec expected = TestData::Convert::Mat3x3::rhs0_solution();

    std::cout << "Matrix A:\n" << A << "\n";
    std::cout << "Right-hand side b:\n" << b.t() << "\n";
    std::cout << "Expected solution:\n" << expected.t() << "\n";

    // Method 1: solve() - general solver (uses LU internally)
    std::cout << "--- solve() (General solver) ---\n";
    {
        arma::vec x = arma::solve(A, b);
        std::cout << "Solution x:\n" << x.t();
        
        arma::vec residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << arma::norm(residual) << "\n\n";
    }

    // Method 2: solve() with options
    std::cout << "--- solve() with fast option ---\n";
    {
        arma::vec x = arma::solve(A, b, arma::solve_opts::fast);
        std::cout << "Solution x:\n" << x.t();
        
        arma::vec residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << arma::norm(residual) << "\n\n";
    }

    // Method 3: LU decomposition
    std::cout << "--- LU Decomposition ---\n";
    {
        arma::mat L, U, P;
        arma::lu(L, U, P, A);
        
        std::cout << "L (lower triangular):\n" << L << "\n";
        std::cout << "U (upper triangular):\n" << U << "\n";
        
        // Solve: PA = LU => Ax = b => LUx = Pb
        // Let y = Ux, then Ly = Pb
        arma::vec Pb = P * b;
        arma::vec y = arma::solve(arma::trimatl(L), Pb);  // Forward substitution
        arma::vec x = arma::solve(arma::trimatu(U), y);   // Back substitution
        
        std::cout << "Solution x:\n" << x.t();
        arma::vec residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << arma::norm(residual) << "\n\n";
    }

    // Method 4: QR decomposition
    std::cout << "--- QR Decomposition ---\n";
    {
        arma::mat Q, R;
        arma::qr(Q, R, A);
        
        std::cout << "Q (orthogonal):\n" << Q << "\n";
        std::cout << "R (upper triangular):\n" << R << "\n";
        
        // Solve: A = QR => QRx = b => Rx = Q'b
        arma::vec Qtb = Q.t() * b;
        arma::vec x = arma::solve(arma::trimatu(R), Qtb);
        
        std::cout << "Solution x:\n" << x.t();
        arma::vec residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << arma::norm(residual) << "\n\n";
    }

    // Method 5: Direct inverse (not recommended for large systems)
    std::cout << "--- Direct Inverse ---\n";
    {
        arma::mat A_inv = arma::inv(A);
        arma::vec x = A_inv * b;
        
        std::cout << "A^(-1):\n" << A_inv << "\n";
        std::cout << "Solution x:\n" << x.t();
        arma::vec residual = A * x - b;
        std::cout << "Residual ||Ax - b||: " << arma::norm(residual) << "\n\n";
    }

    // Method 6: Cholesky (for symmetric positive definite)
    std::cout << "--- Cholesky Decomposition (for SPD matrix) ---\n";
    {
        // Create SPD matrix: B = A'A
        arma::mat B = A.t() * A;
        arma::vec b_spd = A.t() * b;
        
        std::cout << "SPD matrix B = A'A:\n" << B << "\n";
        
        arma::mat L = arma::chol(B, "lower");
        std::cout << "Cholesky factor L:\n" << L << "\n";
        
        // Solve: LL'x = b => Ly = b, L'x = y
        arma::vec y = arma::solve(arma::trimatl(L), b_spd);
        arma::vec x = arma::solve(arma::trimatu(L.t()), y);
        
        std::cout << "Solution x:\n" << x.t();
        arma::vec residual = B * x - b_spd;
        std::cout << "Residual ||Bx - b||: " << arma::norm(residual) << "\n";
    }

    std::cout << "\n=============================================================\n\n";
}
