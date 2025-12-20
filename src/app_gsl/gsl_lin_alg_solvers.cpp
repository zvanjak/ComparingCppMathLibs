/**
 * @file gsl_lin_alg_solvers.cpp
 * @brief Demonstrates GSL linear algebra solvers for Ax = b
 */

#include <iostream>
#include <iomanip>
#include <cmath>

#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_blas.h>

#include "../../converters/convert_gsl.h"

// Helper to print gsl_vector
void print_gsl_vector(const char* name, const gsl_vector* v) {
    std::cout << name << ": [";
    for (size_t i = 0; i < v->size; i++) {
        if (i > 0) std::cout << ", ";
        std::cout << std::setprecision(10) << gsl_vector_get(v, i);
    }
    std::cout << "]\n";
}

// Helper to print gsl_matrix
void print_gsl_matrix(const char* name, const gsl_matrix* m) {
    std::cout << name << ":\n";
    for (size_t i = 0; i < m->size1; i++) {
        std::cout << "  [";
        for (size_t j = 0; j < m->size2; j++) {
            if (j > 0) std::cout << ", ";
            std::cout << std::setw(8) << gsl_matrix_get(m, i, j);
        }
        std::cout << "]\n";
    }
}

// Compute ||Ax - b|| residual norm
double compute_residual(const gsl_matrix* A, const gsl_vector* x, const gsl_vector* b) {
    gsl_vector* Ax = gsl_vector_alloc(A->size1);
    gsl_blas_dgemv(CblasNoTrans, 1.0, A, x, 0.0, Ax);
    gsl_vector_sub(Ax, b);
    double norm = gsl_blas_dnrm2(Ax);
    gsl_vector_free(Ax);
    return norm;
}

void Demo_GSL_LinAlgSolvers()
{
    std::cout << "=============================================================\n";
    std::cout << "GSL Linear Algebra Solvers Demo\n";
    std::cout << "=============================================================\n\n";

    // Get test matrix and vectors using converter (RAII smart pointers)
    auto A = TestData::Convert::Mat3x3::matrix();
    auto b = TestData::Convert::Mat3x3::rhs0();
    auto expected = TestData::Convert::Mat3x3::rhs0_solution();

    print_gsl_matrix("Matrix A", A.get());
    print_gsl_vector("Right-hand side b", b.get());
    print_gsl_vector("Expected solution", expected.get());
    std::cout << "\n";

    const size_t n = 3;

    // Method 1: LU Decomposition
    std::cout << "--- LU Decomposition ---\n";
    {
        // Make copies since GSL modifies matrices in-place
        gsl_matrix* A_copy = gsl_matrix_alloc(n, n);
        gsl_matrix_memcpy(A_copy, A.get());
        
        gsl_vector* x = gsl_vector_alloc(n);
        gsl_permutation* p = gsl_permutation_alloc(n);
        int signum;
        
        gsl_linalg_LU_decomp(A_copy, p, &signum);
        gsl_linalg_LU_solve(A_copy, p, b.get(), x);
        
        print_gsl_vector("Solution x", x);
        std::cout << "Residual ||Ax - b||: " << compute_residual(A.get(), x, b.get()) << "\n\n";
        
        gsl_permutation_free(p);
        gsl_vector_free(x);
        gsl_matrix_free(A_copy);
    }

    // Method 2: QR Decomposition
    std::cout << "--- QR Decomposition ---\n";
    {
        gsl_matrix* A_copy = gsl_matrix_alloc(n, n);
        gsl_matrix_memcpy(A_copy, A.get());
        
        gsl_vector* tau = gsl_vector_alloc(n);
        gsl_vector* x = gsl_vector_alloc(n);
        gsl_vector* residual = gsl_vector_alloc(n);
        gsl_vector_memcpy(residual, b.get());
        
        gsl_linalg_QR_decomp(A_copy, tau);
        gsl_linalg_QR_solve(A_copy, tau, b.get(), x);
        
        print_gsl_vector("Solution x", x);
        std::cout << "Residual ||Ax - b||: " << compute_residual(A.get(), x, b.get()) << "\n\n";
        
        gsl_vector_free(residual);
        gsl_vector_free(x);
        gsl_vector_free(tau);
        gsl_matrix_free(A_copy);
    }

    // Method 3: Householder Solver
    std::cout << "--- Householder Solver ---\n";
    {
        gsl_matrix* A_copy = gsl_matrix_alloc(n, n);
        gsl_matrix_memcpy(A_copy, A.get());
        
        gsl_vector* b_copy = gsl_vector_alloc(n);
        gsl_vector_memcpy(b_copy, b.get());
        gsl_vector* x = gsl_vector_alloc(n);
        
        gsl_linalg_HH_solve(A_copy, b_copy, x);
        
        print_gsl_vector("Solution x", x);
        std::cout << "Residual ||Ax - b||: " << compute_residual(A.get(), x, b.get()) << "\n\n";
        
        gsl_vector_free(x);
        gsl_vector_free(b_copy);
        gsl_matrix_free(A_copy);
    }

    std::cout << "=============================================================\n\n";
}