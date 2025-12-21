#include <iostream>
#include <iomanip>
#include <vector>
#include <mkl.h>

void mkl_vector_operations()
{
    std::cout << "\n========== MKL Vector Operations ==========\n" << std::endl;

    const int n = 5;
    
    // Create vectors
    std::vector<double> x = {1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {5.0, 4.0, 3.0, 2.0, 1.0};
    std::vector<double> result(n);

    // Print vectors
    std::cout << "Vector x: ";
    for (int i = 0; i < n; i++) std::cout << x[i] << " ";
    std::cout << std::endl;

    std::cout << "Vector y: ";
    for (int i = 0; i < n; i++) std::cout << y[i] << " ";
    std::cout << std::endl;

    // BLAS Level 1: Dot product (ddot)
    double dot = cblas_ddot(n, x.data(), 1, y.data(), 1);
    std::cout << "\nDot product (x . y): " << dot << std::endl;

    // BLAS Level 1: Euclidean norm (dnrm2)
    double norm_x = cblas_dnrm2(n, x.data(), 1);
    std::cout << "Euclidean norm of x: " << norm_x << std::endl;

    // BLAS Level 1: Sum of absolute values (dasum)
    double asum = cblas_dasum(n, x.data(), 1);
    std::cout << "Sum of |x_i|: " << asum << std::endl;

    // BLAS Level 1: Index of max absolute value (idamax)
    CBLAS_INDEX imax = cblas_idamax(n, x.data(), 1);
    std::cout << "Index of max |x_i|: " << imax << " (value: " << x[imax] << ")" << std::endl;

    // BLAS Level 1: Scale vector (dscal)
    std::vector<double> scaled = x;
    cblas_dscal(n, 2.0, scaled.data(), 1);
    std::cout << "x scaled by 2: ";
    for (int i = 0; i < n; i++) std::cout << scaled[i] << " ";
    std::cout << std::endl;

    // BLAS Level 1: axpy (y = alpha*x + y)
    std::vector<double> axpy_result = y;
    cblas_daxpy(n, 2.0, x.data(), 1, axpy_result.data(), 1);
    std::cout << "2*x + y: ";
    for (int i = 0; i < n; i++) std::cout << axpy_result[i] << " ";
    std::cout << std::endl;

    // VML: Element-wise operations
    std::cout << "\n--- VML (Vector Math Library) Operations ---\n";
    
    std::vector<double> vml_result(n);
    
    // Square root
    vdSqrt(n, x.data(), vml_result.data());
    std::cout << "sqrt(x): ";
    for (int i = 0; i < n; i++) std::cout << std::fixed << std::setprecision(4) << vml_result[i] << " ";
    std::cout << std::endl;

    // Exponential
    vdExp(n, x.data(), vml_result.data());
    std::cout << "exp(x): ";
    for (int i = 0; i < n; i++) std::cout << std::fixed << std::setprecision(4) << vml_result[i] << " ";
    std::cout << std::endl;

    // Natural log
    vdLn(n, x.data(), vml_result.data());
    std::cout << "ln(x): ";
    for (int i = 0; i < n; i++) std::cout << std::fixed << std::setprecision(4) << vml_result[i] << " ";
    std::cout << std::endl;

    // Sin
    vdSin(n, x.data(), vml_result.data());
    std::cout << "sin(x): ";
    for (int i = 0; i < n; i++) std::cout << std::fixed << std::setprecision(4) << vml_result[i] << " ";
    std::cout << std::endl;
}
