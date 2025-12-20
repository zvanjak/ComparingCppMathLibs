#ifndef TEST_MATRICES_DATA_H
#define TEST_MATRICES_DATA_H

#include <array>
#include <complex>
#include <cstddef>

/**
 * @file test_matrices_data.h
 * @brief Library-agnostic test matrix data definitions.
 * 
 * This file contains raw numerical data for test matrices and vectors.
 * Use the conversion headers to convert to library-specific types:
 *   - converters/convert_mml.h     (MML::Matrix, MML::Vector)
 *   - converters/convert_eigen.h   (Eigen::MatrixXd, Eigen::VectorXd)
 *   - converters/convert_gsl.h     (gsl_matrix*, gsl_vector*)
 */

namespace TestData {

using Complex = std::complex<double>;

/***********************************************************************************************/
/**************                     3 x 3 test matrices                           **************/
/***********************************************************************************************/

namespace Mat3x3 {
    constexpr size_t rows = 3;
    constexpr size_t cols = 3;
    
    // Matrix data (row-major order)
    constexpr std::array<double, 9> data = {{
         1.0,  2.0, -1.0,
        -1.0,  5.0,  6.0,
         3.0,  1.0,  1.0
    }};
    
    // Right-hand side vector
    constexpr std::array<double, 3> rhs0 = {{ 1.0, 2.0, 1.0 }};
    
    // Solution to mat_3x3 * x = rhs0
    constexpr std::array<double, 3> rhs0_sol = {{ 
        0.18867924528301885, 
        0.41509433962264153, 
        0.018867924528301921 
    }};
    
    // Eigenvalues (complex)
    inline const std::array<Complex, 3> eigen_values = {{
        Complex(6.6894939101402411, 0.0),
        Complex(0.15525304492987929, 2.8104746742964433),
        Complex(0.15525304492987929, -2.8104746742964433)
    }};
    
    // Eigenvectors (each row is one eigenvector, complex)
    inline const std::array<std::array<Complex, 3>, 3> eigen_vectors = {{
        {{ Complex(0.2559569335, 0.0), Complex(0.8722704144, 0.0), Complex(0.2882754144, 0.0) }},
        {{ Complex(-0.6589654354, 0.4832617401), Complex(-0.189800524, -0.8080623097), Complex(0.4219347887, 0.6441149315) }},
        {{ Complex(-0.6589654354, -0.4832617401), Complex(-0.189800524, 0.8080623097), Complex(0.4219347887, -0.6441149315) }}
    }};
    
    // Matrix properties
    constexpr double determinant = 53.0;
    constexpr std::array<double, 3> singular_values = {{ 
        7.965662078134766, 
        3.4347838553531793, 
        1.9371568814853632 
    }};
    constexpr double condition_number_2 = 4.112039181691377;
    constexpr int rank = 3;
}

/***********************************************************************************************/
/**************                     4 x 4 test matrices                           **************/
/***********************************************************************************************/

namespace Mat4x4 {
    constexpr size_t rows = 4;
    constexpr size_t cols = 4;
    
    // Hilbert matrix 4x4 (ill-conditioned)
    constexpr std::array<double, 16> hilbert = {{
        1.0,     1.0/2.0, 1.0/3.0, 1.0/4.0,
        1.0/2.0, 1.0/3.0, 1.0/4.0, 1.0/5.0,
        1.0/3.0, 1.0/4.0, 1.0/5.0, 1.0/6.0,
        1.0/4.0, 1.0/5.0, 1.0/6.0, 1.0/7.0
    }};
}

/***********************************************************************************************/
/**************                     5 x 5 test matrices                           **************/
/***********************************************************************************************/

namespace Mat5x5 {
    constexpr size_t rows = 5;
    constexpr size_t cols = 5;
    
    // Symmetric positive definite matrix
    constexpr std::array<double, 25> spd = {{
        4.0,  1.0, -1.0,  0.0,  0.0,
        1.0,  3.0,  1.0,  0.0,  0.0,
       -1.0,  1.0,  4.0,  1.0,  0.0,
        0.0,  0.0,  1.0,  3.0,  1.0,
        0.0,  0.0,  0.0,  1.0,  2.0
    }};
}

} // namespace TestData

#endif // TEST_MATRICES_DATA_H
