#ifndef CONVERT_ARMADILLO_H
#define CONVERT_ARMADILLO_H

#include "../data/test_matrices_data.h"
#include <armadillo>

/**
 * @file convert_armadillo.h
 * @brief Conversion utilities from raw test data to Armadillo types.
 */

namespace TestData {
namespace Convert {

// Convert raw array to arma::mat (row-major input)
template<size_t N>
inline arma::mat toArmaMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    arma::mat mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = data[i * cols + j];
        }
    }
    return mat;
}

// Convert raw array to arma::vec
template<size_t N>
inline arma::vec toArmaVector(const std::array<double, N>& data) {
    arma::vec vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

// Convert complex array to arma::cx_vec
template<size_t N>
inline arma::cx_vec toArmaVectorComplex(const std::array<std::complex<double>, N>& data) {
    arma::cx_vec vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline arma::mat matrix() {
        return toArmaMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline arma::vec rhs0() {
        return toArmaVector(TestData::Mat3x3::rhs0);
    }
    
    inline arma::vec rhs0_solution() {
        return toArmaVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline arma::cx_vec eigen_values() {
        return toArmaVectorComplex(TestData::Mat3x3::eigen_values);
    }
    
    inline arma::vec singular_values() {
        return toArmaVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline arma::mat hilbert() {
        return toArmaMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
}

namespace Mat5x5 {
    inline arma::mat spd() {
        return toArmaMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_ARMADILLO_H
