#ifndef CONVERT_BLAZE_H
#define CONVERT_BLAZE_H

#include "../data/test_matrices_data.h"
#include <blaze/Math.h>

/**
 * @file convert_blaze.h
 * @brief Conversion utilities from raw test data to Blaze types.
 */

namespace TestData {
namespace Convert {

// Convert raw array to blaze::DynamicMatrix (row-major input)
template<size_t N>
inline blaze::DynamicMatrix<double> toBlazeMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    blaze::DynamicMatrix<double> mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = data[i * cols + j];
        }
    }
    return mat;
}

// Convert raw array to blaze::DynamicVector
template<size_t N>
inline blaze::DynamicVector<double> toBlazeVector(const std::array<double, N>& data) {
    blaze::DynamicVector<double> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec[i] = data[i];
    }
    return vec;
}

// Convert complex array to blaze::DynamicVector<complex>
template<size_t N>
inline blaze::DynamicVector<std::complex<double>> toBlazeVectorComplex(const std::array<std::complex<double>, N>& data) {
    blaze::DynamicVector<std::complex<double>> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec[i] = data[i];
    }
    return vec;
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline blaze::DynamicMatrix<double> matrix() {
        return toBlazeMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline blaze::DynamicVector<double> rhs0() {
        return toBlazeVector(TestData::Mat3x3::rhs0);
    }
    
    inline blaze::DynamicVector<double> rhs0_solution() {
        return toBlazeVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline blaze::DynamicVector<std::complex<double>> eigen_values() {
        return toBlazeVectorComplex(TestData::Mat3x3::eigen_values);
    }
    
    inline blaze::DynamicVector<double> singular_values() {
        return toBlazeVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline blaze::DynamicMatrix<double> hilbert() {
        return toBlazeMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
}

namespace Mat5x5 {
    inline blaze::DynamicMatrix<double> spd() {
        return toBlazeMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_BLAZE_H
