#ifndef CONVERT_BOOST_H
#define CONVERT_BOOST_H

#include "../data/test_matrices_data.h"
#include <boost/numeric/ublas/matrix.hpp>
#include <boost/numeric/ublas/vector.hpp>

/**
 * @file convert_boost.h
 * @brief Conversion utilities from raw test data to Boost.uBLAS types.
 */

namespace TestData {
namespace Convert {

namespace ublas = boost::numeric::ublas;

// Convert raw array to ublas::matrix<double> (row-major input)
template<size_t N>
inline ublas::matrix<double> toBoostMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    ublas::matrix<double> mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = data[i * cols + j];
        }
    }
    return mat;
}

// Convert raw array to ublas::vector<double>
template<size_t N>
inline ublas::vector<double> toBoostVector(const std::array<double, N>& data) {
    ublas::vector<double> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

// Convert complex array to ublas::vector<std::complex<double>>
template<size_t N>
inline ublas::vector<std::complex<double>> toBoostVectorComplex(const std::array<std::complex<double>, N>& data) {
    ublas::vector<std::complex<double>> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline ublas::matrix<double> matrix() {
        return toBoostMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline ublas::vector<double> rhs0() {
        return toBoostVector(TestData::Mat3x3::rhs0);
    }
    
    inline ublas::vector<double> rhs0_solution() {
        return toBoostVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline ublas::vector<std::complex<double>> eigen_values() {
        return toBoostVectorComplex(TestData::Mat3x3::eigen_values);
    }
    
    inline ublas::vector<double> singular_values() {
        return toBoostVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline ublas::matrix<double> hilbert() {
        return toBoostMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
}

namespace Mat5x5 {
    inline ublas::matrix<double> spd() {
        return toBoostMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_BOOST_H
