#ifndef CONVERT_MML_H
#define CONVERT_MML_H

#include "../data/test_matrices_data.h"

// MML includes - path relative to include directory set in CMakeLists
#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>

/**
 * @file convert_mml.h
 * @brief Conversion utilities from raw test data to MML types.
 * 
 * Note: Requires MML include path to be set (e.g., libs/MML in CMakeLists.txt)
 */

namespace TestData {
namespace Convert {

// Convert raw array to MML::Matrix
template<size_t N>
inline MML::Matrix<MML::Real> toMMLMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    MML::Matrix<MML::Real> mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = data[i * cols + j];
        }
    }
    return mat;
}

// Convert raw array to MML::Vector
template<size_t N>
inline MML::Vector<MML::Real> toMMLVector(const std::array<double, N>& data) {
    MML::Vector<MML::Real> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec[i] = data[i];
    }
    return vec;
}

// Convert complex array to MML::VectorComplex
template<size_t N>
inline MML::Vector<Complex> toMMLVectorComplex(const std::array<Complex, N>& data) {
    MML::Vector<Complex> vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec[i] = data[i];
    }
    return vec;
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline MML::Matrix<MML::Real> matrix() {
        return toMMLMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline MML::Vector<MML::Real> rhs0() {
        return toMMLVector(TestData::Mat3x3::rhs0);
    }
    
    inline MML::Vector<MML::Real> rhs0_solution() {
        return toMMLVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline MML::Vector<Complex> eigen_values() {
        return toMMLVectorComplex(TestData::Mat3x3::eigen_values);
    }
    
    inline MML::Vector<MML::Real> singular_values() {
        return toMMLVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline MML::Matrix<MML::Real> hilbert() {
        return toMMLMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
}

namespace Mat5x5 {
    inline MML::Matrix<MML::Real> spd() {
        return toMMLMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_MML_H
