#ifndef CONVERT_EIGEN_H
#define CONVERT_EIGEN_H

#include "../data/test_matrices_data.h"
#include <Eigen/Dense>

/**
 * @file convert_eigen.h
 * @brief Conversion utilities from raw test data to Eigen types.
 */

namespace TestData {
namespace Convert {

// Convert raw array to Eigen::MatrixXd (row-major input)
template<size_t N>
inline Eigen::MatrixXd toEigenMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    Eigen::MatrixXd mat(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            mat(i, j) = data[i * cols + j];
        }
    }
    return mat;
}

// Convert raw array to Eigen::VectorXd
template<size_t N>
inline Eigen::VectorXd toEigenVector(const std::array<double, N>& data) {
    Eigen::VectorXd vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

// Convert complex array to Eigen::VectorXcd
template<size_t N>
inline Eigen::VectorXcd toEigenVectorComplex(const std::array<std::complex<double>, N>& data) {
    Eigen::VectorXcd vec(N);
    for (size_t i = 0; i < N; ++i) {
        vec(i) = data[i];
    }
    return vec;
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline Eigen::MatrixXd matrix() {
        return toEigenMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline Eigen::Matrix3d matrix3d() {
        auto mat = matrix();
        return Eigen::Matrix3d(mat);
    }
    
    inline Eigen::VectorXd rhs0() {
        return toEigenVector(TestData::Mat3x3::rhs0);
    }
    
    inline Eigen::Vector3d rhs0_3d() {
        auto vec = rhs0();
        return Eigen::Vector3d(vec);
    }
    
    inline Eigen::VectorXd rhs0_solution() {
        return toEigenVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline Eigen::VectorXcd eigen_values() {
        return toEigenVectorComplex(TestData::Mat3x3::eigen_values);
    }
    
    inline Eigen::VectorXd singular_values() {
        return toEigenVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline Eigen::MatrixXd hilbert() {
        return toEigenMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
    
    inline Eigen::Matrix4d hilbert4d() {
        auto mat = hilbert();
        return Eigen::Matrix4d(mat);
    }
}

namespace Mat5x5 {
    inline Eigen::MatrixXd spd() {
        return toEigenMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_EIGEN_H
