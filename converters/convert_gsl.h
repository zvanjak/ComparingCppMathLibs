#ifndef CONVERT_GSL_H
#define CONVERT_GSL_H

#include "../data/test_matrices_data.h"
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>
#include <memory>

/**
 * @file convert_gsl.h
 * @brief Conversion utilities from raw test data to GSL types.
 * 
 * Note: GSL uses C-style memory management. This header provides both
 * raw pointer functions (caller manages memory) and smart pointer wrappers.
 */

namespace TestData {
namespace Convert {

// Custom deleters for GSL types
struct GSLMatrixDeleter {
    void operator()(gsl_matrix* m) const { if (m) gsl_matrix_free(m); }
};

struct GSLVectorDeleter {
    void operator()(gsl_vector* v) const { if (v) gsl_vector_free(v); }
};

// Smart pointer types
using GSLMatrixPtr = std::unique_ptr<gsl_matrix, GSLMatrixDeleter>;
using GSLVectorPtr = std::unique_ptr<gsl_vector, GSLVectorDeleter>;

// Convert raw array to gsl_matrix* (caller must free with gsl_matrix_free)
template<size_t N>
inline gsl_matrix* toGSLMatrixRaw(size_t rows, size_t cols, const std::array<double, N>& data) {
    gsl_matrix* mat = gsl_matrix_alloc(rows, cols);
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            gsl_matrix_set(mat, i, j, data[i * cols + j]);
        }
    }
    return mat;
}

// Convert raw array to GSLMatrixPtr (RAII)
template<size_t N>
inline GSLMatrixPtr toGSLMatrix(size_t rows, size_t cols, const std::array<double, N>& data) {
    return GSLMatrixPtr(toGSLMatrixRaw(rows, cols, data));
}

// Convert raw array to gsl_vector* (caller must free with gsl_vector_free)
template<size_t N>
inline gsl_vector* toGSLVectorRaw(const std::array<double, N>& data) {
    gsl_vector* vec = gsl_vector_alloc(N);
    for (size_t i = 0; i < N; ++i) {
        gsl_vector_set(vec, i, data[i]);
    }
    return vec;
}

// Convert raw array to GSLVectorPtr (RAII)
template<size_t N>
inline GSLVectorPtr toGSLVector(const std::array<double, N>& data) {
    return GSLVectorPtr(toGSLVectorRaw(data));
}

/***********************************************************************************************/
/**************                     Convenience accessors                         **************/
/***********************************************************************************************/

namespace Mat3x3 {
    inline GSLMatrixPtr matrix() {
        return toGSLMatrix(TestData::Mat3x3::rows, TestData::Mat3x3::cols, TestData::Mat3x3::data);
    }
    
    inline GSLVectorPtr rhs0() {
        return toGSLVector(TestData::Mat3x3::rhs0);
    }
    
    inline GSLVectorPtr rhs0_solution() {
        return toGSLVector(TestData::Mat3x3::rhs0_sol);
    }
    
    inline GSLVectorPtr singular_values() {
        return toGSLVector(TestData::Mat3x3::singular_values);
    }
}

namespace Mat4x4 {
    inline GSLMatrixPtr hilbert() {
        return toGSLMatrix(TestData::Mat4x4::rows, TestData::Mat4x4::cols, TestData::Mat4x4::hilbert);
    }
}

namespace Mat5x5 {
    inline GSLMatrixPtr spd() {
        return toGSLMatrix(TestData::Mat5x5::rows, TestData::Mat5x5::cols, TestData::Mat5x5::spd);
    }
}

} // namespace Convert
} // namespace TestData

#endif // CONVERT_GSL_H
