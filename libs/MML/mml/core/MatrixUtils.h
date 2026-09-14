///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        MatrixUtils.h                                                       ///
///  Description: Matrix comparison, transformation, and orthogonalization helpers    ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_MATRIXUTILS_H
#define MML_MATRIXUTILS_H

#include <mml/MMLBase.h>
#include <mml/base/Vector/Vector.h>
#include <mml/base/Vector/VectorN.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/BaseUtils/VectorOps.h>

namespace MML
{
	namespace Utils
	{
		template<class Type>
		Real MaxAbsDiff(const Matrix<Type>& left, const Matrix<Type>& right)
		{
			Real maximum = REAL(0.0);
			const int rows = std::min(left.rows(), right.rows());
			const int cols = std::min(left.cols(), right.cols());
			for (int row = 0; row < rows; ++row)
				for (int col = 0; col < cols; ++col)
					maximum = std::max(maximum,
						static_cast<Real>(std::abs(left(row, col) - right(row, col))));
			return maximum;
		}

		/// Compute Q^T A Q for a real orthogonal similarity transform.
		template<class Type>
		Matrix<Type> SimilarityTransform(const Matrix<Type>& transformation, const Matrix<Type>& matrix)
		{
			const int size = matrix.rows();
			Matrix<Type> temporary(size, size);
			Matrix<Type> result(size, size);
			for (int row = 0; row < size; ++row)
				for (int col = 0; col < size; ++col)
					for (int index = 0; index < size; ++index)
						temporary(row, col) += matrix(row, index) * transformation(index, col);
			for (int row = 0; row < size; ++row)
				for (int col = 0; col < size; ++col)
					for (int index = 0; index < size; ++index)
						result(row, col) += transformation(index, row) * temporary(index, col);
			return result;
		}
	}

	inline Matrix<Real> GramSchmidt(const Matrix<Real>& matrix, Real tolerance = REAL(1e-12))
	{
		const int rows = matrix.rows();
		const int cols = matrix.cols();
		Matrix<Real> result(rows, cols);
		for (int col = 0; col < cols; ++col) {
			Vector<Real> vector(rows);
			for (int row = 0; row < rows; ++row)
				vector[row] = matrix(row, col);
			for (int previous = 0; previous < col; ++previous) {
				Real projection = REAL(0.0);
				for (int row = 0; row < rows; ++row)
					projection += vector[row] * result(row, previous);
				for (int row = 0; row < rows; ++row)
					vector[row] -= projection * result(row, previous);
			}
			const Real norm = vector.NormL2();
			if (norm >= tolerance)
				for (int row = 0; row < rows; ++row)
					result(row, col) = vector[row] / norm;
		}
		return result;
	}

	template<int N>
	std::vector<VectorN<Real, N>> GramSchmidtVectors(
			const std::vector<VectorN<Real, N>>& vectors, Real tolerance = REAL(1e-12))
	{
		std::vector<VectorN<Real, N>> result;
		result.reserve(vectors.size());
		for (const auto& input : vectors) {
			VectorN<Real, N> vector = input;
			for (const auto& basis : result)
				vector = vector - Utils::ScalarProduct<N>(vector, basis) * basis;
			const Real norm = vector.NormL2();
			if (norm >= tolerance)
				result.push_back(vector / norm);
		}
		return result;
	}

	template<int N>
	bool IsOrthonormal(
			const std::vector<VectorN<Real, N>>& vectors,
			Real tolerance = Precision::OrthogonalityTolerance)
	{
		for (size_t left = 0; left < vectors.size(); ++left) {
			if (std::abs(vectors[left].NormL2() - REAL(1.0)) > tolerance)
				return false;
			for (size_t right = left + 1; right < vectors.size(); ++right)
				if (std::abs(Utils::ScalarProduct<N>(vectors[left], vectors[right])) > tolerance)
					return false;
		}
		return true;
	}

}

#endif
