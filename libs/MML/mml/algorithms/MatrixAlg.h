///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        MatrixAlg.h                                                         ///
///  Description: Canonical stateless matrix analysis algorithms                      ///
///               Structural, scalar, algebraic, and eigensolver-backed operations    ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     MIT License (see LICENSE.md)                                         ///
///                                                                                   ///
///////////////////////////////////////////////////////////////////////////////////////////

#if !defined MML_MATRIX_ALG_H
#define MML_MATRIX_ALG_H

#include <mml/base/Vector/Vector.h>
#include <mml/base/Matrix/Matrix.h>
#include <mml/base/Matrix/MatrixSym.h>
#include <mml/core/LinAlgEqSolvers.h>
#include <mml/algorithms/MatrixAnalysisTypes.h>
#include <mml/algorithms/Eigen/ComplexEigenSolver.h>
#include <mml/algorithms/Eigen/EigenSolver.h>
#include <mml/algorithms/Eigen/HessenbergReduction.h>
#include <mml/algorithms/Eigen/HermitianMatEigenSolverJacobi.h>
#include <mml/algorithms/Eigen/SymmMatEigenSolverJacobi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

namespace MML {
	/// @namespace MatrixAlg
	/// @brief Canonical stateless matrix-analysis API
	///
	/// This namespace owns public matrix analysis semantics. Numerical kernels
	/// remain in the lower-level solver headers and are orchestrated here.
	namespace MatrixAlg {
		namespace Detail {
			template<MMLScalar Scalar>
			constexpr MatrixComparisonTolerance<MatrixMagnitude<Scalar>> DefaultDiagonalTolerance() {
				using Magnitude = MatrixMagnitude<Scalar>;
				constexpr Magnitude tolerance = PrecisionValues<Magnitude>::IsMatrixDiagonalTolerance;
				return {tolerance, tolerance};
			}

			template<MMLScalar Scalar>
			constexpr MatrixComparisonTolerance<MatrixMagnitude<Scalar>> DefaultSymmetryTolerance() {
				using Magnitude = MatrixMagnitude<Scalar>;
				constexpr Magnitude tolerance = PrecisionValues<Magnitude>::IsMatrixSymmetricTolerance;
				return {tolerance, tolerance};
			}

			template<MMLScalar Scalar>
			MatrixMagnitude<Scalar> EntryScale(const Matrix<Scalar>& matrix) {
				using Magnitude = MatrixMagnitude<Scalar>;
				Magnitude scale{1};
				for (int row = 0; row < matrix.rows(); ++row)
					for (int col = 0; col < matrix.cols(); ++col)
						scale = std::max(scale, static_cast<Magnitude>(std::abs(matrix(row, col))));
				return scale;
			}

			template<MMLReal Magnitude>
			void ValidateTolerance(const MatrixComparisonTolerance<Magnitude>& tolerance) {
				if (tolerance.absolute < Magnitude{} || tolerance.relative < Magnitude{})
					throw DomainError("Matrix comparison tolerances must be nonnegative");
			}

			template<MMLReal Magnitude>
			bool IsApproximatelyZero(Magnitude value, Magnitude scale,
									 const MatrixComparisonTolerance<Magnitude>& tolerance) {
				return value <= tolerance.absolute + tolerance.relative * scale;
			}

			template<MMLScalar Scalar>
			Scalar Conjugate(const Scalar& value) {
				if constexpr (MMLComplex<Scalar>)
					return std::conj(value);
				else
					return value;
			}
		}

		template<MMLScalar Scalar>
		int Rows(const Matrix<Scalar>& matrix) noexcept { return matrix.rows(); }

		template<MMLScalar Scalar>
		int Cols(const Matrix<Scalar>& matrix) noexcept { return matrix.cols(); }

		template<MMLScalar Scalar>
		bool IsSquare(const Matrix<Scalar>& matrix) noexcept { return matrix.rows() == matrix.cols(); }

		template<MMLScalar Scalar>
		bool IsTall(const Matrix<Scalar>& matrix) noexcept { return matrix.rows() > matrix.cols(); }

		template<MMLScalar Scalar>
		bool IsWide(const Matrix<Scalar>& matrix) noexcept { return matrix.rows() < matrix.cols(); }

		template<MMLScalar Scalar>
		bool IsUpperHessenberg(const Matrix<Scalar>& matrix,
							  MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols() && col + 1 < row; ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsUpperTriangular(const Matrix<Scalar>& matrix,
							   MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 1; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols() && col < row; ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsLowerTriangular(const Matrix<Scalar>& matrix,
							   MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row + 1; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsDiagonal(const Matrix<Scalar>& matrix,
						MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols(); ++col)
					if (row != col && !Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsSymmetric(const Matrix<Scalar>& matrix,
						 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix))
				return false;
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row + 1; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col) - matrix(col, row))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsSkewSymmetric(const Matrix<Scalar>& matrix,
							 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix))
				return false;
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col) + matrix(col, row))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsHermitian(const Matrix<Scalar>& matrix,
						 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix))
				return false;
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col) - Detail::Conjugate(matrix(col, row)))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsSkewHermitian(const Matrix<Scalar>& matrix,
							 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix))
				return false;
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col) + Detail::Conjugate(matrix(col, row)))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsDiagonallyDominant(const Matrix<Scalar>& matrix,
								MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix) || matrix.rows() == 0)
				return false;
			const auto scale = Detail::EntryScale(matrix);
			const auto margin = tolerance.absolute + tolerance.relative * scale;
			for (int row = 0; row < matrix.rows(); ++row) {
				MatrixMagnitude<Scalar> offDiagonal{};
				for (int col = 0; col < matrix.cols(); ++col)
					if (col != row)
						offDiagonal += static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col)));
				if (static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, row))) <= offDiagonal + margin)
					return false;
			}
			return true;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> Sparsity(const Matrix<Scalar>& matrix,
									 MatrixMagnitude<Scalar> threshold = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverZeroThreshold) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("Sparsity - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			if (threshold < MatrixMagnitude<Scalar>{})
				throw DomainError("Sparsity threshold must be nonnegative");
			int zeros = 0;
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols(); ++col)
					if (std::abs(matrix(row, col)) <= threshold)
						++zeros;
			return static_cast<MatrixMagnitude<Scalar>>(zeros) /
				   static_cast<MatrixMagnitude<Scalar>>(matrix.rows() * matrix.cols());
		}

		template<MMLScalar Scalar>
		Scalar Trace(const Matrix<Scalar>& matrix) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("Trace - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);
			Scalar trace{};
			for (int index = 0; index < matrix.rows(); ++index)
				trace += matrix(index, index);
			return trace;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> FrobeniusNorm(const Matrix<Scalar>& matrix) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("FrobeniusNorm - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			MatrixMagnitude<Scalar> norm{};
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols(); ++col)
					norm = std::hypot(norm, static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))));
			return norm;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> OneNorm(const Matrix<Scalar>& matrix) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("OneNorm - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			MatrixMagnitude<Scalar> maximum{};
			for (int col = 0; col < matrix.cols(); ++col) {
				MatrixMagnitude<Scalar> sum{};
				for (int row = 0; row < matrix.rows(); ++row)
					sum += static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col)));
				maximum = std::max(maximum, sum);
			}
			return maximum;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> InfinityNorm(const Matrix<Scalar>& matrix) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("InfinityNorm - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			MatrixMagnitude<Scalar> maximum{};
			for (int row = 0; row < matrix.rows(); ++row) {
				MatrixMagnitude<Scalar> sum{};
				for (int col = 0; col < matrix.cols(); ++col)
					sum += static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col)));
				maximum = std::max(maximum, sum);
			}
			return maximum;
		}

		template<MMLScalar Scalar>
		bool IsOrthogonal(const Matrix<Scalar>& matrix,
						  MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix) || matrix.rows() == 0)
				return false;
			const int size = matrix.rows();
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < size; ++row)
				for (int col = 0; col < size; ++col) {
					Scalar product{};
					for (int index = 0; index < size; ++index)
						product += matrix(index, row) * matrix(index, col);
					const Scalar expected = row == col ? Scalar{1} : Scalar{};
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(product - expected)), scale, tolerance))
						return false;
				}
			return true;
		}

		template<MMLScalar Scalar>
		bool IsUnitary(const Matrix<Scalar>& matrix,
						MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultSymmetryTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			if (!IsSquare(matrix) || matrix.rows() == 0)
				return false;
			const int size = matrix.rows();
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < size; ++row)
				for (int col = 0; col < size; ++col) {
					Scalar product{};
					for (int index = 0; index < size; ++index)
						product += Detail::Conjugate(matrix(index, row)) * matrix(index, col);
					const Scalar expected = row == col ? Scalar{1} : Scalar{};
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(product - expected)), scale, tolerance))
						return false;
				}
			return true;
		}

		template<MMLScalar Scalar>
		bool IsZero(const Matrix<Scalar>& matrix,
					MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			Detail::ValidateTolerance(tolerance);
			const auto scale = Detail::EntryScale(matrix);
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = 0; col < matrix.cols(); ++col)
					if (!Detail::IsApproximatelyZero(static_cast<MatrixMagnitude<Scalar>>(std::abs(matrix(row, col))), scale, tolerance))
						return false;
			return true;
		}

		template<MMLScalar Scalar>
		bool IsNilpotent(const Matrix<Scalar>& matrix,
						 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("IsNilpotent - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);
			Matrix<Scalar> power = matrix;
			for (int exponent = 1; exponent <= matrix.rows(); ++exponent) {
				if (IsZero(power, tolerance))
					return true;
				if (exponent < matrix.rows())
					power = power * matrix;
			}
			return false;
		}

		template<MMLScalar Scalar>
		bool IsUnipotent(const Matrix<Scalar>& matrix,
						 MatrixComparisonTolerance<MatrixMagnitude<Scalar>> tolerance = Detail::DefaultDiagonalTolerance<Scalar>()) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("IsUnipotent - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);
			return IsNilpotent(matrix - Matrix<Scalar>::Identity(matrix.rows()), tolerance);
		}

		template<MMLScalar Scalar>
		Scalar Determinant(const Matrix<Scalar>& matrix) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("Determinant - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);
			try {
				LUSolver<Scalar> solver(matrix);
				return solver.det();
			}
			catch (const SingularMatrixError&) {
				return Scalar{};
			}
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> Inverse(const Matrix<Scalar>& matrix) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("Inverse - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);
			LUSolver<Scalar> solver(matrix);
			Matrix<Scalar> inverse;
			solver.inverse(inverse);
			return inverse;
		}

		template<MMLScalar Scalar>
		int RankGaussian(const Matrix<Scalar>& matrix,
						 MatrixMagnitude<Scalar> tolerance = static_cast<MatrixMagnitude<Scalar>>(Defaults::RankAlgEPS)) {
			using Magnitude = MatrixMagnitude<Scalar>;
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("RankGaussian - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			if (tolerance < Magnitude{})
				throw DomainError("RankGaussian tolerance must be nonnegative");

			Matrix<Scalar> echelon = matrix;
			int pivotRow = 0;
			for (int col = 0; col < echelon.cols() && pivotRow < echelon.rows(); ++col) {
				int bestRow = pivotRow;
				Magnitude bestMagnitude{};
				for (int row = pivotRow; row < echelon.rows(); ++row) {
					const auto magnitude = static_cast<Magnitude>(std::abs(echelon(row, col)));
					if (magnitude > bestMagnitude) {
						bestMagnitude = magnitude;
						bestRow = row;
					}
				}
				if (bestMagnitude <= tolerance)
					continue;
				if (bestRow != pivotRow)
					for (int index = 0; index < echelon.cols(); ++index)
						std::swap(echelon(pivotRow, index), echelon(bestRow, index));

				for (int row = pivotRow + 1; row < echelon.rows(); ++row) {
					const Scalar factor = echelon(row, col) / echelon(pivotRow, col);
					for (int index = col; index < echelon.cols(); ++index)
						echelon(row, index) -= factor * echelon(pivotRow, index);
				}
				++pivotRow;
			}
			return pivotRow;
		}

		template<MMLScalar Scalar>
		FaddeevLeVerrierResult<Scalar> FaddeevLeVerrier(const Matrix<Scalar>& matrix) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("FaddeevLeVerrier - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);

			const int size = matrix.rows();
			FaddeevLeVerrierResult<Scalar> result;
			result.characteristicCoefficients.Resize(size + 1);
			result.characteristicCoefficients[0] = Scalar{1};

			Matrix<Scalar> recurrence = Matrix<Scalar>::Identity(size);
			for (int coefficientIndex = 1; coefficientIndex <= size; ++coefficientIndex) {
				const Matrix<Scalar> product = matrix * recurrence;
				const Scalar coefficient = -Trace(product) / static_cast<Scalar>(coefficientIndex);
				result.characteristicCoefficients[coefficientIndex] = coefficient;

				if (coefficientIndex == size) {
					result.determinant = (size % 2 == 0) ? coefficient : -coefficient;
					if (Determinant(matrix) != Scalar{}) {
						Matrix<Scalar> inverse(size, size);
						for (int row = 0; row < size; ++row)
							for (int col = 0; col < size; ++col)
								inverse(row, col) = -recurrence(row, col) / coefficient;
						result.inverse = std::move(inverse);
					}
				}
				else {
					recurrence = product;
					for (int index = 0; index < size; ++index)
						recurrence(index, index) += coefficient;
				}
			}
			return result;
		}

		template<MMLScalar Scalar>
		LUDecomposition<Scalar> LUDecompose(const Matrix<Scalar>& matrix) {
			if (!IsSquare(matrix) || matrix.rows() == 0)
				throw MatrixDimensionError("LUDecompose - matrix must be non-empty and square", matrix.rows(), matrix.cols(), -1, -1);

			LUSolver<Scalar> solver(matrix);
			const Matrix<Scalar>& combined = solver.GetDecomposition();
			const int size = matrix.rows();
			LUDecomposition<Scalar> result;
			result.L.Resize(size, size);
			result.U.Resize(size, size);
			for (int row = 0; row < size; ++row)
				for (int col = 0; col < size; ++col) {
					if (row > col)
						result.L(row, col) = combined(row, col);
					else {
						result.L(row, col) = row == col ? Scalar{1} : Scalar{};
						result.U(row, col) = combined(row, col);
					}
				}

			result.permutation.resize(size);
			for (int row = 0; row < size; ++row)
				result.permutation[row] = row;
			const auto& pivots = solver.GetPivotIndices();
			for (int step = 0; step < size; ++step)
				std::swap(result.permutation[step], result.permutation[pivots[step]]);
			result.determinant = solver.det();
			return result;
		}

		template<MMLScalar Scalar>
		QRDecomposition<Scalar> QRDecompose(const Matrix<Scalar>& matrix) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("QRDecompose - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);
			if (matrix.rows() < matrix.cols())
				throw MatrixDimensionError("QRDecompose - economy QR requires rows >= columns", matrix.rows(), matrix.cols(), -1, -1);
			QRSolver<Scalar> solver(matrix);
			return {solver.GetQ(), solver.GetR()};
		}

		template<MMLScalar Scalar>
		CholeskyDecomposition<Scalar> CholeskyDecompose(
				const Matrix<Scalar>& matrix,
				MatrixMagnitude<Scalar> tolerance = PrecisionValues<MatrixMagnitude<Scalar>>::IsMatrixSymmetricTolerance) {
			CholeskySolver<Scalar> solver(matrix, tolerance);
			return {solver.L()};
		}

		namespace Detail {
			template<MMLReal Scalar>
			Matrix<Scalar> CompleteOrthonormalBasis(const Matrix<Scalar>& economy) {
				const int dimension = economy.rows();
				if (economy.cols() > dimension)
					throw MatrixDimensionError("CompleteOrthonormalBasis - too many supplied columns", economy.rows(), economy.cols(), -1, -1);

				Matrix<Scalar> full(dimension, dimension);
				for (int row = 0; row < dimension; ++row)
					for (int col = 0; col < economy.cols(); ++col)
						full(row, col) = economy(row, col);

				const Scalar completionTolerance = std::numeric_limits<Scalar>::epsilon() * static_cast<Scalar>(dimension * 16);
				int completedColumns = economy.cols();
				for (int basisIndex = 0; basisIndex < dimension && completedColumns < dimension; ++basisIndex) {
					Vector<Scalar> candidate(dimension);
					candidate[basisIndex] = Scalar{1};
					for (int pass = 0; pass < 2; ++pass)
						for (int col = 0; col < completedColumns; ++col) {
							Scalar projection{};
							for (int row = 0; row < dimension; ++row)
								projection += full(row, col) * candidate[row];
							for (int row = 0; row < dimension; ++row)
								candidate[row] -= projection * full(row, col);
						}

					const Scalar norm = candidate.NormL2();
					if (norm <= completionTolerance)
						continue;
					for (int row = 0; row < dimension; ++row)
						full(row, completedColumns) = candidate[row] / norm;
					++completedColumns;
				}

				if (completedColumns != dimension)
					throw MatrixNumericalError("CompleteOrthonormalBasis - failed to complete basis");
				return full;
			}

			template<MMLScalar Scalar>
			MatrixMagnitude<Scalar> ResolveSVDThreshold(const Vector<MatrixMagnitude<Scalar>>& singularValues,
												 int rows, int cols,
												 std::optional<MatrixMagnitude<Scalar>> requested) {
				using Magnitude = MatrixMagnitude<Scalar>;
				if (requested.has_value()) {
					if (!std::isfinite(*requested) || *requested < Magnitude{})
						throw DomainError("SVD threshold must be finite and nonnegative");
					return *requested;
				}
				return static_cast<Magnitude>(std::max(rows, cols)) *
					   std::numeric_limits<Magnitude>::epsilon() * singularValues[0];
			}

			template<MMLScalar Scalar>
			Matrix<Scalar> PseudoInverseFromSVD(const SVDDecomposition<Scalar>& svd, int rows, int cols) {
				Matrix<Scalar> result(cols, rows);
				for (int row = 0; row < result.rows(); ++row)
					for (int col = 0; col < result.cols(); ++col) {
						Scalar sum{};
						for (int index = 0; index < svd.singularValues.size(); ++index)
							if (svd.singularValues[index] > svd.threshold)
								sum += svd.V(row, index) * Conjugate(svd.U(col, index)) / svd.singularValues[index];
						result(row, col) = sum;
					}
				return result;
			}

			template<MMLScalar Scalar>
			MatrixAlg::FundamentalSubspaces<Scalar> FundamentalSubspacesFromSVD(
					const SVDDecomposition<Scalar>& svd, int rows, int cols) {
				MatrixAlg::FundamentalSubspaces<Scalar> result;
				result.rank = svd.rank;
				result.threshold = svd.threshold;
				result.columnSpace.Resize(rows, svd.rank);
				result.rowSpace.Resize(cols, svd.rank);
				result.nullSpace.Resize(cols, cols - svd.rank);
				result.leftNullSpace.Resize(rows, rows - svd.rank);

				for (int row = 0; row < rows; ++row) {
					for (int col = 0; col < svd.rank; ++col)
						result.columnSpace(row, col) = svd.U(row, col);
					for (int col = svd.rank; col < rows; ++col)
						result.leftNullSpace(row, col - svd.rank) = svd.U(row, col);
				}
				for (int row = 0; row < cols; ++row) {
					for (int col = 0; col < svd.rank; ++col)
						result.rowSpace(row, col) = svd.V(row, col);
					for (int col = svd.rank; col < cols; ++col)
						result.nullSpace(row, col - svd.rank) = svd.V(row, col);
				}
				return result;
			}

			template<MMLScalar Scalar>
			MatrixMagnitude<Scalar> ConditionNumberFromSVD(const SVDDecomposition<Scalar>& svd) {
				using Magnitude = MatrixMagnitude<Scalar>;
				if (svd.rank < svd.singularValues.size())
					return std::numeric_limits<Magnitude>::infinity();
				return svd.singularValues[0] / svd.singularValues[svd.singularValues.size() - 1];
			}

			template<MMLReal Magnitude>
			MatrixStability StabilityFromConditionNumber(Magnitude condition) {
				if (!std::isfinite(condition))
					return MatrixStability::Singular;
				if (condition < static_cast<Magnitude>(1e4))
					return MatrixStability::WellConditioned;
				if (condition < static_cast<Magnitude>(1e8))
					return MatrixStability::ModeratelyConditioned;
				return MatrixStability::IllConditioned;
			}

			template<MMLReal Magnitude>
			std::optional<int> DigitsLostFromConditionNumber(Magnitude condition) {
				if (!std::isfinite(condition))
					return std::nullopt;
				return static_cast<int>(std::floor(std::log10(std::max(condition, Magnitude{1}))));
			}
		}

		template<MMLReal Scalar>
		SVDDecomposition<Scalar> SVDDecompose(const Matrix<Scalar>& matrix,
										  std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			if (matrix.rows() == 0 || matrix.cols() == 0)
				throw MatrixDimensionError("SVDDecompose - matrix must be non-empty", matrix.rows(), matrix.cols(), -1, -1);

			SVDDecomposition<Scalar> result;
			const int minDimension = std::min(matrix.rows(), matrix.cols());
			if (matrix.rows() >= matrix.cols()) {
				SVDecompositionSolver<Scalar> solver(matrix);
				result.U = Detail::CompleteOrthonormalBasis(solver.getU());
				result.V = solver.getV();
				const auto values = solver.getW();
				result.singularValues.Resize(minDimension);
				for (int index = 0; index < minDimension; ++index)
					result.singularValues[index] = values[index];
			}
			else {
				SVDecompositionSolver<Scalar> solver(matrix.transpose());
				result.U = solver.getV();
				result.V = Detail::CompleteOrthonormalBasis(solver.getU());
				const auto values = solver.getW();
				result.singularValues.Resize(minDimension);
				for (int index = 0; index < minDimension; ++index)
					result.singularValues[index] = values[index];
			}

			result.threshold = Detail::ResolveSVDThreshold<Scalar>(result.singularValues, matrix.rows(), matrix.cols(), threshold);
			for (int index = 0; index < minDimension; ++index)
				if (result.singularValues[index] > result.threshold)
					++result.rank;
			return result;
		}

		inline SVDDecomposition<Complex> SVDDecompose(
				const Matrix<Complex>& matrix,
				std::optional<Real> threshold = std::nullopt) {
			const auto decomposition = ComplexSVDecompositionSolver::Decompose(matrix);
			SVDDecomposition<Complex> result;
			result.U = decomposition.U;
			result.V = decomposition.V;
			result.singularValues = decomposition.singularValues;
			result.threshold = Detail::ResolveSVDThreshold<Complex>(
				result.singularValues, matrix.rows(), matrix.cols(), threshold);
			for (int index = 0; index < result.singularValues.size(); ++index)
				if (result.singularValues[index] > result.threshold)
					++result.rank;
			return result;
		}

		template<MMLScalar Scalar>
		Vector<MatrixMagnitude<Scalar>> SingularValues(const Matrix<Scalar>& matrix) {
			return SVDDecompose(matrix).singularValues;
		}

		template<MMLScalar Scalar>
		int Rank(const Matrix<Scalar>& matrix,
				 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return SVDDecompose(matrix, threshold).rank;
		}

		template<MMLScalar Scalar>
		int Nullity(const Matrix<Scalar>& matrix,
					std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return matrix.cols() - SVDDecompose(matrix, threshold).rank;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> ConditionNumber(const Matrix<Scalar>& matrix,
											std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			const auto svd = SVDDecompose(matrix, threshold);
			return Detail::ConditionNumberFromSVD(svd);
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> PseudoInverse(const Matrix<Scalar>& matrix,
								 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			const auto svd = SVDDecompose(matrix, threshold);
			return Detail::PseudoInverseFromSVD(svd, matrix.rows(), matrix.cols());
		}

		template<MMLScalar Scalar>
		MatrixAlg::FundamentalSubspaces<Scalar> FundamentalSubspacesOf(const Matrix<Scalar>& matrix,
															 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			const auto svd = SVDDecompose(matrix, threshold);
			return Detail::FundamentalSubspacesFromSVD(svd, matrix.rows(), matrix.cols());
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> NullSpace(const Matrix<Scalar>& matrix,
							 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return FundamentalSubspacesOf(matrix, threshold).nullSpace;
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> ColumnSpace(const Matrix<Scalar>& matrix,
							   std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return FundamentalSubspacesOf(matrix, threshold).columnSpace;
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> RowSpace(const Matrix<Scalar>& matrix,
							std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return FundamentalSubspacesOf(matrix, threshold).rowSpace;
		}

		template<MMLScalar Scalar>
		Matrix<Scalar> LeftNullSpace(const Matrix<Scalar>& matrix,
								 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return FundamentalSubspacesOf(matrix, threshold).leftNullSpace;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> ConditionNumber1(const Matrix<Scalar>& matrix,
											 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			using Magnitude = MatrixMagnitude<Scalar>;
			const auto svd = SVDDecompose(matrix, threshold);
			if (svd.rank < svd.singularValues.size())
				return std::numeric_limits<Magnitude>::infinity();
			return OneNorm(matrix) * OneNorm(Detail::PseudoInverseFromSVD(svd, matrix.rows(), matrix.cols()));
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> ConditionNumberInfinity(const Matrix<Scalar>& matrix,
													std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			using Magnitude = MatrixMagnitude<Scalar>;
			const auto svd = SVDDecompose(matrix, threshold);
			if (svd.rank < svd.singularValues.size())
				return std::numeric_limits<Magnitude>::infinity();
			return InfinityNorm(matrix) * InfinityNorm(Detail::PseudoInverseFromSVD(svd, matrix.rows(), matrix.cols()));
		}

		template<MMLScalar Scalar>
		MatrixStability AssessStability(const Matrix<Scalar>& matrix,
									 std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return Detail::StabilityFromConditionNumber(ConditionNumber(matrix, threshold));
		}

		template<MMLScalar Scalar>
		std::optional<int> ExpectedDigitsLost(const Matrix<Scalar>& matrix,
										  std::optional<MatrixMagnitude<Scalar>> threshold = std::nullopt) {
			return Detail::DigitsLostFromConditionNumber(ConditionNumber(matrix, threshold));
		}

		namespace Detail {
			template<MMLScalar Scalar>
			MatrixMagnitude<Scalar> MaximumEigenResidual(
					const Matrix<Scalar>& matrix,
					const Vector<MatrixComplexScalar<Scalar>>& eigenvalues,
					const Matrix<MatrixComplexScalar<Scalar>>& eigenvectors) {
				using Magnitude = MatrixMagnitude<Scalar>;
				using ComplexScalar = MatrixComplexScalar<Scalar>;
				Magnitude matrixNorm{};
				for (int row = 0; row < matrix.rows(); ++row)
					for (int col = 0; col < matrix.cols(); ++col)
						matrixNorm = std::hypot(matrixNorm, static_cast<Magnitude>(std::abs(matrix(row, col))));

				Magnitude maximum{};
				for (int eigenIndex = 0; eigenIndex < matrix.rows(); ++eigenIndex) {
					Magnitude residual{};
					Magnitude vectorNorm{};
					for (int row = 0; row < matrix.rows(); ++row) {
						ComplexScalar product{};
						for (int col = 0; col < matrix.cols(); ++col)
							product += static_cast<ComplexScalar>(matrix(row, col)) * eigenvectors(col, eigenIndex);
						residual = std::hypot(residual, static_cast<Magnitude>(
							std::abs(product - eigenvalues[eigenIndex] * eigenvectors(row, eigenIndex))));
						vectorNorm = std::hypot(vectorNorm,
							static_cast<Magnitude>(std::abs(eigenvectors(row, eigenIndex))));
					}
					maximum = std::max(maximum, residual / std::max(Magnitude{1}, matrixNorm * vectorNorm));
				}
				return maximum;
			}
		}

		inline SelfAdjointEigensystemResult<Real> SymmetricEigensystem(
				const Matrix<Real>& matrix,
				Real tolerance = PrecisionValues<Real>::EigenSolverConvergenceTolerance,
				int maxIterations = 100) {
			if (matrix.rows() == 0 || matrix.rows() != matrix.cols())
				throw MatrixDimensionError("SymmetricEigensystem - matrix must be non-empty and square",
					matrix.rows(), matrix.cols(), -1, -1);
			if (!std::isfinite(tolerance) || tolerance < REAL(0.0))
				throw DomainError("SymmetricEigensystem - tolerance must be finite and nonnegative");
			if (maxIterations < 0)
				throw DomainError("SymmetricEigensystem - maxIterations must be nonnegative");
			if (!IsSymmetric(matrix, MatrixComparisonTolerance<Real>{tolerance, tolerance}))
				throw MatrixDimensionError("SymmetricEigensystem - matrix must be symmetric",
					matrix.rows(), matrix.cols(), -1, -1);
			MatrixSym<Real> symmetric(matrix.rows());
			for (int row = 0; row < matrix.rows(); ++row)
				for (int col = row; col < matrix.cols(); ++col)
					symmetric(row, col) = REAL(0.5) * (matrix(row, col) + matrix(col, row));
			const auto decomposition = SymmMatEigenSolverJacobi::Solve(symmetric, tolerance, maxIterations);
			SelfAdjointEigensystemResult<Real> result;
			result.eigenvalues = decomposition.eigenvalues;
			result.eigenvectors = decomposition.eigenvectors;
			result.converged = decomposition.converged;
			result.iterations = decomposition.iterations;
			result.algorithmName = "SymmetricJacobi";
			result.status = result.converged ? AlgorithmStatus::Success : AlgorithmStatus::MaxIterationsExceeded;
			if (!result.converged)
				result.errorMessage = "Symmetric Jacobi iteration did not converge within " +
					std::to_string(maxIterations) + " sweeps";
			Vector<Complex> eigenvalues(result.eigenvalues.size());
			Matrix<Complex> eigenvectors(result.eigenvectors.rows(), result.eigenvectors.cols());
			for (int index = 0; index < eigenvalues.size(); ++index)
				eigenvalues[index] = Complex{result.eigenvalues[index], REAL(0.0)};
			for (int row = 0; row < eigenvectors.rows(); ++row)
				for (int col = 0; col < eigenvectors.cols(); ++col)
					eigenvectors(row, col) = Complex{result.eigenvectors(row, col), REAL(0.0)};
			result.maxResidual = Detail::MaximumEigenResidual(matrix, eigenvalues, eigenvectors);
			return result;
		}

		inline SelfAdjointEigensystemResult<Complex> HermitianEigensystem(
				const Matrix<Complex>& matrix,
				Real tolerance = PrecisionValues<Real>::EigenSolverConvergenceTolerance,
				int maxIterations = 100) {
			if (matrix.rows() == 0 || matrix.rows() != matrix.cols())
				throw MatrixDimensionError("HermitianEigensystem - matrix must be non-empty and square",
					matrix.rows(), matrix.cols(), -1, -1);
			if (!std::isfinite(tolerance) || tolerance < REAL(0.0))
				throw DomainError("HermitianEigensystem - tolerance must be finite and nonnegative");
			if (maxIterations < 0)
				throw DomainError("HermitianEigensystem - maxIterations must be nonnegative");
			if (!IsHermitian(matrix, MatrixComparisonTolerance<Real>{tolerance, tolerance}))
				throw MatrixDimensionError("HermitianEigensystem - matrix must be Hermitian",
					matrix.rows(), matrix.cols(), -1, -1);
			Matrix<Complex> hermitian(matrix.rows(), matrix.cols());
			for (int row = 0; row < matrix.rows(); ++row) {
				hermitian(row, row) = Complex{matrix(row, row).real(), REAL(0.0)};
				for (int col = row + 1; col < matrix.cols(); ++col) {
					const Complex value = REAL(0.5) * (matrix(row, col) + std::conj(matrix(col, row)));
					hermitian(row, col) = value;
					hermitian(col, row) = std::conj(value);
				}
			}
			const auto decomposition = HermitianMatEigenSolverJacobi::Solve(hermitian, tolerance, maxIterations);
			SelfAdjointEigensystemResult<Complex> result;
			result.eigenvalues = decomposition.eigenvalues;
			result.eigenvectors = decomposition.eigenvectors;
			result.converged = decomposition.converged;
			result.iterations = decomposition.iterations;
			result.algorithmName = decomposition.algorithm_name;
			result.status = result.converged ? AlgorithmStatus::Success : AlgorithmStatus::MaxIterationsExceeded;
			if (!result.converged)
				result.errorMessage = "Hermitian Jacobi iteration did not converge within " +
					std::to_string(maxIterations) + " sweeps";
			Vector<Complex> eigenvalues(result.eigenvalues.size());
			for (int index = 0; index < eigenvalues.size(); ++index)
				eigenvalues[index] = Complex{result.eigenvalues[index], REAL(0.0)};
			result.maxResidual = Detail::MaximumEigenResidual(matrix, eigenvalues, result.eigenvectors);
			return result;
		}

		inline Vector<Real> SymmetricEigenvalues(
				const Matrix<Real>& matrix,
				Real tolerance = PrecisionValues<Real>::EigenSolverConvergenceTolerance,
				int maxIterations = 100) {
			return SymmetricEigensystem(matrix, tolerance, maxIterations).eigenvalues;
		}

		inline Vector<Real> HermitianEigenvalues(
				const Matrix<Complex>& matrix,
				Real tolerance = PrecisionValues<Real>::EigenSolverConvergenceTolerance,
				int maxIterations = 100) {
			return HermitianEigensystem(matrix, tolerance, maxIterations).eigenvalues;
		}

		template<MMLScalar Scalar>
		EigensystemResult<Scalar> Eigensystem(
				const Matrix<Scalar>& matrix,
				MatrixMagnitude<Scalar> tolerance = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance,
				int maxIterations = 1000) {
			using ComplexScalar = MatrixComplexScalar<Scalar>;
			if (matrix.rows() == 0 || matrix.rows() != matrix.cols())
				throw MatrixDimensionError("Eigensystem - matrix must be non-empty and square",
					matrix.rows(), matrix.cols(), -1, -1);
			if (!std::isfinite(tolerance) || tolerance < MatrixMagnitude<Scalar>{})
				throw DomainError("Eigensystem - tolerance must be finite and nonnegative");
			if (maxIterations < 0)
				throw DomainError("Eigensystem - maxIterations must be nonnegative");

			EigensystemResult<Scalar> result;
			if constexpr (MMLComplex<Scalar>) {
				if (IsHermitian(matrix, MatrixComparisonTolerance<MatrixMagnitude<Scalar>>{tolerance, tolerance})) {
					const auto selfAdjoint = HermitianEigensystem(matrix, tolerance, maxIterations);
					result.eigenvalues.Resize(selfAdjoint.eigenvalues.size());
					for (int index = 0; index < result.eigenvalues.size(); ++index)
						result.eigenvalues[index] = ComplexScalar{selfAdjoint.eigenvalues[index], REAL(0.0)};
					result.eigenvectors = selfAdjoint.eigenvectors;
					result.converged = selfAdjoint.converged;
					result.iterations = selfAdjoint.iterations;
					result.maxResidual = selfAdjoint.maxResidual;
					result.status = selfAdjoint.status;
					result.algorithmName = selfAdjoint.algorithmName;
					result.errorMessage = selfAdjoint.errorMessage;
					return result;
				}

				const auto decomposition = ComplexEigenSolver::Solve(matrix, tolerance, maxIterations);
				result.eigenvalues = decomposition.eigenvalues;
				result.eigenvectors = decomposition.eigenvectors;
				result.converged = decomposition.converged;
				result.iterations = decomposition.iterations;
				result.maxResidual = decomposition.maxResidual;
				result.status = decomposition.status;
				result.algorithmName = decomposition.algorithmName;
				result.errorMessage = decomposition.errorMessage;
				return result;
			}
			else {
				if (IsSymmetric(matrix, MatrixComparisonTolerance<MatrixMagnitude<Scalar>>{tolerance, tolerance})) {
					const auto selfAdjoint = SymmetricEigensystem(matrix, tolerance, maxIterations);
					result.eigenvalues.Resize(selfAdjoint.eigenvalues.size());
					for (int index = 0; index < result.eigenvalues.size(); ++index)
						result.eigenvalues[index] = ComplexScalar{selfAdjoint.eigenvalues[index], REAL(0.0)};
					result.eigenvectors.Resize(matrix.rows(), matrix.cols());
					for (int row = 0; row < matrix.rows(); ++row)
						for (int col = 0; col < matrix.cols(); ++col)
							result.eigenvectors(row, col) = ComplexScalar{selfAdjoint.eigenvectors(row, col), REAL(0.0)};
					result.converged = selfAdjoint.converged;
					result.iterations = selfAdjoint.iterations;
					result.maxResidual = selfAdjoint.maxResidual;
					result.status = selfAdjoint.status;
					result.algorithmName = selfAdjoint.algorithmName;
					result.errorMessage = selfAdjoint.errorMessage;
					return result;
				}

				const auto legacy = EigenSolver::Solve(matrix, tolerance, maxIterations);
				result.eigenvalues.Resize(matrix.rows());
				result.eigenvectors.Resize(matrix.rows(), matrix.cols());
				for (int index = 0; index < matrix.rows(); ++index)
					result.eigenvalues[index] = ComplexScalar{legacy.eigenvalues[index].real, legacy.eigenvalues[index].imag};
				for (int index = 0; index < matrix.rows(); ++index) {
					if (legacy.isComplexPair[index] && legacy.eigenvalues[index].imag > tolerance && index + 1 < matrix.rows()) {
						for (int row = 0; row < matrix.rows(); ++row) {
							const ComplexScalar value{legacy.eigenvectors(row, index), legacy.eigenvectors(row, index + 1)};
							result.eigenvectors(row, index) = value;
							result.eigenvectors(row, index + 1) = std::conj(value);
						}
						++index;
					}
					else if (!legacy.isComplexPair[index]) {
						for (int row = 0; row < matrix.rows(); ++row)
							result.eigenvectors(row, index) = ComplexScalar{legacy.eigenvectors(row, index), REAL(0.0)};
					}
				}
				result.converged = legacy.converged;
				result.iterations = legacy.iterations;
				result.status = result.converged ? AlgorithmStatus::Success : AlgorithmStatus::MaxIterationsExceeded;
				result.algorithmName = "GeneralRealQR";
				if (!result.converged)
					result.errorMessage = "General real QR iteration did not converge within " +
						std::to_string(maxIterations) + " iterations";
				result.maxResidual = Detail::MaximumEigenResidual(matrix, result.eigenvalues, result.eigenvectors);
				return result;
			}
		}

		template<MMLScalar Scalar>
		Vector<MatrixComplexScalar<Scalar>> Eigenvalues(
				const Matrix<Scalar>& matrix,
				MatrixMagnitude<Scalar> tolerance = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance,
				int maxIterations = 1000) {
			return Eigensystem(matrix, tolerance, maxIterations).eigenvalues;
		}

		template<MMLScalar Scalar>
		MatrixMagnitude<Scalar> SpectralRadius(
				const Matrix<Scalar>& matrix,
				MatrixMagnitude<Scalar> tolerance = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance,
				int maxIterations = 1000) {
			MatrixMagnitude<Scalar> maximum{};
			for (const auto& eigenvalue : Eigensystem(matrix, tolerance, maxIterations).eigenvalues)
				maximum = std::max(maximum, static_cast<MatrixMagnitude<Scalar>>(std::abs(eigenvalue)));
			return maximum;
		}

		// =========================================================================
		// HESSENBERG REDUCTION - Delegating to the public Eigen API
		// =========================================================================

		/// @struct HessenbergResult
		/// @brief Result of Hessenberg reduction: H = Q^T * A * Q
		/// @note This is a type alias for MML::HessenbergResult
		using HessenbergResult = MML::HessenbergResult;

		/// Reduce matrix A to upper Hessenberg form using Householder reflections.
		///
		/// MATHEMATICAL DEFINITION:
		/// Find orthogonal Q such that H = Q^T * A * Q is upper Hessenberg,
		/// meaning H(i,j) = 0 for all i > j + 1.
		///
		/// The transformation preserves eigenvalues (similarity transformation).
		///
		/// @param A Input matrix (n x n)
		/// @return HessenbergResult containing H and Q where H = Q^T * A * Q
		///
		/// ALGORITHM (Householder):
		/// For k = 0, 1, ..., n-3:
		/// 1. Let x = A(k+1:n, k) be the subdiagonal column
		/// 2. Compute Householder vector v to zero x(1:end)
		/// 3. Apply P = I - 2*v*v^T from left: A = P*A
		/// 4. Apply P from right: A = A*P (similarity)
		/// 5. Accumulate Q = Q * P
		///
		/// Complexity: O(10n³/3) flops
		///
		/// REFERENCES:
		/// - Golub & Van Loan, "Matrix Computations", 4th ed., Section 7.4
		///
		/// @note Implementation: Delegates to MML::ReduceToHessenberg(), the canonical
		///       implementation used by all eigen solvers.
		inline HessenbergResult ReduceToHessenberg(const Matrix<Real>& A) {
			return MML::ReduceToHessenberg(A);
		}

		// =========================================================================
		// MATRIX DEFINITENESS CHECKS
		// =========================================================================
		namespace Detail {
			template<MMLReal Magnitude>
			Definiteness ClassifyEigenvalueSigns(const Vector<Magnitude>& eigenvalues, Magnitude tolerance) {
				int numPositive = 0;
				int numNegative = 0;
				int numZero = 0;

				for (int index = 0; index < eigenvalues.size(); ++index) {
					if (eigenvalues[index] > tolerance)
						++numPositive;
					else if (eigenvalues[index] < -tolerance)
						++numNegative;
					else
						++numZero;
				}

				if (numZero == eigenvalues.size())
					return Definiteness::ZeroSemidefinite;
				if (numNegative == 0 && numZero == 0)
					return Definiteness::PositiveDefinite;
				if (numNegative == 0)
					return Definiteness::PositiveSemidefinite;
				if (numPositive == 0 && numZero == 0)
					return Definiteness::NegativeDefinite;
				if (numPositive == 0)
					return Definiteness::NegativeSemidefinite;
				return Definiteness::Indefinite;
			}
		}

		/// Classify the definiteness of a symmetric matrix.
		///
		/// MATHEMATICAL DEFINITION:
		/// - Positive definite: x^T A x > 0 for all x ≠ 0 (all eigenvalues > 0)
		/// - Positive semi-definite: x^T A x >= 0 for all x (eigenvalues >= 0)
		/// - Negative definite: x^T A x < 0 for all x ≠ 0 (all eigenvalues < 0)
		/// - Negative semi-definite: x^T A x <= 0 for all x (eigenvalues <= 0)
		/// - Indefinite: Has both positive and negative eigenvalues
		///
		/// @param A Symmetric matrix (only upper triangle used)
		/// @param tol Tolerance for zero eigenvalue detection
		/// @return Definiteness classification
		///
		/// @note Matrix must be symmetric. For non-symmetric matrices,
		/// consider using (A + A^T)/2.
		inline Definiteness ClassifyDefiniteness(const MatrixSym<Real>& A, Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			if (A.rows() == 0)
				throw MatrixDimensionError("ClassifyDefiniteness - matrix must be non-empty", 0, 0, -1, -1);
			if (!std::isfinite(tol) || tol < REAL(0.0))
				throw DomainError("ClassifyDefiniteness tolerance must be finite and nonnegative");

			auto result = SymmMatEigenSolverJacobi::Solve(A, tol);
			if (!result.converged)
				throw MatrixNumericalError("ClassifyDefiniteness - symmetric eigensolver did not converge");

			return Detail::ClassifyEigenvalueSigns(result.eigenvalues, tol);
		}

		/// Classify definiteness of a symmetric or Hermitian matrix using general storage.
		template<MMLScalar Scalar>
		Definiteness ClassifyDefiniteness(
				const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			using Magnitude = MatrixMagnitude<Scalar>;
			int n = A.rows();
			if (A.cols() != n || n == 0)
				throw MatrixDimensionError("ClassifyDefiniteness - matrix must be non-empty and square", n, A.cols(), -1, -1);
			if (!std::isfinite(tol) || tol < Magnitude{})
				throw DomainError("ClassifyDefiniteness tolerance must be finite and nonnegative");

			if constexpr (MMLComplex<Scalar>) {
				if (!IsHermitian(A, MatrixComparisonTolerance<Magnitude>{tol, tol}))
					throw MatrixDimensionError("ClassifyDefiniteness - matrix must be Hermitian", n, A.cols(), -1, -1);
				Matrix<Complex> hermitian(n, n);
				for (int row = 0; row < n; ++row) {
					hermitian(row, row) = Complex{A(row, row).real(), REAL(0.0)};
					for (int col = row + 1; col < n; ++col) {
						const Complex value = REAL(0.5) * (A(row, col) + std::conj(A(col, row)));
						hermitian(row, col) = value;
						hermitian(col, row) = std::conj(value);
					}
				}
				const auto result = HermitianMatEigenSolverJacobi::Solve(hermitian, tol);
				if (!result.converged)
					throw MatrixNumericalError("ClassifyDefiniteness - Hermitian eigensolver did not converge");
				return Detail::ClassifyEigenvalueSigns(result.eigenvalues, tol);
			}
			else {
				if (!IsSymmetric(A, MatrixComparisonTolerance<Magnitude>{tol, tol}))
					throw MatrixDimensionError("ClassifyDefiniteness - matrix must be symmetric", n, A.cols(), -1, -1);
				MatrixSym<Real> symmetric(n);
				for (int row = 0; row < n; ++row)
					for (int col = row; col < n; ++col)
						symmetric(row, col) = REAL(0.5) * (A(row, col) + A(col, row));
				return ClassifyDefiniteness(symmetric, tol);
			}
		}

		/// Check if symmetric matrix is positive definite.
		///
		/// A matrix is positive definite if x^T A x > 0 for all x ≠ 0,
		/// which is equivalent to all eigenvalues being positive.
		///
		/// @param A Symmetric matrix
		/// @param tol Tolerance for eigenvalue comparison
		/// @return true if A is positive definite
		inline bool IsPositiveDefinite(const MatrixSym<Real>& A,
				Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::PositiveDefinite;
		}

		/// Check if a symmetric matrix in general storage is positive definite.
		template<MMLScalar Scalar>
		bool IsPositiveDefinite(const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::PositiveDefinite;
		}

		/// Check if symmetric matrix is positive semi-definite.
		///
		/// A matrix is positive semi-definite if x^T A x >= 0 for all x,
		/// which is equivalent to all eigenvalues being non-negative.
		///
		/// @param A Symmetric matrix
		/// @param tol Tolerance for eigenvalue comparison
		/// @return true if A is positive semi-definite (includes positive definite)
		inline bool IsPositiveSemiDefinite(const MatrixSym<Real>& A,
				Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			auto def = ClassifyDefiniteness(A, tol);
			return def == Definiteness::PositiveDefinite || def == Definiteness::PositiveSemidefinite ||
				   def == Definiteness::ZeroSemidefinite;
		}

		template<MMLScalar Scalar>
		bool IsPositiveSemiDefinite(const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			auto def = ClassifyDefiniteness(A, tol);
			return def == Definiteness::PositiveDefinite || def == Definiteness::PositiveSemidefinite ||
				   def == Definiteness::ZeroSemidefinite;
		}

		/// Check if symmetric matrix is negative definite.
		///
		/// A matrix is negative definite if x^T A x < 0 for all x ≠ 0,
		/// which is equivalent to all eigenvalues being negative.
		///
		/// @param A Symmetric matrix
		/// @param tol Tolerance for eigenvalue comparison
		/// @return true if A is negative definite
		inline bool IsNegativeDefinite(const MatrixSym<Real>& A,
				Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::NegativeDefinite;
		}

		template<MMLScalar Scalar>
		bool IsNegativeDefinite(const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::NegativeDefinite;
		}

		/// Check if symmetric matrix is negative semi-definite.
		///
		/// @param A Symmetric matrix
		/// @param tol Tolerance for eigenvalue comparison
		/// @return true if A is negative semi-definite (includes negative definite)
		inline bool IsNegativeSemiDefinite(const MatrixSym<Real>& A,
				Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			auto def = ClassifyDefiniteness(A, tol);
			return def == Definiteness::NegativeDefinite || def == Definiteness::NegativeSemidefinite ||
				   def == Definiteness::ZeroSemidefinite;
		}

		template<MMLScalar Scalar>
		bool IsNegativeSemiDefinite(const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			auto def = ClassifyDefiniteness(A, tol);
			return def == Definiteness::NegativeDefinite || def == Definiteness::NegativeSemidefinite ||
				   def == Definiteness::ZeroSemidefinite;
		}

		/// Check if matrix is indefinite (has both positive and negative eigenvalues).
		///
		/// @param A Symmetric matrix
		/// @param tol Tolerance for eigenvalue comparison
		/// @return true if A is indefinite
		inline bool IsIndefinite(const MatrixSym<Real>& A,
				Real tol = PrecisionValues<Real>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::Indefinite;
		}

		template<MMLScalar Scalar>
		bool IsIndefinite(const Matrix<Scalar>& A,
				MatrixMagnitude<Scalar> tol = PrecisionValues<MatrixMagnitude<Scalar>>::EigenSolverConvergenceTolerance) {
			return ClassifyDefiniteness(A, tol) == Definiteness::Indefinite;
		}

	} // namespace MatrixAlg

} // namespace MML

#endif // MML_MATRIX_ALG_H