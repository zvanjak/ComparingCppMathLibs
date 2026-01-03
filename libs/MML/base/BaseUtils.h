///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        BaseUtils.h                                                         ///
///  Description: Utility functions for vector/matrix operations                      ///
///               Sorting, statistics, data manipulation helpers                      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2025 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_BASEUTILS_H
#define MML_BASEUTILS_H

#include "MMLBase.h"

#include "base/Vector.h"
#include "base/VectorN.h"
#include "base/Matrix.h"
#include "base/MatrixNM.h"

namespace MML
{
	namespace Utils
	{
		/// @brief Computes the 3D Levi-Civita symbol (permutation symbol).
		/// @details Returns +1 for even permutations of (1,2,3), -1 for odd permutations,
		///          and 0 if any indices are equal or out of range.
		/// @param i First index (1-3)
		/// @param j Second index (1-3)
		/// @param k Third index (1-3)
		/// @return +1, -1, or 0 depending on permutation parity
		static int LeviCivita(int i, int j, int k)
		{
			if (i == j || j == k || i == k)
				return 0;

			if (i == 1 && j == 2 && k == 3)
				return 1;
			if (i == 2 && j == 3 && k == 1)
				return 1;
			if (i == 3 && j == 1 && k == 2)
				return 1;
			if (i == 3 && j == 2 && k == 1)
				return -1;
			if (i == 2 && j == 1 && k == 3)
				return -1;
			if (i == 1 && j == 3 && k == 2)
				return -1;

			return 0;
		}

		/// @brief Computes the 4D Levi-Civita symbol (permutation symbol).
		/// @details Returns +1 for even permutations of (1,2,3,4), -1 for odd permutations,
		///          and 0 if any indices are repeated or out of range.
		/// @param i First index (1-4)
		/// @param j Second index (1-4)
		/// @param k Third index (1-4)
		/// @param l Fourth index (1-4)
		/// @return +1, -1, or 0 depending on permutation parity
		static int LeviCivita(int i, int j, int k, int l)
		{
		// Validate input: must be permutation of {1, 2, 3, 4}
		bool present[5] = { false, false, false, false, false }; // index 0 unused
		int indices[4] = { i, j, k, l };
		
		for (int idx = 0; idx < 4; idx++)
		{
			if (indices[idx] < 1 || indices[idx] > 4)
				return 0; // Invalid index
			if (present[indices[idx]])
				return 0; // Duplicate index
			present[indices[idx]] = true;
		}
		
		// All indices 1,2,3,4 present - compute sign from permutation
		int a[4] = { i, j, k, l };
		int ret = 1;

		for (int i = 0; i < 4; i++)
			for (int j = i + 1; j < 4; j++)
				if (a[i] > a[j])
				{
					int tmp = a[i];
					a[i] = a[j];
					a[j] = tmp;
					ret *= -1;
				}
		return ret;
	}

		/// @brief Converts angle from degrees to radians.
		/// @param angleDeg Angle in degrees
		/// @return Angle in radians
		static Real DegToRad(Real angleDeg) { return angleDeg * Constants::PI / 180.0; }

		/// @brief Converts angle from radians to degrees.
		/// @param angleRad Angle in radians
		/// @return Angle in degrees
		static Real RadToDeg(Real angleRad) { return angleRad * 180.0 / Constants::PI; }

		/// @brief Converts decimal degrees to degrees, minutes, seconds.
		/// @param angle Angle in decimal degrees
		/// @param[out] deg Integer degrees
		/// @param[out] min Integer minutes
		/// @param[out] sec Seconds (fractional)
		static void AngleDegToExplicit(Real angle, Real& deg, Real& min, Real& sec)
		{
			deg = floor(angle);
			min = floor((angle - deg) * 60.0);
			sec = (angle - deg - min / 60.0) * 3600.0;
		}

		/// @brief Converts radians to degrees, minutes, seconds.
		/// @param angleRad Angle in radians
		/// @param[out] deg Integer degrees
		/// @param[out] min Integer minutes
		/// @param[out] sec Seconds (fractional)
		static void AngleRadToExplicit(Real angleRad, Real& deg, Real& min, Real& sec) { AngleDegToExplicit(angleRad * 180.0 / Constants::PI, deg, min, sec); }

		/// @brief Converts degrees, minutes, seconds to decimal degrees.
		/// @param deg Integer degrees
		/// @param min Integer minutes
		/// @param sec Seconds
		/// @return Angle in decimal degrees
		static Real ExplicitToAngleDeg(Real deg, Real min, Real sec) { return deg + min / 60.0 + sec / 3600.0; }

		/// @brief Converts degrees, minutes, seconds to radians.
		/// @param deg Integer degrees
		/// @param min Integer minutes
		/// @param sec Seconds
		/// @return Angle in radians
		static Real ExplicitToAngleRad(Real deg, Real min, Real sec) { return ExplicitToAngleDeg(deg, min, sec) * Constants::PI / 180.0; }

		/// @brief Normalizes angle to [0, 2π) range.
		/// @param rad Angle in radians
		/// @return Normalized angle in [0, 2π)
		static Real AngleTo2PiRange(Real rad)
		{
			while (rad < 0)
				rad += 2 * Constants::PI;
			while (rad >= 2 * Constants::PI)
				rad -= 2 * Constants::PI;
			return rad;
		}

		/// @brief Normalizes angle to [-π, π) range.
		/// @param rad Angle in radians
		/// @return Normalized angle in [-π, π)
		static Real AngleToPiPiRange(Real rad)
		{
			while (rad < -Constants::PI)
				rad += 2 * Constants::PI;
			while (rad >= Constants::PI)
				rad -= 2 * Constants::PI;
			return rad;
		}

		///////////////////          Coordinate Transformations                   ///////////////////
		/// @details Basic coordinate transformation functions following Math/ISO conventions.
		/// These are the underlying formulas used by CoordTransf classes in Core layer.
		///
		/// 2D: Cartesian (x, y) <-> Polar (r, phi)
		///     phi = azimuthal angle from positive x-axis
		///
		/// 3D Spherical (r, theta, phi) - Math/ISO convention:
		///     r     = radial distance from origin
		///     theta = polar angle (inclination) from positive z-axis, θ ∈ [0, π]
		///     phi   = azimuthal angle in xy-plane from positive x-axis
		///
		/// 3D Cylindrical (r, phi, z):
		///     r   = distance from z-axis
		///     phi = azimuthal angle in xy-plane from positive x-axis
		///     z   = height along z-axis

		/// @brief Converts 2D Cartesian coordinates to polar coordinates.
		/// @param x X-coordinate
		/// @param y Y-coordinate
		/// @param[out] r Radial distance from origin
		/// @param[out] phi Azimuthal angle from positive x-axis (radians)
		static void CartesianToPolar(Real x, Real y, Real& r, Real& phi)
		{
			r   = std::sqrt(x * x + y * y);
			phi = std::atan2(y, x);
		}

		/// @brief Converts 2D polar coordinates to Cartesian coordinates.
		/// @param r Radial distance from origin
		/// @param phi Azimuthal angle from positive x-axis (radians)
		/// @param[out] x X-coordinate
		/// @param[out] y Y-coordinate
		static void PolarToCartesian(Real r, Real phi, Real& x, Real& y)
		{
			x = r * std::cos(phi);
			y = r * std::sin(phi);
		}

		/// @brief Converts 3D Cartesian coordinates to spherical coordinates (Math/ISO convention).
		/// @param x X-coordinate
		/// @param y Y-coordinate
		/// @param z Z-coordinate
		/// @param[out] r Radial distance from origin
		/// @param[out] theta Polar angle from positive z-axis (radians, [0, π])
		/// @param[out] phi Azimuthal angle in xy-plane from positive x-axis (radians)
		static void CartesianToSpherical(Real x, Real y, Real z, Real& r, Real& theta, Real& phi)
		{
			r = std::sqrt(x * x + y * y + z * z);
			if (r == 0.0) {
				theta = 0.0;
				phi   = 0.0;
			} else {
				theta = std::acos(z / r);
				phi   = std::atan2(y, x);
			}
		}

		/// @brief Converts 3D spherical coordinates to Cartesian coordinates (Math/ISO convention).
		/// @param r Radial distance from origin
		/// @param theta Polar angle from positive z-axis (radians, [0, π])
		/// @param phi Azimuthal angle in xy-plane from positive x-axis (radians)
		/// @param[out] x X-coordinate
		/// @param[out] y Y-coordinate
		/// @param[out] z Z-coordinate
		static void SphericalToCartesian(Real r, Real theta, Real phi, Real& x, Real& y, Real& z)
		{
			x = r * std::sin(theta) * std::cos(phi);
			y = r * std::sin(theta) * std::sin(phi);
			z = r * std::cos(theta);
		}

		/// @brief Converts 3D Cartesian coordinates to cylindrical coordinates.
		/// @param x X-coordinate
		/// @param y Y-coordinate
		/// @param z_in Z-coordinate (input)
		/// @param[out] r Radial distance from z-axis
		/// @param[out] phi Azimuthal angle in xy-plane from positive x-axis (radians)
		/// @param[out] z_out Z-coordinate (output, same as z_in)
		static void CartesianToCylindrical(Real x, Real y, Real z_in, Real& r, Real& phi, Real& z_out)
		{
			r     = std::sqrt(x * x + y * y);
			phi   = std::atan2(y, x);
			z_out = z_in;
		}

		/// @brief Converts 3D cylindrical coordinates to Cartesian coordinates.
		/// @param r Radial distance from z-axis
		/// @param phi Azimuthal angle in xy-plane from positive x-axis (radians)
		/// @param z_in Z-coordinate (input)
		/// @param[out] x X-coordinate
		/// @param[out] y Y-coordinate
		/// @param[out] z_out Z-coordinate (output, same as z_in)
		static void CylindricalToCartesian(Real r, Real phi, Real z_in, Real& x, Real& y, Real& z_out)
		{
			x     = r * std::cos(phi);
			y     = r * std::sin(phi);
			z_out = z_in;
		}

		///////////////////                     Complex helpers                   ///////////////////

		/// @brief Tests if two complex numbers are equal within tolerance (per component).
		/// @param a First complex number
		/// @param b Second complex number
		/// @param eps Tolerance for real and imaginary parts separately
		/// @return True if both real and imaginary differences are within tolerance
		static bool AreEqual(const Complex& a, const Complex& b, double eps = Defaults::ComplexAreEqualTolerance)
		{
			if (std::abs(a.real() - b.real()) > eps || std::abs(a.imag() - b.imag()) > eps)
				return false;
			return true;
		}

		/// @brief Tests if two complex numbers are equal within tolerance (absolute value).
		/// @param a First complex number
		/// @param b Second complex number
		/// @param eps Tolerance for |a - b|
		/// @return True if |a - b| <= eps
		static bool AreEqualAbs(const Complex& a, const Complex& b, double eps = Defaults::ComplexAreEqualAbsTolerance)
		{
			if (Abs(a - b) > eps)
				return false;
			return true;
		}

		///////////////////                     Vector helpers                    ///////////////////

		/// @brief Tests if two real vectors are equal within tolerance.
		/// @param a First vector
		/// @param b Second vector
		/// @param eps Tolerance for element-wise comparison
		/// @return True if vectors are equal within tolerance
		static bool AreEqual(const Vector<Real> &a, const Vector<Real> &b, 
												 Real eps = Defaults::VectorIsEqualTolerance)
		{
			return a.IsEqualTo(b, eps);
		}

		/// @brief Tests if two complex vectors are equal within tolerance (per component).
		/// @param a First complex vector
		/// @param b Second complex vector
		/// @param eps Tolerance for each complex element
		/// @return True if all elements are equal within tolerance
		static bool AreEqual(const Vector<Complex>& a, const Vector<Complex>& b, 
												 Real eps = Defaults::ComplexAreEqualTolerance)
		{
			if (a.size() != b.size())
				return false;

			for (int i = 0; i < a.size(); i++)
				if( !AreEqual(a[i], b[i], eps) )
					return false;

			return true;
		}

		/// @brief Tests if two complex vectors are equal within tolerance (absolute value).
		/// @param a First complex vector
		/// @param b Second complex vector
		/// @param eps Tolerance for |a[i] - b[i]|
		/// @return True if all elements differ by at most eps in absolute value
		static bool AreEqualAbs(const Vector<Complex>& a, const Vector<Complex>& b, 
														Real eps = Defaults::ComplexAreEqualAbsTolerance)
		{
			if (a.size() != b.size())
				return false;

			for (int i = 0; i < a.size(); i++)
				if ( !AreEqualAbs(a[i], b[i], eps) )
					return false;

			return true;
		}

		/// @brief Computes scalar (dot) product of two real vectors.
		/// @param a First vector
		/// @param b Second vector
		/// @return Sum of element-wise products
		/// @throws VectorDimensionError if vectors have different sizes
		static Real		 ScalarProduct(const Vector<Real>& a, const Vector<Real>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("ScalarProduct - must be same dim", a.size(), b.size());

			Real ret = 0;
			for (int i = 0; i < a.size(); i++)
				ret += a[i] * b[i];

			return ret;
		}

		/// @brief Computes scalar (dot) product of two complex vectors.
		/// @details Computes sum of a[i] * conj(b[i]) for proper inner product.
		/// @param a First complex vector
		/// @param b Second complex vector (conjugated in product)
		/// @return Complex inner product
		/// @throws VectorDimensionError if vectors have different sizes
		static Complex ScalarProduct(const Vector<Complex>& a, const Vector<Complex>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("ScalarProduct - must be same dim", a.size(), b.size());

			Complex ret = 0;
			for (int i = 0; i < a.size(); i++)
				ret += a[i] * std::conj(b[i]);

			return ret;
		}

		/// @brief Computes angle between two real vectors.
		/// @param a First vector
		/// @param b Second vector
		/// @return Angle in radians [0, π]
		/// @throws VectorDimensionError if vectors have different sizes
		static Real		 VectorsAngle(const Vector<Real>& a, const Vector<Real>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("Vector::AngleToVector - vectors must be equal size", a.size(), b.size());

			Real cosAngle = ScalarProduct(a, b) / (a.NormL2() * b.NormL2());
			return std::acos(cosAngle);
		}

		/// @brief Computes projection of vector onto direction of another vector.
		/// @param orig Vector to project
		/// @param b Direction vector to project onto
		/// @return Component of orig parallel to b
		static Vector<Real> VectorProjectionParallelTo(const Vector<Real>& orig, const Vector<Real>& b)
		{
			return ScalarProduct(orig, b) / b.NormL2() * b;
		}

		/// @brief Computes rejection of vector from direction of another vector.
		/// @param orig Vector to project
		/// @param b Direction vector to reject from
		/// @return Component of orig perpendicular to b
		static Vector<Real> VectorProjectionPerpendicularTo(const Vector<Real>& orig, const Vector<Real>& b)
		{
			return orig - VectorProjectionParallelTo(orig, b);
		}

		/// @brief Computes scalar (dot) product of two fixed-size real vectors.
		/// @tparam N Vector dimension
		/// @param a First vector
		/// @param b Second vector
		/// @return Sum of element-wise products
		template<int N>
		static Real		 ScalarProduct(const VectorN<Real, N> &a, const VectorN<Real, N> &b)
		{
			Real ret = 0;
			for (int i = 0; i < N; i++)
				ret += a[i] * b[i];
			return ret;
		}

		/// @brief Computes scalar (dot) product of two fixed-size complex vectors.
		/// @details Computes sum of a[i] * conj(b[i]) for proper inner product.
		/// @tparam N Vector dimension
		/// @param a First complex vector
		/// @param b Second complex vector (conjugated in product)
		/// @return Complex inner product
		template<int N> 
		static Complex ScalarProduct(const VectorN<Complex, N>& a, const VectorN<Complex, N>& b)
		{
			Complex ret = 0;
			for (int i = 0; i < N; i++)
				ret += a[i] * std::conj(b[i]);
			return ret;
		}

		/// @brief Computes angle between two fixed-size real vectors.
		/// @tparam N Vector dimension
		/// @param a First vector
		/// @param b Second vector
		/// @return Angle in radians [0, π]
		template<int N> 
		static Real		 VectorsAngle(const VectorN<Real, N> &a, const VectorN<Real, N> &b)
		{
			Real cosAngle = ScalarProduct(a, b) / (a.NormL2() * b.NormL2());
			return std::acos(cosAngle);
		}

		/// @brief Computes outer product of two vectors.
		/// @details Result is matrix C where C[i][j] = a[i] * b[j].
		/// @tparam Type Element type
		/// @param a First vector (determines rows)
		/// @param b Second vector (determines columns)
		/// @return Matrix of size a.size() x b.size()
		template<class Type> static Matrix<Type> OuterProduct(const Vector<Type>& a, const Vector<Type>& b)
		{
			Matrix<Type> ret(a.size(), b.size());

			for (int i = 0; i < a.size(); i++)
				for (int j = 0; j < b.size(); j++)
					ret[i][j] = a[i] * b[j];

			return ret;
		}

		///////////////////       Vector<Complex> - Vector<Real> operations       ///////////////////

		/// @brief Adds complex and real vectors element-wise.
		/// @param a Complex vector
		/// @param b Real vector
		/// @return Complex vector with a[i] + b[i]
		/// @throws VectorDimensionError if vectors have different sizes
		static Vector<Complex> AddVec(const Vector<Complex>& a, const Vector<Real>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("AddVec(Complex, Real) - must be same dim", a.size(), b.size());

			Vector<Complex> ret(b.size());;
			for (int i = 0; i < b.size(); i++)
				ret[i] = a[i] + b[i];
			return ret;
		}

		/// @brief Adds real and complex vectors element-wise.
		/// @param a Real vector
		/// @param b Complex vector
		/// @return Complex vector with a[i] + b[i]
		/// @throws VectorDimensionError if vectors have different sizes
		static Vector<Complex> AddVec(const Vector<Real>& a, const Vector<Complex>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("AddVec(Real, Complex) - must be same dim", a.size(), b.size());

			Vector<Complex> ret(b.size());;
			for (int i = 0; i < b.size(); i++)
				ret[i] = a[i] + b[i];
			return ret;
		}

		/// @brief Subtracts real vector from complex vector element-wise.
		/// @param a Complex vector
		/// @param b Real vector
		/// @return Complex vector with a[i] - b[i]
		/// @throws VectorDimensionError if vectors have different sizes
		static Vector<Complex> SubVec(const Vector<Complex>& a, const Vector<Real>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("SubVec(Complex, Real) - must be same dim", a.size(), b.size());

			Vector<Complex> ret(b.size());;
			for (int i = 0; i < b.size(); i++)
				ret[i] = a[i] - b[i];
			return ret;
		}

		/// @brief Subtracts complex vector from real vector element-wise.
		/// @param a Real vector
		/// @param b Complex vector
		/// @return Complex vector with a[i] - b[i]
		/// @throws VectorDimensionError if vectors have different sizes
		static Vector<Complex> SubVec(const Vector<Real>& a, const Vector<Complex>& b)
		{
			if (a.size() != b.size())
				throw VectorDimensionError("SubVec(Real, Complex) - must be same dim", a.size(), b.size());

			Vector<Complex> ret(b.size());;
			for (int i = 0; i < b.size(); i++)
				ret[i] = a[i] - b[i];
			return ret;
		}

		/// @brief Multiplies complex scalar by real vector.
		/// @param a Complex scalar
		/// @param b Real vector
		/// @return Complex vector with a * b[i]
		static Vector<Complex> MulVec(const Complex& a, const Vector<Real>& b)
		{
			Vector<Complex> ret(b.size());;
			for (int i = 0; i < b.size(); i++)
				ret[i] = a * b[i];
			return ret;
		}

		/// @brief Multiplies real vector by complex scalar.
		/// @param a Real vector
		/// @param b Complex scalar
		/// @return Complex vector with b * a[i]
		static Vector<Complex> MulVec(const Vector<Real>& a, const Complex& b)
		{
			Vector<Complex> ret(a.size());;
			for (int i = 0; i < a.size(); i++)
				ret[i] = b * a[i];
			return ret;
		}

		///////////////////             Creating Matrix from Vector              ///////////////////

		/// @brief Creates 1×n row matrix from vector.
		/// @tparam Type Element type
		/// @param b Source vector
		/// @return Matrix with single row containing vector elements
		template<class Type> static Matrix<Type> RowMatrixFromVector(const Vector<Type>& b)
		{
			Matrix<Type> ret(1, (int)b.size());
			for (int i = 0; i < b.size(); i++)
				ret[0][i] = b[i];

			return ret;
		}
		/// @brief Creates n×1 column matrix from vector.
		/// @tparam Type Element type
		/// @param b Source vector
		/// @return Matrix with single column containing vector elements
		template<class Type> static Matrix<Type> ColumnMatrixFromVector(const Vector<Type>& b)
		{
			Matrix<Type> ret((int)b.size(), 1);
			for (int i = 0; i < b.size(); i++)
				ret[i][0] = b[i];

			return ret;
		}

		/// @brief Creates n×n diagonal matrix from vector.
		/// @tparam Type Element type
		/// @param b Source vector (becomes diagonal elements)
		/// @return Square diagonal matrix with b[i] on diagonal
		template<class Type> static Matrix<Type> DiagonalMatrixFromVector(const Vector<Type>& b)
		{
			Matrix<Type> ret((int)b.size(), (int)b.size());
			for (int i = 0; i < b.size(); i++)
				ret[i][i] = b[i];

			return ret;
		}

		/// @brief Creates matrix with vectors as rows.
		/// @tparam Type Element type
		/// @param b List of vectors (each becomes a row)
		/// @return Matrix with b.size() rows
		template<class Type> static Matrix<Type> MatrixFromVectorsInRows(const std::vector<Vector<Type>>& b)
		{
			Matrix<Type> ret((int)b.size(), (int)b[0].size());
			for (int i = 0; i < b.size(); i++)
				for (int j = 0; j < b[i].size(); j++)
					ret[i][j] = b[i][j];
			return ret;
		}

		/// @brief Creates matrix with vectors as columns.
		/// @tparam Type Element type
		/// @param b List of vectors (each becomes a column)
		/// @return Matrix with b.size() columns
		template<class Type> static Matrix<Type> MatrixFromVectorsInColumns(const std::vector<Vector<Type>>& b)
		{
			Matrix<Type> ret((int)b[0].size(), (int)b.size());
			for (int i = 0; i < b.size(); i++)
				for (int j = 0; j < b[i].size(); j++)
					ret[j][i] = b[i][j];
			return ret;
		}

		/// @brief Creates 1×N row matrix from fixed-size vector.
		/// @tparam Type Element type
		/// @tparam N Vector dimension
		/// @param b Source vector
		/// @return MatrixNM<1,N> row matrix
		template<class Type, int N> MatrixNM<Type, 1, N> RowMatrixFromVector(const VectorN<Type, N>& b)
		{
			MatrixNM<Type, 1, N>  ret;
			for (int j = 0; j < N; j++)
				ret._vals[0][j] = b[j];

			return ret;
		}

		/// @brief Creates N×1 column matrix from fixed-size vector.
		/// @tparam Type Element type
		/// @tparam N Vector dimension
		/// @param b Source vector
		/// @return MatrixNM<N,1> column matrix
		template<class Type, int N> MatrixNM<Type, N, 1> ColumnMatrixFromVector(const VectorN<Type, N>& b)
		{
			MatrixNM<Type, N, 1>  ret;
			for (int i = 0; i < N; i++)
				ret._vals[i][0] = b[i];
			return ret;
		}

		/// @brief Creates N×N diagonal matrix from fixed-size vector.
		/// @tparam Type Element type
		/// @tparam N Vector dimension
		/// @param b Source vector (becomes diagonal elements)
		/// @return MatrixNM<N,N> diagonal matrix
		template<class Type, int N> MatrixNM<Type, N, N> DiagonalMatrixFromVector(const VectorN<Type, N>& b)
		{
			MatrixNM<Type, N, N> ret;
			for (int i = 0; i < N; i++)
				ret[i][i] = b[i];
			return ret;
		}

		///////////////////                   Matrix helpers                     ///////////////////

		/// @brief Computes matrix commutator [A, B] = AB - BA.
		/// @tparam Type Element type
		/// @param a First matrix
		/// @param b Second matrix
		/// @return Commutator matrix AB - BA
		template<class Type> static Matrix<Type> Commutator(const Matrix<Type>& a, const Matrix<Type>& b)
		{
			return a * b - b * a;
		}

		/// @brief Computes matrix anti-commutator {A, B} = AB + BA.
		/// @tparam Type Element type
		/// @param a First matrix
		/// @param b Second matrix
		/// @return Anti-commutator matrix AB + BA
		template<class Type> static Matrix<Type> AntiCommutator(const Matrix<Type>& a, const Matrix<Type>& b)
		{
			return a * b + b * a;
		}

		/// @brief Decomposes matrix into symmetric and antisymmetric parts.
		/// @details For any matrix A: A = (A + Aᵀ)/2 + (A - Aᵀ)/2 = Sym + Antisym
		/// @tparam Type Element type
		/// @param orig Original square matrix
		/// @param[out] outSym Symmetric part (A + Aᵀ)/2
		/// @param[out] outAntiSym Antisymmetric part (A - Aᵀ)/2
		/// @throws MatrixDimensionError if matrix is not square
		template<class Type> 
		static void MatrixDecomposeToSymAntisym(const Matrix<Type>& orig, 
																						Matrix<Type>& outSym, 
																						Matrix<Type>& outAntiSym)
		{
			if (orig.RowNum() != orig.ColNum())
				throw MatrixDimensionError("MatrixDecompose - matrix must be square", orig.RowNum(), orig.ColNum(), -1, -1);

			auto transp = orig.GetTranspose();
			outSym = (orig + transp) * 0.5;
			outAntiSym = (orig - transp) * 0.5;
		}

		///////////////////                  Matrix functions                    ///////////////////
		/// @brief Computes matrix exponential exp(A) via power series.
		/// @details exp(A) = I + A + A²/2! + A³/3! + ... (truncated at n terms)
		/// @tparam Type Element type
		/// @param a Square matrix
		/// @param n Number of terms in series expansion (default 10)
		/// @return Matrix exponential exp(A)
		template<class Type> static Matrix<Type> Exp(const Matrix<Type>& a, int n = 10)
		{
			Matrix<Type> ret(a.RowNum(), a.ColNum());
			Matrix<Type> a_pow_n(a);

			double fact = 1.0;
			ret.MakeUnitMatrix();

			for (int i = 1; i <= n; i++)
			{
				ret += a_pow_n / fact;

				a_pow_n = a_pow_n * a;
				fact *= (double)i;
			}

			return ret;
		}

		/// @brief Computes matrix sine sin(A) via power series.
		/// @details sin(A) = A - A³/3! + A⁵/5! - ... (odd powers, alternating signs)
		/// @tparam Type Element type
		/// @param a Square matrix
		/// @param n Number of terms in series expansion (default 10)
		/// @return Matrix sine sin(A)
		template<class Type> static Matrix<Type> Sin(const Matrix<Type>& a, int n = 10)
		{
			Matrix<Type> ret(a.RowNum(), a.ColNum());		// initialized to zero matrix!
			Matrix<Type> a_pow_n(a);
			
			double fact = 1.0;
			
			for (int i = 1; i <= n; i += 2)
			{
				ret += a_pow_n / fact;
				
				a_pow_n = (-1.0) * a_pow_n * a * a;
				fact *= (double)(i + 1) * (i + 2);
			}
			return ret;
		}

		/// @brief Computes matrix cosine cos(A) via power series.
		/// @details cos(A) = I - A²/2! + A⁴/4! - ... (even powers, alternating signs)
		/// @tparam Type Element type
		/// @param a Square matrix
		/// @param n Number of terms in series expansion (default 10)
		/// @return Matrix cosine cos(A)
		template<class Type> static Matrix<Type> Cos(const Matrix<Type>& a, int n = 10)
		{
			Matrix<Type> ret(a.RowNum(), a.ColNum());
			Matrix<Type> a_pow_n;

			double fact = 1.0;
			ret.MakeUnitMatrix();
			a_pow_n.MakeUnitMatrix();

			for (int i = 1; i <= n; i+=2)
			{
				a_pow_n = (-1.0) * a_pow_n * a * a;
				fact *= (double)(i) * (i + 1);

				ret += a_pow_n / fact;
			}
			return ret;
		}

		/**
		 * @brief Matrix hyperbolic sine: sinh(A) = (exp(A) - exp(-A)) / 2
		 * 
		 * Power series: sinh(A) = A + A³/3! + A⁵/5! + ...
		 * 
		 * @param a Square matrix
		 * @param n Number of terms in series expansion
		 * @return Matrix sinh(A)
		 */
		template<class Type> static Matrix<Type> Sinh(const Matrix<Type>& a, int n = 10)
		{
			Matrix<Type> ret(a.RowNum(), a.ColNum());		// initialized to zero matrix
			Matrix<Type> a_pow_n(a);
			
			double fact = 1.0;
			
			// sinh(x) = x + x³/3! + x⁵/5! + ... (odd powers, all positive)
			for (int i = 1; i <= n; i += 2)
			{
				ret += a_pow_n / fact;
				
				a_pow_n = a_pow_n * a * a;  // Next odd power
				fact *= (double)(i + 1) * (i + 2);
			}
			return ret;
		}

		/**
		 * @brief Matrix hyperbolic cosine: cosh(A) = (exp(A) + exp(-A)) / 2
		 * 
		 * Power series: cosh(A) = I + A²/2! + A⁴/4! + ...
		 * 
		 * @param a Square matrix
		 * @param n Number of terms in series expansion
		 * @return Matrix cosh(A)
		 */
		template<class Type> static Matrix<Type> Cosh(const Matrix<Type>& a, int n = 10)
		{
			Matrix<Type> ret(a.RowNum(), a.ColNum());
			Matrix<Type> a_pow_n(a.RowNum(), a.ColNum());

			double fact = 1.0;
			ret.MakeUnitMatrix();
			a_pow_n.MakeUnitMatrix();

			// cosh(x) = 1 + x²/2! + x⁴/4! + ... (even powers, all positive)
			for (int i = 2; i <= n; i += 2)
			{
				a_pow_n = a_pow_n * a * a;  // Next even power
				fact *= (double)(i - 1) * i;

				ret += a_pow_n / fact;
			}
			return ret;
		}

		///////////////////                Real matrix helpers                   ///////////////////

		/// @brief Tests if a real matrix is orthogonal (Q·Qᵀ = I).
		/// @param mat Square real matrix
		/// @param eps Tolerance for unit matrix comparison
		/// @return True if matrix is orthogonal within tolerance
		/// @throws MatrixDimensionError if matrix is not square
		static bool IsOrthogonal(const Matrix<Real>& mat, double eps = Defaults::IsMatrixOrthogonalTolerance)
		{
			if (mat.RowNum() != mat.ColNum())
				throw MatrixDimensionError("IsOrthogonal - matrix must be square", mat.RowNum(), mat.ColNum(), -1, -1);

			Matrix<Real> matProd = mat * mat.GetTranspose();

			return matProd.IsUnit(eps);
		}

		///////////////////               Complex matrix helpers                 ///////////////////

		/// @brief Extracts real part of complex matrix.
		/// @param a Complex matrix
		/// @return Real matrix with a[i][j].real()
		static Matrix<Real> GetRealPart(const Matrix<Complex>& a)
		{
			Matrix<Real> ret(a.RowNum(), a.ColNum());

			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = a[i][j].real();
				}

			return	ret;
		}

		/// @brief Extracts imaginary part of complex matrix.
		/// @param a Complex matrix
		/// @return Real matrix with a[i][j].imag()
		static Matrix<Real> GetImagPart(const Matrix<Complex>& a)
		{
			Matrix<Real> ret(a.RowNum(), a.ColNum());

			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = a[i][j].imag();
				}

			return	ret;
		}

		/// @brief Computes conjugate transpose (Hermitian adjoint) of complex matrix.
		/// @details Result[j][i] = conj(mat[i][j])
		/// @param mat Complex matrix
		/// @return Conjugate transpose matrix
		static Matrix<Complex> GetConjugateTranspose(const Matrix<Complex>& mat)
		{
			Matrix<Complex> ret(mat.ColNum(), mat.RowNum());

			for (int i = 0; i < mat.RowNum(); i++)
				for (int j = 0; j < mat.ColNum(); j++)
					ret[j][i] = std::conj(mat[i][j]);

			return ret;
		}

		/// @brief Creates complex matrix from real matrix (zero imaginary parts).
		/// @param mat Real matrix
		/// @return Complex matrix with mat[i][j] + 0i
		static Matrix<Complex> CmplxMatFromRealMat(const Matrix<Real>& mat)
		{
			Matrix<Complex> mat_cmplx(mat.RowNum(), mat.ColNum());

			for (int i = 0; i < mat.RowNum(); i++)
				for (int j = 0; j < mat.ColNum(); j++)
					mat_cmplx[i][j] = Complex(mat(i, j), 0.0);

			return mat_cmplx;
		}

		/// @brief Tests if complex matrix has all real entries (zero imaginary parts).
		/// @param mat Complex matrix
		/// @return True if all imaginary parts are exactly zero
		static bool IsComplexMatReal(const Matrix<Complex>& mat)
		{
			for (int i = 0; i < mat.RowNum(); i++)
				for (int j = 0; j < mat.ColNum(); j++)
					if (mat[i][j].imag() != 0.0)
						return false;

			return true;
		}

		/// @brief Tests if complex matrix is Hermitian (A = A†).
		/// @details A Hermitian matrix equals its conjugate transpose: A[i][j] = conj(A[j][i])
		/// @param mat Square complex matrix
		/// @return True if matrix is Hermitian
		/// @throws MatrixDimensionError if matrix is not square
		static bool IsHermitian(const Matrix<Complex>& mat)
		{
			if (mat.RowNum() != mat.ColNum())
				throw MatrixDimensionError("IsHermitian - matrix must be square", mat.RowNum(), mat.ColNum(), -1, -1);

			for (int i = 0; i < mat.RowNum(); i++)
				for (int j = i + 1; j < mat.ColNum(); j++)
					if (mat[i][j] != std::conj(mat[j][i]))
						return false;
			return true;
		}

		/// @brief Tests if complex matrix is unitary (U·U† = I).
		/// @details A unitary matrix has its conjugate transpose as its inverse.
		/// @param mat Square complex matrix
		/// @return True if matrix is unitary
		/// @throws MatrixDimensionError if matrix is not square
		static bool IsUnitary(const Matrix<Complex>& mat)
		{
			// IsUnitary - complex square matrix U is unitary if its conjugate transpose U* is also its inverse
			if (mat.RowNum() != mat.ColNum())
				throw MatrixDimensionError("IsUnitary - matrix must be square", mat.RowNum(), mat.ColNum(), -1, -1);

			Matrix<Complex> matProd = mat * GetConjugateTranspose(mat);

			return matProd.IsUnit();
		}

		///////////////////       Matrix<Complex> - Matrix<Real>  operations     ///////////////////

		/// @brief Adds complex and real matrices element-wise.
		/// @param a Complex matrix
		/// @param b Real matrix
		/// @return Complex matrix with a[i][j] + b[i][j]
		/// @throws MatrixDimensionError if matrices have different dimensions
		static Matrix<Complex> AddMat(const Matrix<Complex>& a, const Matrix<Real>& b)
		{
			if (a.RowNum() != b.RowNum() || a.ColNum() != b.ColNum())
				throw MatrixDimensionError("AddMat(Complex, Real) - must be same dim", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex> ret(a);
			for (int i = 0; i < b.RowNum(); i++)
				for (int j = 0; j < b.ColNum(); j++)
					ret[i][j] += b[i][j];
			return ret;
		}

		/// @brief Adds real and complex matrices element-wise.
		/// @param a Real matrix
		/// @param b Complex matrix
		/// @return Complex matrix with a[i][j] + b[i][j]
		/// @throws MatrixDimensionError if matrices have different dimensions
		static Matrix<Complex> AddMat(const Matrix<Real>& a, const Matrix<Complex>& b)
		{
			if (a.RowNum() != b.RowNum() || a.ColNum() != b.ColNum())
				throw MatrixDimensionError("AddMat(Real, Complex) - must be same dim", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex> ret(b);
			for (int i = 0; i < a.RowNum(); i++)
				for (int j = 0; j < a.ColNum(); j++)
					ret[i][j] += a[i][j];
			return ret;
		}

		/// @brief Subtracts real matrix from complex matrix element-wise.
		/// @param a Complex matrix
		/// @param b Real matrix
		/// @return Complex matrix with a[i][j] - b[i][j]
		/// @throws MatrixDimensionError if matrices have different dimensions
		static Matrix<Complex> SubMat(const Matrix<Complex>& a, const Matrix<Real>& b)
		{
			if (a.RowNum() != b.RowNum() || a.ColNum() != b.ColNum())
				throw MatrixDimensionError("AddMat(Complex, Real) - must be same dim", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex> ret(a);
			for (int i = 0; i < b.RowNum(); i++)
				for (int j = 0; j < b.ColNum(); j++)
					ret[i][j] -= b[i][j];
			return ret;
		}

		/// @brief Subtracts complex matrix from real matrix element-wise.
		/// @param a Real matrix
		/// @param b Complex matrix
		/// @return Complex matrix with a[i][j] - b[i][j]
		/// @throws MatrixDimensionError if matrices have different dimensions
		static Matrix<Complex> SubMat(const Matrix<Real>& a, const Matrix<Complex>& b)
		{
			if (a.RowNum() != b.RowNum() || a.ColNum() != b.ColNum())
				throw MatrixDimensionError("AddMat(Real, Complex) - must be same dim", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex> ret(b);
			for (int i = 0; i < a.RowNum(); i++)
				for (int j = 0; j < a.ColNum(); j++)
					ret[i][j] = a[i][j] - b[i][j];
			return ret;
		}

		/// @brief Multiplies complex scalar by real matrix.
		/// @param a Complex scalar
		/// @param b Real matrix
		/// @return Complex matrix with a * b[i][j]
		static Matrix<Complex> MulMat(const Complex& a, const Matrix<Real>& b)
		{
			Matrix<Complex>	ret(b.RowNum(), b.ColNum());

			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = a * b[i][j];
				}

			return	ret;
		}

		/// @brief Multiplies real matrix by complex scalar.
		/// @param a Real matrix
		/// @param b Complex scalar
		/// @return Complex matrix with b * a[i][j]
		static Matrix<Complex> MulMat(const Matrix<Real>& a, const Complex& b)
		{
			Matrix<Complex>	ret(a.RowNum(), a.ColNum());

			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = b * a[i][j];
				}

			return	ret;
		}
		
		/// @brief Multiplies complex matrix by real matrix.
		/// @param a Complex matrix (m×n)
		/// @param b Real matrix (n×p)
		/// @return Complex matrix (m×p)
		/// @throws MatrixDimensionError if inner dimensions don't match
		static Matrix<Complex> MulMat(const Matrix<Complex>& a, const Matrix<Real>& b)
		{
			if (a.ColNum() != b.RowNum())
				throw MatrixDimensionError("Matrix::operator*(Complex, Real)) - a.colNum must be equal to b.rowNum", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex>	ret(a.RowNum(), b.ColNum());
			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = 0.0;
					for (int k = 0; k < a.ColNum(); k++)
						ret[i][j] += a[i][k] * b[k][j];
				}

			return	ret;
		}

		/// @brief Multiplies real matrix by complex matrix.
		/// @param a Real matrix (m×n)
		/// @param b Complex matrix (n×p)
		/// @return Complex matrix (m×p)
		/// @throws MatrixDimensionError if inner dimensions don't match
		static Matrix<Complex> MulMat(const Matrix<Real>& a, const Matrix<Complex>& b)
		{
			if (a.ColNum() != b.RowNum())
				throw MatrixDimensionError("Matrix::operator*(Real, Complex)) - a.colNum must be equal to b.rowNum", a.RowNum(), a.ColNum(), b.RowNum(), b.ColNum());

			Matrix<Complex>	ret(a.RowNum(), b.ColNum());
			for (int i = 0; i < ret.RowNum(); i++)
				for (int j = 0; j < ret.ColNum(); j++) {
					ret[i][j] = 0.0;
					for (int k = 0; k < a.ColNum(); k++)
						ret[i][j] += a[i][k] * b[k][j];
				}

			return	ret;
		}

		/// @brief Multiplies real matrix by complex vector.
		/// @param a Real matrix (m×n)
		/// @param b Complex vector (size n)
		/// @return Complex vector (size m)
		/// @throws MatrixDimensionError if matrix columns don't match vector size
		static Vector<Complex> MulMatVec(const Matrix<Real>& a, const Vector<Complex>& b)
		{
			if (a.ColNum() != b.size())
				throw MatrixDimensionError("operator*(Mat a, Vec b) - a.colNum must be equal to vector size", a.RowNum(), a.ColNum(), (int)b.size(), -1);

			Vector<Complex>	ret(a.RowNum());
			for (int i = 0; i < a.RowNum(); i++)
			{
				ret[i] = 0;
				for (int j = 0; j < a.ColNum(); j++)
					ret[i] += a[i][j] * b[j];
			}
			return ret;
		}

		/// @brief Multiplies complex matrix by real vector.
		/// @param a Complex matrix (m×n)
		/// @param b Real vector (size n)
		/// @return Complex vector (size m)
		/// @throws MatrixDimensionError if matrix columns don't match vector size
		static Vector<Complex> MulMatVec(const Matrix<Complex>& a, const Vector<Real>& b)
		{
			if (a.ColNum() != b.size())
				throw MatrixDimensionError("operator*(Mat a, Vec b) - a.colNum must be equal to vector size", a.RowNum(), a.ColNum(), (int)b.size(), -1);

			Vector<Complex>	ret(a.RowNum());
			for (int i = 0; i < a.RowNum(); i++)
			{
				ret[i] = 0;
				for (int j = 0; j < a.ColNum(); j++)
					ret[i] += a[i][j] * b[j];
			}
			return ret;
		}

		/// @brief Multiplies complex row vector by real matrix.
		/// @param a Complex vector (size m)
		/// @param b Real matrix (m×n)
		/// @return Complex vector (size n)
		/// @throws MatrixDimensionError if vector size doesn't match matrix rows
		static Vector<Complex> MulVecMat(const Vector<Complex>& a, const Matrix<Real>& b)
		{
			if (a.size() != b.RowNum())
				throw MatrixDimensionError("operator*(Vec a, Mat b) - vector size must be equal to b.rowNum", (int)a.size(), -1, b.RowNum(), b.ColNum());

			Vector<Complex>	ret(b.ColNum());
			for (int i = 0; i < b.ColNum(); i++)
			{
				ret[i] = 0;
				for (int j = 0; j < b.RowNum(); j++)
					ret[i] += a[j] * b[j][i];
			}
			return ret;
		}

		/// @brief Multiplies real row vector by complex matrix.
		/// @param a Real vector (size m)
		/// @param b Complex matrix (m×n)
		/// @return Complex vector (size n)
		/// @throws MatrixDimensionError if vector size doesn't match matrix rows
		static Vector<Complex> MulVecMat(const Vector<Real>& a, const Matrix<Complex>& b)
		{
			if (a.size() != b.RowNum())
				throw MatrixDimensionError("operator*(Vec a, Mat b) - vector size must be equal to b.rowNum", (int)a.size(), -1, b.RowNum(), b.ColNum());

			Vector<Complex>	ret(b.ColNum());
			for (int i = 0; i < b.ColNum(); i++)
			{
				ret[i] = 0;
				for (int j = 0; j < b.RowNum(); j++)
					ret[i] += a[j] * b[j][i];
			}
			return ret;
		}
	}
}
#endif // !MML_BASEUTILS_H