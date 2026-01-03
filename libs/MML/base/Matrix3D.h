///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Matrix3D.h                                                          ///
///  Description: Three-dimensional matrix (tensor) class for volumetric data         ///
///               Contiguous memory layout for cache efficiency                       ///
///                                                                                   ///
///  Copyright:   (c) 2024-2025 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_MATRIX_3D_H
#define MML_MATRIX_3D_H

#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <functional>

#include "MMLBase.h"

namespace MML
{
	/// <summary>
	/// 3D matrix (tensor) with contiguous memory layout for volumetric data.
	/// Memory is allocated as single contiguous block for cache efficiency.
	/// Supports both [i][j][k] and (i,j,k) access patterns.
	/// </summary>
	template <class Type>
	class Matrix3D
	{
	private:
		int _dim1, _dim2, _dim3;  // Dimensions
		Type*** _v;               // Pointer structure for [i][j][k] access
		Type* _data;              // Contiguous data block

		void Allocate(int d1, int d2, int d3)
		{
			if (d1 <= 0 || d2 <= 0 || d3 <= 0)
				throw std::invalid_argument("Matrix3D dimensions must be positive");

			_dim1 = d1; _dim2 = d2; _dim3 = d3;
			
			// Allocate contiguous data block
			_data = new Type[d1 * d2 * d3];
			
			// Build pointer structure for [i][j][k] access
			_v = new Type**[d1];
			_v[0] = new Type*[d1 * d2];
			
			for (int i = 0; i < d1; ++i)
			{
				_v[i] = _v[0] + i * d2;
				for (int j = 0; j < d2; ++j)
					_v[i][j] = _data + (i * d2 + j) * d3;
			}
		}

		void Deallocate()
		{
			if (_v != nullptr)
			{
				delete[] _v[0];  // Row pointers
				delete[] _v;     // Slice pointers
				delete[] _data;  // Actual data
				_v = nullptr;
				_data = nullptr;
			}
		}

	public:
		// === Constructors ===
		
		Matrix3D() : _dim1(0), _dim2(0), _dim3(0), _v(nullptr), _data(nullptr) {}

		Matrix3D(int d1, int d2, int d3) : _v(nullptr), _data(nullptr)
		{
			Allocate(d1, d2, d3);
		}

		Matrix3D(int d1, int d2, int d3, const Type& initVal) : _v(nullptr), _data(nullptr)
		{
			Allocate(d1, d2, d3);
			Fill(initVal);
		}

		// Copy constructor
		Matrix3D(const Matrix3D& other) : _v(nullptr), _data(nullptr)
		{
			if (other._data != nullptr)
			{
				Allocate(other._dim1, other._dim2, other._dim3);
				std::copy(other._data, other._data + Size(), _data);
			}
		}

		// Move constructor
		Matrix3D(Matrix3D&& other) noexcept
			: _dim1(other._dim1), _dim2(other._dim2), _dim3(other._dim3),
			  _v(other._v), _data(other._data)
		{
			other._dim1 = other._dim2 = other._dim3 = 0;
			other._v = nullptr;
			other._data = nullptr;
		}

		~Matrix3D() { Deallocate(); }

		// === Assignment ===

		Matrix3D& operator=(const Matrix3D& other)
		{
			if (this != &other)
			{
				Deallocate();
				if (other._data != nullptr)
				{
					Allocate(other._dim1, other._dim2, other._dim3);
					std::copy(other._data, other._data + Size(), _data);
				}
			}
			return *this;
		}

		Matrix3D& operator=(Matrix3D&& other) noexcept
		{
			if (this != &other)
			{
				Deallocate();
				_dim1 = other._dim1; _dim2 = other._dim2; _dim3 = other._dim3;
				_v = other._v; _data = other._data;
				other._dim1 = other._dim2 = other._dim3 = 0;
				other._v = nullptr; other._data = nullptr;
			}
			return *this;
		}

		// === Accessors ===

		int Dim1() const { return _dim1; }
		int Dim2() const { return _dim2; }
		int Dim3() const { return _dim3; }
		int Size() const { return _dim1 * _dim2 * _dim3; }
		bool IsEmpty() const { return _data == nullptr; }

		// Raw data access (for algorithms needing contiguous memory)
		Type*       Data()       { return _data; }
		const Type* Data() const { return _data; }

		// === Element Access ===

		// Bracket notation: m[i][j][k]
		Type**       operator[](int i)       { return _v[i]; }
		const Type* const* operator[](int i) const { return _v[i]; }

		// Parenthesis notation: m(i, j, k)
		Type& operator()(int i, int j, int k)
		{
#ifdef MML_DEBUG
			if (i < 0 || i >= _dim1 || j < 0 || j >= _dim2 || k < 0 || k >= _dim3)
				throw std::out_of_range("Matrix3D index out of bounds");
#endif
			return _v[i][j][k];
		}

		const Type& operator()(int i, int j, int k) const
		{
#ifdef MML_DEBUG
			if (i < 0 || i >= _dim1 || j < 0 || j >= _dim2 || k < 0 || k >= _dim3)
				throw std::out_of_range("Matrix3D index out of bounds");
#endif
			return _v[i][j][k];
		}

		// Checked access (always bounds-checked)
		Type& At(int i, int j, int k)
		{
			if (i < 0 || i >= _dim1 || j < 0 || j >= _dim2 || k < 0 || k >= _dim3)
				throw std::out_of_range("Matrix3D::At index out of bounds");
			return _v[i][j][k];
		}

		const Type& At(int i, int j, int k) const
		{
			if (i < 0 || i >= _dim1 || j < 0 || j >= _dim2 || k < 0 || k >= _dim3)
				throw std::out_of_range("Matrix3D::At index out of bounds");
			return _v[i][j][k];
		}

		// === Utilities ===

		void Fill(const Type& value)
		{
			std::fill(_data, _data + Size(), value);
		}

		void Apply(std::function<Type(Type)> func)
		{
			for (int i = 0; i < Size(); ++i)
				_data[i] = func(_data[i]);
		}

		void Resize(int d1, int d2, int d3)
		{
			if (d1 == _dim1 && d2 == _dim2 && d3 == _dim3) return;
			Deallocate();
			_dim1 = _dim2 = _dim3 = 0;
			if (d1 > 0 && d2 > 0 && d3 > 0)
				Allocate(d1, d2, d3);
		}

		void Resize(int d1, int d2, int d3, const Type& initVal)
		{
			Resize(d1, d2, d3);
			if (!IsEmpty()) Fill(initVal);
		}

		// === Comparison ===

		bool operator==(const Matrix3D& other) const
		{
			if (_dim1 != other._dim1 || _dim2 != other._dim2 || _dim3 != other._dim3)
				return false;
			return std::equal(_data, _data + Size(), other._data);
		}

		bool operator!=(const Matrix3D& other) const { return !(*this == other); }

		// === Scalar Operations ===

		Matrix3D& operator*=(const Type& scalar)
		{
			for (int i = 0; i < Size(); ++i) _data[i] *= scalar;
			return *this;
		}

		Matrix3D& operator/=(const Type& scalar)
		{
			for (int i = 0; i < Size(); ++i) _data[i] /= scalar;
			return *this;
		}

		Matrix3D& operator+=(const Type& scalar)
		{
			for (int i = 0; i < Size(); ++i) _data[i] += scalar;
			return *this;
		}

		Matrix3D operator*(const Type& scalar) const { Matrix3D r(*this); r *= scalar; return r; }
		Matrix3D operator/(const Type& scalar) const { Matrix3D r(*this); r /= scalar; return r; }
		Matrix3D operator+(const Type& scalar) const { Matrix3D r(*this); r += scalar; return r; }

		// === Element-wise Operations ===

		Matrix3D& operator+=(const Matrix3D& other)
		{
			if (_dim1 != other._dim1 || _dim2 != other._dim2 || _dim3 != other._dim3)
				throw std::invalid_argument("Matrix3D dimensions must match for addition");
			for (int i = 0; i < Size(); ++i) _data[i] += other._data[i];
			return *this;
		}

		Matrix3D& operator-=(const Matrix3D& other)
		{
			if (_dim1 != other._dim1 || _dim2 != other._dim2 || _dim3 != other._dim3)
				throw std::invalid_argument("Matrix3D dimensions must match for subtraction");
			for (int i = 0; i < Size(); ++i) _data[i] -= other._data[i];
			return *this;
		}

		Matrix3D operator+(const Matrix3D& other) const { Matrix3D r(*this); r += other; return r; }
		Matrix3D operator-(const Matrix3D& other) const { Matrix3D r(*this); r -= other; return r; }

		// === String Output ===

		std::string ToString() const
		{
			std::ostringstream oss;
			oss << "Matrix3D[" << _dim1 << "×" << _dim2 << "×" << _dim3 << "]";
			return oss.str();
		}

		std::string ToStringFull(int precision = 4) const
		{
			std::ostringstream oss;
			oss << std::fixed << std::setprecision(precision);
			oss << "Matrix3D[" << _dim1 << "×" << _dim2 << "×" << _dim3 << "]:\n";
			for (int i = 0; i < _dim1; ++i)
			{
				oss << "Slice " << i << ":\n";
				for (int j = 0; j < _dim2; ++j)
				{
					oss << "  [";
					for (int k = 0; k < _dim3; ++k)
					{
						if (k > 0) oss << ", ";
						oss << _v[i][j][k];
					}
					oss << "]\n";
				}
			}
			return oss.str();
		}

		friend std::ostream& operator<<(std::ostream& os, const Matrix3D& m)
		{
			return os << m.ToString();
		}
	};

	// Common type aliases
	using Matrix3Dd = Matrix3D<double>;
	using Matrix3Df = Matrix3D<float>;
	using Matrix3Di = Matrix3D<int>;
	//using Tensor3D  = Matrix3D<Real>;
}

#endif
