///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Tensor.h                                                            ///
///  Description: Tensor classes for multi-linear algebra                             ///
///               Rank-2, Rank-3, Rank-4 tensors with index notation                  ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_TENSORS_H
#define MML_TENSORS_H

#include <cassert>

#include "MMLBase.h"

#include "interfaces/ITensor.h"

#include "base/VectorN.h"
#include "base/MatrixNM.h"

// Standard headers - include what we use
#include <iomanip>
#include <initializer_list>
#include <iostream>

namespace MML
{
	template <int N>
	class Tensor2 : public ITensor2<N>
	{
		MatrixNM<Real, N, N> _coeff;
	public:
		int _numContravar = 0;
		int _numCovar = 0;
		bool _isContravar[2];

		Tensor2(int nCovar, int nContraVar) : _numContravar(nContraVar), _numCovar(nCovar)
		{
			if ( _numContravar < 0 || _numCovar  < 0 || _numContravar + _numCovar != 2 )
				throw TensorCovarContravarNumError("Tensor2 ctor, wrong number of contravariant and covariant indices", nCovar, nContraVar);

			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;

			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;
		}
		Tensor2(int nCovar, int nContraVar, std::initializer_list<Real> values) : _numContravar(nContraVar), _numCovar(nCovar)
		{
			if ( _numContravar < 0 || _numCovar  < 0 || _numContravar + _numCovar != 2 )
				throw TensorCovarContravarNumError("Tensor2 ctor, wrong number of covariant and contravariant indices", nCovar, nContraVar);

			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;

			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;

			auto val = values.begin();
			for (size_t i = 0; i < N; ++i)
				for (size_t j = 0; j < N; ++j)
					if (val != values.end())
						_coeff[i][j] = *val++;
					else
						_coeff[i][j] = 0.0;
		}

		int  NumContravar() const override { return _numContravar; }
		int  NumCovar()     const override { return _numCovar; }

		MatrixNM<Real, N, N> GetMatrix() const {	return _coeff; }

		bool IsContravar(int i) const { return _isContravar[i]; }
		bool IsCovar(int i) const			{ return !_isContravar[i]; }

		Real  operator()(int i, int j) const override { 
			assert(i >= 0 && i < N && "Tensor2: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor2: index j out of bounds");
			return _coeff[i][j]; 
		}
		Real& operator()(int i, int j) override { 
			assert(i >= 0 && i < N && "Tensor2: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor2: index j out of bounds");
			return _coeff[i][j]; 
		}
		
		// Checked access with exceptions
		Real at(int i, int j) const {
			if (i < 0 || i >= N || j < 0 || j >= N)
				throw TensorIndexError("Tensor2::at - index out of bounds");
			return _coeff[i][j];
		}
		Real& at(int i, int j) {
			if (i < 0 || i >= N || j < 0 || j >= N)
				throw TensorIndexError("Tensor2::at - index out of bounds");
			return _coeff[i][j];
		}

		Tensor2 operator+(const Tensor2& other) const
		{
			if (_numContravar != other._numContravar || _numCovar != other._numCovar)
				throw TensorCovarContravarArithmeticError("Tensor2 operator+, wrong number of contravariant and covariant indices", _numContravar, _numCovar, other._numContravar, other._numCovar);

			Tensor2 result(_numContravar, _numCovar);

			result._coeff = _coeff + other._coeff;

			return result;
		}
		Tensor2 operator-(const Tensor2& other) const
		{
			if (_numContravar != other._numContravar || _numCovar != other._numCovar)
				throw TensorCovarContravarArithmeticError("Tensor2 operator-, wrong number of contravariant and covariant indices", _numContravar, _numCovar, other._numContravar, other._numCovar);

			Tensor2 result(_numContravar, _numCovar);

			result._coeff = _coeff - other._coeff;

			return result;
		}
		Tensor2 operator*(Real scalar) const
		{
			Tensor2 result(_numContravar, _numCovar);

			result._coeff = _coeff * scalar;

			return result;
		}
		Tensor2 operator/(Real scalar) const
		{
			Tensor2 result(_numContravar, _numCovar);

			result._coeff = _coeff / scalar;

			return result;
		}

		friend Tensor2 operator*(Real scalar, const Tensor2& b)
		{
			Tensor2 result(b.NumContravar(), b.NumCovar());

			result._coeff = b._coeff * scalar;

			return result;
		}

		Real Contract() const
		{
			if (_numContravar != 1 || _numCovar != 1)
				throw TensorCovarContravarNumError("Tensor2 Contract, wrong number of contravariant and covariant indices", _numContravar, _numCovar);

			Real result = 0.0;
			for (int i = 0; i < N; i++)
				result += _coeff[i][i];

			return result;
		}
		Real operator()(const VectorN<Real, N>& v1, const VectorN<Real, N>& v2) const
		{
			Real sum = 0.0;
			for (int i = 0; i < N; i++)
				for (int j = 0; j < N; j++)
					sum += _coeff[i][j] * v1[i] * v2[j];

			return sum;
		}

		void   Print(std::ostream& stream, int width, int precision) const
		{
			stream << std::fixed << "(N = " << N << ")" << std::endl;

			for (size_t i = 0; i < N; i++)
			{
				stream << "[ ";
				for (size_t j = 0; j < N; j++)
					stream << std::setw(width) << std::setprecision(precision) << _coeff[i][j] << ", ";
				stream << " ]" << std::endl;
			}
		}
		friend std::ostream& operator<<(std::ostream& stream, const Tensor2& a)
		{
			a.Print(stream, 15, 10);

			return stream;
		}
	};

	template <int N>
	class Tensor3 : public ITensor3<N>
	{
		Real _coeff[N][N][N] = { 0 };
	public:
		int _numContravar;
		int _numCovar;
		bool _isContravar[3];

		Tensor3(int nCovar, int nContraVar) : _numContravar(nContraVar), _numCovar(nCovar)
		{
			if (_numContravar + _numCovar != 3)
				throw TensorCovarContravarNumError("Tensor3 ctor, wrong number of contravariant and covariant indices", nCovar, nContraVar);

			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;

			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;
		}
		Tensor3(int nCovar, int nContraVar, std::initializer_list<Real> values) : _numContravar(nContraVar), _numCovar(nCovar)
		{
			if (_numContravar + _numCovar != 3)
				throw TensorCovarContravarNumError("Tensor3 ctor, wrong number of contravariant and covariant indices", nCovar, nContraVar);
			
			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;
			
			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;
			
			auto val = values.begin();
			for (size_t i = 0; i < N; ++i)
				for (size_t j = 0; j < N; ++j)
					for (size_t k = 0; k < N; ++k)
						if (val != values.end())
							_coeff[i][j][k] = *val++;
						else
							_coeff[i][j][k] = 0.0;
		}

		int   NumContravar() const override { return _numContravar; }
		int   NumCovar()     const override { return _numCovar; }

		Real  operator()(int i, int j, int k) const override { 
			assert(i >= 0 && i < N && "Tensor3: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor3: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor3: index k out of bounds");
			return _coeff[i][j][k]; 
		}
		Real& operator()(int i, int j, int k) override { 
			assert(i >= 0 && i < N && "Tensor3: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor3: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor3: index k out of bounds");
			return _coeff[i][j][k]; 
		}
		
		// Checked access with exceptions
		Real at(int i, int j, int k) const {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N)
				throw TensorIndexError("Tensor3::at - index out of bounds");
			return _coeff[i][j][k];
		}
		Real& at(int i, int j, int k) {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N)
				throw TensorIndexError("Tensor3::at - index out of bounds");
			return _coeff[i][j][k];
		}

		Real operator()(const VectorN<Real, N>& v1, const VectorN<Real, N>& v2, const VectorN<Real, N>& v3) const
		{
			Real sum = 0.0;
			for (int i = 0; i < N; i++)
				for (int j = 0; j < N; j++)
					for (int k = 0; k < N; k++)
						sum += _coeff[i][j][k] * v1[i] * v2[j] * v3[k];

			return sum;
		}

		// Contract two indices, returning a VectorN (rank-1 tensor)
		// ind1 and ind2 are the indices to contract (0-2), must be different
		VectorN<Real, N> Contract(int ind1, int ind2) const
		{
			if (ind1 < 0 || ind1 > 2 || ind2 < 0 || ind2 > 2)
				throw TensorIndexError("Tensor3 Contract, index out of range [0,2]");
			if (ind1 == ind2)
				throw TensorIndexError("Tensor3 Contract, indices must be different");
			if (ind1 > ind2) std::swap(ind1, ind2);  // Normalize: ind1 < ind2

			VectorN<Real, N> result;

			// Find the remaining index (the one not being contracted)
			int remaining = -1;
			for (int i = 0; i < 3; i++)
				if (i != ind1 && i != ind2)
					remaining = i;

			// Contract: sum over the contracted index
			for (int a = 0; a < N; a++)  // result index
			{
				Real sum = 0.0;
				for (int s = 0; s < N; s++)  // contracted index
				{
					int idx[3];
					idx[ind1] = s;
					idx[ind2] = s;
					idx[remaining] = a;
					sum += _coeff[idx[0]][idx[1]][idx[2]];
				}
				result[a] = sum;
			}

			return result;
		}
	};

	template <int N>
	class Tensor4 : public ITensor4<N>
	{
		Real _coeff[N][N][N][N] = { 0 };
	public:
		int _numContravar;
		int _numCovar;
		bool _isContravar[4];

		Tensor4(int nCovar, int nContraVar) : _numContravar(nContraVar), _numCovar(nCovar) 
		{
			if (_numContravar + _numCovar != 4)
				throw TensorCovarContravarNumError("Tensor4 ctor, wrong number of contravariant and covariant indices", nCovar, nContraVar);

			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;

			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;
		}

		int   NumContravar() const override { return _numContravar; }
		int   NumCovar()     const override { return _numCovar; }

		Real  operator()(int i, int j, int k, int l) const override { 
			assert(i >= 0 && i < N && "Tensor4: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor4: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor4: index k out of bounds");
			assert(l >= 0 && l < N && "Tensor4: index l out of bounds");
			return _coeff[i][j][k][l]; 
		}
		Real& operator()(int i, int j, int k, int l) override { 
			assert(i >= 0 && i < N && "Tensor4: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor4: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor4: index k out of bounds");
			assert(l >= 0 && l < N && "Tensor4: index l out of bounds");
			return _coeff[i][j][k][l]; 
		}
		
		// Checked access with exceptions
		Real at(int i, int j, int k, int l) const {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N || l < 0 || l >= N)
				throw TensorIndexError("Tensor4::at - index out of bounds");
			return _coeff[i][j][k][l];
		}
		Real& at(int i, int j, int k, int l) {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N || l < 0 || l >= N)
				throw TensorIndexError("Tensor4::at - index out of bounds");
			return _coeff[i][j][k][l];
		}

		Real operator()(const VectorN<Real, N>& v1, const VectorN<Real, N>& v2, const VectorN<Real, N>& v3, const VectorN<Real, N>& v4) const
		{
			Real sum = 0.0;
			for (int i = 0; i < N; i++)
				for (int j = 0; j < N; j++)
					for (int k = 0; k < N; k++)
						for (int l = 0; l < N; l++)
							sum += _coeff[i][j][k][l] * v1[i] * v2[j] * v3[k] * v4[l];

			return sum;
		}

		// Contract two indices, returning a Tensor2
		// ind1 and ind2 are the indices to contract (0-3), must be different
		Tensor2<N> Contract(int ind1, int ind2) const
		{
			if (ind1 < 0 || ind1 > 3 || ind2 < 0 || ind2 > 3)
				throw TensorIndexError("Tensor4 Contract, index out of range [0,3]");
			if (ind1 == ind2)
				throw TensorIndexError("Tensor4 Contract, indices must be different");
			if (ind1 > ind2) std::swap(ind1, ind2);  // Normalize: ind1 < ind2

			// Determine covariant/contravariant counts for result
			int newCovar = _numCovar;
			int newContravar = _numContravar;
			if (_isContravar[ind1]) newContravar--; else newCovar--;
			if (_isContravar[ind2]) newContravar--; else newCovar--;

			Tensor2<N> result(newCovar, newContravar);

			// Build mapping: which original indices become result indices
			int map[2];  // map[result_idx] = original_idx
			int m_idx = 0;
			for (int i = 0; i < 4; i++)
				if (i != ind1 && i != ind2)
					map[m_idx++] = i;

			// Contract: sum over the contracted index
			for (int a = 0; a < N; a++)        // result index 0
				for (int b = 0; b < N; b++)    // result index 1
				{
					Real sum = 0.0;
					for (int s = 0; s < N; s++)  // contracted index
					{
						int idx[4];
						idx[ind1] = s;
						idx[ind2] = s;
						idx[map[0]] = a;
						idx[map[1]] = b;
						sum += _coeff[idx[0]][idx[1]][idx[2]][idx[3]];
					}
					result(a, b) = sum;
				}

			return result;
		}
	};

	template <int N>
	class Tensor5 : public ITensor5<N>
	{
		Real _coeff[N][N][N][N][N] = { 0 };
	public:
		int _numContravar;
		int _numCovar;
		bool _isContravar[5];

		Tensor5(int nCovar, int nContraVar) : _numContravar(nContraVar), _numCovar(nCovar) 
		{
			if (_numContravar + _numCovar != 5)
				throw TensorCovarContravarNumError("Tensor5 ctor, wrong number of contravariant and covariant indices", nCovar, nContraVar);

			for (int i = 0; i < _numCovar; i++)
				_isContravar[i] = false;

			for (int i = _numCovar; i < _numCovar + _numContravar; i++)
				_isContravar[i] = true;

		}

		int   NumContravar() const override { return _numContravar; }
		int   NumCovar()     const override { return _numCovar; }

		Real  operator()(int i, int j, int k, int l, int m) const override { 
			assert(i >= 0 && i < N && "Tensor5: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor5: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor5: index k out of bounds");
			assert(l >= 0 && l < N && "Tensor5: index l out of bounds");
			assert(m >= 0 && m < N && "Tensor5: index m out of bounds");
			return _coeff[i][j][k][l][m]; 
		}
		Real& operator()(int i, int j, int k, int l, int m) override { 
			assert(i >= 0 && i < N && "Tensor5: index i out of bounds");
			assert(j >= 0 && j < N && "Tensor5: index j out of bounds");
			assert(k >= 0 && k < N && "Tensor5: index k out of bounds");
			assert(l >= 0 && l < N && "Tensor5: index l out of bounds");
			assert(m >= 0 && m < N && "Tensor5: index m out of bounds");
			return _coeff[i][j][k][l][m]; 
		}
		
		// Checked access with exceptions
		Real at(int i, int j, int k, int l, int m) const {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N || l < 0 || l >= N || m < 0 || m >= N)
				throw TensorIndexError("Tensor5::at - index out of bounds");
			return _coeff[i][j][k][l][m];
		}
		Real& at(int i, int j, int k, int l, int m) {
			if (i < 0 || i >= N || j < 0 || j >= N || k < 0 || k >= N || l < 0 || l >= N || m < 0 || m >= N)
				throw TensorIndexError("Tensor5::at - index out of bounds");
			return _coeff[i][j][k][l][m];
		}

		Real operator()(const VectorN<Real, N>& v1, const VectorN<Real, N>& v2, 
		                const VectorN<Real, N>& v3, const VectorN<Real, N>& v4, 
		                const VectorN<Real, N>& v5) const
		{
			Real sum = 0.0;
			for (int i = 0; i < N; i++)
				for (int j = 0; j < N; j++)
					for (int k = 0; k < N; k++)
						for (int l = 0; l < N; l++)
							for (int m = 0; m < N; m++)
								sum += _coeff[i][j][k][l][m] * v1[i] * v2[j] * v3[k] * v4[l] * v5[m];
			return sum;
		}

		// Contract two indices, returning a Tensor3
		// ind1 and ind2 are the indices to contract (0-4), must be different
		// Result tensor has indices in order of remaining indices
		Tensor3<N> Contract(int ind1, int ind2) const
		{
			if (ind1 < 0 || ind1 > 4 || ind2 < 0 || ind2 > 4)
				throw TensorIndexError("Tensor5 Contract, index out of range [0,4]");
			if (ind1 == ind2)
				throw TensorIndexError("Tensor5 Contract, indices must be different");
			if (ind1 > ind2) std::swap(ind1, ind2);  // Normalize: ind1 < ind2

			// Determine covariant/contravariant counts for result
			int newCovar = _numCovar;
			int newContravar = _numContravar;
			if (_isContravar[ind1]) newContravar--; else newCovar--;
			if (_isContravar[ind2]) newContravar--; else newCovar--;

			Tensor3<N> result(newCovar, newContravar);

			// Build mapping: which original indices become result indices
			int map[3];  // map[result_idx] = original_idx
			int m_idx = 0;
			for (int i = 0; i < 5; i++)
				if (i != ind1 && i != ind2)
					map[m_idx++] = i;

			// Contract: sum over the contracted index
			for (int a = 0; a < N; a++)        // result index 0
				for (int b = 0; b < N; b++)    // result index 1
					for (int c = 0; c < N; c++)// result index 2
					{
						Real sum = 0.0;
						for (int s = 0; s < N; s++)  // contracted index
						{
							// Build the 5 indices for _coeff access
							int idx[5];
							idx[ind1] = s;
							idx[ind2] = s;
							idx[map[0]] = a;
							idx[map[1]] = b;
							idx[map[2]] = c;
							sum += _coeff[idx[0]][idx[1]][idx[2]][idx[3]][idx[4]];
						}
						result(a, b, c) = sum;
					}

			return result;
		}
	};
}
#endif