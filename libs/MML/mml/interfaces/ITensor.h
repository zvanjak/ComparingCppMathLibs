///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ITensor.h                                                           ///
///  Description: Interface for tensor objects (contravariant/covariant indices)      ///
///               Base class for tensor algebra operations                            ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

/**
 * @file ITensor.h
 * @brief Interfaces for tensor objects with index variance tracking.
 * 
 * Defines abstract interfaces for tensors of rank 2 through 5 in N-dimensional
 * space. Each tensor interface tracks the number of contravariant (upper) and
 * covariant (lower) indices, enabling proper transformation behavior under
 * coordinate changes.
 * 
 * **Tensor Notation:**
 * - Contravariant indices (superscripts): Transform like coordinate differentials dx^i
 * - Covariant indices (subscripts): Transform like gradient components ∂f/∂x_i
 * - Mixed tensors: Have both types, e.g., T^i_j (1 contravariant, 1 covariant)
 * 
 * **Rank Hierarchy:**
 * - ITensor2<N>: Rank-2 tensors (matrices), e.g., metric tensor g_ij
 * - ITensor3<N>: Rank-3 tensors, e.g., Christoffel symbols Γ^i_jk
 * - ITensor4<N>: Rank-4 tensors, e.g., Riemann curvature R^i_jkl
 * - ITensor5<N>: Rank-5 tensors for specialized applications
 * 
 * @see ITensorField.h for position-dependent tensor fields
 */

#if !defined MML_ITENSOR_H
#define MML_ITENSOR_H

#include "MMLBase.h"

namespace MML
{
	/**
	 * @brief Enumeration for tensor index variance type.
	 */
	enum TensorIndexType { 
		CONTRAVARIANT,  ///< Upper index, transforms with inverse Jacobian
		COVARIANT       ///< Lower index, transforms with Jacobian
	};
    
	/**
	 * @brief Interface for rank-2 tensors in N-dimensional space.
	 * 
	 * Represents tensors with 2 indices, such as:
	 * - Metric tensor g_ij (0 contravariant, 2 covariant)
	 * - Inverse metric g^ij (2 contravariant, 0 covariant)
	 * - Mixed tensor T^i_j (1 contravariant, 1 covariant)
	 * 
	 * @tparam N Dimension of the underlying space
	 */
	template<int N>
	class ITensor2
	{
	public:
		virtual ~ITensor2() = default;

		/** @brief Get the number of contravariant (upper) indices. */
		virtual int   NumContravar() const = 0;
		
		/** @brief Get the number of covariant (lower) indices. */
		virtual int   NumCovar() const = 0;

		/**
		 * @brief Access tensor component (const).
		 * @param i First index (0 to N-1)
		 * @param j Second index (0 to N-1)
		 * @return The tensor component T_ij or T^ij
		 */
		virtual Real  operator()(int i, int j) const = 0;
		
		/**
		 * @brief Access tensor component (mutable).
		 * @param i First index (0 to N-1)
		 * @param j Second index (0 to N-1)
		 * @return Reference to the tensor component
		 */
		virtual Real& operator()(int i, int j) = 0;
	};

	/**
	 * @brief Interface for rank-3 tensors in N-dimensional space.
	 * 
	 * Represents tensors with 3 indices, commonly used for:
	 * - Christoffel symbols Γ^i_jk (connection coefficients)
	 * - Torsion tensors T^i_jk
	 * - Structure constants of Lie algebras
	 * 
	 * @tparam N Dimension of the underlying space
	 */
	template<int N>
	class ITensor3
	{
	public:
		virtual ~ITensor3() = default;

		virtual int   NumContravar() const = 0;
		virtual int   NumCovar() const = 0;

		/**
		 * @brief Access tensor component.
		 * @param i First index
		 * @param j Second index
		 * @param k Third index
		 */
		virtual Real  operator()(int i, int j, int k) const = 0;
		virtual Real& operator()(int i, int j, int k) = 0;
	};

	/**
	 * @brief Interface for rank-4 tensors in N-dimensional space.
	 * 
	 * Represents tensors with 4 indices, most notably:
	 * - Riemann curvature tensor R^i_jkl
	 * - Elasticity tensor C_ijkl (in continuum mechanics)
	 * - Weyl conformal tensor
	 * 
	 * @tparam N Dimension of the underlying space
	 */
	template<int N>
	class ITensor4
	{
	public:
		virtual ~ITensor4() = default;

		virtual int   NumContravar() const = 0;
		virtual int   NumCovar() const = 0;

		/**
		 * @brief Access tensor component.
		 * @param i First index
		 * @param j Second index
		 * @param k Third index
		 * @param l Fourth index
		 */
		virtual Real  operator()(int i, int j, int k, int l) const = 0;
		virtual Real& operator()(int i, int j, int k, int l) = 0;
	};

	/**
	 * @brief Interface for rank-5 tensors in N-dimensional space.
	 * 
	 * Represents tensors with 5 indices for specialized applications
	 * such as higher-order derivatives or multi-field theories.
	 * 
	 * @tparam N Dimension of the underlying space
	 */
	template<int N>
	class ITensor5
	{
	public:
		virtual ~ITensor5() = default;

		virtual int   NumContravar() const = 0;
		virtual int   NumCovar() const = 0;

		/**
		 * @brief Access tensor component.
		 * @param i First index
		 * @param j Second index
		 * @param k Third index
		 * @param l Fourth index
		 * @param m Fifth index
		 */
		virtual Real  operator()(int i, int j, int k, int l, int m) const = 0;
		virtual Real& operator()(int i, int j, int k, int l, int m) = 0;
	};
}
#endif


