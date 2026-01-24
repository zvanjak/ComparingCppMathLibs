///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Fields.h                                                            ///
///  Description: Scalar, vector, and tensor field classes                            ///
///               Field representations for physical simulations                      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_FIELDS_H
#define MML_FIELDS_H


#ifdef MML_USE_SINGLE_HEADER
#include "MML.h"
#else
#include "interfaces/IFunction.h"

#include "base/VectorN.h"
#include "base/VectorTypes.h"

#include "core/FieldOperations.h"

#endif


namespace MML::Fields
{
	////////////////////             INVERSE RADIAL FIELD                /////////////////
	/// @brief Inverse radial potential field functions (Φ ∝ 1/r)
	/// @details Used for gravitational and Coulomb potentials: Φ(r) = -GM/r, Φ(r) = kQ/r
	
	/// @brief Cartesian inverse radial potential Φ = 1/|r|
	static Real InverseRadialPotentialFieldCart(const VectorN<Real, 3>& x) { return 1.0 / x.NormL2(); }
	/// @brief Cartesian inverse radial potential with constant Φ = C/|r|
	static Real InverseRadialPotentialFieldCart(Real constant, const VectorN<Real, 3>& x) { return constant / x.NormL2(); }
	/// @brief Spherical inverse radial potential Φ = 1/r
	static Real InverseRadialPotentialFieldSpher(const VectorN<Real, 3>& x) { return 1.0 / x[0]; }
	/// @brief Spherical inverse radial potential with constant Φ = C/r
	static Real InverseRadialPotentialFieldSpher(Real constant, const VectorN<Real, 3>& x) { return constant / x[0]; }
	/// @brief Cylindrical inverse radial potential Φ = 1/√(r²+z²)
	static Real InverseRadialPotentialFieldCyl(const VectorN<Real, 3>& x) { return 1.0 / sqrt(x[0] * x[0] + x[2] * x[2]); }
	/// @brief Cylindrical inverse radial potential with constant Φ = C/√(r²+z²)
	static Real InverseRadialPotentialFieldCyl(Real constant, const VectorN<Real, 3>& x) { return constant / sqrt(x[0] * x[0] + x[2] * x[2]); }

	/// @brief Force field functions (F = -∇Φ for inverse square law)
	/// @details F(r) ∝ r/|r|³, used for gravity and Coulomb force
	
	/// @brief Cartesian force field F = -r/|r|³
	/// @note Returns VectorN<Real,3> for VectorFunction<3> interface compatibility
	static VectorN<Real, 3> InverseRadialPotentialForceFieldCart(const VectorN<Real, 3>& x)
	{
		return (-1) * x / std::pow((x).NormL2(), 3);
	}
	/// @brief Cartesian force field with constant F = -C·r/|r|³
	static VectorN<Real, 3> InverseRadialPotentialForceFieldCart(Real constant, const VectorN<Real, 3>& x)
	{
		return -constant * x / std::pow((x).NormL2(), 3);
	}
	/// @brief Spherical force field F = (-1/r²)e_r
	static VectorN<Real, 3> InverseRadialPotentialForceFieldSph(const VectorN<Real, 3>& x)
	{
		return VectorN<Real, 3>{-1 / (x[0] * x[0]), 0.0, 0.0};
	}
	/// @brief Spherical force field with constant F = (-C/r²)e_r
	static VectorN<Real, 3> InverseRadialPotentialForceFieldSph(Real constant, const VectorN<Real, 3>& x)
	{
		return VectorN<Real, 3>{-constant / (x[0] * x[0]), 0.0, 0.0};
	}

	/// @brief Inverse radial scalar field in Cartesian coordinates
	/// @details Represents gravitational or Coulomb potential Φ(r) = C/|r|
	class InverseRadialFieldCart : public IScalarFunction<3>
	{
	protected:
		Real _constant;
	public:
		InverseRadialFieldCart() : _constant(-1.0) {}
		InverseRadialFieldCart(Real constant) : _constant(constant) {}

		Real operator()(const VectorN<Real, 3>& x) const { return _constant * Fields::InverseRadialPotentialFieldCart(x); }
	};
	/// @brief Inverse radial scalar field in spherical coordinates
	/// @details Represents gravitational or Coulomb potential Φ(r) = C/r
	class InverseRadialFieldSpher : public IScalarFunction<3>
	{
	protected:
		Real _constant;
	public:
		InverseRadialFieldSpher() : _constant(-1.0) {}
		InverseRadialFieldSpher(Real constant) : _constant(constant) {}

		Real operator()(const VectorN<Real, 3>& x) const { return _constant * InverseRadialPotentialFieldSpher(x); }
	};

	/// @brief Inverse radial force field in Cartesian coordinates
	/// @details Represents gravitational or Coulomb force F(r) = C·r/|r|³
	class InverseRadialForceFieldCart : public IVectorFunction<3>
	{
	private:
		Real _constant;
	public:
		InverseRadialForceFieldCart() : _constant(-1.0) {}
		InverseRadialForceFieldCart(Real constant) : _constant(constant) {}

		VectorN<Real, 3> operator()(const VectorN<Real, 3>& x) const { return _constant * Fields::InverseRadialPotentialForceFieldCart(x); }
	};
	/// @brief Inverse radial force field in spherical coordinates
	/// @details Represents gravitational or Coulomb force F(r) = (C/r²)e_r
	class InverseRadialForceFieldSpher : public IVectorFunction<3>
	{
	private:
		Real _constant;
	public:
		InverseRadialForceFieldSpher() : _constant(-1.0) {}
		InverseRadialForceFieldSpher(Real constant) : _constant(constant) {}

		VectorN<Real, 3> operator()(const VectorN<Real, 3>& x) const { return _constant * InverseRadialPotentialForceFieldSph(x); }
	};
	// TODO - dodati multibody gravity
	// TODO - dodati InfiniteLineCurrentField
	// TODO - dodati InfinitePlaneCurrentField

}

#endif
