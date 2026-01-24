///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry.h                                                          ///
///  Description: Basic geometric primitives (Point2D, Point3D, Line, Plane)          ///
///               Coordinate representations and geometric operations                 ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GEOMETRY_H
#define MML_GEOMETRY_H

// Standard headers - include what we use
#include <algorithm>
#include <cmath>

#include "mml/MMLBase.h"


namespace MML {
	/// @brief 2D point in Cartesian coordinates (x, y)
	/// @details Represents a point in 2D Euclidean space using Cartesian coordinates.
	///          Supports basic arithmetic operations (addition, subtraction, scalar multiplication/division),
	///          distance calculations, and equality comparisons with configurable tolerance.
	class Point2Cartesian {
	private:
		Real _x, _y;

	public:
		/// @brief Gets the x-coordinate (const version)
		Real X() const { return _x; }
		/// @brief Gets the x-coordinate (mutable reference)
		Real& X() { return _x; }
		/// @brief Gets the y-coordinate (const version)
		Real Y() const { return _y; }
		/// @brief Gets the y-coordinate (mutable reference)
		Real& Y() { return _y; }

		/// @brief Default constructor - initializes to origin (0, 0)
		Point2Cartesian()
			: _x(0)
			, _y(0) {}
		/// @brief Constructs a point from Cartesian coordinates
		/// @param x The x-coordinate
		/// @param y The y-coordinate
		Point2Cartesian(Real x, Real y)
			: _x(x)
			, _y(y) {}

		/// @brief Computes Euclidean distance to another point
		/// @param b The other point
		/// @return Distance between this point and b
		Real Dist(const Point2Cartesian& b) const { return sqrt(POW2(b.X() - X()) + POW2(b.Y() - Y())); }

		/// @brief Exact equality comparison
		bool operator==(const Point2Cartesian& b) const { return (X() == b.X()) && (Y() == b.Y()); }
		/// @brief Exact inequality comparison
		bool operator!=(const Point2Cartesian& b) const { return (X() != b.X()) || (Y() != b.Y()); }
		/// @brief Approximate equality comparison with tolerance
		/// @param b The other point
		/// @param eps Tolerance for comparison (default: Defaults::Pnt2CartIsEqualTolerance)
		/// @return True if distance between points is less than eps
		bool IsEqualTo(const Point2Cartesian& b, Real eps = Defaults::Pnt2CartIsEqualTolerance) const { return Dist(b) < eps; }

		/// @brief Vector addition of two points
		Point2Cartesian operator+(const Point2Cartesian& b) const { return Point2Cartesian(X() + b.X(), Y() + b.Y()); }
		/// @brief In-place vector addition
		Point2Cartesian& operator+=(const Point2Cartesian& b) {
			_x += b.X();
			_y += b.Y();
			return *this;
		}

		/// @brief Vector subtraction of two points
		Point2Cartesian operator-(const Point2Cartesian& b) const { return Point2Cartesian(X() - b.X(), Y() - b.Y()); }
		/// @brief In-place vector subtraction
		Point2Cartesian& operator-=(const Point2Cartesian& b) {
			_x -= b.X();
			_y -= b.Y();
			return *this;
		}

		/// @brief Scalar multiplication (point * scalar)
		Point2Cartesian operator*(Real b) const { return Point2Cartesian(X() * b, Y() * b); }
		/// @brief In-place scalar multiplication
		Point2Cartesian& operator*=(Real b) {
			_x *= b;
			_y *= b;
			return *this;
		}

		/// @brief Scalar division
		Point2Cartesian operator/(Real b) const { return Point2Cartesian(X() / b, Y() / b); }
		/// @brief In-place scalar division
		Point2Cartesian& operator/=(Real b) {
			_x /= b;
			_y /= b;
			return *this;
		}

		/// @brief Scalar multiplication (scalar * point)
		friend Point2Cartesian operator*(Real a, const Point2Cartesian& b) { return Point2Cartesian(a * b.X(), a * b.Y()); }
	};

	/// @brief 2D point in polar coordinates (r, φ)
	/// @details Represents a point in 2D space using polar coordinates where r is the radial
	///          distance from origin and φ (phi) is the angle from the positive x-axis in radians.
	///          Supports conversion to/from Cartesian coordinates and distance calculations.
	class Point2Polar {
	private:
		Real _r, _phi;

	public:
		/// @brief Gets the radial coordinate (const version)
		Real R() const { return _r; }
		/// @brief Gets the radial coordinate (mutable reference)
		Real& R() { return _r; }
		/// @brief Gets the angular coordinate φ in radians (const version)
		Real Phi() const { return _phi; }
		/// @brief Gets the angular coordinate φ in radians (mutable reference)
		Real& Phi() { return _phi; }

		/// @brief Default constructor - initializes to origin (0, 0)
		Point2Polar()
			: _r(0)
			, _phi(0) {}
		/// @brief Constructs a point from polar coordinates
		/// @param r Radial distance from origin
		/// @param phi Angle from positive x-axis (in radians)
		Point2Polar(Real r, Real phi)
			: _r(r)
			, _phi(phi) {}
		/// @brief Constructs a polar point from a Cartesian point
		/// @param pnt The Cartesian point to convert
		Point2Polar(const Point2Cartesian& pnt) {
			_r = sqrt(POW2(pnt.X()) + POW2(pnt.Y()));
			_phi = atan2(pnt.Y(), pnt.X());
		}

		/// @brief Exact equality comparison
		bool operator==(const Point2Polar& b) const { return (R() == b.R()) && (Phi() == b.Phi()); }
		/// @brief Exact inequality comparison
		bool operator!=(const Point2Polar& b) const { return (R() != b.R()) || (Phi() != b.Phi()); }
		/// @brief Approximate equality comparison with tolerance
		/// @param b The other point
		/// @param eps Tolerance for comparison (default: Defaults::Pnt2PolarIsEqualTolerance)
		/// @return True if distance between points is less than eps
		bool IsEqualTo(const Point2Polar& b, Real eps = Defaults::Pnt2PolarIsEqualTolerance) const { return Dist(b) < eps; }

		/// @brief Converts this polar point to Cartesian coordinates
		/// @return Equivalent Point2Cartesian (x = r*cos(φ), y = r*sin(φ))
		Point2Cartesian TransfToCart() const { return Point2Cartesian(R() * cos(Phi()), R() * sin(Phi())); }

		/// @brief Computes distance to another polar point using law of cosines
		/// @param b The other point
		/// @return Euclidean distance between the two points
		Real Dist(const Point2Polar& b) const { return sqrt(R() * R() + b.R() * b.R() - 2 * R() * b.R() * cos(b.Phi() - Phi())); }
	};

	/// @brief 3D point in Cartesian coordinates (x, y, z)
	/// @details Represents a point in 3D Euclidean space using Cartesian coordinates.
	///          Supports basic arithmetic operations (addition, subtraction, scalar multiplication/division),
	///          distance calculations, and equality comparisons with configurable tolerance.
	class Point3Cartesian {
	private:
		Real _x, _y, _z;

	public:
		/// @brief Gets the x-coordinate (const version)
		Real X() const { return _x; }
		/// @brief Gets the x-coordinate (mutable reference)
		Real& X() { return _x; }
		/// @brief Gets the y-coordinate (const version)
		Real Y() const { return _y; }
		/// @brief Gets the y-coordinate (mutable reference)
		Real& Y() { return _y; }
		/// @brief Gets the z-coordinate (const version)
		Real Z() const { return _z; }
		/// @brief Gets the z-coordinate (mutable reference)
		Real& Z() { return _z; }

		/// @brief Default constructor - initializes to origin (0, 0, 0)
		Point3Cartesian()
			: _x(0)
			, _y(0)
			, _z(0) {}
		/// @brief Constructs a point from Cartesian coordinates
		/// @param x The x-coordinate
		/// @param y The y-coordinate
		/// @param z The z-coordinate
		Point3Cartesian(Real x, Real y, Real z)
			: _x(x)
			, _y(y)
			, _z(z) {}

		/// @brief Computes Euclidean distance to another point
		/// @param b The other point
		/// @return Distance between this point and b
		Real Dist(const Point3Cartesian& b) const { return sqrt(POW2(b.X() - X()) + POW2(b.Y() - Y()) + POW2(b.Z() - Z())); }

		/// @brief Exact equality comparison
		bool operator==(const Point3Cartesian& b) const { return (X() == b.X()) && (Y() == b.Y()) && (Z() == b.Z()); }
		/// @brief Exact inequality comparison
		bool operator!=(const Point3Cartesian& b) const { return (X() != b.X()) || (Y() != b.Y()) || (Z() != b.Z()); }
		/// @brief Approximate equality comparison with tolerance
		/// @param b The other point
		/// @param eps Tolerance for comparison (default: Defaults::Pnt3CartIsEqualTolerance)
		/// @return True if distance between points is less than eps
		bool IsEqualTo(const Point3Cartesian& b, Real eps = Defaults::Pnt3CartIsEqualTolerance) const { return Dist(b) < eps; }

		/// @brief Vector addition of two points
		Point3Cartesian operator+(const Point3Cartesian& b) const { return Point3Cartesian(X() + b.X(), Y() + b.Y(), Z() + b.Z()); }
		/// @brief In-place vector addition
		Point3Cartesian& operator+=(const Point3Cartesian& b) {
			_x += b.X();
			_y += b.Y();
			_z += b.Z();
			return *this;
		}

		/// @brief Vector subtraction of two points
		Point3Cartesian operator-(const Point3Cartesian& b) const { return Point3Cartesian(X() - b.X(), Y() - b.Y(), Z() - b.Z()); }
		/// @brief In-place vector subtraction
		Point3Cartesian& operator-=(const Point3Cartesian& b) {
			_x -= b.X();
			_y -= b.Y();
			_z -= b.Z();
			return *this;
		}

		/// @brief Scalar multiplication (point * scalar)
		Point3Cartesian operator*(Real b) const { return Point3Cartesian(X() * b, Y() * b, Z() * b); }
		/// @brief In-place scalar multiplication
		Point3Cartesian& operator*=(Real b) {
			_x *= b;
			_y *= b;
			_z *= b;
			return *this;
		}

		/// @brief Scalar division
		Point3Cartesian operator/(Real b) const { return Point3Cartesian(X() / b, Y() / b, Z() / b); }
		/// @brief In-place scalar division
		Point3Cartesian& operator/=(Real b) {
			_x /= b;
			_y /= b;
			_z /= b;
			return *this;
		}

		/// @brief Scalar multiplication (scalar * point)
		friend Point3Cartesian operator*(Real a, const Point3Cartesian& b) { return Point3Cartesian(a * b.X(), a * b.Y(), a * b.Z()); }
	};

	/// @brief 3D point in spherical coordinates (r, θ, φ)
	/// @details Represents a point in 3D space using spherical coordinates where:
	///          - r: radial distance from origin
	///          - θ (theta): polar angle from positive z-axis (0 to π)
	///          - φ (phi): azimuthal angle from positive x-axis in xy-plane (0 to 2π)
	///          Uses physics convention (ISO 31-11). Supports conversion to Cartesian coordinates.
	class Point3Spherical {
	private:
		Real _r, _theta, _phi;

	public:
		/// @brief Gets the radial coordinate (const version)
		Real R() const { return _r; }
		/// @brief Gets the radial coordinate (mutable reference)
		Real& R() { return _r; }
		/// @brief Gets the polar angle θ in radians (const version)
		Real Theta() const { return _theta; }
		/// @brief Gets the polar angle θ in radians (mutable reference)
		Real& Theta() { return _theta; }
		/// @brief Gets the azimuthal angle φ in radians (const version)
		Real Phi() const { return _phi; }
		/// @brief Gets the azimuthal angle φ in radians (mutable reference)
		Real& Phi() { return _phi; }

		/// @brief Default constructor - initializes to origin
		Point3Spherical()
			: _r(0)
			, _theta(0)
			, _phi(0) {}
		/// @brief Constructs a point from spherical coordinates
		/// @param r Radial distance from origin
		/// @param theta Polar angle from z-axis (in radians, 0 to π)
		/// @param phi Azimuthal angle in xy-plane (in radians, 0 to 2π)
		Point3Spherical(Real r, Real theta, Real phi)
			: _r(r)
			, _theta(theta)
			, _phi(phi) {}
		/// @brief Constructs a spherical point from a Cartesian point
		/// @param pnt The Cartesian point to convert
		Point3Spherical(const Point3Cartesian& pnt) {
			_r = sqrt(POW2(pnt.X()) + POW2(pnt.Y()) + POW2(pnt.Z()));
			_theta = atan2(sqrt(POW2(pnt.X()) + POW2(pnt.Y())), pnt.Z());
			_phi = atan2(pnt.Y(), pnt.X());
		}

		/// @brief Exact equality comparison
		bool operator==(const Point3Spherical& b) const { return (R() == b.R()) && (Theta() == b.Theta()) && (Phi() == b.Phi()); }
		/// @brief Exact inequality comparison
		bool operator!=(const Point3Spherical& b) const { return (R() != b.R()) || (Theta() != b.Theta()) || (Phi() != b.Phi()); }
		/// @brief Approximate equality comparison with tolerance
		/// @param b The other point
		/// @param eps Tolerance for comparison (default: Defaults::Pnt3SphIsEqualTolerance)
		/// @return True if distance between points is less than eps
		bool IsEqualTo(const Point3Spherical& b, Real eps = Defaults::Pnt3SphIsEqualTolerance) const { return Dist(b) < eps; }

		/// @brief Converts this spherical point to Cartesian coordinates
		/// @return Equivalent Point3Cartesian using spherical-to-Cartesian transformation
		Point3Cartesian TransfToCart() const {
			return Point3Cartesian(R() * sin(Theta()) * cos(Phi()), R() * sin(Theta()) * sin(Phi()), R() * cos(Theta()));
		}

		/// @brief Computes distance to another spherical point
		/// @param b The other point
		/// @return Euclidean distance between the two points
		Real Dist(const Point3Spherical& b) const {
			return sqrt(R() * R() + b.R() * b.R() - 2 * R() * b.R() * cos(b.Theta() - Theta()) * cos(b.Phi() - Phi()));
		}
	};

	/// @brief 3D point in cylindrical coordinates (r, φ, z)
	/// @details Represents a point in 3D space using cylindrical coordinates where:
	///          - r: radial distance from z-axis
	///          - φ (phi): azimuthal angle from positive x-axis in xy-plane (in radians)
	///          - z: height along z-axis
	///          Supports conversion to Cartesian coordinates and distance calculations.
	class Point3Cylindrical {
	private:
		Real _r, _phi, _z;

	public:
		/// @brief Gets the radial coordinate (const version)
		Real R() const { return _r; }
		/// @brief Gets the radial coordinate (mutable reference)
		Real& R() { return _r; }
		/// @brief Gets the azimuthal angle φ in radians (const version)
		Real Phi() const { return _phi; }
		/// @brief Gets the azimuthal angle φ in radians (mutable reference)
		Real& Phi() { return _phi; }
		/// @brief Gets the z-coordinate (const version)
		Real Z() const { return _z; }
		/// @brief Gets the z-coordinate (mutable reference)
		Real& Z() { return _z; }

		/// @brief Default constructor - initializes to origin
		Point3Cylindrical()
			: _r(0)
			, _phi(0)
			, _z(0) {}
		/// @brief Constructs a point from cylindrical coordinates
		/// @param r Radial distance from z-axis
		/// @param phi Azimuthal angle from x-axis (in radians)
		/// @param z Height along z-axis
		Point3Cylindrical(Real r, Real phi, Real z)
			: _r(r)
			, _phi(phi)
			, _z(z) {}
		/// @brief Constructs a cylindrical point from a Cartesian point
		/// @param pnt The Cartesian point to convert
		Point3Cylindrical(const Point3Cartesian& pnt) {
			_r = sqrt(POW2(pnt.X()) + POW2(pnt.Y()));
			_phi = atan2(pnt.Y(), pnt.X());
			_z = pnt.Z();
		}

		/// @brief Exact equality comparison
		bool operator==(const Point3Cylindrical& b) const { return (R() == b.R()) && (Phi() == b.Phi()) && (Z() == b.Z()); }
		/// @brief Exact inequality comparison
		bool operator!=(const Point3Cylindrical& b) const { return (R() != b.R()) || (Phi() != b.Phi()) || (Z() != b.Z()); }
		/// @brief Approximate equality comparison with tolerance
		/// @param b The other point
		/// @param eps Tolerance for comparison (default: Defaults::Pnt3CylIsEqualTolerance)
		/// @return True if distance between points is less than eps
		bool IsEqualTo(const Point3Cylindrical& b, Real eps = Defaults::Pnt3CylIsEqualTolerance) const { return Dist(b) < eps; }

		/// @brief Converts this cylindrical point to Cartesian coordinates
		/// @return Equivalent Point3Cartesian using cylindrical-to-Cartesian transformation
		Point3Cartesian TransfToCart() const { return Point3Cartesian(R() * cos(Phi()), R() * sin(Phi()), Z()); }

		/// @brief Computes distance to another cylindrical point
		/// @param b The other point
		/// @return Euclidean distance between the two points
		Real Dist(const Point3Cylindrical& b) const {
			return sqrt(R() * R() + b.R() * b.R() - 2 * R() * b.R() * cos(b.Phi() - Phi()) + POW2(b.Z() - Z()));
		}
	};

	//=============================================================================
	// PURE GEOMETRIC SHAPES - Coordinate-free intrinsic geometry
	//=============================================================================

	/// @brief Triangle defined by three side lengths (coordinate-free)
	/// Represents a triangle purely by its side lengths a, b, c.
	/// All properties are intrinsic - independent of position or orientation.

	class Triangle {
	private:
		Real _a, _b, _c;

	public:
		// Accessors
		Real A() const { return _a; }
		Real& A() { return _a; }
		Real B() const { return _b; }
		Real& B() { return _b; }
		Real C() const { return _c; }
		Real& C() { return _c; }

		// Constructors
		Triangle()
			: _a(0.0)
			, _b(0.0)
			, _c(0.0) {}
		Triangle(Real a, Real b, Real c)
			: _a(a)
			, _b(b)
			, _c(c) {}

		// Validity
		bool IsValid() const { return _a > 0 && _b > 0 && _c > 0 && _a + _b > _c && _a + _c > _b && _b + _c > _a; }

		// Basic properties
		Real Perimeter() const { return _a + _b + _c; }
		Real Semiperimeter() const { return (_a + _b + _c) / 2.0; }

		Real Area() const {
			Real s = Semiperimeter();
			return sqrt(s * (s - _a) * (s - _b) * (s - _c)); // Heron's formula
		}

		// Angles (in radians) - using law of cosines
		Real AngleA() const { return acos((_b * _b + _c * _c - _a * _a) / (2 * _b * _c)); } // opposite to side a
		Real AngleB() const { return acos((_a * _a + _c * _c - _b * _b) / (2 * _a * _c)); } // opposite to side b
		Real AngleC() const { return acos((_a * _a + _b * _b - _c * _c) / (2 * _a * _b)); } // opposite to side c

		// Altitudes (heights)
		Real AltitudeToA() const { return 2.0 * Area() / _a; }
		Real AltitudeToB() const { return 2.0 * Area() / _b; }
		Real AltitudeToC() const { return 2.0 * Area() / _c; }

		// Medians
		Real MedianToA() const { return 0.5 * sqrt(2 * _b * _b + 2 * _c * _c - _a * _a); }
		Real MedianToB() const { return 0.5 * sqrt(2 * _a * _a + 2 * _c * _c - _b * _b); }
		Real MedianToC() const { return 0.5 * sqrt(2 * _a * _a + 2 * _b * _b - _c * _c); }

		// Inscribed and circumscribed circles
		Real Inradius() const { return Area() / Semiperimeter(); }
		Real Circumradius() const { return (_a * _b * _c) / (4.0 * Area()); }

		// Classification
		bool IsRight(Real eps = Defaults::ShapePropertyTolerance) const {
			Real a2 = _a * _a, b2 = _b * _b, c2 = _c * _c;
			return std::abs(a2 + b2 - c2) < eps || std::abs(a2 + c2 - b2) < eps || std::abs(b2 + c2 - a2) < eps;
		}
		bool IsIsosceles(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) < eps || std::abs(_a - _c) < eps || std::abs(_b - _c) < eps; }
		bool IsEquilateral(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) < eps && std::abs(_a - _c) < eps; }
		bool IsAcute() const {
			Real a2 = _a * _a, b2 = _b * _b, c2 = _c * _c;
			return (a2 + b2 > c2) && (a2 + c2 > b2) && (b2 + c2 > a2);
		}
		bool IsObtuse() const {
			Real a2 = _a * _a, b2 = _b * _b, c2 = _c * _c;
			return (a2 + b2 < c2) || (a2 + c2 < b2) || (b2 + c2 < a2);
		}
		bool IsScalene(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) > eps && std::abs(_a - _c) > eps && std::abs(_b - _c) > eps; }
	};

	/// @brief Circle defined by radius (coordinate-free)

	class Circle {
	private:
		Real _radius;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Diameter() const { return 2.0 * _radius; }

		Circle()
			: _radius(0.0) {}
		explicit Circle(Real radius)
			: _radius(radius) {}

		bool IsValid() const { return _radius > 0; }

		Real Area() const { return Constants::PI * _radius * _radius; }
		Real Circumference() const { return 2.0 * Constants::PI * _radius; }
		Real Perimeter() const { return Circumference(); }

		// Arc and sector for given central angle (radians)
		Real ArcLength(Real angle) const { return _radius * angle; }
		Real SectorArea(Real angle) const { return 0.5 * _radius * _radius * angle; }

		// Chord length for given central angle
		Real ChordLength(Real angle) const { return 2.0 * _radius * sin(angle / 2.0); }

		// Segment area (region between chord and arc)
		Real SegmentArea(Real angle) const { return 0.5 * _radius * _radius * (angle - sin(angle)); }

		// Relationships
		static Circle FromArea(Real area) { return Circle(sqrt(area / Constants::PI)); }
		static Circle FromCircumference(Real circ) { return Circle(circ / (2.0 * Constants::PI)); }
		static Circle Inscribed(const Triangle& t) { return Circle(t.Inradius()); }
		static Circle Circumscribed(const Triangle& t) { return Circle(t.Circumradius()); }
	};

	/// @brief Ellipse defined by semi-major and semi-minor axes (coordinate-free)

	class Ellipse {
	private:
		Real _a; // semi-major axis
		Real _b; // semi-minor axis

	public:
		Real SemiMajor() const { return _a; }
		Real& SemiMajor() { return _a; }
		Real SemiMinor() const { return _b; }
		Real& SemiMinor() { return _b; }
		Real MajorAxis() const { return 2.0 * _a; }
		Real MinorAxis() const { return 2.0 * _b; }

		Ellipse()
			: _a(0.0)
			, _b(0.0) {}
		Ellipse(Real semiMajor, Real semiMinor)
			: _a(semiMajor)
			, _b(semiMinor) {}

		bool IsValid() const { return _a > 0 && _b > 0; }
		bool IsCircle(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) < eps; }

		Real Area() const { return Constants::PI * _a * _b; }

		// Circumference approximation (Ramanujan's formula)
		Real Circumference() const {
			Real h = POW2(_a - _b) / POW2(_a + _b);
			return Constants::PI * (_a + _b) * (1.0 + 3.0 * h / (10.0 + sqrt(4.0 - 3.0 * h)));
		}
		Real Perimeter() const { return Circumference(); }

		// Eccentricity e = sqrt(1 - b²/a²), ranges from 0 (circle) to 1 (parabola limit)
		Real Eccentricity() const {
			if (_a == 0)
				return 0;
			return sqrt(1.0 - (_b * _b) / (_a * _a));
		}

		// Linear eccentricity (distance from center to focus)
		Real LinearEccentricity() const { return sqrt(_a * _a - _b * _b); }

		// Focal distance (distance between foci)
		Real FocalDistance() const { return 2.0 * LinearEccentricity(); }

		// Semi-latus rectum (half the chord through focus perpendicular to major axis)
		Real SemiLatusRectum() const { return (_b * _b) / _a; }

		// Directrix distance from center
		Real DirectrixDistance() const { return _a / Eccentricity(); }

		static Ellipse FromFoci(Real focalDist, Real majorAxis) {
			Real a = majorAxis / 2.0;
			Real c = focalDist / 2.0;
			Real b = sqrt(a * a - c * c);
			return Ellipse(a, b);
		}
	};

	/// @brief Circular sector (pie slice) defined by radius and central angle

	/// @brief Circular sector (pie slice) defined by radius and central angle
	/// @details A circular sector is the portion of a disk enclosed by two radii
	/// and an arc. Sometimes called a "pie slice" or "wedge".

	class CircularSector {
	private:
		Real _radius;
		Real _angle; // central angle in radians

	public:
		/// @brief Gets the radius (const version)
		Real Radius() const { return _radius; }
		/// @brief Gets the radius (mutable reference)
		Real& Radius() { return _radius; }
		/// @brief Gets the central angle in radians (const version)
		Real Angle() const { return _angle; }
		/// @brief Gets the central angle in radians (mutable reference)
		Real& Angle() { return _angle; }
		/// @brief Gets the central angle in degrees
		Real AngleDegrees() const { return _angle * 180.0 / Constants::PI; }

		/// @brief Default constructor - creates invalid sector
		CircularSector()
			: _radius(0.0)
			, _angle(0.0) {}
		/// @brief Constructs a sector from radius and central angle
		/// @param radius The radius of the sector
		/// @param angle The central angle in radians
		CircularSector(Real radius, Real angle)
			: _radius(radius)
			, _angle(angle) {}

		/// @brief Checks if the sector parameters are valid
		/// @return True if radius > 0 and 0 < angle ≤ 2π
		bool IsValid() const { return _radius > 0 && _angle > 0 && _angle <= 2.0 * Constants::PI; }

		/// @brief Calculates the area of the sector
		/// @return Area = ½r²θ
		Real Area() const { return 0.5 * _radius * _radius * _angle; }
		/// @brief Calculates the arc length
		/// @return Arc length = rθ
		Real ArcLength() const { return _radius * _angle; }
		/// @brief Calculates the perimeter (two radii plus arc)
		/// @return Perimeter = 2r + arc length
		Real Perimeter() const { return 2.0 * _radius + ArcLength(); }
		/// @brief Calculates the chord length (straight line between arc endpoints)
		/// @return Chord length = 2r·sin(θ/2)
		Real ChordLength() const { return 2.0 * _radius * sin(_angle / 2.0); }
	};

	/// @brief Circular segment (region between chord and arc)

	class CircularSegment {
	private:
		Real _radius;
		Real _angle; // central angle in radians

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Angle() const { return _angle; }
		Real& Angle() { return _angle; }

		CircularSegment()
			: _radius(0.0)
			, _angle(0.0) {}
		CircularSegment(Real radius, Real angle)
			: _radius(radius)
			, _angle(angle) {}

		// Construct from radius and chord height (sagitta)
		static CircularSegment FromSagitta(Real radius, Real sagitta) {
			Real angle = 2.0 * acos(1.0 - sagitta / radius);
			return CircularSegment(radius, angle);
		}

		bool IsValid() const { return _radius > 0 && _angle > 0 && _angle <= 2.0 * Constants::PI; }

		Real Area() const { return 0.5 * _radius * _radius * (_angle - sin(_angle)); }
		Real ArcLength() const { return _radius * _angle; }
		Real ChordLength() const { return 2.0 * _radius * sin(_angle / 2.0); }
		Real Sagitta() const { return _radius * (1.0 - cos(_angle / 2.0)); } // height of segment
		Real Perimeter() const { return ArcLength() + ChordLength(); }
	};

	/// @brief Annulus (ring) defined by inner and outer radii

	class Annulus {
	private:
		Real _innerRadius;
		Real _outerRadius;

	public:
		Real InnerRadius() const { return _innerRadius; }
		Real& InnerRadius() { return _innerRadius; }
		Real OuterRadius() const { return _outerRadius; }
		Real& OuterRadius() { return _outerRadius; }
		Real Width() const { return _outerRadius - _innerRadius; }

		Annulus()
			: _innerRadius(0.0)
			, _outerRadius(0.0) {}
		Annulus(Real inner, Real outer)
			: _innerRadius(inner)
			, _outerRadius(outer) {}

		bool IsValid() const { return _innerRadius >= 0 && _outerRadius > _innerRadius; }

		Real Area() const { return Constants::PI * (_outerRadius * _outerRadius - _innerRadius * _innerRadius); }

		Real InnerCircumference() const { return 2.0 * Constants::PI * _innerRadius; }
		Real OuterCircumference() const { return 2.0 * Constants::PI * _outerRadius; }
		Real MeanCircumference() const { return Constants::PI * (_innerRadius + _outerRadius); }

		Circle InnerCircle() const { return Circle(_innerRadius); }
		Circle OuterCircle() const { return Circle(_outerRadius); }
	};

	/// @brief Regular polygon defined by number of sides and side length

	class RegularPolygon {
	private:
		int _n; // number of sides
		Real _sideLength;

	public:
		int NumSides() const { return _n; }
		int& NumSides() { return _n; }
		Real SideLength() const { return _sideLength; }
		Real& SideLength() { return _sideLength; }

		RegularPolygon()
			: _n(3)
			, _sideLength(0.0) {}
		RegularPolygon(int n, Real sideLength)
			: _n(n)
			, _sideLength(sideLength) {}

		bool IsValid() const { return _n >= 3 && _sideLength > 0; }

		Real InteriorAngle() const { return (_n - 2) * Constants::PI / _n; }
		Real ExteriorAngle() const { return 2.0 * Constants::PI / _n; }
		Real CentralAngle() const { return 2.0 * Constants::PI / _n; }

		Real Perimeter() const { return _n * _sideLength; }

		Real Area() const { return 0.25 * _n * _sideLength * _sideLength / tan(Constants::PI / _n); }

		// Apothem (distance from center to midpoint of side)
		Real Apothem() const { return _sideLength / (2.0 * tan(Constants::PI / _n)); }

		// Circumradius (distance from center to vertex)
		Real Circumradius() const { return _sideLength / (2.0 * sin(Constants::PI / _n)); }

		// Inradius = apothem
		Real Inradius() const { return Apothem(); }

		Circle InscribedCircle() const { return Circle(Inradius()); }
		Circle CircumscribedCircle() const { return Circle(Circumradius()); }

		// Factory methods
		static RegularPolygon FromCircumradius(int n, Real R) {
			Real side = 2.0 * R * sin(Constants::PI / n);
			return RegularPolygon(n, side);
		}

		static RegularPolygon FromInradius(int n, Real r) {
			Real side = 2.0 * r * tan(Constants::PI / n);
			return RegularPolygon(n, side);
		}

		static RegularPolygon FromArea(int n, Real area) {
			Real side = sqrt(4.0 * area * tan(Constants::PI / n) / n);
			return RegularPolygon(n, side);
		}

		// Named polygons
		static RegularPolygon EquilateralTriangle(Real side) { return RegularPolygon(3, side); }
		static RegularPolygon Square(Real side) { return RegularPolygon(4, side); }
		static RegularPolygon Pentagon(Real side) { return RegularPolygon(5, side); }
		static RegularPolygon Hexagon(Real side) { return RegularPolygon(6, side); }
		static RegularPolygon Heptagon(Real side) { return RegularPolygon(7, side); }
		static RegularPolygon Octagon(Real side) { return RegularPolygon(8, side); }
		static RegularPolygon Nonagon(Real side) { return RegularPolygon(9, side); }
		static RegularPolygon Decagon(Real side) { return RegularPolygon(10, side); }
		static RegularPolygon Dodecagon(Real side) { return RegularPolygon(12, side); }
	};

	/// @brief Rectangle defined by width and height (coordinate-free)

	class Rectangle {
	private:
		Real _width;
		Real _height;

	public:
		Real Width() const { return _width; }
		Real& Width() { return _width; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		Rectangle()
			: _width(0.0)
			, _height(0.0) {}
		Rectangle(Real width, Real height)
			: _width(width)
			, _height(height) {}

		bool IsValid() const { return _width > 0 && _height > 0; }
		bool IsSquare(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_width - _height) < eps; }

		Real Area() const { return _width * _height; }
		Real Perimeter() const { return 2.0 * (_width + _height); }
		Real Diagonal() const { return sqrt(_width * _width + _height * _height); }

		// Aspect ratio (width/height)
		Real AspectRatio() const { return _width / _height; }

		// Inscribed/circumscribed circles
		Real InscribedCircleRadius() const { return std::min(_width, _height) / 2.0; }
		Real CircumscribedCircleRadius() const { return Diagonal() / 2.0; }

		static Rectangle Square(Real side) { return Rectangle(side, side); }
		static Rectangle GoldenRectangle(Real width) { return Rectangle(width, width / Constants::GoldenRatio); }
		static Rectangle FromDiagonalAndRatio(Real diagonal, Real ratio) {
			Real h = diagonal / sqrt(1.0 + ratio * ratio);
			Real w = h * ratio;
			return Rectangle(w, h);
		}
	};

	/// @brief Parallelogram defined by two sides and included angle

	class Parallelogram {
	private:
		Real _a;	 // one pair of parallel sides
		Real _b;	 // other pair of parallel sides
		Real _angle; // included angle in radians

	public:
		Real SideA() const { return _a; }
		Real& SideA() { return _a; }
		Real SideB() const { return _b; }
		Real& SideB() { return _b; }
		Real Angle() const { return _angle; }
		Real& Angle() { return _angle; }
		Real AngleDegrees() const { return _angle * 180.0 / Constants::PI; }

		Parallelogram()
			: _a(0.0)
			, _b(0.0)
			, _angle(0.0) {}
		Parallelogram(Real a, Real b, Real angle)
			: _a(a)
			, _b(b)
			, _angle(angle) {}

		bool IsValid() const { return _a > 0 && _b > 0 && _angle > 0 && _angle < Constants::PI; }
		bool IsRectangle(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_angle - Constants::PI / 2) < eps; }
		bool IsRhombus(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) < eps; }
		bool IsSquare(Real eps = Defaults::ShapePropertyTolerance) const { return IsRectangle(eps) && IsRhombus(eps); }

		Real Area() const { return _a * _b * sin(_angle); }
		Real Perimeter() const { return 2.0 * (_a + _b); }

		// Heights
		Real HeightToA() const { return _b * sin(_angle); }
		Real HeightToB() const { return _a * sin(_angle); }

		// Diagonals (using law of cosines)
		Real DiagonalP() const { return sqrt(_a * _a + _b * _b - 2 * _a * _b * cos(_angle)); }
		Real DiagonalQ() const { return sqrt(_a * _a + _b * _b + 2 * _a * _b * cos(_angle)); }

		// The two angles
		Real AcuteAngle() const { return std::min(_angle, Constants::PI - _angle); }
		Real ObtuseAngle() const { return std::max(_angle, Constants::PI - _angle); }

		static Parallelogram FromDiagonals(Real p, Real q, Real angleBetween) {
			// Diagonals bisect each other; use parallelogram law
			Real a = 0.5 * sqrt(p * p + q * q + 2 * p * q * cos(angleBetween));
			Real b = 0.5 * sqrt(p * p + q * q - 2 * p * q * cos(angleBetween));
			Real angle = acos((a * a + b * b - 0.25 * p * p) / (2 * a * b));
			return Parallelogram(a, b, angle);
		}
	};

	/// @brief Rhombus defined by side length and one diagonal (or both diagonals)

	class Rhombus {
	private:
		Real _side;
		Real _d1; // first diagonal
		Real _d2; // second diagonal

	public:
		Real Side() const { return _side; }
		Real& Side() { return _side; }
		Real Diagonal1() const { return _d1; }
		Real& Diagonal1() { return _d1; }
		Real Diagonal2() const { return _d2; }
		Real& Diagonal2() { return _d2; }

		Rhombus()
			: _side(0.0)
			, _d1(0.0)
			, _d2(0.0) {}

		// From diagonals (diagonals of rhombus are perpendicular bisectors)
		Rhombus(Real d1, Real d2)
			: _d1(d1)
			, _d2(d2) {
			_side = sqrt(d1 * d1 + d2 * d2) / 2.0;
		}

		static Rhombus FromSideAndDiagonal(Real side, Real diagonal) {
			Real halfD1 = diagonal / 2.0;
			Real halfD2 = sqrt(side * side - halfD1 * halfD1);
			return Rhombus(diagonal, 2.0 * halfD2);
		}

		static Rhombus FromSideAndAngle(Real side, Real angle) {
			Real d1 = 2.0 * side * sin(angle / 2.0);
			Real d2 = 2.0 * side * cos(angle / 2.0);
			return Rhombus(d1, d2);
		}

		bool IsValid() const { return _side > 0 && _d1 > 0 && _d2 > 0; }
		bool IsSquare(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_d1 - _d2) < eps; }

		Real Area() const { return 0.5 * _d1 * _d2; }
		Real Perimeter() const { return 4.0 * _side; }

		// Angles (acute and obtuse)
		Real AcuteAngle() const { return 2.0 * atan(std::min(_d1, _d2) / std::max(_d1, _d2)); }
		Real ObtuseAngle() const { return Constants::PI - AcuteAngle(); }

		// Height (perpendicular distance between parallel sides)
		Real Height() const { return Area() / _side; }

		// Inscribed circle (rhombus has incircle tangent to all sides)
		Real Inradius() const { return (_d1 * _d2) / (2.0 * sqrt(_d1 * _d1 + _d2 * _d2)); }
		Circle InscribedCircle() const { return Circle(Inradius()); }
	};

	/// @brief Trapezoid defined by parallel sides and height

	class Trapezoid {
	private:
		Real _a;	  // one parallel side
		Real _b;	  // other parallel side
		Real _height; // perpendicular distance between parallel sides

	public:
		Real ParallelSideA() const { return _a; }
		Real& ParallelSideA() { return _a; }
		Real ParallelSideB() const { return _b; }
		Real& ParallelSideB() { return _b; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		Trapezoid()
			: _a(0.0)
			, _b(0.0)
			, _height(0.0) {}
		Trapezoid(Real a, Real b, Real height)
			: _a(a)
			, _b(b)
			, _height(height) {}

		bool IsValid() const { return _a > 0 && _b > 0 && _height > 0; }
		bool IsParallelogram(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_a - _b) < eps; }

		Real Area() const { return 0.5 * (_a + _b) * _height; }

		// Median (midsegment) - line connecting midpoints of non-parallel sides
		Real Median() const { return 0.5 * (_a + _b); }

		// For isosceles trapezoid with known leg length
		static Trapezoid Isosceles(Real base, Real top, Real leg) {
			Real height = sqrt(leg * leg - 0.25 * POW2(base - top));
			return Trapezoid(base, top, height);
		}
	};

	//=============================================================================
	// 3D PURE GEOMETRIC SHAPES
	//=============================================================================

	/// @brief Sphere defined by radius (coordinate-free pure geometry)
	/// Note: Named SphereGeom to avoid conflict with Surfaces::Sphere parametric surface.

	class SphereGeom {
	private:
		Real _radius;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Diameter() const { return 2.0 * _radius; }

		SphereGeom()
			: _radius(0.0) {}
		explicit SphereGeom(Real radius)
			: _radius(radius) {}

		bool IsValid() const { return _radius > 0; }

		Real Volume() const { return (4.0 / 3.0) * Constants::PI * _radius * _radius * _radius; }
		Real SurfaceArea() const { return 4.0 * Constants::PI * _radius * _radius; }

		// Great circle (equator)
		Circle GreatCircle() const { return Circle(_radius); }

		// Spherical cap for given height h
		Real CapArea(Real h) const { return 2.0 * Constants::PI * _radius * h; }
		Real CapVolume(Real h) const { return Constants::PI * h * h * (3.0 * _radius - h) / 3.0; }

		// Spherical zone (between two parallel planes)
		Real ZoneArea(Real h) const { return 2.0 * Constants::PI * _radius * h; }

		static SphereGeom FromVolume(Real vol) { return SphereGeom(cbrt(3.0 * vol / (4.0 * Constants::PI))); }
		static SphereGeom FromSurfaceArea(Real area) { return SphereGeom(sqrt(area / (4.0 * Constants::PI))); }
		static SphereGeom Circumscribed(const Rectangle& rect, Real depth) {
			Real d = sqrt(rect.Width() * rect.Width() + rect.Height() * rect.Height() + depth * depth);
			return SphereGeom(d / 2.0);
		}
	};

	/// @brief CylinderSurface defined by radius and height (coordinate-free pure geometry)
	/// Note: Named CylinderGeom to avoid conflict with Surfaces::CylinderSurface parametric surface.

	class CylinderGeom {
	private:
		Real _radius;
		Real _height;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }
		Real Diameter() const { return 2.0 * _radius; }

		CylinderGeom()
			: _radius(0.0)
			, _height(0.0) {}
		CylinderGeom(Real radius, Real height)
			: _radius(radius)
			, _height(height) {}

		bool IsValid() const { return _radius > 0 && _height > 0; }

		Real Volume() const { return Constants::PI * _radius * _radius * _height; }

		Real LateralArea() const { return 2.0 * Constants::PI * _radius * _height; }
		Real BaseArea() const { return Constants::PI * _radius * _radius; }
		Real SurfaceArea() const { return LateralArea() + 2.0 * BaseArea(); }

		Circle Base() const { return Circle(_radius); }

		static CylinderGeom FromVolume(Real volume, Real radius) {
			Real h = volume / (Constants::PI * radius * radius);
			return CylinderGeom(radius, h);
		}
	};

	/// @brief Cone defined by base radius and height (coordinate-free pure geometry)
	/// Note: Named ConeGeom to avoid conflict with Surfaces::Cone parametric surface.

	class ConeGeom {
	private:
		Real _radius;
		Real _height;

	public:
		Real Radius() const { return _radius; }
		Real& Radius() { return _radius; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		ConeGeom()
			: _radius(0.0)
			, _height(0.0) {}
		ConeGeom(Real radius, Real height)
			: _radius(radius)
			, _height(height) {}

		bool IsValid() const { return _radius > 0 && _height > 0; }

		Real SlantHeight() const { return sqrt(_radius * _radius + _height * _height); }
		Real Volume() const { return Constants::PI * _radius * _radius * _height / 3.0; }

		Real LateralArea() const { return Constants::PI * _radius * SlantHeight(); }
		Real BaseArea() const { return Constants::PI * _radius * _radius; }
		Real SurfaceArea() const { return LateralArea() + BaseArea(); }

		// Half-angle at apex
		Real ApexAngle() const { return atan(_radius / _height); }

		Circle Base() const { return Circle(_radius); }

		static ConeGeom FromSlantHeight(Real radius, Real slant) {
			Real h = sqrt(slant * slant - radius * radius);
			return ConeGeom(radius, h);
		}
	};

	/// @brief Frustum (truncated cone) defined by two radii and height

	class Frustum {
	private:
		Real _r1; // bottom radius
		Real _r2; // top radius
		Real _height;

	public:
		Real BottomRadius() const { return _r1; }
		Real& BottomRadius() { return _r1; }
		Real TopRadius() const { return _r2; }
		Real& TopRadius() { return _r2; }
		Real Height() const { return _height; }
		Real& Height() { return _height; }

		Frustum()
			: _r1(0.0)
			, _r2(0.0)
			, _height(0.0) {}
		Frustum(Real r1, Real r2, Real height)
			: _r1(r1)
			, _r2(r2)
			, _height(height) {}

		bool IsValid() const { return _r1 > 0 && _r2 > 0 && _height > 0; }

		Real SlantHeight() const {
			Real dr = _r1 - _r2;
			return sqrt(dr * dr + _height * _height);
		}

		Real Volume() const { return Constants::PI * _height * (_r1 * _r1 + _r1 * _r2 + _r2 * _r2) / 3.0; }

		Real LateralArea() const { return Constants::PI * (_r1 + _r2) * SlantHeight(); }

		Real SurfaceArea() const { return LateralArea() + Constants::PI * (_r1 * _r1 + _r2 * _r2); }

		Circle BottomBase() const { return Circle(_r1); }
		Circle TopBase() const { return Circle(_r2); }
	};

	/// @brief Tetrahedron defined by six edge lengths (coordinate-free)
	/// Vertices: A, B, C, D
	/// Edges: AB=a, AC=b, AD=c, BC=d, BD=e, CD=f

	class Tetrahedron {
	private:
		Real _ab, _ac, _ad; // edges from vertex A
		Real _bc, _bd, _cd; // edges opposite to edges from A

	public:
		Real AB() const { return _ab; }
		Real& AB() { return _ab; }
		Real AC() const { return _ac; }
		Real& AC() { return _ac; }
		Real AD() const { return _ad; }
		Real& AD() { return _ad; }
		Real BC() const { return _bc; }
		Real& BC() { return _bc; }
		Real BD() const { return _bd; }
		Real& BD() { return _bd; }
		Real CD() const { return _cd; }
		Real& CD() { return _cd; }

		Tetrahedron()
			: _ab(0)
			, _ac(0)
			, _ad(0)
			, _bc(0)
			, _bd(0)
			, _cd(0) {}
		Tetrahedron(Real ab, Real ac, Real ad, Real bc, Real bd, Real cd)
			: _ab(ab)
			, _ac(ac)
			, _ad(ad)
			, _bc(bc)
			, _bd(bd)
			, _cd(cd) {}

		// Regular tetrahedron (all edges equal)
		static Tetrahedron Regular(Real edge) { return Tetrahedron(edge, edge, edge, edge, edge, edge); }

		bool IsRegular(Real eps = Defaults::ShapePropertyTolerance) const {
			return std::abs(_ab - _ac) < eps && std::abs(_ab - _ad) < eps && std::abs(_ab - _bc) < eps && std::abs(_ab - _bd) < eps &&
				   std::abs(_ab - _cd) < eps;
		}

		// Volume using Cayley-Menger determinant
		Real Volume() const {
			Real a2 = _ab * _ab, b2 = _ac * _ac, c2 = _ad * _ad;
			Real d2 = _bc * _bc, e2 = _bd * _bd, f2 = _cd * _cd;

			// Cayley-Menger determinant / 288
			Real term1 = a2 * f2 * (b2 + c2 + d2 + e2 - a2 - f2);
			Real term2 = b2 * e2 * (a2 + c2 + d2 + f2 - b2 - e2);
			Real term3 = c2 * d2 * (a2 + b2 + e2 + f2 - c2 - d2);
			Real term4 = -a2 * b2 * f2 - a2 * c2 * e2 - b2 * c2 * d2;
			Real term5 = -d2 * e2 * f2;

			Real det = term1 + term2 + term3 + term4 + term5;
			return sqrt(std::abs(det)) / 12.0;
		}

		// Surface area (sum of four triangular faces)
		Real SurfaceArea() const {
			Triangle abc(_ab, _ac, _bc); // face ABC
			Triangle abd(_ab, _ad, _bd); // face ABD
			Triangle acd(_ac, _ad, _cd); // face ACD
			Triangle bcd(_bc, _bd, _cd); // face BCD
			return abc.Area() + abd.Area() + acd.Area() + bcd.Area();
		}

		// The four faces as triangles
		Triangle FaceABC() const { return Triangle(_ab, _ac, _bc); }
		Triangle FaceABD() const { return Triangle(_ab, _ad, _bd); }
		Triangle FaceACD() const { return Triangle(_ac, _ad, _cd); }
		Triangle FaceBCD() const { return Triangle(_bc, _bd, _cd); }

		// For regular tetrahedron
		Real Inradius() const { return 3.0 * Volume() / SurfaceArea(); }

		Real Circumradius() const {
			if (!IsRegular())
				return 0; // Only valid for regular
			return _ab * sqrt(6.0) / 4.0;
		}
	};

	/// @brief Spheroid (ellipsoid of revolution) - oblate or prolate

	class Spheroid {
	private:
		Real _equatorial; // equatorial radius (a)
		Real _polar;	  // polar radius (c)

	public:
		Real EquatorialRadius() const { return _equatorial; }
		Real& EquatorialRadius() { return _equatorial; }
		Real PolarRadius() const { return _polar; }
		Real& PolarRadius() { return _polar; }

		Spheroid()
			: _equatorial(0.0)
			, _polar(0.0) {}
		Spheroid(Real equatorial, Real polar)
			: _equatorial(equatorial)
			, _polar(polar) {}

		bool IsValid() const { return _equatorial > 0 && _polar > 0; }
		bool IsSphere(Real eps = Defaults::ShapePropertyTolerance) const { return std::abs(_equatorial - _polar) < eps; }
		bool IsOblate() const { return _equatorial > _polar; }	// flattened at poles (like Earth)
		bool IsProlate() const { return _polar > _equatorial; } // elongated at poles

		Real Volume() const { return (4.0 / 3.0) * Constants::PI * _equatorial * _equatorial * _polar; }

		// Flattening f = (a - c) / a
		Real Flattening() const { return (_equatorial - _polar) / _equatorial; }

		// Eccentricity
		Real Eccentricity() const {
			if (IsOblate())
				return sqrt(1.0 - (_polar * _polar) / (_equatorial * _equatorial));
			else
				return sqrt(1.0 - (_equatorial * _equatorial) / (_polar * _polar));
		}

		// Surface area (exact formula involves elliptic integrals, using approximation)
		Real SurfaceArea() const {
			if (IsSphere())
				return 4.0 * Constants::PI * _equatorial * _equatorial;

			Real a = _equatorial, c = _polar;
			if (IsOblate()) {
				Real e = Eccentricity();
				return 2.0 * Constants::PI * a * a * (1.0 + (1.0 - e * e) / e * atanh(e));
			} else // Prolate
			{
				Real e = Eccentricity();
				return 2.0 * Constants::PI * a * a * (1.0 + c / (a * e) * asin(e));
			}
		}

		static Spheroid Earth() {
			// WGS84 ellipsoid
			return Spheroid(6378137.0, 6356752.3142);
		}
	};

	/// @brief Torus defined by major and minor radii (coordinate-free pure geometry)
	/// Note: Named TorusGeom to avoid conflict with Surfaces::Torus parametric surface.

	class TorusGeom {
	private:
		Real _R; // major radius (center of tube to center of torus)
		Real _r; // minor radius (radius of tube)

	public:
		Real MajorRadius() const { return _R; }
		Real& MajorRadius() { return _R; }
		Real MinorRadius() const { return _r; }
		Real& MinorRadius() { return _r; }

		TorusGeom()
			: _R(0.0)
			, _r(0.0) {}
		TorusGeom(Real major, Real minor)
			: _R(major)
			, _r(minor) {}

		bool IsValid() const { return _R > 0 && _r > 0; }
		bool IsRingTorus() const { return _R > _r; }	// donut shape, hole in middle
		bool IsHornTorus() const { return _R == _r; }	// tangent to axis
		bool IsSpindleTorus() const { return _R < _r; } // self-intersecting

		Real Volume() const { return 2.0 * Constants::PI * Constants::PI * _R * _r * _r; }
		Real SurfaceArea() const { return 4.0 * Constants::PI * Constants::PI * _R * _r; }

		// Inner and outer radii (for ring torus)
		Real InnerRadius() const { return _R - _r; }
		Real OuterRadius() const { return _R + _r; }

		// Cross-section
		Circle TubeCrossSection() const { return Circle(_r); }
	};

	//=============================================================================
	// TYPE ALIASES
	//=============================================================================

	/// @brief Alias for Point2Cartesian
	typedef Point2Cartesian Pnt2Cart;
	/// @brief Alias for Point2Polar
	typedef Point2Polar Pnt2Pol;
	/// @brief Alias for Point3Cartesian
	typedef Point3Cartesian Pnt3Cart;
	/// @brief Alias for Point3Spherical
	typedef Point3Spherical Pnt3Sph;
	/// @brief Alias for Point3Cylindrical
	typedef Point3Cylindrical Pnt3Cyl;
} // namespace MML
#endif
