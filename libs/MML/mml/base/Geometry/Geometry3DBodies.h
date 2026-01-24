///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry3DBodies.h                                                  ///
///  Description: 3D solid bodies (Sphere, Box, CylinderSurface, Cone, Torus)                ///
///               Volume, surface area, intersection calculations                     ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////

/// @file Geometry3DBodies.h
/// @brief 3D solid body representations with geometric and spatial query operations.
/// This file provides a comprehensive hierarchy of 3D solid body classes for:
/// - **Bounding volumes**: BoundingSphere3D, Box3D (AABB)
/// - **Simple solids**: Cube3D, Sphere3D, Cylinder3D, Torus3D, Pyramid3D
/// - **Surface-based bodies**: BodyWithTriangleSurfaces, BodyWithRectSurfaces
/// - **Boundary-defined solids**: ISolidBodyWithBoundary for integration
/// ## Class Hierarchy
/// ```
/// IBody (interface)
/// ├── ISolidBodyWithBoundary - Bodies defined by boundary functions
/// │   ├── SolidBodyWithBoundary - Variable density
/// │   └── SolidBodyWithBoundaryConstDensity - Constant density
/// ├── BodyWithTriangleSurfaces - Triangulated mesh bodies
/// │   ├── CubeWithTriangles3D
/// │   ├── Cylinder3D
/// │   ├── Sphere3D
/// │   └── Pyramid3D, PyramidEquilateral3D
/// └── BodyWithRectSurfaces - Quad mesh bodies
/// ├── Cube3D
/// └── Torus3D
/// ```
/// ## Common Operations
/// All IBody implementations provide:
/// - Volume() - Analytic volume calculation
/// - SurfaceArea() - Analytic surface area
/// - GetCenter() - Geometric centroid
/// - GetBoundingBox() - Axis-aligned bounding box
/// - GetBoundingSphere() - Minimal bounding sphere
/// - IsInside(point) - Point containment test
/// ## Usage Examples
/// ```cpp
/// // Create a sphere at origin
/// Sphere3D sphere(2.0);  // Radius 2
/// std::cout << sphere.Volume() << std::endl;  // ~33.51
/// // Create a cylinder
/// Cylinder3D cyl(1.0, 3.0);  // R=1, H=3
/// if (cyl.IsInside(Pnt3Cart(0.5, 0.5, 1.0))) { ... }
/// // Bounding box operations
/// Box3D box = Box3D::FromCenterAndSize(Pnt3Cart(0,0,0), 2, 2, 2);
/// if (box.Intersects(sphere.GetBoundingBox())) { ... }
/// ```
/// @see Geometry3D.h for primitive 3D geometric objects
/// @see Geometry2D.h for 2D analogs


#if !defined MML_GEOMETRY_3D_BODIES_H
#define MML_GEOMETRY_3D_BODIES_H

// Standard headers - include what we use
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "mml/MMLBase.h"
#include "mml/MMLExceptions.h"

#include "mml/interfaces/IFunction.h"

#include "mml/base/BaseUtils.h"

#include "mml/base/VectorN.h"
#include "mml/base/VectorTypes.h"
#include "mml/base/Geometry/Geometry3D.h"

namespace MML {
	// Forward declaration
	class Box3D;

	/// @brief Bounding sphere for fast spatial queries and collision detection.
	/// A bounding sphere is defined by a center point and radius. While less tight-fitting
	/// than an AABB, sphere-sphere intersection tests are extremely fast (single distance
	/// comparison), making them ideal for broad-phase collision detection.
	/// @note Bounding spheres are rotation-invariant, unlike AABBs.

	class BoundingSphere3D {
	private:
		Pnt3Cart _center; ///< Center point of the sphere
		Real _radius;	  ///< Radius (must be non-negative)

	public:
		/// @name Constructors
		/// @{

		/// /** @brief Default constructor: unit sphere at origin. */

		BoundingSphere3D()
			: _center(0, 0, 0)
			, _radius(0) {}

		/// @brief Construct from center and radius.
		/// @param center Center point
		/// @param radius Sphere radius (must be ≥ 0)
		/// @throws ArgumentError if radius is negative

		BoundingSphere3D(const Pnt3Cart& center, Real radius)
			: _center(center)
			, _radius(radius) {
			if (radius < 0.0)
				throw ArgumentError("BoundingSphere3D: radius must be non-negative");
		}
		/// @}

		/// @name Accessors
		/// @{
		Pnt3Cart Center() const { return _center; }
		Real Radius() const { return _radius; }
		/// @}

		/// /** @brief Calculate sphere volume: V = 4/3 π r³ */

		Real Volume() const { return (4.0 / 3.0) * Constants::PI * _radius * _radius * _radius; }

		/// @brief Test if a point lies inside or on the sphere.
		/// @param pnt Point to test
		/// @return true if distance from center ≤ radius

		bool Contains(const Pnt3Cart& pnt) const { return _center.Dist(pnt) <= _radius; }

		/// @brief Test intersection with another bounding sphere.
		/// @param other The other sphere
		/// @return true if spheres overlap or touch

		bool Intersects(const BoundingSphere3D& other) const {
			Real centerDist = _center.Dist(other._center);
			return centerDist <= (_radius + other._radius);
		}

		/// @brief Expand sphere to include a point.
		/// @param pnt Point to include
		/// @note Only increases radius; center remains fixed.

		void ExpandToInclude(const Pnt3Cart& pnt) {
			Real dist = _center.Dist(pnt);
			if (dist > _radius)
				_radius = dist;
		}

		std::string ToString() const {
			std::ostringstream oss;
			oss << "BoundingSphere3D[Center=(" << _center.X() << "," << _center.Y() << "," << _center.Z() << ")"
				<< ", Radius=" << _radius << "]";
			return oss.str();
		}
	};

	/// @brief Axis-Aligned Bounding Box (AABB) for 3D spatial queries.
	/// An AABB is defined by its minimum and maximum corner points, with edges
	/// parallel to the coordinate axes. AABBs provide:
	/// - Fast intersection tests (separating axis theorem)
	/// - Tight bounds for axis-aligned geometry
	/// - Efficient spatial partitioning (octrees, BVH)
	/// ## Factory Methods
	/// - FromCenterAndSize() - From center point and dimensions
	/// - FromCenterAndHalfExtents() - From center and half-sizes
	/// - FromPoints() - Minimal box containing point set
	/// - UnitBox(), CenteredUnitCube() - Standard unit boxes
	/// @note Coordinates are automatically normalized (min ≤ max) on construction.

	class Box3D {
	private:
		Pnt3Cart _min; ///< Minimum corner (smallest x, y, z)
		Pnt3Cart _max; ///< Maximum corner (largest x, y, z)

	public:
		/// @name Constructors
		/// @{

		/// /** @brief Default constructor: unit cube [0,1]³. */

		Box3D()
			: _min(0, 0, 0)
			, _max(1, 1, 1) {}

		/// @brief Construct from min/max corner points.
		/// @param min Minimum corner point
		/// @param max Maximum corner point
		/// @note Automatically normalizes if min > max in any dimension.

		Box3D(const Pnt3Cart& min, const Pnt3Cart& max)
			: _min(min)
			, _max(max) {
			Normalize();
		}

		/// @brief Construct from explicit coordinates.
		/// @param minX,minY,minZ Minimum corner coordinates
		/// @param maxX,maxY,maxZ Maximum corner coordinates

		Box3D(Real minX, Real minY, Real minZ, Real maxX, Real maxY, Real maxZ)
			: _min(minX, minY, minZ)
			, _max(maxX, maxY, maxZ) {
			Normalize();
		}
		/// @}

		/// @name Factory Methods
		/// @{

		/// @brief Create box from center point and full dimensions.
		/// @param center Center point of the box
		/// @param width Size in X direction
		/// @param height Size in Y direction
		/// @param depth Size in Z direction

		static Box3D FromCenterAndSize(const Pnt3Cart& center, Real width, Real height, Real depth) {
			Real halfW = width / 2;
			Real halfH = height / 2;
			Real halfD = depth / 2;
			return Box3D(center.X() - halfW, center.Y() - halfH, center.Z() - halfD, center.X() + halfW, center.Y() + halfH,
						 center.Z() + halfD);
		}

		/// /** @brief Create box from center and half-extents (scalars). */

		static Box3D FromCenterAndHalfExtents(const Pnt3Cart& center, Real halfWidth, Real halfHeight, Real halfDepth) {
			return Box3D(center.X() - halfWidth, center.Y() - halfHeight, center.Z() - halfDepth, center.X() + halfWidth,
						 center.Y() + halfHeight, center.Z() + halfDepth);
		}

		/// /** @brief Create box from center and half-extents vector. */

		static Box3D FromCenterAndHalfExtents(const Pnt3Cart& center, const Vec3Cart& halfExtents) {
			return Box3D(center.X() - halfExtents.X(), center.Y() - halfExtents.Y(), center.Z() - halfExtents.Z(),
						 center.X() + halfExtents.X(), center.Y() + halfExtents.Y(), center.Z() + halfExtents.Z());
		}

		/// @brief Create minimal AABB containing a set of points.
		/// @param points Vector of points to bound
		/// @throws GeometryError if points is empty

		static Box3D FromPoints(const std::vector<Pnt3Cart>& points) {
			if (points.empty())
				throw GeometryError("Box3D::FromPoints - empty point set");

			Real minX = points[0].X(), maxX = points[0].X();
			Real minY = points[0].Y(), maxY = points[0].Y();
			Real minZ = points[0].Z(), maxZ = points[0].Z();

			for (size_t i = 1; i < points.size(); ++i) {
				minX = std::min(minX, points[i].X());
				maxX = std::max(maxX, points[i].X());
				minY = std::min(minY, points[i].Y());
				maxY = std::max(maxY, points[i].Y());
				minZ = std::min(minZ, points[i].Z());
				maxZ = std::max(maxZ, points[i].Z());
			}

			return Box3D(minX, minY, minZ, maxX, maxY, maxZ);
		}

		/// /** @brief Unit box [0,1]³. */

		static Box3D UnitBox() { return Box3D(0, 0, 0, 1, 1, 1); }

		/// /** @brief Unit cube [0,1]³ (alias for UnitBox). */

		static Box3D UnitCube() { return Box3D(0, 0, 0, 1, 1, 1); }

		/// /** @brief Centered unit cube [-0.5, 0.5]³. */

		static Box3D CenteredUnitCube() { return Box3D(-0.5, -0.5, -0.5, 0.5, 0.5, 0.5); }
		/// @}

		/// /** @brief Ensure min ≤ max in all dimensions (swaps if needed). */

		void Normalize() {
			if (_min.X() > _max.X())
				std::swap(_min.X(), _max.X());
			if (_min.Y() > _max.Y())
				std::swap(_min.Y(), _max.Y());
			if (_min.Z() > _max.Z())
				std::swap(_min.Z(), _max.Z());
		}

		/// @name Accessors
		/// @{
		Pnt3Cart Min() const { return _min; }
		Pnt3Cart& Min() { return _min; }
		Pnt3Cart Max() const { return _max; }
		Pnt3Cart& Max() { return _max; }

		Real MinX() const { return _min.X(); }
		Real MinY() const { return _min.Y(); }
		Real MinZ() const { return _min.Z(); }
		Real MaxX() const { return _max.X(); }
		Real MaxY() const { return _max.Y(); }
		Real MaxZ() const { return _max.Z(); }
		/// @}

		/// @name Dimensions
		/// @{
		Real Width() const { return _max.X() - _min.X(); }	///< Size in X direction
		Real Height() const { return _max.Y() - _min.Y(); } ///< Size in Y direction
		Real Depth() const { return _max.Z() - _min.Z(); }	///< Size in Z direction
		Vec3Cart Size() const { return Vec3Cart(Width(), Height(), Depth()); }
		Vec3Cart HalfExtents() const { return Vec3Cart(Width() / 2, Height() / 2, Depth() / 2); }
		Real Diagonal() const { return std::sqrt(Width() * Width() + Height() * Height() + Depth() * Depth()); }
		/// @}

		/// @name Geometric Properties
		/// @{

		/// /** @brief Calculate box volume: V = W × H × D */

		Real Volume() const { return Width() * Height() * Depth(); }
		/// /** @brief Calculate surface area: A = 2(WH + HD + DW) */

		Real SurfaceArea() const { return 2 * (Width() * Height() + Height() * Depth() + Depth() * Width()); }

		/// /** @brief Get the center point of the box. */

		Pnt3Cart Center() const { return Pnt3Cart((_min.X() + _max.X()) / 2, (_min.Y() + _max.Y()) / 2, (_min.Z() + _max.Z()) / 2); }
		/// @}

		/// @name Corner Access
		/// @{
		/// /** @brief Get corner at (minX, minY, minZ). */

		Pnt3Cart Corner000() const { return _min; }
		Pnt3Cart Corner100() const { return Pnt3Cart(_max.X(), _min.Y(), _min.Z()); }
		Pnt3Cart Corner010() const { return Pnt3Cart(_min.X(), _max.Y(), _min.Z()); }
		Pnt3Cart Corner110() const { return Pnt3Cart(_max.X(), _max.Y(), _min.Z()); }
		Pnt3Cart Corner001() const { return Pnt3Cart(_min.X(), _min.Y(), _max.Z()); }
		Pnt3Cart Corner101() const { return Pnt3Cart(_max.X(), _min.Y(), _max.Z()); }
		Pnt3Cart Corner011() const { return Pnt3Cart(_min.X(), _max.Y(), _max.Z()); }
		/// /** @brief Get corner at (maxX, maxY, maxZ). */

		Pnt3Cart Corner111() const { return _max; }

		/// /** @brief Get all 8 corners as a vector. */

		std::vector<Pnt3Cart> Corners() const {
			return {Corner000(), Corner100(), Corner010(), Corner110(), Corner001(), Corner101(), Corner011(), Corner111()};
		}
		/// @}

		/// @name Spatial Queries
		/// @{

		/// @brief Test if a point is inside or on the box boundary.
		/// @param p Point to test
		/// @param epsilon Tolerance for boundary tests

		bool Contains(const Pnt3Cart& p, Real epsilon = Constants::GEOMETRY_EPSILON) const {
			return p.X() >= _min.X() - epsilon && p.X() <= _max.X() + epsilon && p.Y() >= _min.Y() - epsilon &&
				   p.Y() <= _max.Y() + epsilon && p.Z() >= _min.Z() - epsilon && p.Z() <= _max.Z() + epsilon;
		}

		/// @brief Test if another box is fully contained within this box.
		/// @param other Box to test
		/// @param epsilon Tolerance for boundary tests

		bool Contains(const Box3D& other, Real epsilon = Constants::GEOMETRY_EPSILON) const {
			return other._min.X() >= _min.X() - epsilon && other._max.X() <= _max.X() + epsilon && other._min.Y() >= _min.Y() - epsilon &&
				   other._max.Y() <= _max.Y() + epsilon && other._min.Z() >= _min.Z() - epsilon && other._max.Z() <= _max.Z() + epsilon;
		}

		/// @brief Calculate distance from a point to the box surface.
		/// @param p Point to measure from
		/// @return 0 if inside, positive distance otherwise

		Real DistanceToPoint(const Pnt3Cart& p) const {
			Real dx = std::max({_min.X() - p.X(), REAL(0.0), p.X() - _max.X()});
			Real dy = std::max({_min.Y() - p.Y(), REAL(0.0), p.Y() - _max.Y()});
			Real dz = std::max({_min.Z() - p.Z(), REAL(0.0), p.Z() - _max.Z()});
			return std::sqrt(dx * dx + dy * dy + dz * dz);
		}

		/// @brief Find the closest point on the box to a given point.
		/// @param p External point
		/// @return Closest point on or inside the box

		Pnt3Cart ClosestPoint(const Pnt3Cart& p) const {
			return Pnt3Cart(std::clamp(p.X(), _min.X(), _max.X()), std::clamp(p.Y(), _min.Y(), _max.Y()),
							std::clamp(p.Z(), _min.Z(), _max.Z()));
		}

		/// @brief Test if two boxes overlap.
		/// @param other Box to test against
		/// @return true if boxes intersect (including touching)

		bool Intersects(const Box3D& other) const {
			return _min.X() <= other._max.X() && _max.X() >= other._min.X() && _min.Y() <= other._max.Y() && _max.Y() >= other._min.Y() &&
				   _min.Z() <= other._max.Z() && _max.Z() >= other._min.Z();
		}
		/// @}

		/// @name Set Operations
		/// @{

		/// @brief Compute intersection of two boxes.
		/// @param other Box to intersect with
		/// @return Intersection box, or empty box (0,0,0,0,0,0) if disjoint

		Box3D Intersection(const Box3D& other) const {
			Real minX = std::max(_min.X(), other._min.X());
			Real minY = std::max(_min.Y(), other._min.Y());
			Real minZ = std::max(_min.Z(), other._min.Z());
			Real maxX = std::min(_max.X(), other._max.X());
			Real maxY = std::min(_max.Y(), other._max.Y());
			Real maxZ = std::min(_max.Z(), other._max.Z());

			if (minX > maxX || minY > maxY || minZ > maxZ)
				return Box3D(0, 0, 0, 0, 0, 0); // Empty box

			return Box3D(minX, minY, minZ, maxX, maxY, maxZ);
		}

		/// @brief Compute union (smallest enclosing box) of two boxes.
		/// @param other Box to merge with
		/// @return Minimal AABB containing both boxes

		Box3D Union(const Box3D& other) const {
			return Box3D(std::min(_min.X(), other._min.X()), std::min(_min.Y(), other._min.Y()), std::min(_min.Z(), other._min.Z()),
						 std::max(_max.X(), other._max.X()), std::max(_max.Y(), other._max.Y()), std::max(_max.Z(), other._max.Z()));
		}

		/// @brief Expand box in-place to include a point.
		/// @param p Point to include

		void ExpandToInclude(const Pnt3Cart& p) {
			_min.X() = std::min(_min.X(), p.X());
			_min.Y() = std::min(_min.Y(), p.Y());
			_min.Z() = std::min(_min.Z(), p.Z());
			_max.X() = std::max(_max.X(), p.X());
			_max.Y() = std::max(_max.Y(), p.Y());
			_max.Z() = std::max(_max.Z(), p.Z());
		}

		/// @brief Create expanded copy with uniform margin.
		/// @param margin Distance to expand in all directions

		Box3D Expanded(Real margin) const {
			return Box3D(_min.X() - margin, _min.Y() - margin, _min.Z() - margin, _max.X() + margin, _max.Y() + margin, _max.Z() + margin);
		}
		/// @}

		/// @name Transformations & Utilities
		/// @{

		/// @brief Check if box is degenerate (zero volume in any dimension).
		/// @param epsilon Tolerance for near-zero dimension

		bool IsDegenerate(Real epsilon = Constants::GEOMETRY_EPSILON) const {
			return Width() < epsilon || Height() < epsilon || Depth() < epsilon;
		}

		/// @brief Create translated copy.
		/// @param v Translation vector

		Box3D Translated(const Vec3Cart& v) const { return Box3D(_min + v, _max + v); }

		/// @brief Create scaled copy (about center).
		/// @param factor Scale factor

		Box3D Scaled(Real factor) const {
			Pnt3Cart c = Center();
			Vec3Cart half = HalfExtents();
			return Box3D::FromCenterAndHalfExtents(c, half.X() * factor, half.Y() * factor, half.Z() * factor);
		}
		/// @}

		std::string ToString() const {
			std::ostringstream oss;
			oss << "Box3D[Min=(" << _min.X() << "," << _min.Y() << "," << _min.Z() << ")"
				<< ", Max=(" << _max.X() << "," << _max.Y() << "," << _max.Z() << ")"
				<< ", Size=(" << Width() << "×" << Height() << "×" << Depth() << ")]";
			return oss.str();
		}
	};

	/// @brief Abstract interface for 3D solid bodies.
	/// Defines the contract for all solid body representations in MML.
	/// Implementations provide geometric properties (volume, surface area),
	/// spatial queries (containment), and bounding volumes.

	class IBody {
	public:
		/// @name Geometric Properties
		/// @{
		virtual Real Volume() const = 0;		///< Total enclosed volume
		virtual Real SurfaceArea() const = 0;	///< Total surface area
		virtual Pnt3Cart GetCenter() const = 0; ///< Geometric centroid
		/// @}

		/// @name Bounding Volumes
		/// @{
		virtual Box3D GetBoundingBox() const = 0;				///< Axis-aligned bounding box
		virtual BoundingSphere3D GetBoundingSphere() const = 0; ///< Bounding sphere
		/// @}

		/// @name Spatial Queries
		/// @{

		/// @brief Test if a point lies inside the body.
		/// @param pnt Point to test
		/// @return true if point is strictly inside

		virtual bool IsInside(const Pnt3Cart& pnt) const = 0;
		/// @}

		virtual std::string ToString() const = 0;

		virtual ~IBody() = default;
	};

	/// @brief Solid body defined by boundary functions for numerical integration.
	/// This class represents a 3D solid defined by functional boundaries:
	/// - x ∈ [x1, x2]
	/// - y ∈ [y1(x), y2(x)]
	/// - z ∈ [z1(x,y), z2(x,y)]
	/// This representation is ideal for:
	/// - Volume integration (mass, center of mass)
	/// - Moment of inertia calculations
	/// - Bodies with variable density
	/// @note Volume/SurfaceArea require numerical integration via
	/// ContinuousMassMomentOfInertiaTensorCalculator.
	/// @see SolidBodyWithBoundary for variable density implementation
	/// @see SolidBodyWithBoundaryConstDensity for constant density

	class ISolidBodyWithBoundary : public IBody {
	public:
		Real _x1, _x2; ///< X-axis bounds

		Real (*_y1)(Real); ///< Lower Y bound as function of x
		Real (*_y2)(Real); ///< Upper Y bound as function of x

		Real (*_z1)(Real, Real); ///< Lower Z bound as function of (x, y)
		Real (*_z2)(Real, Real); ///< Upper Z bound as function of (x, y)

	public:
		/// @brief Construct body from boundary functions.
		/// @param x1,x2 X-axis bounds
		/// @param y1,y2 Y bounds as functions of x
		/// @param z1,z2 Z bounds as functions of (x, y)

		ISolidBodyWithBoundary(Real x1, Real x2, Real (*y1)(Real), Real (*y2)(Real), Real (*z1)(Real, Real), Real (*z2)(Real, Real))
			: _x1(x1)
			, _x2(x2)
			, _y1(y1)
			, _y2(y2)
			, _z1(z1)
			, _z2(z2) {}

		/// @brief Get density at a point inside the body.
		/// @param x Position vector (3D)
		/// @return Density at that position

		virtual Real getDensity(const VectorN<Real, 3>& x) const = 0;

		virtual bool IsInside(const Pnt3Cart& pnt) const override {
			const Real x = pnt.X();
			const Real y = pnt.Y();
			const Real z = pnt.Z();

			if (_x1 < x && x < _x2) {
				// check y bounds
				if (_y1(x) < y && y < _y2(x)) {
					// check z bounds
					if (_z1(x, y) < z && z < _z2(x, y)) {
						return true; // point is inside the solid body
					}
				}
			}
			return false;
		}

		// IBody interface - provide default implementations
		// These are primarily used for physics calculations, not geometric queries
		virtual Real Volume() const override {
			// Volume would require integration - not implemented for general case
			throw NotImplementedError("Volume() requires integration - use ContinuousMassMomentOfInertiaTensorCalculator for mass properties");
		}

		virtual Real SurfaceArea() const override {
			// Surface area would require integration - not implemented for general case
			throw NotImplementedError("SurfaceArea() requires integration - not implemented for general ISolidBodyWithBoundary");
		}

		virtual Pnt3Cart GetCenter() const override {
			// Return geometric center of the bounding box as approximation
			Real cx = (_x1 + _x2) / 2.0;
			Real cy = (_y1(cx) + _y2(cx)) / 2.0;
			Real cz = (_z1(cx, cy) + _z2(cx, cy)) / 2.0;
			return Pnt3Cart(cx, cy, cz);
		}

		virtual Box3D GetBoundingBox() const override {
			// For general case, we need to find min/max across the entire domain
			// This is an approximation - assumes boundaries are monotonic
			Real minY = std::min(_y1(_x1), _y1(_x2));
			Real maxY = std::max(_y2(_x1), _y2(_x2));

			Real midX = (_x1 + _x2) / 2.0;
			Real midY = (_y1(midX) + _y2(midX)) / 2.0;
			Real minZ = std::min(_z1(_x1, midY), std::min(_z1(_x2, midY), _z1(midX, minY)));
			Real maxZ = std::max(_z2(_x1, midY), std::max(_z2(_x2, midY), _z2(midX, maxY)));

			return Box3D(Pnt3Cart(_x1, minY, minZ), Pnt3Cart(_x2, maxY, maxZ));
		}

		virtual BoundingSphere3D GetBoundingSphere() const override {
			Pnt3Cart center = GetCenter();
			Box3D box = GetBoundingBox();

			// Use half the diagonal of bounding box as radius
			Real dx = box.Max().X() - box.Min().X();
			Real dy = box.Max().Y() - box.Min().Y();
			Real dz = box.Max().Z() - box.Min().Z();
			Real radius = 0.5 * std::sqrt(dx * dx + dy * dy + dz * dz);

			return BoundingSphere3D(center, radius);
		}

		virtual std::string ToString() const override {
			std::ostringstream oss;
			oss << "ISolidBodyWithBoundary[x∈[" << _x1 << "," << _x2 << "]]";
			return oss.str();
		}
	};

	/// @brief Solid body with variable density distribution.
	/// Extension of ISolidBodyWithBoundary where density varies spatially
	/// according to a user-provided function.

	class SolidBodyWithBoundary : public ISolidBodyWithBoundary {
		Real (*_density)(const VectorN<Real, 3>& x); ///< Density function
	public:
		/// @brief Construct with boundary functions and density function.

		SolidBodyWithBoundary(Real x1, Real x2, Real (*y1)(Real), Real (*y2)(Real), Real (*z1)(Real, Real), Real (*z2)(Real, Real),
							  Real (*density)(const VectorN<Real, 3>& x))
			: ISolidBodyWithBoundary(x1, x2, y1, y2, z1, z2)
			, _density(density) {}

		virtual Real getDensity(const VectorN<Real, 3>& x) const { return _density(x); }
	};

	/// @brief Solid body with uniform constant density.
	/// Simplified ISolidBodyWithBoundary for homogeneous materials.

	class SolidBodyWithBoundaryConstDensity : public ISolidBodyWithBoundary {
		Real _density; ///< Constant density value
	public:
		SolidBodyWithBoundaryConstDensity(Real x1, Real x2, Real (*y1)(Real), Real (*y2)(Real), Real (*z1)(Real, Real),
										  Real (*z2)(Real, Real), Real density)
			: ISolidBodyWithBoundary(x1, x2, y1, y2, z1, z2)
			, _density(density) {}

		virtual Real getDensity(const VectorN<Real, 3>& x) const { return _density; }
	};

	/// @brief Solid body defined by triangular surface mesh.
	/// Base class for bodies represented as a collection of Triangle3D faces.
	/// Used for mesh-based geometric representations that support:
	/// - Surface rendering
	/// - Surface integration
	/// - Ray casting (with appropriate algorithms)
	/// @note IBody methods throw by default; override in derived classes.

	class BodyWithTriangleSurfaces : public IBody {
	protected:
		std::vector<Triangle3D> _surfaces; ///< Triangle faces
	public:
		/// /** @brief Get the number of triangular faces. */

		int GetSurfaceCount() const { return _surfaces.size(); }

		/// @brief Access a triangle face by index.
		/// @param index Face index (0 to GetSurfaceCount()-1)
		/// @throws IndexError if index invalid

		const Triangle3D& GetSurface(int index) const {
			if (index < 0 || index >= GetSurfaceCount())
				throw IndexError("BodyWithTriangleSurfaces::GetSurface - index out of range");
			return _surfaces[index];
		}

		// IBody interface - to be implemented by derived classes
		Real Volume() const override { throw NotImplementedError("Volume() not implemented"); }
		Real SurfaceArea() const override { throw NotImplementedError("SurfaceArea() not implemented"); }
		Pnt3Cart GetCenter() const override { throw NotImplementedError("GetCenter() not implemented"); }
		Box3D GetBoundingBox() const override { throw NotImplementedError("GetBoundingBox() not implemented"); }
		BoundingSphere3D GetBoundingSphere() const override { throw NotImplementedError("GetBoundingSphere() not implemented"); }
		bool IsInside(const Pnt3Cart& pnt) const override { throw NotImplementedError("IsInside() not implemented"); }
		std::string ToString() const override { throw NotImplementedError("ToString() not implemented"); }
	};

	/// @brief Solid body defined by rectangular (quad) surface mesh.
	/// Base class for bodies represented as RectSurface3D faces.
	/// Commonly used for:
	/// - Box-shaped objects
	/// - Parametric surfaces (torus, etc.)
	/// - CAD-style representations
	/// @note IBody methods throw by default; override in derived classes.

	class BodyWithRectSurfaces : public IBody {
	protected:
		std::vector<RectSurface3D> _surfaces; ///< Rectangular faces

	public:
		int GetSurfaceCount() const { return static_cast<int>(_surfaces.size()); }
		const RectSurface3D& GetSurface(int index) const {
			if (index < 0 || index >= GetSurfaceCount())
				throw IndexError("BodyWithRectSurfaces::GetSurface - index out of range");
			return _surfaces[index];
		}

		// IBody interface - to be implemented by derived classes
		Real Volume() const override { throw NotImplementedError("Volume() not implemented"); }
		Real SurfaceArea() const override { throw NotImplementedError("SurfaceArea() not implemented"); }
		Pnt3Cart GetCenter() const override { throw NotImplementedError("GetCenter() not implemented"); }
		Box3D GetBoundingBox() const override { throw NotImplementedError("GetBoundingBox() not implemented"); }
		BoundingSphere3D GetBoundingSphere() const override { throw NotImplementedError("GetBoundingSphere() not implemented"); }
		bool IsInside(const Pnt3Cart& pnt) const override { throw NotImplementedError("IsInside() not implemented"); }
		std::string ToString() const override { throw NotImplementedError("ToString() not implemented"); }

		// TODO: isClosed() - cast rays from center of mass in all directions
		// and check if they hit at least one surface
	};

	/// @brief Composite solid made of multiple IBody components.
	/// Represents a solid that is the union of other solids.
	/// Point containment returns true if point is inside ANY component.
	/// @note For tight/watertight validation, compute flux through all surfaces.

	class ComposedSolidSurfaces3D {
	private:
		std::vector<IBody*> _solids; ///< Component bodies (not owned)

	public:
		ComposedSolidSurfaces3D() = default;
		ComposedSolidSurfaces3D(const std::vector<IBody*>& solids)
			: _solids(solids) {}

		void AddSolid(IBody* solid) { _solids.push_back(solid); }
		size_t GetSolidCount() const { return _solids.size(); }
		IBody* GetSolid(size_t index) { return _solids[index]; }
		const IBody* GetSolid(size_t index) const { return _solids[index]; }

		/// /** @brief Test if point is inside any component solid. */

		bool IsInside(const Pnt3Cart& pnt) const {
			for (const auto* solid : _solids) {
				if (solid && solid->IsInside(pnt))
					return true;
			}
			return false;
		}
	};

	/// @brief Axis-aligned cube with rectangular (quad) surface mesh.
	/// Represents a cube with 6 rectangular faces (RectSurface3D).
	/// The cube is axis-aligned with faces parallel to coordinate planes.
	/// @note Vertex ordering produces outward-facing normals.
	/// @see CubeWithTriangles3D for triangulated version
	/// @see Box3D for AABB representation

	class Cube3D : public BodyWithRectSurfaces {
		Real _a;		  ///< Side length
		Pnt3Cart _center; ///< Center point
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct cube centered at origin.
		/// @param a Side length

		Cube3D(Real a)
			: _a(a)
			, _center(0, 0, 0) {
			Pnt3Cart pnt1(a / 2, -a / 2, -a / 2);
			Pnt3Cart pnt2(a / 2, a / 2, -a / 2);
			Pnt3Cart pnt3(-a / 2, a / 2, -a / 2);
			Pnt3Cart pnt4(-a / 2, -a / 2, -a / 2);
			Pnt3Cart pnt5(a / 2, -a / 2, a / 2);
			Pnt3Cart pnt6(a / 2, a / 2, a / 2);
			Pnt3Cart pnt7(-a / 2, a / 2, a / 2);
			Pnt3Cart pnt8(-a / 2, -a / 2, a / 2);

			// Add all 6 faces
			_surfaces.push_back(RectSurface3D(pnt1, pnt4, pnt3, pnt2)); // lower side in xy plane
			_surfaces.push_back(RectSurface3D(pnt5, pnt6, pnt7, pnt8)); // upper side in xy plane
			_surfaces.push_back(RectSurface3D(pnt1, pnt2, pnt6, pnt5)); // front side in yz plane
			_surfaces.push_back(RectSurface3D(pnt4, pnt8, pnt7, pnt3)); // back side in yz plane
			_surfaces.push_back(RectSurface3D(pnt1, pnt5, pnt8, pnt4)); // left side in xz plane
			_surfaces.push_back(RectSurface3D(pnt2, pnt3, pnt7, pnt6)); // right side in xz plane
		}

		/// @brief Construct cube centered at specified point.
		/// @param a Side length
		/// @param center Center point of the cube

		Cube3D(Real a, const Pnt3Cart& center)
			: _a(a)
			, _center(center) {
			// Create 8 corner vertices centered at the given point
			Pnt3Cart pnt1(center.X() + a / 2, center.Y() - a / 2, center.Z() - a / 2);
			Pnt3Cart pnt2(center.X() + a / 2, center.Y() + a / 2, center.Z() - a / 2);
			Pnt3Cart pnt3(center.X() - a / 2, center.Y() + a / 2, center.Z() - a / 2);
			Pnt3Cart pnt4(center.X() - a / 2, center.Y() - a / 2, center.Z() - a / 2);
			Pnt3Cart pnt5(center.X() + a / 2, center.Y() - a / 2, center.Z() + a / 2);
			Pnt3Cart pnt6(center.X() + a / 2, center.Y() + a / 2, center.Z() + a / 2);
			Pnt3Cart pnt7(center.X() - a / 2, center.Y() + a / 2, center.Z() + a / 2);
			Pnt3Cart pnt8(center.X() - a / 2, center.Y() - a / 2, center.Z() + a / 2);

			// Add all 6 faces
			_surfaces.push_back(RectSurface3D(pnt1, pnt4, pnt3, pnt2)); // lower side in xy plane
			_surfaces.push_back(RectSurface3D(pnt5, pnt6, pnt7, pnt8)); // upper side in xy plane
			_surfaces.push_back(RectSurface3D(pnt1, pnt2, pnt6, pnt5)); // front side in yz plane
			_surfaces.push_back(RectSurface3D(pnt4, pnt8, pnt7, pnt3)); // back side in yz plane
			_surfaces.push_back(RectSurface3D(pnt1, pnt5, pnt8, pnt4)); // left side in xz plane
			_surfaces.push_back(RectSurface3D(pnt2, pnt3, pnt7, pnt6)); // right side in xz plane
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			Real half_a = _a / 2.0;
			return (pnt.X() >= _center.X() - half_a && pnt.X() <= _center.X() + half_a && pnt.Y() >= _center.Y() - half_a &&
					pnt.Y() <= _center.Y() + half_a && pnt.Z() >= _center.Z() - half_a && pnt.Z() <= _center.Z() + half_a);
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = a³ */

		Real Volume() const override { return _a * _a * _a; }

		/// /** @brief Surface area = 6a² */

		Real SurfaceArea() const override { return 6.0 * _a * _a; }

		Pnt3Cart GetCenter() const override { return _center; }

		Box3D GetBoundingBox() const override {
			Real half_a = _a / 2.0;
			Pnt3Cart min(_center.X() - half_a, _center.Y() - half_a, _center.Z() - half_a);
			Pnt3Cart max(_center.X() + half_a, _center.Y() + half_a, _center.Z() + half_a);
			return Box3D(min, max);
		}

		/// /** @brief Bounding sphere radius = (a√3)/2 (half space diagonal) */

		BoundingSphere3D GetBoundingSphere() const override {
			Real radius = _a * std::sqrt(3.0) / 2.0;
			return BoundingSphere3D(_center, radius);
		}

		std::string ToString() const override {
			std::ostringstream oss;
			oss << "Cube3D{Center=(" << _center.X() << ", " << _center.Y() << ", " << _center.Z() << "), Side=" << _a
				<< ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << "}";
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		/// /** @brief Get side length. */

		Real GetSide() const { return _a; }
		/// @}
	};

	/// @brief Axis-aligned cube with triangular surface mesh.
	/// Represents a cube with 12 triangular faces (2 per quad face).
	/// Triangle winding is CCW for outward-facing normals.
	/// @see Cube3D for quad-face version

	class CubeWithTriangles3D : public BodyWithTriangleSurfaces {
		Real _a;		  ///< Side length
		Pnt3Cart _center; ///< Center point
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct cube centered at origin.
		/// @param a Side length

		CubeWithTriangles3D(Real a)
			: _a(a)
			, _center(0, 0, 0) {
			Real h = a / 2.0;
			// 8 vertices of the cube
			Pnt3Cart p1(h, -h, -h);
			Pnt3Cart p2(h, h, -h);
			Pnt3Cart p3(-h, h, -h);
			Pnt3Cart p4(-h, -h, -h);
			Pnt3Cart p5(h, -h, h);
			Pnt3Cart p6(h, h, h);
			Pnt3Cart p7(-h, h, h);
			Pnt3Cart p8(-h, -h, h);

			// Each face: two triangles (CCW order for outward normals)
			// Bottom face (z = -h)
			_surfaces.emplace_back(p1, p4, p3);
			_surfaces.emplace_back(p1, p3, p2);

			// Top face (z = +h)
			_surfaces.emplace_back(p5, p6, p7);
			_surfaces.emplace_back(p5, p7, p8);

			// Front face (y = +h)
			_surfaces.emplace_back(p2, p3, p7);
			_surfaces.emplace_back(p2, p7, p6);

			// Back face (y = -h)
			_surfaces.emplace_back(p1, p5, p8);
			_surfaces.emplace_back(p1, p8, p4);

			// Left face (x = -h)
			_surfaces.emplace_back(p4, p8, p7);
			_surfaces.emplace_back(p4, p7, p3);

			// Right face (x = +h)
			_surfaces.emplace_back(p1, p2, p6);
			_surfaces.emplace_back(p1, p6, p5);
		}

		/// @brief Construct cube centered at specified point.
		/// @param a Side length
		/// @param center Center point of the cube

		CubeWithTriangles3D(Real a, const Pnt3Cart& center)
			: _a(a)
			, _center(center) {
			Real h = a / 2.0;
			// 8 vertices centered at _center
			Pnt3Cart p1(center.X() + h, center.Y() - h, center.Z() - h);
			Pnt3Cart p2(center.X() + h, center.Y() + h, center.Z() - h);
			Pnt3Cart p3(center.X() - h, center.Y() + h, center.Z() - h);
			Pnt3Cart p4(center.X() - h, center.Y() - h, center.Z() - h);
			Pnt3Cart p5(center.X() + h, center.Y() - h, center.Z() + h);
			Pnt3Cart p6(center.X() + h, center.Y() + h, center.Z() + h);
			Pnt3Cart p7(center.X() - h, center.Y() + h, center.Z() + h);
			Pnt3Cart p8(center.X() - h, center.Y() - h, center.Z() + h);

			// Each face: two triangles (CCW order for outward normals)
			// Bottom face (z = -h)
			_surfaces.emplace_back(p1, p4, p3);
			_surfaces.emplace_back(p1, p3, p2);

			// Top face (z = +h)
			_surfaces.emplace_back(p5, p6, p7);
			_surfaces.emplace_back(p5, p7, p8);

			// Front face (y = +h)
			_surfaces.emplace_back(p2, p3, p7);
			_surfaces.emplace_back(p2, p7, p6);

			// Back face (y = -h)
			_surfaces.emplace_back(p1, p5, p8);
			_surfaces.emplace_back(p1, p8, p4);

			// Left face (x = -h)
			_surfaces.emplace_back(p4, p8, p7);
			_surfaces.emplace_back(p4, p7, p3);

			// Right face (x = +h)
			_surfaces.emplace_back(p1, p2, p6);
			_surfaces.emplace_back(p1, p6, p5);
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			Real h = _a / 2.0;
			return (pnt.X() >= _center.X() - h && pnt.X() <= _center.X() + h && pnt.Y() >= _center.Y() - h && pnt.Y() <= _center.Y() + h &&
					pnt.Z() >= _center.Z() - h && pnt.Z() <= _center.Z() + h);
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = a³ */

		Real Volume() const override { return _a * _a * _a; }

		/// /** @brief Surface area = 6a² */

		Real SurfaceArea() const override { return 6.0 * _a * _a; }

		Pnt3Cart GetCenter() const override { return _center; }

		Box3D GetBoundingBox() const override {
			Real h = _a / 2.0;
			Pnt3Cart min(_center.X() - h, _center.Y() - h, _center.Z() - h);
			Pnt3Cart max(_center.X() + h, _center.Y() + h, _center.Z() + h);
			return Box3D(min, max);
		}

		/// /** @brief Bounding sphere radius = (a/2)√3 (corner distance) */

		BoundingSphere3D GetBoundingSphere() const override {
			Real radius = (_a / 2.0) * std::sqrt(3.0);
			return BoundingSphere3D(_center, radius);
		}

		std::string ToString() const override {
			std::ostringstream oss;
			oss << "CubeWithTriangles3D: Center=(" << _center.X() << ", " << _center.Y() << ", " << _center.Z() << ")"
				<< ", Side=" << _a << ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << ", Triangles=" << _surfaces.size();
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		/// /** @brief Get side length. */

		Real GetSide() const { return _a; }
		/// @}
	};

	/// @brief Torus (donut shape) with rectangular surface mesh.
	/// Parametric surface: (R + r·cos(v))·cos(u), (R + r·cos(v))·sin(u), r·sin(v)
	/// where R is major radius and r is minor (tube) radius.
	/// @note Formulas:
	/// - Volume = 2π²Rr²
	/// - Surface Area = 4π²Rr

	class Torus3D : public BodyWithRectSurfaces {
		Real _R;		  ///< Major radius (center to tube center)
		Real _r;		  ///< Minor radius (tube radius)
		Pnt3Cart _center; ///< Center of the torus
		int _numU;		  ///< Divisions around major circle
		int _numV;		  ///< Divisions around tube
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct torus centered at origin.
		/// @param R Major radius
		/// @param r Minor radius (tube)
		/// @param numU Divisions around major circle (default 20)
		/// @param numV Divisions around tube (default 12)

		Torus3D(Real R, Real r, int numU = 20, int numV = 12)
			: _R(R)
			, _r(r)
			, _center(0, 0, 0)
			, _numU(numU)
			, _numV(numV) {
			constructSurfaces();
		}

		/// @brief Construct torus centered at specified point.
		/// @param R Major radius
		/// @param r Minor radius (tube)
		/// @param center Center point
		/// @param numU Divisions around major circle (default 20)
		/// @param numV Divisions around tube (default 12)

		Torus3D(Real R, Real r, const Pnt3Cart& center, int numU = 20, int numV = 12)
			: _R(R)
			, _r(r)
			, _center(center)
			, _numU(numU)
			, _numV(numV) {
			constructSurfaces();
		}
		/// @}

		/// @name Surface Generation
		/// @{

		/// /** @brief Generate rectangular patches for the torus surface. */

		void constructSurfaces() {
			_surfaces.clear();
			Real du = 2.0 * Constants::PI / _numU;
			Real dv = 2.0 * Constants::PI / _numV;

			for (int i = 0; i < _numU; ++i) {
				for (int j = 0; j < _numV; ++j) {
					Real u1 = i * du;
					Real u2 = (i + 1) * du;
					Real v1 = j * dv;
					Real v2 = (j + 1) * dv;

					// Four corners of this patch
					Pnt3Cart p1 = torusPoint(u1, v1);
					Pnt3Cart p2 = torusPoint(u2, v1);
					Pnt3Cart p3 = torusPoint(u2, v2);
					Pnt3Cart p4 = torusPoint(u1, v2);

					_surfaces.push_back(RectSurface3D(p1, p2, p3, p4));
				}
			}
		}

		/// @brief Compute point on torus surface.
		/// @param u Angle around major circle [0, 2π]
		/// @param v Angle around tube [0, 2π]

		Pnt3Cart torusPoint(Real u, Real v) const {
			Real x = (_R + _r * std::cos(v)) * std::cos(u);
			Real y = (_R + _r * std::cos(v)) * std::sin(u);
			Real z = _r * std::sin(v);
			return Pnt3Cart(_center.X() + x, _center.Y() + y, _center.Z() + z);
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			// Translate to torus-centered coordinates
			Real x = pnt.X() - _center.X();
			Real y = pnt.Y() - _center.Y();
			Real z = pnt.Z() - _center.Z();

			// Distance from point to Z-axis
			Real d = std::sqrt(x * x + y * y);

			// Distance from point to the tube center circle
			Real dist = std::sqrt((d - _R) * (d - _R) + z * z);

			return dist <= _r;
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = 2π²Rr² */

		Real Volume() const override { return 2.0 * Constants::PI * Constants::PI * _R * _r * _r; }

		/// /** @brief Surface area = 4π²Rr */

		Real SurfaceArea() const override { return 4.0 * Constants::PI * Constants::PI * _R * _r; }

		Pnt3Cart GetCenter() const override { return _center; }

		Box3D GetBoundingBox() const override {
			Real outerRadius = _R + _r;
			Pnt3Cart min(_center.X() - outerRadius, _center.Y() - outerRadius, _center.Z() - _r);
			Pnt3Cart max(_center.X() + outerRadius, _center.Y() + outerRadius, _center.Z() + _r);
			return Box3D(min, max);
		}

		/// /** @brief Bounding sphere radius = R + r (outer radius) */

		BoundingSphere3D GetBoundingSphere() const override {
			Real radius = _R + _r;
			return BoundingSphere3D(_center, radius);
		}

		std::string ToString() const override {
			std::ostringstream oss;
			oss << "Torus3D{Center=(" << _center.X() << ", " << _center.Y() << ", " << _center.Z() << "), MajorRadius=" << _R
				<< ", MinorRadius=" << _r << ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << "}";
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		Real GetMajorRadius() const { return _R; }
		Real GetMinorRadius() const { return _r; }
		int GetNumU() const { return _numU; }
		int GetNumV() const { return _numV; }
		/// @}
	};

	/// @brief Cylinder with triangular surface mesh.
	/// Cylinder aligned with Z-axis, with circular caps at top and bottom.
	/// Surface includes:
	/// - Bottom cap (triangular fan)
	/// - Top cap (triangular fan)
	/// - Lateral surface (rectangular strips as triangle pairs)
	/// @note Formulas:
	/// - Volume = πR²H
	/// - Surface Area = 2πR² + 2πRH

	class Cylinder3D : public BodyWithTriangleSurfaces {
		Real _R;		  ///< Radius
		Real _H;		  ///< Height
		Pnt3Cart _center; ///< Bottom center
		int _numSegments; ///< Divisions around circumference
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct cylinder centered at origin (bottom at z = -H/2).
		/// @param R Radius
		/// @param H Height
		/// @param numSegments Circumferential divisions (default 20)

		Cylinder3D(Real R, Real H, int numSegments = 20)
			: _R(R)
			, _H(H)
			, _center(0, 0, -H / 2)
			, _numSegments(numSegments) {
			constructSurfaces();
		}

		/// @brief Construct cylinder with specified bottom center.
		/// @param R Radius
		/// @param H Height
		/// @param center Bottom center point
		/// @param numSegments Circumferential divisions (default 20)

		Cylinder3D(Real R, Real H, const Pnt3Cart& center, int numSegments = 20)
			: _R(R)
			, _H(H)
			, _center(center)
			, _numSegments(numSegments) {
			constructSurfaces();
		}
		/// @}

		/// @name Surface Generation
		/// @{

		/// /** @brief Generate triangles for caps and lateral surface. */

		void constructSurfaces() {
			_surfaces.clear();
			Real angleStep = 2.0 * Constants::PI / _numSegments;

			Pnt3Cart bottomCenter(_center.X(), _center.Y(), _center.Z());
			Pnt3Cart topCenter(_center.X(), _center.Y(), _center.Z() + _H);

			for (int i = 0; i < _numSegments; ++i) {
				Real angle1 = i * angleStep;
				Real angle2 = (i + 1) * angleStep;

				// Points on bottom circle
				Pnt3Cart b1(_center.X() + _R * std::cos(angle1), _center.Y() + _R * std::sin(angle1), _center.Z());
				Pnt3Cart b2(_center.X() + _R * std::cos(angle2), _center.Y() + _R * std::sin(angle2), _center.Z());

				// Points on top circle
				Pnt3Cart t1(_center.X() + _R * std::cos(angle1), _center.Y() + _R * std::sin(angle1), _center.Z() + _H);
				Pnt3Cart t2(_center.X() + _R * std::cos(angle2), _center.Y() + _R * std::sin(angle2), _center.Z() + _H);

				// Bottom cap (CCW when viewed from above)
				_surfaces.emplace_back(bottomCenter, b2, b1);

				// Top cap (CCW when viewed from below)
				_surfaces.emplace_back(topCenter, t1, t2);

				// Lateral surface (two triangles per segment)
				_surfaces.emplace_back(b1, b2, t2);
				_surfaces.emplace_back(b1, t2, t1);
			}
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			Real x = pnt.X() - _center.X();
			Real y = pnt.Y() - _center.Y();
			Real z = pnt.Z() - _center.Z();

			// Height check
			if (z < 0.0 || z > _H)
				return false;

			// Circular cross-section check
			Real distSq = x * x + y * y;
			return distSq <= _R * _R;
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = πR²H */

		Real Volume() const override { return Constants::PI * _R * _R * _H; }

		/// /** @brief Surface area = 2πR² + 2πRH */

		Real SurfaceArea() const override { return 2.0 * Constants::PI * _R * _R + 2.0 * Constants::PI * _R * _H; }

		/// /** @brief Return geometric center (middle of cylinder). */

		Pnt3Cart GetCenter() const override { return Pnt3Cart(_center.X(), _center.Y(), _center.Z() + _H / 2.0); }

		Box3D GetBoundingBox() const override {
			Pnt3Cart min(_center.X() - _R, _center.Y() - _R, _center.Z());
			Pnt3Cart max(_center.X() + _R, _center.Y() + _R, _center.Z() + _H);
			return Box3D(min, max);
		}

		/// /** @brief Bounding sphere radius = √(R² + (H/2)²) */

		BoundingSphere3D GetBoundingSphere() const override {
			Pnt3Cart geomCenter = GetCenter();
			Real halfH = _H / 2.0;
			Real radius = std::sqrt(_R * _R + halfH * halfH);
			return BoundingSphere3D(geomCenter, radius);
		}

		std::string ToString() const override {
			std::ostringstream oss;
			Pnt3Cart geomCenter = GetCenter();
			oss << "Cylinder3D{Center=(" << geomCenter.X() << ", " << geomCenter.Y() << ", " << geomCenter.Z() << "), Radius=" << _R
				<< ", Height=" << _H << ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << "}";
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		Real GetRadius() const { return _R; }
		Real GetHeight() const { return _H; }
		Pnt3Cart GetBaseCenter() const { return _center; }
		int GetNumSegments() const { return _numSegments; }
		/// @}
	};

	/// @brief Sphere with triangular surface mesh.
	/// UV-sphere parameterization with latitude/longitude divisions.
	/// Special handling at poles to avoid degenerate triangles.
	/// @note Formulas:
	/// - Volume = (4/3)πR³
	/// - Surface Area = 4πR²

	class Sphere3D : public BodyWithTriangleSurfaces {
		Real _R;		   ///< Radius
		Pnt3Cart _center;  ///< Center point
		int _numLatitude;  ///< Latitude divisions (θ: 0 to π)
		int _numLongitude; ///< Longitude divisions (φ: 0 to 2π)
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct sphere centered at origin.
		/// @param R Radius
		/// @param numLatitude Latitude divisions (default 16)
		/// @param numLongitude Longitude divisions (default 20)

		Sphere3D(Real R, int numLatitude = 16, int numLongitude = 20)
			: _R(R)
			, _center(0, 0, 0)
			, _numLatitude(numLatitude)
			, _numLongitude(numLongitude) {
			constructSurfaces();
		}

		/// @brief Construct sphere centered at specified point.
		/// @param R Radius
		/// @param center Center point
		/// @param numLatitude Latitude divisions (default 16)
		/// @param numLongitude Longitude divisions (default 20)

		Sphere3D(Real R, const Pnt3Cart& center, int numLatitude = 16, int numLongitude = 20)
			: _R(R)
			, _center(center)
			, _numLatitude(numLatitude)
			, _numLongitude(numLongitude) {
			constructSurfaces();
		}
		/// @}

		/// @name Surface Generation
		/// @{

		/// /** @brief Generate triangles for the sphere surface. */

		void constructSurfaces() {
			_surfaces.clear();
			Real dTheta = Constants::PI / _numLatitude;
			Real dPhi = 2.0 * Constants::PI / _numLongitude;

			for (int i = 0; i < _numLatitude; ++i) {
				Real theta1 = i * dTheta;
				Real theta2 = (i + 1) * dTheta;

				for (int j = 0; j < _numLongitude; ++j) {
					Real phi1 = j * dPhi;
					Real phi2 = (j + 1) * dPhi;

					Pnt3Cart p1 = spherePoint(theta1, phi1);
					Pnt3Cart p2 = spherePoint(theta1, phi2);
					Pnt3Cart p3 = spherePoint(theta2, phi2);
					Pnt3Cart p4 = spherePoint(theta2, phi1);

					// Special pole handling (avoid degenerate triangles)
					if (i == 0) {
						// Top pole: single triangle
						_surfaces.emplace_back(p1, p4, p3);
					} else if (i == _numLatitude - 1) {
						// Bottom pole: single triangle
						_surfaces.emplace_back(p1, p2, p3);
					} else {
						// Regular patch: two triangles
						_surfaces.emplace_back(p1, p2, p3);
						_surfaces.emplace_back(p1, p3, p4);
					}
				}
			}
		}

		/// @brief Compute point on sphere surface.
		/// @param theta Latitude angle [0, π] (0 = north pole)
		/// @param phi Longitude angle [0, 2π]

		Pnt3Cart spherePoint(Real theta, Real phi) const {
			Real x = _R * std::sin(theta) * std::cos(phi);
			Real y = _R * std::sin(theta) * std::sin(phi);
			Real z = _R * std::cos(theta);
			return Pnt3Cart(_center.X() + x, _center.Y() + y, _center.Z() + z);
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			Real dx = pnt.X() - _center.X();
			Real dy = pnt.Y() - _center.Y();
			Real dz = pnt.Z() - _center.Z();
			Real distSq = dx * dx + dy * dy + dz * dz;
			return distSq <= _R * _R;
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = (4/3)πR³ */

		Real Volume() const override { return (4.0 / 3.0) * Constants::PI * _R * _R * _R; }

		/// /** @brief Surface area = 4πR² */

		Real SurfaceArea() const override { return 4.0 * Constants::PI * _R * _R; }

		Pnt3Cart GetCenter() const override { return _center; }

		Box3D GetBoundingBox() const override {
			Pnt3Cart min(_center.X() - _R, _center.Y() - _R, _center.Z() - _R);
			Pnt3Cart max(_center.X() + _R, _center.Y() + _R, _center.Z() + _R);
			return Box3D(min, max);
		}

		/// /** @brief Bounding sphere = the sphere itself. */

		BoundingSphere3D GetBoundingSphere() const override { return BoundingSphere3D(_center, _R); }

		std::string ToString() const override {
			std::ostringstream oss;
			oss << "Sphere3D{Center=(" << _center.X() << ", " << _center.Y() << ", " << _center.Z() << "), Radius=" << _R
				<< ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << "}";
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		Real GetRadius() const { return _R; }
		int GetNumLatitude() const { return _numLatitude; }
		int GetNumLongitude() const { return _numLongitude; }
		/// @}
	};

	/// @brief Square-based pyramid with triangular surface mesh.
	/// Pyramid with square base in XY plane and apex at (0, 0, h).
	/// Base is centered at origin (or specified center), extending ±a/2 in X and Y.
	/// @note Formulas:
	/// - Volume = (1/3)a²h
	/// - Surface Area = a² + 2as (s = slant height = √(h² + (a/2)²))

	class Pyramid3D : public BodyWithTriangleSurfaces {
		Real _a;		  ///< Base side length
		Real _h;		  ///< Pyramid height
		Vec3Cart _center; ///< Base center
	public:
		/// @name Constructors
		/// @{

		/// @brief Construct pyramid with base centered at origin.
		/// @param a Base side length
		/// @param h Height (apex at z = h)

		Pyramid3D(Real a, Real h)
			: _a(a)
			, _h(h)
			, _center(0, 0, 0) {
			Pnt3Cart pnt1(a / 2, -a / 2, -a / 2);
			Pnt3Cart pnt2(a / 2, a / 2, -a / 2);
			Pnt3Cart pnt3(-a / 2, a / 2, -a / 2);
			Pnt3Cart pnt4(-a / 2, -a / 2, -a / 2);
			Pnt3Cart pnt5(0, 0, h); // apex

			_surfaces.push_back(TriangleSurface3D(pnt1, pnt4, pnt3)); // base
			_surfaces.push_back(TriangleSurface3D(pnt5, pnt1, pnt2)); // front face
			_surfaces.push_back(TriangleSurface3D(pnt5, pnt2, pnt3)); // right face
			_surfaces.push_back(TriangleSurface3D(pnt5, pnt3, pnt4)); // back face
			_surfaces.push_back(TriangleSurface3D(pnt5, pnt4, pnt1)); // left face
		}

		/// @brief Construct pyramid with base centered at specified point.
		/// @param a Base side length
		/// @param h Height
		/// @param center Base center point

		Pyramid3D(Real a, Real h, const Vec3Cart& center)
			: Pyramid3D(a, h) {
			_center = center;
		}
		/// @}

		/// @name Containment Test
		/// @{

		bool IsInside(const Pnt3Cart& pnt) const override {
			// Translate relative to center
			Real x = pnt.X() - _center.X();
			Real y = pnt.Y() - _center.Y();
			Real z = pnt.Z() - _center.Z();

			// Height bounds
			if (z < 0.0 || z > _h)
				return false;

			// Cross-section shrinks linearly from base to apex
			Real half_side = (_a / 2.0) * (1.0 - z / _h);

			return (std::abs(x) <= half_side && std::abs(y) <= half_side);
		}
		/// @}

		/// @name IBody Interface
		/// @{

		/// /** @brief Volume = (1/3)a²h */

		Real Volume() const override { return (_a * _a * _h) / 3.0; }

		/// /** @brief Surface area = a² + 2as where s = √(h² + (a/2)²) */

		Real SurfaceArea() const override {
			Real slant_height = std::sqrt(_h * _h + (_a / 2.0) * (_a / 2.0));
			return _a * _a + 2.0 * _a * slant_height;
		}

		/// /** @brief Centroid at 1/4 height from base. */

		Pnt3Cart GetCenter() const override { return Pnt3Cart(_center.X(), _center.Y(), _center.Z() + _h / 4.0); }

		Box3D GetBoundingBox() const override {
			Real half_a = _a / 2.0;
			Pnt3Cart min(_center.X() - half_a, _center.Y() - half_a, _center.Z());
			Pnt3Cart max(_center.X() + half_a, _center.Y() + half_a, _center.Z() + _h);
			return Box3D(min, max);
		}

		BoundingSphere3D GetBoundingSphere() const override {
			Pnt3Cart geomCenter = GetCenter();
			Real half_a = _a / 2.0;

			// Distance from centroid to base corner
			Real distToBaseCorner = std::sqrt(half_a * half_a + half_a * half_a + (_h / 4.0) * (_h / 4.0));

			// Distance from centroid to apex (dz = 3h/4)
			Real distToApex = (3.0 * _h) / 4.0;

			Real radius = std::max(distToBaseCorner, distToApex);
			return BoundingSphere3D(geomCenter, radius);
		}

		std::string ToString() const override {
			std::ostringstream oss;
			Pnt3Cart geomCenter = GetCenter();
			oss << "Pyramid3D{Center=(" << geomCenter.X() << ", " << geomCenter.Y() << ", " << geomCenter.Z() << "), BaseSize=" << _a
				<< ", Height=" << _h << ", Volume=" << Volume() << ", SurfaceArea=" << SurfaceArea() << "}";
			return oss.str();
		}
		/// @}

		/// @name Accessors
		/// @{

		Real GetBaseSize() const { return _a; }
		Real GetHeight() const { return _h; }
		Vec3Cart GetBaseCenter() const { return _center; }
		/// @}
	};

	/// @brief Equilateral pyramid (height = a/√3).
	/// Special case of Pyramid3D with all edges equal length.

	class PyramidEquilateral3D : public Pyramid3D {
	public:
		/// @brief Construct equilateral pyramid centered at origin.
		/// @param a Base side length (height = a/√3)

		PyramidEquilateral3D(Real a)
			: Pyramid3D(a, a / sqrt(3)) {}

		/// @brief Construct equilateral pyramid centered at specified point.
		/// @param a Base side length
		/// @param center Base center point

		PyramidEquilateral3D(Real a, const Vec3Cart& center)
			: Pyramid3D(a, a / sqrt(3), center) {}

		std::string ToString() const override {
			std::ostringstream oss;
			Vec3Cart baseCenter = GetBaseCenter();
			oss << "PyramidEquilateral3D (Equilateral triangular base): Center=(" << baseCenter.X() << ", " << baseCenter.Y() << ", "
				<< baseCenter.Z() << ")"
				<< ", BaseSize=" << GetBaseSize() << ", Height=" << GetHeight() << ", Volume=" << Volume()
				<< ", SurfaceArea=" << SurfaceArea();
			return oss.str();
		}
	};
} // namespace MML

#endif
