///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        comp_geometry/CompGeometryTypes.h                                   ///
///  Description: Type definitions for computational geometry algorithms             ///
///               Enums and result structs used across multiple algorithms           ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_COMP_GEOMETRY_TYPES_H
#define MML_COMP_GEOMETRY_TYPES_H

#include "mml/MMLBase.h"
#include "mml/base/Geometry/Geometry2D.h"
#include "mml/base/Geometry/Geometry3D.h"

#include <tuple>

namespace MML {

	// ============================================================================
	// Segment Intersection Results
	// ============================================================================

	/// Classification of segment-segment intersection
	enum class SegmentIntersectionType {
		None,	   ///< No intersection
		Point,	   ///< Single point intersection
		Collinear, ///< Segments are collinear (may or may not overlap)
		Overlap	   ///< Collinear and overlapping
	};

	/// Result of segment-segment intersection
	struct SegmentIntersection {
		SegmentIntersectionType type = SegmentIntersectionType::None;
		Point2Cartesian point;		  ///< Intersection point (for Point type)
		Point2Cartesian overlapStart; ///< Start of overlap (for Overlap type)
		Point2Cartesian overlapEnd;	  ///< End of overlap (for Overlap type)

		bool HasIntersection() const { return type != SegmentIntersectionType::None; }
		bool IsPointIntersection() const { return type == SegmentIntersectionType::Point; }
		bool IsOverlap() const { return type == SegmentIntersectionType::Overlap; }
	};

	// ============================================================================
	// Ray-Triangle Intersection Result
	// ============================================================================

	/// @brief Result of ray-triangle intersection test
	/// @details Contains hit status, distance along ray, barycentric coordinates,
	///          and the 3D intersection point if the ray hits the triangle.
	struct RayTriangleHit {
		bool hit = false;          ///< True if ray hits the triangle
		Real t = 0.0;              ///< Distance along ray to hit point (ray_origin + t * direction)
		Real u = 0.0;              ///< Barycentric coordinate u (weight for v1)
		Real v = 0.0;              ///< Barycentric coordinate v (weight for v2)
		Point3Cartesian point;     ///< Intersection point in 3D space

		/// @brief Check if ray hit the triangle
		bool Hit() const { return hit; }

		/// @brief Get barycentric coordinate for v0 (1 - u - v)
		Real BarycentricW() const { return 1.0 - u - v; }

		/// @brief Get barycentric coordinates as a tuple (u, v, w) where w = 1-u-v
		/// @details Point = w*v0 + u*v1 + v*v2
		std::tuple<Real, Real, Real> GetBarycentricCoords() const {
			return std::make_tuple(u, v, 1.0 - u - v);
		}
	};

	// ============================================================================
	// 2D Line Intersection Result
	// ============================================================================

	/// Classification of 2D line-line intersection
	enum class LineIntersectionType2D {
		Point,		///< Lines intersect at a single point
		Parallel,	///< Lines are parallel (no intersection)
		Coincident	///< Lines are the same (infinite intersections)
	};

	/// Result of 2D line-line intersection
	struct LineIntersection2D {
		LineIntersectionType2D type = LineIntersectionType2D::Parallel;
		Point2Cartesian point;	///< Intersection point (valid only for Point type)
		Real t1 = 0.0;			///< Parameter on first line: point = p1 + t1 * d1
		Real t2 = 0.0;			///< Parameter on second line: point = p2 + t2 * d2

		bool HasIntersection() const { return type == LineIntersectionType2D::Point; }
		bool IsPoint() const { return type == LineIntersectionType2D::Point; }
		bool IsParallel() const { return type == LineIntersectionType2D::Parallel; }
		bool IsCoincident() const { return type == LineIntersectionType2D::Coincident; }
	};

	// ============================================================================
	// 3D Line Intersection Result
	// ============================================================================

	/// Classification of 3D line-line intersection
	enum class LineIntersectionType3D {
		Point,		///< Lines intersect at a single point
		Parallel,	///< Lines are parallel (no intersection)
		Coincident,	///< Lines are the same (infinite intersections)
		Skew		///< Lines are skew (not parallel but don't intersect)
	};

	/// Result of 3D line-line intersection
	struct LineIntersection3D {
		LineIntersectionType3D type = LineIntersectionType3D::Parallel;
		Point3Cartesian point1;	///< Closest point on first line (also intersection point)
		Point3Cartesian point2;	///< Closest point on second line
		Real t1 = 0.0;			///< Parameter on first line
		Real t2 = 0.0;			///< Parameter on second line
		Real distance = 0.0;	///< Distance between closest points (0 if intersecting)

		bool HasIntersection() const { return type == LineIntersectionType3D::Point; }
		bool IsIntersecting() const { return type == LineIntersectionType3D::Point; }
		bool AreSkew() const { return type == LineIntersectionType3D::Skew; }
		bool IsSkew() const { return type == LineIntersectionType3D::Skew; }
		bool IsParallel() const { return type == LineIntersectionType3D::Parallel; }
		bool IsCoincident() const { return type == LineIntersectionType3D::Coincident; }
		
		/// Alias for point1 - the intersection point (when IsIntersecting is true)
		/// Returns const reference to point1 for backward compatibility
		Point3Cartesian& point = point1;
	};

	// ============================================================================
	// Closest Pair Result
	// ============================================================================

	/// Result of closest pair of points algorithm
	struct ClosestPairResult {
		Point2Cartesian p1, p2;
		Real distance;

		ClosestPairResult()
			: distance(std::numeric_limits<Real>::max()) {}
		ClosestPairResult(const Point2Cartesian& a, const Point2Cartesian& b, Real d)
			: p1(a), p2(b), distance(d) {}
	};

} // namespace MML

#endif // MML_COMP_GEOMETRY_TYPES_H
