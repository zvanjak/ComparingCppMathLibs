///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        comp_geometry/Intersections.h                                       ///
///  Description: Intersection algorithms for segments, lines, and rays             ///
///               Includes 2D and 3D variants                                         ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_COMP_GEOMETRY_INTERSECTIONS_H
#define MML_COMP_GEOMETRY_INTERSECTIONS_H

#include "mml/algorithms/CompGeometry/CompGeometryTypes.h"
#include "mml/MMLBase.h"
#include "mml/base/Geometry/Geometry2D.h"
#include "mml/base/Geometry/Geometry3D.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace MML {
namespace CompGeometry {

	/// @brief Intersection algorithms for geometric primitives
	/// @details Includes segment-segment, line-line (2D/3D), and ray-triangle intersections
	class Intersections {
	private:
		static constexpr Real EPSILON = 1e-10;

		/// Cross product of vectors OA and OB
		static Real Cross(const Point2Cartesian& O, const Point2Cartesian& A, const Point2Cartesian& B) {
			return (A.X() - O.X()) * (B.Y() - O.Y()) - (A.Y() - O.Y()) * (B.X() - O.X());
		}

		/// Orientation test
		static Real Orientation(const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r) {
			return Cross(p, q, r);
		}

		/// Check if point q lies on segment pr (assuming collinearity)
		static bool OnSegment(const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r) {
			return q.X() <= std::max(p.X(), r.X()) && q.X() >= std::min(p.X(), r.X()) && 
			       q.Y() <= std::max(p.Y(), r.Y()) && q.Y() >= std::min(p.Y(), r.Y());
		}

	public:
		// ========================================================================
		// Robust Segment-Segment Intersection
		// ========================================================================
		// Handles all cases: crossing, endpoint touching, collinear, overlapping.
		// Complexity: O(1)
		// ========================================================================

		static SegmentIntersection IntersectSegments(
			const Point2Cartesian& p1, const Point2Cartesian& q1, // Segment 1: p1 to q1
			const Point2Cartesian& p2, const Point2Cartesian& q2) // Segment 2: p2 to q2
		{
			SegmentIntersection result;

			Real d1 = Orientation(p2, q2, p1);
			Real d2 = Orientation(p2, q2, q1);
			Real d3 = Orientation(p1, q1, p2);
			Real d4 = Orientation(p1, q1, q2);

			// General case: segments cross
			if (((d1 > EPSILON && d2 < -EPSILON) || (d1 < -EPSILON && d2 > EPSILON)) &&
				((d3 > EPSILON && d4 < -EPSILON) || (d3 < -EPSILON && d4 > EPSILON))) {
				Real dx1 = q1.X() - p1.X();
				Real dy1 = q1.Y() - p1.Y();
				Real dx2 = q2.X() - p2.X();
				Real dy2 = q2.Y() - p2.Y();
				Real dx12 = p2.X() - p1.X();
				Real dy12 = p2.Y() - p1.Y();

				Real denom = dx1 * dy2 - dy1 * dx2;
				Real t = (dx12 * dy2 - dy12 * dx2) / denom;

				result.type = SegmentIntersectionType::Point;
				result.point = Point2Cartesian(p1.X() + t * dx1, p1.Y() + t * dy1);
				return result;
			}

			// Check for collinearity
			bool collinear = (std::abs(d1) <= EPSILON && std::abs(d2) <= EPSILON);

			if (collinear) {
				auto onSeg = [](const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r) {
					return r.X() <= std::max(p.X(), q.X()) + EPSILON && r.X() >= std::min(p.X(), q.X()) - EPSILON &&
					       r.Y() <= std::max(p.Y(), q.Y()) + EPSILON && r.Y() >= std::min(p.Y(), q.Y()) - EPSILON;
				};

				bool p2_on_seg1 = onSeg(p1, q1, p2);
				bool q2_on_seg1 = onSeg(p1, q1, q2);
				bool p1_on_seg2 = onSeg(p2, q2, p1);
				bool q1_on_seg2 = onSeg(p2, q2, q1);

				if (p2_on_seg1 || q2_on_seg1 || p1_on_seg2 || q1_on_seg2) {
					std::vector<Point2Cartesian> candidates;
					if (p2_on_seg1) candidates.push_back(p2);
					if (q2_on_seg1) candidates.push_back(q2);
					if (p1_on_seg2) candidates.push_back(p1);
					if (q1_on_seg2) candidates.push_back(q1);

					if (candidates.size() >= 2) {
						std::sort(candidates.begin(), candidates.end(), 
							[&p1, &q1](const Point2Cartesian& a, const Point2Cartesian& b) {
								Real ta = (std::abs(q1.X() - p1.X()) > EPSILON) 
									? (a.X() - p1.X()) / (q1.X() - p1.X())
									: (a.Y() - p1.Y()) / (q1.Y() - p1.Y());
								Real tb = (std::abs(q1.X() - p1.X()) > EPSILON) 
									? (b.X() - p1.X()) / (q1.X() - p1.X())
									: (b.Y() - p1.Y()) / (q1.Y() - p1.Y());
								return ta < tb;
							});

						result.overlapStart = candidates.front();
						result.overlapEnd = candidates.back();

						if (result.overlapStart.Dist(result.overlapEnd) < EPSILON) {
							result.type = SegmentIntersectionType::Point;
							result.point = result.overlapStart;
						} else {
							result.type = SegmentIntersectionType::Overlap;
						}
						return result;
					}
				}
				result.type = SegmentIntersectionType::Collinear;
				return result;
			}

			// Check for endpoint touches
			if (std::abs(d1) <= EPSILON && OnSegment(p2, p1, q2)) {
				result.type = SegmentIntersectionType::Point;
				result.point = p1;
				return result;
			}
			if (std::abs(d2) <= EPSILON && OnSegment(p2, q1, q2)) {
				result.type = SegmentIntersectionType::Point;
				result.point = q1;
				return result;
			}
			if (std::abs(d3) <= EPSILON && OnSegment(p1, p2, q1)) {
				result.type = SegmentIntersectionType::Point;
				result.point = p2;
				return result;
			}
			if (std::abs(d4) <= EPSILON && OnSegment(p1, q2, q1)) {
				result.type = SegmentIntersectionType::Point;
				result.point = q2;
				return result;
			}

			return result; // No intersection
		}

		/// Convenience overload for SegmentLine2D
		static SegmentIntersection IntersectSegments(const SegmentLine2D& seg1, const SegmentLine2D& seg2) {
			return IntersectSegments(seg1.StartPoint(), seg1.EndPoint(), seg2.StartPoint(), seg2.EndPoint());
		}

		// ========================================================================
		// Line-Line Intersection (2D)
		// ========================================================================
		// Handles all cases: intersecting, parallel, coincident lines.
		// Complexity: O(1)
		// ========================================================================

		static LineIntersection2D IntersectLines2D(
			const Point2Cartesian& p1, const Vector2Cartesian& d1,
			const Point2Cartesian& p2, const Vector2Cartesian& d2)
		{
			LineIntersection2D result;

			Real cross = d1.X() * d2.Y() - d1.Y() * d2.X();
			Real dx = p2.X() - p1.X();
			Real dy = p2.Y() - p1.Y();

			if (std::abs(cross) < EPSILON) {
				Real crossP = dx * d1.Y() - dy * d1.X();
				if (std::abs(crossP) < EPSILON)
					result.type = LineIntersectionType2D::Coincident;
				else
					result.type = LineIntersectionType2D::Parallel;
				return result;
			}

			Real t = (dx * d2.Y() - dy * d2.X()) / cross;
			result.type = LineIntersectionType2D::Point;
			result.point = Point2Cartesian(p1.X() + t * d1.X(), p1.Y() + t * d1.Y());
			result.t1 = t;
			result.t2 = (dx * d1.Y() - dy * d1.X()) / cross;
			return result;
		}

		static LineIntersection2D IntersectLines2D(const Line2D& line1, const Line2D& line2) {
			return IntersectLines2D(line1.StartPoint(), line1.Direction(), 
			                        line2.StartPoint(), line2.Direction());
		}

		// ========================================================================
		// Line-Line Intersection (3D)
		// ========================================================================
		// Handles: intersecting, parallel, coincident, and skew lines.
		// For skew lines, returns the closest points on each line.
		// Complexity: O(1)
		// ========================================================================

		static LineIntersection3D IntersectLines3D(
			const Point3Cartesian& p1, const Vector3Cartesian& d1,
			const Point3Cartesian& p2, const Vector3Cartesian& d2)
		{
			LineIntersection3D result;
			result.distance = 0;

			Vector3Cartesian cross = VectorProduct(d1, d2);
			Real crossMagSq = cross.NormL2() * cross.NormL2();
			Vector3Cartesian w(p1.X() - p2.X(), p1.Y() - p2.Y(), p1.Z() - p2.Z());

			if (crossMagSq < EPSILON * EPSILON) {
				Vector3Cartesian crossW = VectorProduct(d1, w);
				if (crossW.NormL2() < EPSILON)
					result.type = LineIntersectionType3D::Coincident;
				else
					result.type = LineIntersectionType3D::Parallel;
				return result;
			}

			Real a = ScalarProduct(d1, d1);
			Real b = ScalarProduct(d1, d2);
			Real c = ScalarProduct(d2, d2);
			Real d = ScalarProduct(d1, w);
			Real e = ScalarProduct(d2, w);
			Real denom = a * c - b * b;

			Real t1 = (b * e - c * d) / denom;
			Real t2 = (a * e - b * d) / denom;

			result.point1 = Point3Cartesian(p1.X() + t1 * d1.X(), p1.Y() + t1 * d1.Y(), p1.Z() + t1 * d1.Z());
			result.point2 = Point3Cartesian(p2.X() + t2 * d2.X(), p2.Y() + t2 * d2.Y(), p2.Z() + t2 * d2.Z());
			result.t1 = t1;
			result.t2 = t2;
			result.distance = result.point1.Dist(result.point2);

			if (result.distance < EPSILON) {
				result.type = LineIntersectionType3D::Point;
			} else {
				result.type = LineIntersectionType3D::Skew;
			}
			return result;
		}

		static LineIntersection3D IntersectLines3D(const Line3D& line1, const Line3D& line2) {
			return IntersectLines3D(line1.StartPoint(), line1.Direction(), 
			                        line2.StartPoint(), line2.Direction());
		}

		// ========================================================================
		// Ray-Triangle Intersection (Moller-Trumbore Algorithm)
		// ========================================================================
		// Fast ray-triangle intersection using barycentric coordinates.
		// Complexity: O(1)
		// Reference: Moller & Trumbore, "Fast, Minimum Storage Ray-Triangle Intersection"
		// ========================================================================

		static RayTriangleHit IntersectRayTriangle(
			const Point3Cartesian& rayOrigin,
			const Vector3Cartesian& rayDir,
			const Point3Cartesian& v0,
			const Point3Cartesian& v1,
			const Point3Cartesian& v2,
			bool cullBackface = false)
		{
			RayTriangleHit result;

			Vector3Cartesian edge1(v0, v1);
			Vector3Cartesian edge2(v0, v2);
			Vector3Cartesian pvec = VectorProduct(rayDir, edge2);
			Real det = ScalarProduct(edge1, pvec);

			if (cullBackface) {
				if (det < EPSILON) return result;
			} else {
				if (std::abs(det) < EPSILON) return result;
			}

			Real invDet = 1.0 / det;
			Vector3Cartesian tvec(v0, rayOrigin);

			Real u = ScalarProduct(tvec, pvec) * invDet;
			if (u < 0.0 || u > 1.0) return result;

			Vector3Cartesian qvec = VectorProduct(tvec, edge1);
			Real v = ScalarProduct(rayDir, qvec) * invDet;
			if (v < 0.0 || u + v > 1.0) return result;

			Real t = ScalarProduct(edge2, qvec) * invDet;
			if (t < 0.0) return result;

			result.hit = true;
			result.t = t;
			result.u = u;
			result.v = v;
			result.point = rayOrigin + t * rayDir;
			return result;
		}

		static RayTriangleHit IntersectRayTriangle(
			const Point3Cartesian& rayOrigin,
			const Vector3Cartesian& rayDir,
			const Triangle3D& triangle,
			bool cullBackface = false)
		{
			return IntersectRayTriangle(rayOrigin, rayDir, 
				triangle.Pnt1(), triangle.Pnt2(), triangle.Pnt3(), cullBackface);
		}

		static RayTriangleHit IntersectRayTriangle(
			const Line3D& ray,
			const Point3Cartesian& v0,
			const Point3Cartesian& v1,
			const Point3Cartesian& v2,
			bool cullBackface = false)
		{
			return IntersectRayTriangle(ray.StartPoint(), ray.Direction(), v0, v1, v2, cullBackface);
		}

		static RayTriangleHit IntersectRayTriangle(
			const Line3D& ray,
			const Triangle3D& triangle,
			bool cullBackface = false)
		{
			return IntersectRayTriangle(ray.StartPoint(), ray.Direction(), 
				triangle.Pnt1(), triangle.Pnt2(), triangle.Pnt3(), cullBackface);
		}
	};

} // namespace CompGeometry
} // namespace MML

#endif // MML_COMP_GEOMETRY_INTERSECTIONS_H
