///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ComputationalGeometry.h                                             ///
///  Description: Computational geometry algorithms                                   ///
///               - Convex Hull (Graham scan / Andrew's monotone chain)               ///
///               - Segment-Segment Intersection (robust)                             ///
///               - Ear Clipping Triangulation                                        ///
///               - Minimum Bounding Circle (Welzl's algorithm)                       ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_COMPUTATIONAL_GEOMETRY_H
#define MML_COMPUTATIONAL_GEOMETRY_H

#include "MMLBase.h"
#include "base/Geometry.h"
#include "base/Geometry2D.h"
#include "base/Geometry3D.h"

#include <algorithm>
#include <random>

namespace MML
{
	// ============================================================================
	// Segment Intersection Results
	// ============================================================================

	// Classification of segment-segment intersection
	enum class SegmentIntersectionType
	{
		None,           // No intersection
		Point,          // Single point intersection
		Collinear,      // Segments are collinear (may or may not overlap)
		Overlap         // Collinear and overlapping
	};

	// Result of segment-segment intersection
	struct SegmentIntersection
	{
		SegmentIntersectionType type = SegmentIntersectionType::None;
		Point2Cartesian point;              // Intersection point (for Point type)
		Point2Cartesian overlapStart;       // Start of overlap (for Overlap type)
		Point2Cartesian overlapEnd;         // End of overlap (for Overlap type)

		bool HasIntersection() const { return type != SegmentIntersectionType::None; }
		bool IsPointIntersection() const { return type == SegmentIntersectionType::Point; }
		bool IsOverlap() const { return type == SegmentIntersectionType::Overlap; }
	};

	// ============================================================================
	// Computational Geometry Algorithms
	// ============================================================================

	class ComputationalGeometry
	{
	private:
		static constexpr Real EPSILON = 1e-10;

		// Cross product of vectors OA and OB (2D cross product = z-component of 3D cross)
		static Real Cross(const Point2Cartesian& O, const Point2Cartesian& A, const Point2Cartesian& B)
		{
			return (A.X() - O.X()) * (B.Y() - O.Y()) - (A.Y() - O.Y()) * (B.X() - O.X());
		}

		// Orientation of triplet (p, q, r)
		// Returns: 0 = collinear, positive = CCW, negative = CW
		static Real Orientation(const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r)
		{
			return Cross(p, q, r);
		}

		// Check if point q lies on segment pr (assuming collinearity)
		static bool OnSegment(const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r)
		{
			return q.X() <= std::max(p.X(), r.X()) && q.X() >= std::min(p.X(), r.X()) &&
			       q.Y() <= std::max(p.Y(), r.Y()) && q.Y() >= std::min(p.Y(), r.Y());
		}

		// Helper for minimum enclosing circle: circle from 2 points
		static void CircleFrom2Points(const Point2Cartesian& p1, const Point2Cartesian& p2,
		                              Point2Cartesian& center, Real& radius)
		{
			center = Point2Cartesian((p1.X() + p2.X()) / 2.0, (p1.Y() + p2.Y()) / 2.0);
			radius = p1.Dist(p2) / 2.0;
		}

		// Helper for minimum enclosing circle: circle from 3 points (circumcircle)
		static bool CircleFrom3Points(const Point2Cartesian& p1, const Point2Cartesian& p2, 
		                              const Point2Cartesian& p3, Point2Cartesian& center, Real& radius)
		{
			Real ax = p2.X() - p1.X();
			Real ay = p2.Y() - p1.Y();
			Real bx = p3.X() - p1.X();
			Real by = p3.Y() - p1.Y();

			Real d = 2.0 * (ax * by - ay * bx);
			if (std::abs(d) < EPSILON)
				return false; // Collinear points

			Real aSq = ax * ax + ay * ay;
			Real bSq = bx * bx + by * by;

			Real cx = (by * aSq - ay * bSq) / d;
			Real cy = (ax * bSq - bx * aSq) / d;

			center = Point2Cartesian(p1.X() + cx, p1.Y() + cy);
			radius = std::sqrt(cx * cx + cy * cy);
			return true;
		}

		// Check if point is inside circle (with epsilon tolerance)
		static bool IsInsideCircle(const Point2Cartesian& p, const Point2Cartesian& center, Real radius)
		{
			return p.Dist(center) <= radius + EPSILON;
		}

		// Welzl's algorithm recursive helper
		static void WelzlHelper(std::vector<Point2Cartesian>& points, std::vector<Point2Cartesian>& boundary,
		                        int n, Point2Cartesian& center, Real& radius, std::mt19937& rng)
		{
			// Base cases
			if (n == 0 || boundary.size() == 3)
			{
				if (boundary.empty())
				{
					center = Point2Cartesian(0, 0);
					radius = 0;
				}
				else if (boundary.size() == 1)
				{
					center = boundary[0];
					radius = 0;
				}
				else if (boundary.size() == 2)
				{
					CircleFrom2Points(boundary[0], boundary[1], center, radius);
				}
				else // boundary.size() == 3
				{
					// Try circumcircle first
					if (!CircleFrom3Points(boundary[0], boundary[1], boundary[2], center, radius))
					{
						// Collinear points - use largest pair
						Real d01 = boundary[0].Dist(boundary[1]);
						Real d02 = boundary[0].Dist(boundary[2]);
						Real d12 = boundary[1].Dist(boundary[2]);

						if (d01 >= d02 && d01 >= d12)
							CircleFrom2Points(boundary[0], boundary[1], center, radius);
						else if (d02 >= d12)
							CircleFrom2Points(boundary[0], boundary[2], center, radius);
						else
							CircleFrom2Points(boundary[1], boundary[2], center, radius);
					}
				}
				return;
			}

			// Pick a random point and remove it from consideration
			std::uniform_int_distribution<int> dist(0, n - 1);
			int idx = dist(rng);
			std::swap(points[idx], points[n - 1]);
			Point2Cartesian p = points[n - 1];

			// Recursively compute circle without this point
			WelzlHelper(points, boundary, n - 1, center, radius, rng);

			// If the point is already inside the circle, we're done
			if (IsInsideCircle(p, center, radius))
				return;

			// Otherwise, the point must be on the boundary of the MEC
			boundary.push_back(p);
			WelzlHelper(points, boundary, n - 1, center, radius, rng);
			boundary.pop_back();
		}

		// Check if vertex at index i is an "ear" in the polygon
		static bool IsEar(const std::vector<Point2Cartesian>& vertices, int i, int n)
		{
			int prev = (i - 1 + n) % n;
			int next = (i + 1) % n;

			const Point2Cartesian& a = vertices[prev];
			const Point2Cartesian& b = vertices[i];
			const Point2Cartesian& c = vertices[next];

			// Check if the triangle is convex (CCW orientation means convex for CCW polygon)
			if (Cross(a, b, c) <= EPSILON)
				return false; // Reflex vertex, not an ear

			// Check that no other vertex is inside this triangle
			for (int j = 0; j < n; j++)
			{
				if (j == prev || j == i || j == next)
					continue;

				if (IsPointInTriangle(vertices[j], a, b, c))
					return false;
			}

			return true;
		}

		// Point-in-triangle test using barycentric coordinates
		static bool IsPointInTriangle(const Point2Cartesian& p, 
		                              const Point2Cartesian& a, const Point2Cartesian& b, const Point2Cartesian& c)
		{
			Real d1 = Cross(a, b, p);
			Real d2 = Cross(b, c, p);
			Real d3 = Cross(c, a, p);

			bool hasNeg = (d1 < -EPSILON) || (d2 < -EPSILON) || (d3 < -EPSILON);
			bool hasPos = (d1 > EPSILON) || (d2 > EPSILON) || (d3 > EPSILON);

			return !(hasNeg && hasPos);
		}

	public:
		// ========================================================================
		// Convex Hull - Andrew's Monotone Chain Algorithm
		// ========================================================================
		// Computes convex hull of a set of 2D points in O(n log n) time.
		// Returns vertices in counter-clockwise order.
		// ========================================================================

		static Polygon2D ConvexHull(std::vector<Point2Cartesian> points)
		{
			int n = static_cast<int>(points.size());
			if (n < 3)
			{
				// Degenerate cases
				if (n == 0) return Polygon2D();
				if (n == 1) return Polygon2D({ points[0] });
				if (n == 2) return Polygon2D({ points[0], points[1] });
			}

			// Sort points lexicographically (by x, then by y)
			std::sort(points.begin(), points.end(), [](const Point2Cartesian& a, const Point2Cartesian& b) {
				return (a.X() < b.X()) || (a.X() == b.X() && a.Y() < b.Y());
			});

			// Remove duplicates
			auto last = std::unique(points.begin(), points.end(), [](const Point2Cartesian& a, const Point2Cartesian& b) {
				return std::abs(a.X() - b.X()) < EPSILON && std::abs(a.Y() - b.Y()) < EPSILON;
			});
			points.erase(last, points.end());
			n = static_cast<int>(points.size());

			if (n < 3)
			{
				return Polygon2D(points);
			}

			std::vector<Point2Cartesian> hull(2 * n);
			int k = 0;

			// Build lower hull
			for (int i = 0; i < n; ++i)
			{
				while (k >= 2 && Cross(hull[k - 2], hull[k - 1], points[i]) <= EPSILON)
					--k;
				hull[k++] = points[i];
			}

			// Build upper hull
			int lowerSize = k + 1;
			for (int i = n - 2; i >= 0; --i)
			{
				while (k >= lowerSize && Cross(hull[k - 2], hull[k - 1], points[i]) <= EPSILON)
					--k;
				hull[k++] = points[i];
			}

			// Remove last point (it's the same as first)
			hull.resize(k - 1);

			return Polygon2D(hull);
		}

		// Convenience method for Polygon2D
		static Polygon2D ConvexHull(const Polygon2D& polygon)
		{
			return ConvexHull(polygon.Vertices());
		}

		// ========================================================================
		// Robust Segment-Segment Intersection
		// ========================================================================
		// Handles all cases: crossing, endpoint touching, collinear, overlapping.
		// Uses orientation tests for robustness.
		// ========================================================================

		static SegmentIntersection IntersectSegments(
			const Point2Cartesian& p1, const Point2Cartesian& q1,  // Segment 1: p1 to q1
			const Point2Cartesian& p2, const Point2Cartesian& q2)  // Segment 2: p2 to q2
		{
			SegmentIntersection result;

			Real d1 = Orientation(p2, q2, p1);
			Real d2 = Orientation(p2, q2, q1);
			Real d3 = Orientation(p1, q1, p2);
			Real d4 = Orientation(p1, q1, q2);

			// General case: segments cross
			if (((d1 > EPSILON && d2 < -EPSILON) || (d1 < -EPSILON && d2 > EPSILON)) &&
			    ((d3 > EPSILON && d4 < -EPSILON) || (d3 < -EPSILON && d4 > EPSILON)))
			{
				// Compute intersection point using parametric form:
				// Line 1: P = p1 + t*(q1-p1)
				// Line 2: P = p2 + s*(q2-p2)
				// t = ((p2-p1) × (q2-p2)) / ((q1-p1) × (q2-p2))
				Real dx1 = q1.X() - p1.X();
				Real dy1 = q1.Y() - p1.Y();
				Real dx2 = q2.X() - p2.X();
				Real dy2 = q2.Y() - p2.Y();
				Real dx12 = p2.X() - p1.X();
				Real dy12 = p2.Y() - p1.Y();

				Real denom = dx1 * dy2 - dy1 * dx2;  // (q1-p1) × (q2-p2)
				Real t = (dx12 * dy2 - dy12 * dx2) / denom;  // ((p2-p1) × (q2-p2)) / denom

				result.type = SegmentIntersectionType::Point;
				result.point = Point2Cartesian(p1.X() + t * dx1, p1.Y() + t * dy1);
				return result;
			}

			// Check for collinearity
			bool collinear = (std::abs(d1) <= EPSILON && std::abs(d2) <= EPSILON);

			if (collinear)
			{
				// Check if segments overlap
				auto onSegment = [](const Point2Cartesian& p, const Point2Cartesian& q, const Point2Cartesian& r) {
					return r.X() <= std::max(p.X(), q.X()) + EPSILON && 
					       r.X() >= std::min(p.X(), q.X()) - EPSILON &&
					       r.Y() <= std::max(p.Y(), q.Y()) + EPSILON && 
					       r.Y() >= std::min(p.Y(), q.Y()) - EPSILON;
				};

				bool p2_on_seg1 = onSegment(p1, q1, p2);
				bool q2_on_seg1 = onSegment(p1, q1, q2);
				bool p1_on_seg2 = onSegment(p2, q2, p1);
				bool q1_on_seg2 = onSegment(p2, q2, q1);

				if (p2_on_seg1 || q2_on_seg1 || p1_on_seg2 || q1_on_seg2)
				{
					// Compute overlap region
					std::vector<Point2Cartesian> candidates;
					if (p2_on_seg1) candidates.push_back(p2);
					if (q2_on_seg1) candidates.push_back(q2);
					if (p1_on_seg2) candidates.push_back(p1);
					if (q1_on_seg2) candidates.push_back(q1);

					if (candidates.size() >= 2)
					{
						// Sort by position along the line
						std::sort(candidates.begin(), candidates.end(), [&p1, &q1](const Point2Cartesian& a, const Point2Cartesian& b) {
							Real ta = (std::abs(q1.X() - p1.X()) > EPSILON) ? 
							          (a.X() - p1.X()) / (q1.X() - p1.X()) : 
							          (a.Y() - p1.Y()) / (q1.Y() - p1.Y());
							Real tb = (std::abs(q1.X() - p1.X()) > EPSILON) ? 
							          (b.X() - p1.X()) / (q1.X() - p1.X()) : 
							          (b.Y() - p1.Y()) / (q1.Y() - p1.Y());
							return ta < tb;
						});

						result.overlapStart = candidates.front();
						result.overlapEnd = candidates.back();

						// Check if it's a single point or actual overlap
						if (result.overlapStart.Dist(result.overlapEnd) < EPSILON)
						{
							result.type = SegmentIntersectionType::Point;
							result.point = result.overlapStart;
						}
						else
						{
							result.type = SegmentIntersectionType::Overlap;
						}
						return result;
					}
				}

				result.type = SegmentIntersectionType::Collinear;
				return result;
			}

			// Check for endpoint touches
			if (std::abs(d1) <= EPSILON && OnSegment(p2, p1, q2))
			{
				result.type = SegmentIntersectionType::Point;
				result.point = p1;
				return result;
			}
			if (std::abs(d2) <= EPSILON && OnSegment(p2, q1, q2))
			{
				result.type = SegmentIntersectionType::Point;
				result.point = q1;
				return result;
			}
			if (std::abs(d3) <= EPSILON && OnSegment(p1, p2, q1))
			{
				result.type = SegmentIntersectionType::Point;
				result.point = p2;
				return result;
			}
			if (std::abs(d4) <= EPSILON && OnSegment(p1, q2, q1))
			{
				result.type = SegmentIntersectionType::Point;
				result.point = q2;
				return result;
			}

			return result; // No intersection
		}

		// Convenience overload for SegmentLine2D
		static SegmentIntersection IntersectSegments(const SegmentLine2D& seg1, const SegmentLine2D& seg2)
		{
			return IntersectSegments(seg1.StartPoint(), seg1.EndPoint(), 
			                         seg2.StartPoint(), seg2.EndPoint());
		}

		// ========================================================================
		// Ear Clipping Triangulation
		// ========================================================================
		// Triangulates a simple polygon using the ear clipping method.
		// Works for both convex and non-convex simple polygons.
		// Time complexity: O(n²)
		// ========================================================================

		static std::vector<Triangle2D> EarClipTriangulation(const Polygon2D& polygon)
		{
			std::vector<Triangle2D> triangles;
			int n = polygon.NumVertices();

			if (n < 3)
				return triangles;

			if (n == 3)
			{
				triangles.push_back(Triangle2D(polygon[0], polygon[1], polygon[2]));
				return triangles;
			}

			// Copy vertices to working list
			std::vector<Point2Cartesian> vertices = polygon.Vertices();

			// Ensure CCW orientation (ear clipping assumes CCW)
			Real signedArea = 0;
			for (int i = 0; i < n; i++)
			{
				int j = (i + 1) % n;
				signedArea += vertices[i].X() * vertices[j].Y();
				signedArea -= vertices[i].Y() * vertices[j].X();
			}
			if (signedArea < 0)
			{
				std::reverse(vertices.begin(), vertices.end());
			}

			// Clip ears until only a triangle remains
			while (vertices.size() > 3)
			{
				n = static_cast<int>(vertices.size());
				bool earFound = false;

				for (int i = 0; i < n; i++)
				{
					if (IsEar(vertices, i, n))
					{
						// Found an ear - add triangle and remove vertex
						int prev = (i - 1 + n) % n;
						int next = (i + 1) % n;

						triangles.push_back(Triangle2D(vertices[prev], vertices[i], vertices[next]));
						vertices.erase(vertices.begin() + i);
						earFound = true;
						break;
					}
				}

				if (!earFound)
				{
					// Polygon may be self-intersecting or degenerate
					// Fall back to fan triangulation for remaining vertices
					for (size_t i = 1; i < vertices.size() - 1; i++)
					{
						triangles.push_back(Triangle2D(vertices[0], vertices[i], vertices[i + 1]));
					}
					break;
				}
			}

			// Add final triangle
			if (vertices.size() == 3)
			{
				triangles.push_back(Triangle2D(vertices[0], vertices[1], vertices[2]));
			}

			return triangles;
		}

		// ========================================================================
		// Minimum Enclosing Circle (Welzl's Algorithm)
		// ========================================================================
		// Computes the smallest circle containing all given points.
		// Expected time complexity: O(n)
		// ========================================================================

		static Circle2D MinimumEnclosingCircle(std::vector<Point2Cartesian> points)
		{
			int n = static_cast<int>(points.size());

			if (n == 0)
				return Circle2D(Point2Cartesian(0, 0), 0);
			if (n == 1)
				return Circle2D(points[0], 0);

			// Shuffle points for expected linear time
			std::random_device rd;
			std::mt19937 rng(rd());
			std::shuffle(points.begin(), points.end(), rng);

			Point2Cartesian center;
			Real radius;
			std::vector<Point2Cartesian> boundary;

			WelzlHelper(points, boundary, n, center, radius, rng);

			return Circle2D(center, radius);
		}

		// Convenience method for Polygon2D
		static Circle2D MinimumEnclosingCircle(const Polygon2D& polygon)
		{
			return MinimumEnclosingCircle(polygon.Vertices());
		}

		// ========================================================================
		// Closest Pair of Points - Divide and Conquer
		// ========================================================================
		// Finds the two closest points in a set using divide-and-conquer.
		// Time complexity: O(n log n)
		// ========================================================================

		struct ClosestPairResult
		{
			Point2Cartesian p1, p2;
			Real distance;

			ClosestPairResult() : distance(std::numeric_limits<Real>::max()) {}
			ClosestPairResult(const Point2Cartesian& a, const Point2Cartesian& b, Real d)
				: p1(a), p2(b), distance(d) {}
		};

	private:
		static ClosestPairResult ClosestPairBruteForce(const std::vector<Point2Cartesian>& points, int left, int right)
		{
			ClosestPairResult best;
			for (int i = left; i < right; i++)
			{
				for (int j = i + 1; j <= right; j++)
				{
					Real d = points[i].Dist(points[j]);
					if (d < best.distance)
						best = ClosestPairResult(points[i], points[j], d);
				}
			}
			return best;
		}

		static ClosestPairResult ClosestPairStrip(std::vector<Point2Cartesian>& strip, Real delta)
		{
			ClosestPairResult best;
			best.distance = delta;

			// Sort strip by y-coordinate
			std::sort(strip.begin(), strip.end(), [](const Point2Cartesian& a, const Point2Cartesian& b) {
				return a.Y() < b.Y();
			});

			// Check each point against at most 7 following points
			int n = static_cast<int>(strip.size());
			for (int i = 0; i < n; i++)
			{
				for (int j = i + 1; j < n && (strip[j].Y() - strip[i].Y()) < best.distance; j++)
				{
					Real d = strip[i].Dist(strip[j]);
					if (d < best.distance)
						best = ClosestPairResult(strip[i], strip[j], d);
				}
			}
			return best;
		}

		static ClosestPairResult ClosestPairHelper(std::vector<Point2Cartesian>& pointsX, int left, int right)
		{
			// Base case: use brute force for small sets
			if (right - left <= 3)
				return ClosestPairBruteForce(pointsX, left, right);

			int mid = (left + right) / 2;
			Point2Cartesian midPoint = pointsX[mid];

			// Recursively find closest pairs in left and right halves
			ClosestPairResult leftResult = ClosestPairHelper(pointsX, left, mid);
			ClosestPairResult rightResult = ClosestPairHelper(pointsX, mid + 1, right);

			// Take the better of the two
			ClosestPairResult best = (leftResult.distance < rightResult.distance) ? leftResult : rightResult;

			// Build strip of points within delta of the dividing line
			std::vector<Point2Cartesian> strip;
			for (int i = left; i <= right; i++)
			{
				if (std::abs(pointsX[i].X() - midPoint.X()) < best.distance)
					strip.push_back(pointsX[i]);
			}

			// Check strip for closer pairs
			ClosestPairResult stripResult = ClosestPairStrip(strip, best.distance);
			if (stripResult.distance < best.distance)
				best = stripResult;

			return best;
		}

	public:
		static ClosestPairResult ClosestPair(std::vector<Point2Cartesian> points)
		{
			int n = static_cast<int>(points.size());
			if (n < 2)
				return ClosestPairResult();

			if (n == 2)
				return ClosestPairResult(points[0], points[1], points[0].Dist(points[1]));

			// Sort by x-coordinate
			std::sort(points.begin(), points.end(), [](const Point2Cartesian& a, const Point2Cartesian& b) {
				return a.X() < b.X();
			});

			return ClosestPairHelper(points, 0, n - 1);
		}

		// ========================================================================
		// Line-Line Intersection (2D)
		// ========================================================================
		// Handles all cases: intersecting, parallel, coincident lines.
		// ========================================================================

		enum class LineIntersectionType2D
		{
			Parallel,       // Lines are parallel and distinct
			Coincident,     // Lines are the same
			Point           // Lines intersect at a single point
		};

		struct LineIntersection2D
		{
			LineIntersectionType2D type = LineIntersectionType2D::Parallel;
			Point2Cartesian point;  // Intersection point (for Point type)

			bool IsParallel() const { return type == LineIntersectionType2D::Parallel; }
			bool IsCoincident() const { return type == LineIntersectionType2D::Coincident; }
			bool IsPoint() const { return type == LineIntersectionType2D::Point; }
		};

		// Line defined by point and direction: P(t) = point + t * direction
		static LineIntersection2D IntersectLines2D(
			const Point2Cartesian& p1, const Vector2Cartesian& d1,  // Line 1
			const Point2Cartesian& p2, const Vector2Cartesian& d2)  // Line 2
		{
			LineIntersection2D result;

			// Cross product of directions
			Real cross = d1.X() * d2.Y() - d1.Y() * d2.X();

			// Vector from p1 to p2
			Real dx = p2.X() - p1.X();
			Real dy = p2.Y() - p1.Y();

			if (std::abs(cross) < EPSILON)
			{
				// Lines are parallel - check if coincident
				Real crossP = dx * d1.Y() - dy * d1.X();
				if (std::abs(crossP) < EPSILON)
					result.type = LineIntersectionType2D::Coincident;
				else
					result.type = LineIntersectionType2D::Parallel;
				return result;
			}

			// Compute parameter t for line 1: P = p1 + t * d1
			Real t = (dx * d2.Y() - dy * d2.X()) / cross;

			result.type = LineIntersectionType2D::Point;
			result.point = Point2Cartesian(p1.X() + t * d1.X(), p1.Y() + t * d1.Y());
			return result;
		}

		// Convenience overload using Line2D
		static LineIntersection2D IntersectLines2D(const Line2D& line1, const Line2D& line2)
		{
			return IntersectLines2D(line1.StartPoint(), line1.Direction(), line2.StartPoint(), line2.Direction());
		}

		// ========================================================================
		// Line-Line Intersection (3D)
		// ========================================================================
		// Handles: intersecting, parallel, coincident, and skew lines.
		// For skew lines, returns the closest points on each line.
		// ========================================================================

		enum class LineIntersectionType3D
		{
			Parallel,       // Lines are parallel and distinct
			Coincident,     // Lines are the same
			Intersecting,   // Lines intersect at a single point
			Skew            // Lines are skew (don't intersect, not parallel)
		};

		struct LineIntersection3D
		{
			LineIntersectionType3D type = LineIntersectionType3D::Parallel;
			Point3Cartesian point;          // Intersection point (for Intersecting type)
			Point3Cartesian closest1;       // Closest point on line 1 (for Skew type)
			Point3Cartesian closest2;       // Closest point on line 2 (for Skew type)
			Real distance;                  // Distance between closest points (for Skew type)

			bool IsParallel() const { return type == LineIntersectionType3D::Parallel; }
			bool IsCoincident() const { return type == LineIntersectionType3D::Coincident; }
			bool IsIntersecting() const { return type == LineIntersectionType3D::Intersecting; }
			bool IsSkew() const { return type == LineIntersectionType3D::Skew; }
		};

		// Line defined by point and direction: P(t) = point + t * direction
		static LineIntersection3D IntersectLines3D(
			const Point3Cartesian& p1, const Vector3Cartesian& d1,  // Line 1
			const Point3Cartesian& p2, const Vector3Cartesian& d2)  // Line 2
		{
			LineIntersection3D result;
			result.distance = 0;

			// Cross product of directions
			Vector3Cartesian cross = VectorProduct(d1, d2);
			Real crossMagSq = cross.NormL2() * cross.NormL2();

			// Vector from p1 to p2
			Vector3Cartesian w(p1.X() - p2.X(), p1.Y() - p2.Y(), p1.Z() - p2.Z());

			if (crossMagSq < EPSILON * EPSILON)
			{
				// Lines are parallel - check if coincident
				Vector3Cartesian crossW = VectorProduct(d1, w);
				if (crossW.NormL2() < EPSILON)
					result.type = LineIntersectionType3D::Coincident;
				else
					result.type = LineIntersectionType3D::Parallel;
				return result;
			}

			// Lines are not parallel - find closest points
			// Using the formula for closest approach of two lines
			Real a = ScalarProduct(d1, d1);  // |d1|²
			Real b = ScalarProduct(d1, d2);  // d1 · d2
			Real c = ScalarProduct(d2, d2);  // |d2|²
			Real d = ScalarProduct(d1, w);   // d1 · w
			Real e = ScalarProduct(d2, w);   // d2 · w

			Real denom = a * c - b * b;

			Real t1 = (b * e - c * d) / denom;
			Real t2 = (a * e - b * d) / denom;

			result.closest1 = Point3Cartesian(p1.X() + t1 * d1.X(), p1.Y() + t1 * d1.Y(), p1.Z() + t1 * d1.Z());
			result.closest2 = Point3Cartesian(p2.X() + t2 * d2.X(), p2.Y() + t2 * d2.Y(), p2.Z() + t2 * d2.Z());
			result.distance = result.closest1.Dist(result.closest2);

			if (result.distance < EPSILON)
			{
				// Lines actually intersect
				result.type = LineIntersectionType3D::Intersecting;
				result.point = result.closest1;
			}
			else
			{
				// Lines are skew
				result.type = LineIntersectionType3D::Skew;
			}

			return result;
		}

		// Convenience overload using Line3D
		static LineIntersection3D IntersectLines3D(const Line3D& line1, const Line3D& line2)
		{
			return IntersectLines3D(line1.StartPoint(), line1.Direction(), line2.StartPoint(), line2.Direction());
		}

		// ========================================================================
		// Sutherland-Hodgman Polygon Clipping
		// ========================================================================
		// Clips a subject polygon against a CONVEX clipping polygon.
		// Time complexity: O(n * m) where n = subject vertices, m = clip edges
		// ========================================================================

	private:
		// Intersect segment (p1->p2) with infinite line through (l1, l2)
		// Returns intersection point and whether it exists
		static std::pair<Point2Cartesian, bool> IntersectSegmentWithLine(
			const Point2Cartesian& p1, const Point2Cartesian& p2,
			const Point2Cartesian& l1, const Point2Cartesian& l2)
		{
			// Direction vectors
			Real dx = p2.X() - p1.X();
			Real dy = p2.Y() - p1.Y();
			Real lx = l2.X() - l1.X();
			Real ly = l2.Y() - l1.Y();

			Real denom = dx * ly - dy * lx;
			if (std::abs(denom) < EPSILON)
			{
				// Parallel - no intersection
				return { Point2Cartesian(), false };
			}

			// Parameter t for segment p1->p2
			Real t = ((l1.X() - p1.X()) * ly - (l1.Y() - p1.Y()) * lx) / denom;

			// Only accept if within segment bounds (with small tolerance)
			if (t < -EPSILON || t > 1.0 + EPSILON)
			{
				return { Point2Cartesian(), false };
			}

			// Clamp to [0, 1]
			t = std::max(REAL(0), std::min(REAL(1), t));

			Point2Cartesian intersection(p1.X() + t * dx, p1.Y() + t * dy);
			return { intersection, true };
		}

		// Clip polygon against a single edge (half-plane)
		static std::vector<Point2Cartesian> ClipAgainstEdge(
			const std::vector<Point2Cartesian>& polygon,
			const Point2Cartesian& edgeStart,
			const Point2Cartesian& edgeEnd)
		{
			std::vector<Point2Cartesian> output;
			int n = static_cast<int>(polygon.size());
			if (n == 0) return output;

			// Edge direction for inside test (left side is inside for CCW clip polygon)
			auto isInside = [&](const Point2Cartesian& p) {
				return Cross(edgeStart, edgeEnd, p) >= -EPSILON;
			};

			for (int i = 0; i < n; i++)
			{
				const Point2Cartesian& current = polygon[i];
				const Point2Cartesian& next = polygon[(i + 1) % n];

				bool currentInside = isInside(current);
				bool nextInside = isInside(next);

				if (currentInside)
				{
					output.push_back(current);
					if (!nextInside)
					{
						// Exiting: add intersection with clip edge (infinite line)
						auto [point, found] = IntersectSegmentWithLine(current, next, edgeStart, edgeEnd);
						if (found)
							output.push_back(point);
					}
				}
				else if (nextInside)
				{
					// Entering: add intersection with clip edge (infinite line)
					auto [point, found] = IntersectSegmentWithLine(current, next, edgeStart, edgeEnd);
					if (found)
						output.push_back(point);
				}
			}

			return output;
		}

	public:
		static Polygon2D ClipPolygon(const Polygon2D& subject, const Polygon2D& clipRegion)
		{
			if (subject.NumVertices() < 3 || clipRegion.NumVertices() < 3)
				return Polygon2D();

			std::vector<Point2Cartesian> output = subject.Vertices();

			int clipN = clipRegion.NumVertices();
			for (int i = 0; i < clipN; i++)
			{
				if (output.empty()) break;

				const Point2Cartesian& edgeStart = clipRegion[i];
				const Point2Cartesian& edgeEnd = clipRegion[(i + 1) % clipN];

				output = ClipAgainstEdge(output, edgeStart, edgeEnd);
			}

			return output.size() >= 3 ? Polygon2D(output) : Polygon2D();
		}

		// Convenience method: clip to axis-aligned rectangle
		// Note: Rectangle vertices in CCW order for Sutherland-Hodgman
		static Polygon2D ClipToRect(const Polygon2D& subject, Real minX, Real minY, Real maxX, Real maxY)
		{
			// CCW order: bottom-left -> bottom-right -> top-right -> top-left
			Polygon2D rect({
				Point2Cartesian(minX, minY),  // bottom-left
				Point2Cartesian(maxX, minY),  // bottom-right
				Point2Cartesian(maxX, maxY),  // top-right
				Point2Cartesian(minX, maxY)   // top-left
			});
			return ClipPolygon(subject, rect);
		}

		// ========================================================================
		// Boolean Polygon Operations - Weiler-Atherton Algorithm
		// ========================================================================
		// Implements Union, Intersection, and Difference for simple polygons.
		// Returns potentially multiple result polygons.
		// Time complexity: O((n + k) log n) where k = intersections
		// ========================================================================

	private:
		struct WAVertex
		{
			Point2Cartesian point;
			int nextA = -1;           // Next vertex in polygon A
			int nextB = -1;           // Next vertex in polygon B
			bool isIntersection = false;
			bool isEntering = false;  // Entering polygon B (for A->B traversal)
			bool visited = false;
		};

		static void InsertIntersections(
			std::vector<WAVertex>& verticesA,
			std::vector<WAVertex>& verticesB,
			const Polygon2D& polyA,
			const Polygon2D& polyB)
		{
			int nA = polyA.NumVertices();
			int nB = polyB.NumVertices();

			// Check all edge pairs for intersections
			for (int i = 0; i < nA; i++)
			{
				const Point2Cartesian& a1 = polyA[i];
				const Point2Cartesian& a2 = polyA[(i + 1) % nA];

				for (int j = 0; j < nB; j++)
				{
					const Point2Cartesian& b1 = polyB[j];
					const Point2Cartesian& b2 = polyB[(j + 1) % nB];

					auto result = IntersectSegments(a1, a2, b1, b2);
					if (result.IsPointIntersection())
					{
						WAVertex iv;
						iv.point = result.point;
						iv.isIntersection = true;
						
						// Determine if this is an entering or exiting intersection
						// Use orientation: crossing from outside to inside of B
						Real crossBefore = Cross(b1, b2, a1);
						iv.isEntering = crossBefore < 0;  // Was outside, now entering

						verticesA.push_back(iv);
						verticesB.push_back(iv);
					}
				}
			}
		}

	public:
		// Polygon intersection (A ∩ B)
		static std::vector<Polygon2D> PolygonIntersection(const Polygon2D& polyA, const Polygon2D& polyB)
		{
			std::vector<Polygon2D> result;

			// Simple case: use Sutherland-Hodgman for convex clip region
			if (polyB.IsConvex())
			{
				Polygon2D clipped = ClipPolygon(polyA, polyB);
				if (clipped.NumVertices() >= 3)
					result.push_back(clipped);
				return result;
			}

			// For non-convex B, clip A against B, then B against A, take common region
			// This is a simplified approach - full Weiler-Atherton is complex
			
			// Fallback: if both are convex, result is convex
			if (polyA.IsConvex() && polyB.IsConvex())
			{
				Polygon2D clipped = ClipPolygon(polyA, polyB);
				if (clipped.NumVertices() >= 3)
					result.push_back(clipped);
				return result;
			}

			// For general non-convex case, use point-in-polygon tests
			// Build intersection by collecting vertices of A inside B and vice versa
			std::vector<Point2Cartesian> intersectionPts;
			
			// Add vertices of A that are inside B
			for (int i = 0; i < polyA.NumVertices(); i++)
			{
				if (polyB.Contains(polyA[i]))
					intersectionPts.push_back(polyA[i]);
			}
			
			// Add vertices of B that are inside A
			for (int i = 0; i < polyB.NumVertices(); i++)
			{
				if (polyA.Contains(polyB[i]))
					intersectionPts.push_back(polyB[i]);
			}
			
			// Add intersection points
			for (int i = 0; i < polyA.NumVertices(); i++)
			{
				for (int j = 0; j < polyB.NumVertices(); j++)
				{
					auto isect = IntersectSegments(
						polyA[i], polyA[(i + 1) % polyA.NumVertices()],
						polyB[j], polyB[(j + 1) % polyB.NumVertices()]);
					if (isect.IsPointIntersection())
						intersectionPts.push_back(isect.point);
				}
			}

			if (intersectionPts.size() >= 3)
			{
				// Form convex hull of intersection points as approximation
				Polygon2D hull = ConvexHull(intersectionPts);
				if (hull.NumVertices() >= 3)
					result.push_back(hull);
			}

			return result;
		}

		// Polygon union (A ∪ B) - simplified for convex polygons
		static std::vector<Polygon2D> PolygonUnion(const Polygon2D& polyA, const Polygon2D& polyB)
		{
			std::vector<Polygon2D> result;

			// Collect all vertices
			std::vector<Point2Cartesian> allPts;
			for (int i = 0; i < polyA.NumVertices(); i++)
				allPts.push_back(polyA[i]);
			for (int i = 0; i < polyB.NumVertices(); i++)
				allPts.push_back(polyB[i]);

			// For convex polygons, union is convex hull
			if (polyA.IsConvex() && polyB.IsConvex())
			{
				Polygon2D hull = ConvexHull(allPts);
				if (hull.NumVertices() >= 3)
					result.push_back(hull);
				return result;
			}

			// For general case, return convex hull as approximation
			// Full non-convex union requires complex boundary tracing
			Polygon2D hull = ConvexHull(allPts);
			if (hull.NumVertices() >= 3)
				result.push_back(hull);

			return result;
		}

		// Polygon difference (A - B) - simplified
		static std::vector<Polygon2D> PolygonDifference(const Polygon2D& polyA, const Polygon2D& polyB)
		{
			std::vector<Polygon2D> result;

			// Check if polygons don't overlap
			auto intersection = PolygonIntersection(polyA, polyB);
			if (intersection.empty())
			{
				// No overlap - return A unchanged
				result.push_back(polyA);
				return result;
			}

			// Collect vertices of A that are outside B
			std::vector<Point2Cartesian> outsidePts;
			for (int i = 0; i < polyA.NumVertices(); i++)
			{
				if (!polyB.Contains(polyA[i]))
					outsidePts.push_back(polyA[i]);
			}

			// Add intersection points on boundary of A
			for (int i = 0; i < polyA.NumVertices(); i++)
			{
				for (int j = 0; j < polyB.NumVertices(); j++)
				{
					auto isect = IntersectSegments(
						polyA[i], polyA[(i + 1) % polyA.NumVertices()],
						polyB[j], polyB[(j + 1) % polyB.NumVertices()]);
					if (isect.IsPointIntersection())
						outsidePts.push_back(isect.point);
				}
			}

			if (outsidePts.size() >= 3)
			{
				// Form polygon from outside points
				// This is approximate - proper difference may result in multiple polygons
				Polygon2D hull = ConvexHull(outsidePts);
				if (hull.NumVertices() >= 3)
					result.push_back(hull);
			}

			return result;
		}
	};

	// ============================================================================
	// Convenience namespace-level functions
	// ============================================================================

	inline Polygon2D ConvexHull(const std::vector<Point2Cartesian>& points)
	{
		return ComputationalGeometry::ConvexHull(std::vector<Point2Cartesian>(points));
	}

	inline Polygon2D ConvexHull(const Polygon2D& polygon)
	{
		return ComputationalGeometry::ConvexHull(polygon);
	}

	inline SegmentIntersection IntersectSegments(const SegmentLine2D& seg1, const SegmentLine2D& seg2)
	{
		return ComputationalGeometry::IntersectSegments(seg1, seg2);
	}

	inline SegmentIntersection IntersectSegments(
		const Point2Cartesian& p1, const Point2Cartesian& q1,
		const Point2Cartesian& p2, const Point2Cartesian& q2)
	{
		return ComputationalGeometry::IntersectSegments(p1, q1, p2, q2);
	}

	inline std::vector<Triangle2D> EarClipTriangulation(const Polygon2D& polygon)
	{
		return ComputationalGeometry::EarClipTriangulation(polygon);
	}

	inline Circle2D MinimumEnclosingCircle(const std::vector<Point2Cartesian>& points)
	{
		return ComputationalGeometry::MinimumEnclosingCircle(std::vector<Point2Cartesian>(points));
	}

	inline Circle2D MinimumEnclosingCircle(const Polygon2D& polygon)
	{
		return ComputationalGeometry::MinimumEnclosingCircle(polygon);
	}

	// P2 Algorithm convenience functions
	using ClosestPairResult = ComputationalGeometry::ClosestPairResult;
	using LineIntersectionType2D = ComputationalGeometry::LineIntersectionType2D;
	using LineIntersection2D = ComputationalGeometry::LineIntersection2D;
	using LineIntersectionType3D = ComputationalGeometry::LineIntersectionType3D;
	using LineIntersection3D = ComputationalGeometry::LineIntersection3D;

	inline ClosestPairResult FindClosestPair(const std::vector<Point2Cartesian>& points)
	{
		return ComputationalGeometry::ClosestPair(std::vector<Point2Cartesian>(points));
	}

	inline LineIntersection2D IntersectLines(const Point2Cartesian& p1, const Vector2Cartesian& d1,
	                                          const Point2Cartesian& p2, const Vector2Cartesian& d2)
	{
		return ComputationalGeometry::IntersectLines2D(p1, d1, p2, d2);
	}

	inline LineIntersection2D IntersectLines(const Line2D& line1, const Line2D& line2)
	{
		return ComputationalGeometry::IntersectLines2D(line1, line2);
	}

	inline LineIntersection3D IntersectLines(const Point3Cartesian& p1, const Vector3Cartesian& d1,
	                                          const Point3Cartesian& p2, const Vector3Cartesian& d2)
	{
		return ComputationalGeometry::IntersectLines3D(p1, d1, p2, d2);
	}

	inline LineIntersection3D IntersectLines(const Line3D& line1, const Line3D& line2)
	{
		return ComputationalGeometry::IntersectLines3D(line1, line2);
	}

	inline Polygon2D ClipPolygon(const Polygon2D& subject, const Polygon2D& clipRegion)
	{
		return ComputationalGeometry::ClipPolygon(subject, clipRegion);
	}

	inline Polygon2D ClipToRect(const Polygon2D& subject, Real minX, Real minY, Real maxX, Real maxY)
	{
		return ComputationalGeometry::ClipToRect(subject, minX, minY, maxX, maxY);
	}

	inline std::vector<Polygon2D> PolygonIntersection(const Polygon2D& a, const Polygon2D& b)
	{
		return ComputationalGeometry::PolygonIntersection(a, b);
	}

	inline std::vector<Polygon2D> PolygonUnion(const Polygon2D& a, const Polygon2D& b)
	{
		return ComputationalGeometry::PolygonUnion(a, b);
	}

	inline std::vector<Polygon2D> PolygonDifference(const Polygon2D& a, const Polygon2D& b)
	{
		return ComputationalGeometry::PolygonDifference(a, b);
	}
}

#endif // MML_COMPUTATIONAL_GEOMETRY_H
