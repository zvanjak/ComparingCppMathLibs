///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry2D.h                                                        ///
///  Description: 2D geometry classes (Triangle2D, Polygon2D, Circle, Ellipse)        ///
///               Intersection, area, perimeter calculations                          ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GEOMETRY_2D_H
#define MML_GEOMETRY_2D_H

// Standard headers - include what we use
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <vector>

#include "mml/MMLBase.h"

#include "mml/base/VectorTypes.h"
#include "mml/base/Geometry/Geometry.h"

namespace MML
{
	/// @brief Helper function for floating-point comparisons with tolerance
	/// @param a First value
	/// @param b Second value
	/// @param eps Tolerance (default: GEOMETRY_EPSILON)
	/// @return True if |a - b| < eps
	inline bool AreEqual(Real a, Real b, Real eps = Constants::GEOMETRY_EPSILON) {
		return std::abs(a - b) < eps;
	}

	/// @brief 2D infinite line defined by a point and direction vector
	/// @details Represents an infinite line in 2D space using parametric form: P(t) = point + t * direction.
	///          The direction is automatically normalized to a unit vector.
	///          Provides methods for point distance, closest point, perpendicular lines, and line-line intersection.
	class Line2D
	{
	private:
		Point2Cartesian _point;
		Vector2Cartesian _direction;					// unit vector in line direction

	public:
		/// @brief Constructs a line from a point and direction vector
		/// @param pnt A point on the line
		/// @param dir Direction vector (will be normalized)
		Line2D(const Point2Cartesian& pnt, const Vector2Cartesian& dir)
		{
			_point = pnt;
			_direction = dir.GetAsUnitVector();
		}

		/// @brief Constructs a line through two points
		/// @param a First point on the line
		/// @param b Second point on the line
		Line2D(const Point2Cartesian& a, const Point2Cartesian& b)
		{
			Vector2Cartesian dir(a, b);
			_point = a;
			_direction = dir.GetAsUnitVector();
		}

		/// @brief Gets the start point (const version)
		Point2Cartesian   StartPoint() const { return _point; }
		/// @brief Gets the start point (mutable reference)
		Point2Cartesian&  StartPoint() { return _point; }

		/// @brief Gets the unit direction vector (const version)
		Vector2Cartesian  Direction() const { return _direction; }
		/// @brief Gets the unit direction vector (mutable reference)
		Vector2Cartesian& Direction() { return _direction; }

		/// @brief Gets point on line at parameter t
		/// @param t Parameter value (signed distance along direction)
		/// @return Point at StartPoint + t * Direction
		Point2Cartesian operator()(Real t) const
		{
			Vector2Cartesian dist = t * _direction;
			Point2Cartesian ret = _point + dist;
			return ret;
		}

		/// @brief Calculates perpendicular distance from point to line
		/// @param p The point
		/// @return Shortest distance from p to the line
		Real DistanceToPoint(const Point2Cartesian& p) const
		{
			Vector2Cartesian v(_point, p);
			// Distance = |v × direction| (2D cross product magnitude)
			Real cross = v.X() * _direction.Y() - v.Y() * _direction.X();
			return std::abs(cross);
		}

		/// @brief Finds the closest point on the line to a given point
		/// @param p The point
		/// @return Point on line closest to p
		Point2Cartesian ClosestPoint(const Point2Cartesian& p) const
		{
			Vector2Cartesian v(_point, p);
			// Project v onto direction
			Real t = v.X() * _direction.X() + v.Y() * _direction.Y();
			return (*this)(t);
		}

		/// @brief Creates a perpendicular line through a given point
		/// @param throughPoint The point through which the perpendicular passes
		/// @return Line perpendicular to this one, passing through throughPoint
		Line2D Perpendicular(const Point2Cartesian& throughPoint) const
		{
			// Perpendicular direction in 2D: rotate 90 degrees
			Vector2Cartesian perpDir(-_direction.Y(), _direction.X());
			return Line2D(throughPoint, perpDir);
		}

		/// @brief Checks if a point lies on the line
		/// @param p The point to test
		/// @param epsilon Tolerance for the test
		/// @return True if point is within epsilon of the line
		bool Contains(const Point2Cartesian& p, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return DistanceToPoint(p) < epsilon;
		}

		/// @brief Tests for intersection with another line
		/// @param other The other line
		/// @param intersection Optional output parameter for intersection point
		/// @return True if lines intersect (not parallel), false if parallel
		bool Intersects(const Line2D& other, Point2Cartesian* intersection = nullptr) const
		{
			// Lines: P1 + t*D1 and P2 + s*D2
			// Solve: P1 + t*D1 = P2 + s*D2
			Real det = _direction.X() * other._direction.Y() - _direction.Y() * other._direction.X();
			
			if (std::abs(det) < Constants::GEOMETRY_EPSILON)
				return false; // Parallel or coincident
			
			if (intersection) {
				Vector2Cartesian dp(other._point, _point);
				Real t = (dp.X() * other._direction.Y() - dp.Y() * other._direction.X()) / det;
				*intersection = (*this)(t);
			}
			
			return true;
		}
	};

	/// @brief 2D line segment defined by two endpoints
	/// @details Represents a finite line segment in 2D space between two points.
	///          Provides methods for point-on-segment access, distance calculations,
	///          closest point computation, and segment-segment intersection tests.
	class SegmentLine2D
	{
	private:
		Point2Cartesian _point1;
		Point2Cartesian _point2;

	public:
		/// @brief Constructs a segment from two endpoints
		/// @param pnt1 Start point
		/// @param pnt2 End point
		SegmentLine2D(const Point2Cartesian& pnt1, const Point2Cartesian& pnt2) : _point1(pnt1), _point2(pnt2)
		{ }

		/// @brief Constructs a segment from a start point, direction, and length
		/// @param pnt1 Start point
		/// @param direction Direction vector (not necessarily unit)
		/// @param t Length parameter (endpoint = pnt1 + direction * t)
		SegmentLine2D(const Point2Cartesian& pnt1, const Vector2Cartesian& direction, Real t) : _point1(pnt1)
		{
			_point2 = pnt1 + direction * t;
		}

		/// @brief Gets the start point (const version)
		Point2Cartesian  StartPoint() const { return _point1; }
		/// @brief Gets the start point (mutable reference)
		Point2Cartesian& StartPoint() { return _point1; }

		/// @brief Gets the end point (const version)
		Point2Cartesian  EndPoint()  const { return _point2; }
		/// @brief Gets the end point (mutable reference)
		Point2Cartesian& EndPoint() { return _point2; }

		/// @brief Gets a point on the segment at parameter t ∈ [0,1]
		/// @param t Parameter value (0 = start, 1 = end)
		/// @return Point on segment at the specified parameter
		/// @throws GeometryError if t is outside [0,1]
		Point2Cartesian PointOnSegment(Real t) const
		{
			if (t < 0.0 || t > 1.0)
				throw GeometryError("SegmentLine2D::PointOnSegment t must be in [0,1]");

			Vector2Cartesian dist = t * Direction();
			Point2Cartesian ret = _point1 + dist;
			return ret;
		}

		/// @brief Gets the length of the segment
		Real                Length()    const { return _point1.Dist(_point2); }
		/// @brief Gets the direction vector from start to end (not normalized)
		Vector2Cartesian    Direction() const { return Vector2Cartesian(_point1, _point2); }
		
		/// @brief Gets the midpoint of the segment
		Point2Cartesian Midpoint() const
		{
			return Point2Cartesian((_point1.X() + _point2.X()) / 2.0,
			                      (_point1.Y() + _point2.Y()) / 2.0);
		}

		/// @brief Calculates the distance from a point to the segment
		/// @param p The point
		/// @return Shortest distance from p to any point on the segment
		Real DistanceToPoint(const Point2Cartesian& p) const
		{
			Vector2Cartesian v(_point1, _point2);
			Vector2Cartesian w(_point1, p);
			
			Real lenSq = v.NormL2() * v.NormL2();
			if (lenSq < Constants::GEOMETRY_EPSILON)
				return _point1.Dist(p); // Degenerate segment
			
			// Project w onto v
			Real t = (w.X() * v.X() + w.Y() * v.Y()) / lenSq;
			t = std::clamp(t, REAL(0.0), REAL(1.0)); // Clamp to segment
			
			Point2Cartesian projection = _point1 + v * t;
			return p.Dist(projection);
		}

		/// @brief Finds the closest point on the segment to a given point
		/// @param p The point
		/// @return Point on segment closest to p
		Point2Cartesian ClosestPoint(const Point2Cartesian& p) const
		{
			Vector2Cartesian v(_point1, _point2);
			Vector2Cartesian w(_point1, p);
			
			Real lenSq = v.NormL2() * v.NormL2();
			if (lenSq < Constants::GEOMETRY_EPSILON)
				return _point1; // Degenerate segment
			
			Real t = (w.X() * v.X() + w.Y() * v.Y()) / lenSq;
			t = std::clamp(t, REAL(0.0), REAL(1.0));
			
			return _point1 + v * t;
		}

		/// @brief Tests for intersection with another segment
		/// @param other The other segment
		/// @param intersection Optional output parameter for intersection point
		/// @return True if segments intersect (proper intersection)
		bool Intersects(const SegmentLine2D& other, Point2Cartesian* intersection = nullptr) const
		{
			Vector2Cartesian r = Direction();
			Vector2Cartesian s = other.Direction();
			Vector2Cartesian pq(_point1, other._point1);
			
			Real rxs = r.X() * s.Y() - r.Y() * s.X();
			Real pqxr = pq.X() * r.Y() - pq.Y() * r.X();
			
			// Check if parallel
			if (std::abs(rxs) < Constants::GEOMETRY_EPSILON) {
				return false; // Parallel or collinear (collinear overlap not handled)
			}
			
			// Compute parameters
			Real t = (pq.X() * s.Y() - pq.Y() * s.X()) / rxs;
			Real u = pqxr / rxs;
			
			// Check if intersection is within both segments
			if (t >= 0.0 && t <= 1.0 && u >= 0.0 && u <= 1.0) {
				if (intersection) {
					*intersection = _point1 + r * t;
				}
				return true;
			}
			
			return false;
		}
	};

	/// @brief 2D triangle defined by three vertices
	/// @details Professional 2D triangle class with cached side lengths for efficiency.
	///          Provides comprehensive geometric computations including area (signed and unsigned),
	///          perimeter, centroid, circumcenter, incenter, circumradius, inradius, angles,
	///          point containment tests, and triangle classification (right, isosceles, equilateral).
	class Triangle2D
	{
	private:
		Point2Cartesian _pnt1, _pnt2, _pnt3;
		mutable Real _a, _b, _c; // Cached side lengths
		mutable bool _sidesComputed;

		/// @brief Computes and caches side lengths on demand
		void ComputeSides() const
		{
			if (!_sidesComputed) {
				_a = _pnt1.Dist(_pnt2);
				_b = _pnt2.Dist(_pnt3);
				_c = _pnt3.Dist(_pnt1);
				_sidesComputed = true;
			}
		}

	public:
		/// @brief Constructs a triangle from three vertices
		/// @param pnt1 First vertex
		/// @param pnt2 Second vertex
		/// @param pnt3 Third vertex
		Triangle2D(const Point2Cartesian& pnt1, const Point2Cartesian& pnt2, const Point2Cartesian& pnt3) 
			: _pnt1(pnt1), _pnt2(pnt2), _pnt3(pnt3), _a(0), _b(0), _c(0), _sidesComputed(false)
		{ }

		/// @brief Gets first vertex (const version)
		Point2Cartesian  Pnt1() const { return _pnt1; }
		/// @brief Gets first vertex (mutable reference, invalidates cache)
		Point2Cartesian& Pnt1() { _sidesComputed = false; return _pnt1; }
		/// @brief Gets second vertex (const version)
		Point2Cartesian  Pnt2() const { return _pnt2; }
		/// @brief Gets second vertex (mutable reference, invalidates cache)
		Point2Cartesian& Pnt2() { _sidesComputed = false; return _pnt2; }
		/// @brief Gets third vertex (const version)
		Point2Cartesian  Pnt3() const { return _pnt3; }
		/// @brief Gets third vertex (mutable reference, invalidates cache)
		Point2Cartesian& Pnt3() { _sidesComputed = false; return _pnt3; }

		/// @brief Gets length of side a (P1 to P2)
		Real A() const { ComputeSides(); return _a; }
		/// @brief Gets length of side b (P2 to P3)
		Real B() const { ComputeSides(); return _b; }
		/// @brief Gets length of side c (P3 to P1)
		Real C() const { ComputeSides(); return _c; }

		/// @brief Calculates the perimeter
		Real Perimeter() const { return A() + B() + C(); }

		/// @brief Calculates the area using Heron's formula
		Real Area() const
		{
			Real a = A(), b = B(), c = C();
			Real s = (a + b + c) / 2.0;
			return std::sqrt(s * (s - a) * (s - b) * (s - c));
		}

		/// @brief Calculates the signed area (positive = CCW, negative = CW)
		Real SignedArea() const
		{
			Real area = (_pnt2.X() - _pnt1.X()) * (_pnt3.Y() - _pnt1.Y()) -
			           (_pnt3.X() - _pnt1.X()) * (_pnt2.Y() - _pnt1.Y());
			return area / 2.0;
		}

		/// @brief Calculates the centroid (geometric center)
		/// @return Point at (P1 + P2 + P3) / 3
		Point2Cartesian Centroid() const
		{
			return Point2Cartesian((_pnt1.X() + _pnt2.X() + _pnt3.X()) / 3.0,
			                      (_pnt1.Y() + _pnt2.Y() + _pnt3.Y()) / 3.0);
		}

		/// @brief Calculates the circumcenter (center of circumscribed circle)
		/// @throws GeometryError if triangle is degenerate
		Point2Cartesian Circumcenter() const
		{
			Real D = 2.0 * (_pnt1.X() * (_pnt2.Y() - _pnt3.Y()) +
			               _pnt2.X() * (_pnt3.Y() - _pnt1.Y()) +
			               _pnt3.X() * (_pnt1.Y() - _pnt2.Y()));
			
			if (std::abs(D) < Constants::GEOMETRY_EPSILON)
				throw GeometryError("Triangle2D::Circumcenter - degenerate triangle");
			
			Real p1Sq = _pnt1.X() * _pnt1.X() + _pnt1.Y() * _pnt1.Y();
			Real p2Sq = _pnt2.X() * _pnt2.X() + _pnt2.Y() * _pnt2.Y();
			Real p3Sq = _pnt3.X() * _pnt3.X() + _pnt3.Y() * _pnt3.Y();
			
			Real ux = (p1Sq * (_pnt2.Y() - _pnt3.Y()) +
			          p2Sq * (_pnt3.Y() - _pnt1.Y()) +
			          p3Sq * (_pnt1.Y() - _pnt2.Y())) / D;
			
			Real uy = (p1Sq * (_pnt3.X() - _pnt2.X()) +
			          p2Sq * (_pnt1.X() - _pnt3.X()) +
			          p3Sq * (_pnt2.X() - _pnt1.X())) / D;
			
			return Point2Cartesian(ux, uy);
		}

		/// @brief Calculates the circumradius (radius of circumscribed circle)
		/// @throws GeometryError if triangle is degenerate
		Real CircumRadius() const
		{
			Real a = A(), b = B(), c = C();
			Real area = Area();
			
			if (area < Constants::GEOMETRY_EPSILON)
				throw GeometryError("Triangle2D::CircumRadius - degenerate triangle");
			
			return (a * b * c) / (4.0 * area);
		}

		/// @brief Calculates the incenter (center of inscribed circle)
		/// @throws GeometryError if triangle is degenerate
		Point2Cartesian Incenter() const
		{
			Real a = A(), b = B(), c = C();
			Real perimeter = a + b + c;
			
			if (perimeter < Constants::GEOMETRY_EPSILON)
				throw GeometryError("Triangle2D::Incenter - degenerate triangle");
			
			Real x = (a * _pnt3.X() + b * _pnt1.X() + c * _pnt2.X()) / perimeter;
			Real y = (a * _pnt3.Y() + b * _pnt1.Y() + c * _pnt2.Y()) / perimeter;
			
			return Point2Cartesian(x, y);
		}

		/// @brief Calculates the inradius (radius of inscribed circle)
		/// @throws GeometryError if triangle is degenerate
		Real InRadius() const
		{
			Real area = Area();
			Real s = Perimeter() / 2.0;
			
			if (s < Constants::GEOMETRY_EPSILON)
				throw GeometryError("Triangle2D::InRadius - degenerate triangle");
			
			return area / s;
		}

		/// @brief Calculates angle A at vertex 3 (opposite to side a) in radians
		Real AngleA() const
		{
			Real a = A(), b = B(), c = C();
			// Law of cosines: a² = b² + c² - 2bc·cos(A)
			Real cosA = (b * b + c * c - a * a) / (2.0 * b * c);
			return std::acos(std::clamp(cosA, REAL(-1.0), REAL(1.0)));
		}

		/// @brief Calculates angle B at vertex 1 (opposite to side b) in radians
		Real AngleB() const
		{
			Real a = A(), b = B(), c = C();
			Real cosB = (a * a + c * c - b * b) / (2.0 * a * c);
			return std::acos(std::clamp(cosB, REAL(-1.0), REAL(1.0)));
		}

		/// @brief Calculates angle C at vertex 2 (opposite to side c) in radians
		Real AngleC() const
		{
			Real a = A(), b = B(), c = C();
			Real cosC = (a * a + b * b - c * c) / (2.0 * a * b);
			return std::acos(std::clamp(cosC, REAL(-1.0), REAL(1.0)));
		}

		/// @brief Tests if a point is inside the triangle using barycentric coordinates
		/// @param p The point to test
		/// @param epsilon Tolerance for boundary cases
		/// @return True if point is inside or on the boundary
		bool Contains(const Point2Cartesian& p, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			// Compute barycentric coordinates
			Real denom = (_pnt2.Y() - _pnt3.Y()) * (_pnt1.X() - _pnt3.X()) +
			            (_pnt3.X() - _pnt2.X()) * (_pnt1.Y() - _pnt3.Y());
			
			if (std::abs(denom) < epsilon)
				return false; // Degenerate triangle
			
			Real a = ((_pnt2.Y() - _pnt3.Y()) * (p.X() - _pnt3.X()) +
			         (_pnt3.X() - _pnt2.X()) * (p.Y() - _pnt3.Y())) / denom;
			
			Real b = ((_pnt3.Y() - _pnt1.Y()) * (p.X() - _pnt3.X()) +
			         (_pnt1.X() - _pnt3.X()) * (p.Y() - _pnt3.Y())) / denom;
			
			Real c = 1.0 - a - b;
			
			// Point is inside if all barycentric coordinates are non-negative
			return (a >= -epsilon) && (b >= -epsilon) && (c >= -epsilon);
		}

		/// @brief Tests if the triangle is a right triangle
		/// @param epsilon Tolerance for the test
		bool IsRight(Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			Real a = A(), b = B(), c = C();
			Real aSq = a * a, bSq = b * b, cSq = c * c;
			
			return AreEqual(aSq + bSq, cSq, epsilon) ||
			       AreEqual(aSq + cSq, bSq, epsilon) ||
			       AreEqual(bSq + cSq, aSq, epsilon);
		}

		/// @brief Tests if the triangle is isosceles (at least two equal sides)
		/// @param epsilon Tolerance for the test
		bool IsIsosceles(Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			Real a = A(), b = B(), c = C();
			return AreEqual(a, b, epsilon) || AreEqual(a, c, epsilon) || AreEqual(b, c, epsilon);
		}

		/// @brief Tests if the triangle is equilateral (all sides equal)
		/// @param epsilon Tolerance for the test
		bool IsEquilateral(Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			Real a = A(), b = B(), c = C();
			return AreEqual(a, b, epsilon) && AreEqual(a, c, epsilon);
		}

		/// @brief Tests if vertices are ordered counter-clockwise
		bool IsCounterClockwise() const
		{
			return SignedArea() > 0.0;
		}

		/// @brief Tests if vertices are ordered clockwise
		bool IsClockwise() const
		{
			return SignedArea() < 0.0;
		}
	};

	/// @brief 2D polygon defined by an ordered sequence of vertices
	/// @details Professional computational geometry polygon class supporting
	///          simple and convex polygons. Provides comprehensive operations
	///          including area (shoelace formula), centroid, bounding box,
	///          point containment (ray casting and winding number), convexity test,
	///          simplicity test, and basic triangularization.
	class Polygon2D
	{
	private:
		std::vector<Point2Cartesian> _vertices;

		/// @brief Helper for segment intersection test (proper intersection only)
		static bool SegmentsIntersect(const Point2Cartesian& p1, const Point2Cartesian& p2,
		                              const Point2Cartesian& p3, const Point2Cartesian& p4)
		{
			auto sign = [](Real val) { return (val > 0) - (val < 0); };
			
			// Compute cross products for orientation tests
			Real d1 = (p3.X() - p1.X()) * (p2.Y() - p1.Y()) - (p3.Y() - p1.Y()) * (p2.X() - p1.X());
			Real d2 = (p4.X() - p1.X()) * (p2.Y() - p1.Y()) - (p4.Y() - p1.Y()) * (p2.X() - p1.X());
			Real d3 = (p1.X() - p3.X()) * (p4.Y() - p3.Y()) - (p1.Y() - p3.Y()) * (p4.X() - p3.X());
			Real d4 = (p2.X() - p3.X()) * (p4.Y() - p3.Y()) - (p2.Y() - p3.Y()) * (p4.X() - p3.X());
			
			// Check if segments straddle each other
			if (sign(d1) * sign(d2) < 0 && sign(d3) * sign(d4) < 0)
				return true;
			
			return false;
		}

	public:
		/// @brief Default constructor - creates empty polygon
		Polygon2D() {}
		
		/// @brief Constructs polygon from vector of vertices
		/// @param vertices The vertices in order
		Polygon2D(const std::vector<Point2Cartesian>& vertices) : _vertices(vertices) {}
		
		/// @brief Constructs polygon from initializer list
		/// @param list The vertices in order
		Polygon2D(std::initializer_list<Point2Cartesian> list) : _vertices(list) {}

		/// @brief Gets the number of vertices
		int NumVertices() const { return static_cast<int>(_vertices.size()); }
		
		/// @brief Gets const reference to vertices vector
		const std::vector<Point2Cartesian>& Vertices() const { return _vertices; }
		/// @brief Gets mutable reference to vertices vector
		std::vector<Point2Cartesian>& Vertices() { return _vertices; }
		
		/// @brief Index operator for vertex access (const)
		const Point2Cartesian& operator[](int i) const { return _vertices[i]; }
		/// @brief Index operator for vertex access (mutable)
		Point2Cartesian& operator[](int i) { return _vertices[i]; }
		
		/// @brief Gets vertex by index with bounds checking
		/// @throws VectorAccessBoundsError if index out of range
		const Point2Cartesian& Vertex(int i) const { 
			if (i < 0 || i >= NumVertices())
				throw VectorAccessBoundsError("Polygon2D::Vertex - index out of range", i, NumVertices());
			return _vertices[i]; 
		}
		
		/// @brief Adds a vertex to the polygon
		void AddVertex(const Point2Cartesian& p) { _vertices.push_back(p); }
		
		/// @brief Removes all vertices
		void Clear() { _vertices.clear(); }

		/// @brief Gets edge as a segment
		/// @param i Edge index (0 to NumVertices-1)
		/// @throws VectorAccessBoundsError if index out of range
		SegmentLine2D Edge(int i) const {
			if (i < 0 || i >= NumVertices())
				throw VectorAccessBoundsError("Polygon2D::Edge - index out of range", i, NumVertices());
			return SegmentLine2D(_vertices[i], _vertices[(i + 1) % NumVertices()]);
		}

		/// @brief Calculates the perimeter
		Real Perimeter() const {
			if (NumVertices() < 2) return 0.0;
			
			Real perimeter = 0.0;
			int n = NumVertices();
			for (int i = 0; i < n; i++) {
				perimeter += _vertices[i].Dist(_vertices[(i + 1) % n]);
			}
			return perimeter;
		}

		/// @brief Calculates the signed area using shoelace formula
		/// @return Positive for CCW, negative for CW orientation
		Real SignedArea() const {
			if (NumVertices() < 3) return 0.0;
			
			Real area = 0.0;
			int n = NumVertices();
			for (int i = 0; i < n; i++) {
				area += _vertices[i].X() * _vertices[(i + 1) % n].Y();
				area -= _vertices[i].Y() * _vertices[(i + 1) % n].X();
			}
			return area / 2.0;
		}

		/// @brief Calculates the unsigned area
		Real Area() const {
			return std::abs(SignedArea());
		}

		/// @brief Calculates the centroid (geometric center)
		/// @throws GeometryError if polygon is empty or degenerate
		Point2Cartesian Centroid() const {
			if (NumVertices() == 0)
				throw GeometryError("Polygon2D::Centroid - empty polygon");
			
			if (NumVertices() == 1)
				return _vertices[0];
			
			if (NumVertices() == 2)
				return Point2Cartesian((_vertices[0].X() + _vertices[1].X()) / 2.0,
				                      (_vertices[0].Y() + _vertices[1].Y()) / 2.0);
			
			// For polygons with 3+ vertices, use area-weighted formula
			Real cx = 0.0, cy = 0.0;
			Real signedArea = 0.0;
			int n = NumVertices();
			
			for (int i = 0; i < n; i++) {
				int j = (i + 1) % n;
				Real cross = _vertices[i].X() * _vertices[j].Y() - _vertices[j].X() * _vertices[i].Y();
				signedArea += cross;
				cx += (_vertices[i].X() + _vertices[j].X()) * cross;
				cy += (_vertices[i].Y() + _vertices[j].Y()) * cross;
			}
			
			signedArea /= 2.0;
			if (std::abs(signedArea) < Constants::GEOMETRY_EPSILON)
				throw GeometryError("Polygon2D::Centroid - degenerate polygon (zero area)");
			
			cx /= (6.0 * signedArea);
			cy /= (6.0 * signedArea);
			
			return Point2Cartesian(cx, cy);
		}

		/// @brief Axis-aligned bounding box structure
		struct BoundingBox {
			Real minX, maxX, minY, maxY;
			
			/// @brief Gets the width of the bounding box
			Real Width() const { return maxX - minX; }
			/// @brief Gets the height of the bounding box
			Real Height() const { return maxY - minY; }
			/// @brief Gets the center of the bounding box
			Point2Cartesian Center() const { return Point2Cartesian((minX + maxX) / 2.0, (minY + maxY) / 2.0); }
		};
		
		/// @brief Computes the axis-aligned bounding box
		/// @throws GeometryError if polygon is empty
		BoundingBox GetBoundingBox() const {
			if (NumVertices() == 0)
				throw GeometryError("Polygon2D::GetBoundingBox - empty polygon");
			
			BoundingBox box;
			box.minX = box.maxX = _vertices[0].X();
			box.minY = box.maxY = _vertices[0].Y();
			
			for (int i = 1; i < NumVertices(); i++) {
				box.minX = std::min(box.minX, _vertices[i].X());
				box.maxX = std::max(box.maxX, _vertices[i].X());
				box.minY = std::min(box.minY, _vertices[i].Y());
				box.maxY = std::max(box.maxY, _vertices[i].Y());
			}
			
			return box;
		}

		/// @brief Tests if vertices are ordered counter-clockwise
		bool IsCounterClockwise() const {
			return SignedArea() > 0.0;
		}
		
		/// @brief Tests if vertices are ordered clockwise
		bool IsClockwise() const {
			return SignedArea() < 0.0;
		}

		/// @brief Reverses the vertex order
		void Reverse() {
			std::reverse(_vertices.begin(), _vertices.end());
		}

		/// @brief Tests if the polygon is simple (no self-intersections)
		bool IsSimple() const {
			int n = NumVertices();
			if (n < 3) return false;
			
			// Check all non-adjacent edge pairs for intersections
			for (int i = 0; i < n; i++) {
				Point2Cartesian p1 = _vertices[i];
				Point2Cartesian p2 = _vertices[(i + 1) % n];
				
				// Check against non-adjacent edges
				for (int j = i + 2; j < n; j++) {
					// Skip if edges are adjacent (share a vertex)
					if (j == (i + n - 1) % n) continue;
					
					Point2Cartesian p3 = _vertices[j];
					Point2Cartesian p4 = _vertices[(j + 1) % n];
					
					if (SegmentsIntersect(p1, p2, p3, p4))
						return false;
				}
			}
			
			return true;
		}

		/// @brief Tests if the polygon is convex
		bool IsConvex() const {
			int n = NumVertices();
			if (n < 3) return false;
			
			bool hasPositive = false;
			bool hasNegative = false;
			
			for (int i = 0; i < n; i++) {
				Point2Cartesian p0 = _vertices[i];
				Point2Cartesian p1 = _vertices[(i + 1) % n];
				Point2Cartesian p2 = _vertices[(i + 2) % n];
				
				// Compute cross product of edges (p0->p1) and (p1->p2)
				Vector2Cartesian v1(p0, p1);
				Vector2Cartesian v2(p1, p2);
				Real cross = v1.X() * v2.Y() - v1.Y() * v2.X();
				
				if (cross > Constants::GEOMETRY_EPSILON) hasPositive = true;
				if (cross < -Constants::GEOMETRY_EPSILON) hasNegative = true;
				
				// If we have both signs, polygon is not convex
				if (hasPositive && hasNegative)
					return false;
			}
			
			return true;
		}

		/// @brief Tests if a point is inside the polygon using ray-casting
		/// @details Works for simple polygons (both convex and non-convex)
		/// @param point The point to test
		/// @return True if point is inside the polygon
		bool Contains(const Point2Cartesian& point) const {
			int n = NumVertices();
			if (n < 3) return false;
			
			// Ray casting: count intersections of horizontal ray from point to the right
			int intersections = 0;
			
			for (int i = 0; i < n; i++) {
				Point2Cartesian p1 = _vertices[i];
				Point2Cartesian p2 = _vertices[(i + 1) % n];
				
				// Check if ray intersects edge
				if ((p1.Y() > point.Y()) != (p2.Y() > point.Y())) {
					// Compute x-coordinate of intersection
					Real xIntersect = p1.X() + (point.Y() - p1.Y()) * (p2.X() - p1.X()) / (p2.Y() - p1.Y());
					
					if (point.X() < xIntersect)
						intersections++;
				}
			}
			
			// Odd number of intersections = inside
			return (intersections % 2) == 1;
		}

		/// @brief Computes the winding number for a point
		/// @details More robust than ray-casting for complex polygons
		/// @param point The point to test
		/// @return Winding number (non-zero means inside)
		int WindingNumber(const Point2Cartesian& point) const {
			int n = NumVertices();
			if (n < 3) return 0;
			
			int wn = 0; // winding number counter
			
			for (int i = 0; i < n; i++) {
				Point2Cartesian p1 = _vertices[i];
				Point2Cartesian p2 = _vertices[(i + 1) % n];
				
				if (p1.Y() <= point.Y()) {
					if (p2.Y() > point.Y()) {
						// Upward crossing
						Real cross = (p2.X() - p1.X()) * (point.Y() - p1.Y()) - (point.X() - p1.X()) * (p2.Y() - p1.Y());
						if (cross > 0) {
							wn++; // Point is left of edge
						}
					}
				} else {
					if (p2.Y() <= point.Y()) {
						// Downward crossing
						Real cross = (p2.X() - p1.X()) * (point.Y() - p1.Y()) - (point.X() - p1.X()) * (p2.Y() - p1.Y());
						if (cross < 0) {
							wn--; // Point is right of edge
						}
					}
				}
			}
			
			return wn;
		}

		/// @brief Legacy alias for Vertices()
		std::vector<Point2Cartesian> Points() const { return _vertices; }
		/// @brief Legacy alias for Vertices() (mutable)
		std::vector<Point2Cartesian>& Points() { return _vertices; }
		/// @brief Legacy alias for Contains()
		bool IsInside(const Point2Cartesian& pnt) const { return Contains(pnt); }

		/// @brief Decomposes polygon into triangles
		/// @details Uses fan triangulation (works correctly for convex polygons)
		/// @return Vector of triangles covering the polygon
		std::vector<Triangle2D> Triangularization() const {
			std::vector<Triangle2D> triangles;
			int n = NumVertices();
			
			if (n < 3) return triangles;
			if (n == 3) {
				triangles.push_back(Triangle2D(_vertices[0], _vertices[1], _vertices[2]));
				return triangles;
			}
			
			// Simple fan triangulation from first vertex (works for convex polygons)
			// For non-convex, this is a placeholder - full ear clipping would be more complex
			for (int i = 1; i < n - 1; i++) {
				triangles.push_back(Triangle2D(_vertices[0], _vertices[i], _vertices[i + 1]));
			}
			
			return triangles;
		}
	};

	/// @brief Circle positioned in 2D space with center and radius
	/// @details Provides comprehensive circle operations including point containment,
	///          closest point, tangent vectors, arc/sector calculations, and
	///          intersection tests with other circles and lines.
	class Circle2D
	{
	private:
		Point2Cartesian _center;
		Real _radius;

	public:
		/// @brief Default constructor - unit circle at origin
		Circle2D() : _center(0, 0), _radius(1) {}
		/// @brief Constructs a circle from center point and radius
		/// @param center Center point
		/// @param radius Radius (must be non-negative)
		/// @throws GeometryError if radius is negative
		Circle2D(const Point2Cartesian& center, Real radius) : _center(center), _radius(radius)
		{
			if (radius < 0)
				throw GeometryError("Circle2D - radius must be non-negative");
		}
		/// @brief Constructs a circle from center coordinates and radius
		/// @param centerX Center x-coordinate
		/// @param centerY Center y-coordinate
		/// @param radius Radius (must be non-negative)
		/// @throws GeometryError if radius is negative
		Circle2D(Real centerX, Real centerY, Real radius) : _center(centerX, centerY), _radius(radius)
		{
			if (radius < 0)
				throw GeometryError("Circle2D - radius must be non-negative");
		}

		/// @brief Creates a circle from two diameter endpoints
		static Circle2D FromDiameter(const Point2Cartesian& p1, const Point2Cartesian& p2)
		{
			Point2Cartesian center((p1.X() + p2.X()) / 2, (p1.Y() + p2.Y()) / 2);
			Real radius = p1.Dist(p2) / 2;
			return Circle2D(center, radius);
		}

		/// @brief Creates the circumcircle of three points
		static Circle2D FromThreePoints(const Point2Cartesian& p1, const Point2Cartesian& p2, const Point2Cartesian& p3)
		{
			// Circumcircle of triangle
			Triangle2D tri(p1, p2, p3);
			return Circle2D(tri.Circumcenter(), tri.CircumRadius());
		}

		/// @brief Creates a unit circle centered at origin
		static Circle2D UnitCircle() { return Circle2D(Point2Cartesian(0, 0), 1); }

		/// @brief Gets the center (const version)
		Point2Cartesian  Center() const { return _center; }
		/// @brief Gets the center (mutable reference)
		Point2Cartesian& Center() { return _center; }
		/// @brief Gets the radius (const version)
		Real  Radius() const { return _radius; }
		/// @brief Gets the radius (mutable reference)
		Real& Radius() { return _radius; }
		/// @brief Gets the diameter
		Real  Diameter() const { return 2 * _radius; }

		/// @brief Calculates the area
		Real Area() const { return Constants::PI * _radius * _radius; }
		/// @brief Calculates the circumference
		Real Circumference() const { return 2 * Constants::PI * _radius; }
		/// @brief Alias for Circumference()
		Real Perimeter() const { return Circumference(); }

		/// @brief Gets the point on the circle at angle theta
		/// @param theta Angle from positive x-axis (in radians)
		Point2Cartesian PointAt(Real theta) const
		{
			return Point2Cartesian(_center.X() + _radius * std::cos(theta),
			                       _center.Y() + _radius * std::sin(theta));
		}

		/// @brief Calculates arc length for given central angle
		/// @param theta Central angle in radians
		Real ArcLength(Real theta) const { return _radius * std::abs(theta); }

		/// @brief Calculates sector area for given central angle
		/// @param theta Central angle in radians
		Real SectorArea(Real theta) const { return 0.5 * _radius * _radius * std::abs(theta); }

		/// @brief Calculates chord length for given central angle
		/// @param theta Central angle in radians
		Real ChordLength(Real theta) const { return 2 * _radius * std::sin(std::abs(theta) / 2); }

		/// @brief Gets distance from center to a point
		Real DistanceFromCenter(const Point2Cartesian& p) const { return _center.Dist(p); }

		/// @brief Gets signed distance from circle boundary to point
		/// @return Negative if inside, positive if outside
		Real SignedDistance(const Point2Cartesian& p) const { return DistanceFromCenter(p) - _radius; }
		/// @brief Gets absolute distance from circle boundary to point
		Real DistanceToPoint(const Point2Cartesian& p) const { return std::abs(SignedDistance(p)); }

		/// @brief Tests if a point is inside or on the circle
		/// @param p The point to test
		/// @param epsilon Tolerance for boundary cases
		bool Contains(const Point2Cartesian& p, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return DistanceFromCenter(p) <= _radius + epsilon;
		}

		/// @brief Tests if a point is on the circle boundary
		/// @param p The point to test
		/// @param epsilon Tolerance for the test
		bool IsOnBoundary(const Point2Cartesian& p, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return std::abs(DistanceFromCenter(p) - _radius) < epsilon;
		}

		/// @brief Finds the closest point on the circle to a given point
		/// @param p The point
		/// @return Point on circle closest to p
		Point2Cartesian ClosestPoint(const Point2Cartesian& p) const
		{
			Real dist = DistanceFromCenter(p);
			if (dist < Constants::GEOMETRY_EPSILON)
			{
				// Point at center - return arbitrary point on circle
				return PointAt(0);
			}
			// Scale vector from center to point to radius length
			Real scale = _radius / dist;
			return Point2Cartesian(_center.X() + scale * (p.X() - _center.X()),
			                       _center.Y() + scale * (p.Y() - _center.Y()));
		}

		/// @brief Gets the tangent vector at angle theta
		/// @param theta Angle in radians
		/// @return Unit tangent vector (perpendicular to radius)
		Vector2Cartesian TangentAt(Real theta) const
		{
			return Vector2Cartesian(-std::sin(theta), std::cos(theta));
		}

		/// @brief Tests for intersection with another circle
		bool Intersects(const Circle2D& other) const
		{
			Real d = _center.Dist(other._center);
			return d <= _radius + other._radius && d >= std::abs(_radius - other._radius);
		}

		/// @brief Tests for intersection with a line
		bool Intersects(const Line2D& line) const
		{
			return line.DistanceToPoint(_center) <= _radius;
		}

		/// @brief Gets the axis-aligned bounding box
		Polygon2D::BoundingBox GetBoundingBox() const
		{
			Polygon2D::BoundingBox box;
			box.minX = _center.X() - _radius;
			box.maxX = _center.X() + _radius;
			box.minY = _center.Y() - _radius;
			box.maxY = _center.Y() + _radius;
			return box;
		}

		/// @brief Creates a translated copy of the circle
		/// @param v Translation vector
		Circle2D Translated(const Vector2Cartesian& v) const
		{
			return Circle2D(_center + v, _radius);
		}

		/// @brief Creates a scaled copy of the circle (from center)
		/// @param factor Scale factor (must be positive)
		/// @throws GeometryError if factor is not positive
		Circle2D Scaled(Real factor) const
		{
			if (factor <= 0)
				throw GeometryError("Circle2D::Scaled - factor must be positive");
			return Circle2D(_center, _radius * factor);
		}
	};

	/// @brief 2D axis-aligned bounding box (AABB)
	/// @details Represents a rectangular region aligned with the coordinate axes.
	///          Provides comprehensive operations including point/box containment,
	///          distance calculations, intersection/union, and transformation methods.
	class Box2D
	{
	private:
		Point2Cartesian _min;  // Bottom-left corner
		Point2Cartesian _max;  // Top-right corner

	public:
		/// @brief Default constructor - unit box from (0,0) to (1,1)
		Box2D() : _min(0, 0), _max(1, 1) {}
		
		/// @brief Constructs a box from corner points
		/// @param min Bottom-left corner
		/// @param max Top-right corner
		Box2D(const Point2Cartesian& min, const Point2Cartesian& max) : _min(min), _max(max)
		{
			Normalize();
		}
		
		/// @brief Constructs a box from coordinates
		/// @param minX Minimum x-coordinate
		/// @param minY Minimum y-coordinate
		/// @param maxX Maximum x-coordinate
		/// @param maxY Maximum y-coordinate
		Box2D(Real minX, Real minY, Real maxX, Real maxY) : _min(minX, minY), _max(maxX, maxY)
		{
			Normalize();
		}

		/// @brief Creates a box from center and dimensions
		static Box2D FromCenterAndSize(const Point2Cartesian& center, Real width, Real height)
		{
			Real halfW = width / 2;
			Real halfH = height / 2;
			return Box2D(center.X() - halfW, center.Y() - halfH,
			            center.X() + halfW, center.Y() + halfH);
		}

		/// @brief Creates a box from center and half-extents
		static Box2D FromCenterAndHalfExtents(const Point2Cartesian& center, Real halfWidth, Real halfHeight)
		{
			return Box2D(center.X() - halfWidth, center.Y() - halfHeight,
			            center.X() + halfWidth, center.Y() + halfHeight);
		}

		/// @brief Creates a bounding box for a set of points
		/// @throws GeometryError if points vector is empty
		static Box2D FromPoints(const std::vector<Point2Cartesian>& points)
		{
			if (points.empty())
				throw GeometryError("Box2D::FromPoints - empty point set");
			
			Real minX = points[0].X(), maxX = points[0].X();
			Real minY = points[0].Y(), maxY = points[0].Y();
			
			for (size_t i = 1; i < points.size(); ++i)
			{
				minX = std::min(minX, points[i].X());
				maxX = std::max(maxX, points[i].X());
				minY = std::min(minY, points[i].Y());
				maxY = std::max(maxY, points[i].Y());
			}
			
			return Box2D(minX, minY, maxX, maxY);
		}

		/// @brief Creates a unit box from (0,0) to (1,1)
		static Box2D UnitBox() { return Box2D(0, 0, 1, 1); }

		/// @brief Ensures min <= max for all coordinates
		void Normalize()
		{
			if (_min.X() > _max.X()) std::swap(_min.X(), _max.X());
			if (_min.Y() > _max.Y()) std::swap(_min.Y(), _max.Y());
		}

		/// @brief Gets the minimum corner (const version)
		Point2Cartesian  Min() const { return _min; }
		/// @brief Gets the minimum corner (mutable reference)
		Point2Cartesian& Min() { return _min; }
		/// @brief Gets the maximum corner (const version)
		Point2Cartesian  Max() const { return _max; }
		/// @brief Gets the maximum corner (mutable reference)
		Point2Cartesian& Max() { return _max; }

		/// @brief Gets the minimum x-coordinate
		Real MinX() const { return _min.X(); }
		/// @brief Gets the minimum y-coordinate
		Real MinY() const { return _min.Y(); }
		/// @brief Gets the maximum x-coordinate
		Real MaxX() const { return _max.X(); }
		/// @brief Gets the maximum y-coordinate
		Real MaxY() const { return _max.Y(); }

		/// @brief Gets the width
		Real Width() const { return _max.X() - _min.X(); }
		/// @brief Gets the height
		Real Height() const { return _max.Y() - _min.Y(); }
		/// @brief Gets the size as a vector
		Vector2Cartesian Size() const { return Vector2Cartesian(Width(), Height()); }
		/// @brief Gets the half-extents
		Vector2Cartesian HalfExtents() const { return Vector2Cartesian(Width() / 2, Height() / 2); }
		/// @brief Gets the diagonal length
		Real Diagonal() const { return std::sqrt(Width() * Width() + Height() * Height()); }
		/// @brief Gets the aspect ratio (width/height)
		Real AspectRatio() const { return Width() / Height(); }

		/// @brief Calculates the area
		Real Area() const { return Width() * Height(); }
		/// @brief Calculates the perimeter
		Real Perimeter() const { return 2 * (Width() + Height()); }

		/// @brief Gets the center point
		Point2Cartesian Center() const
		{
			return Point2Cartesian((_min.X() + _max.X()) / 2, (_min.Y() + _max.Y()) / 2);
		}

		/// @brief Gets the bottom-left corner
		Point2Cartesian BottomLeft() const { return _min; }
		/// @brief Gets the bottom-right corner
		Point2Cartesian BottomRight() const { return Point2Cartesian(_max.X(), _min.Y()); }
		/// @brief Gets the top-left corner
		Point2Cartesian TopLeft() const { return Point2Cartesian(_min.X(), _max.Y()); }
		/// @brief Gets the top-right corner
		Point2Cartesian TopRight() const { return _max; }

		/// @brief Gets all four corners as a vector
		std::vector<Point2Cartesian> Corners() const
		{
			return { BottomLeft(), BottomRight(), TopRight(), TopLeft() };
		}

		/// @brief Converts to a polygon
		Polygon2D ToPolygon() const
		{
			return Polygon2D({ BottomLeft(), BottomRight(), TopRight(), TopLeft() });
		}

		/// @brief Tests if a point is inside the box
		/// @param p The point to test
		/// @param epsilon Tolerance for boundary cases
		bool Contains(const Point2Cartesian& p, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return p.X() >= _min.X() - epsilon && p.X() <= _max.X() + epsilon &&
			       p.Y() >= _min.Y() - epsilon && p.Y() <= _max.Y() + epsilon;
		}

		/// @brief Tests if another box is fully contained within this box
		/// @param other The box to test
		/// @param epsilon Tolerance for boundary cases
		bool Contains(const Box2D& other, Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return other._min.X() >= _min.X() - epsilon && other._max.X() <= _max.X() + epsilon &&
			       other._min.Y() >= _min.Y() - epsilon && other._max.Y() <= _max.Y() + epsilon;
		}

		/// @brief Calculates distance from point to box
		/// @param p The point
		/// @return Distance (0 if inside)
		Real DistanceToPoint(const Point2Cartesian& p) const
		{
			Real dx = std::max({ _min.X() - p.X(), REAL(0.0), p.X() - _max.X() });
			Real dy = std::max({ _min.Y() - p.Y(), REAL(0.0), p.Y() - _max.Y() });
			return std::sqrt(dx * dx + dy * dy);
		}

		/// @brief Finds the closest point on the box boundary to a given point
		/// @param p The point
		/// @return Point on box closest to p
		Point2Cartesian ClosestPoint(const Point2Cartesian& p) const
		{
			return Point2Cartesian(std::clamp(p.X(), _min.X(), _max.X()),
			                       std::clamp(p.Y(), _min.Y(), _max.Y()));
		}

		/// @brief Tests for intersection with another box
		bool Intersects(const Box2D& other) const
		{
			return _min.X() <= other._max.X() && _max.X() >= other._min.X() &&
			       _min.Y() <= other._max.Y() && _max.Y() >= other._min.Y();
		}

		/// @brief Computes the intersection of two boxes
		/// @return Intersection box, or empty box (0,0,0,0) if no intersection
		Box2D Intersection(const Box2D& other) const
		{
			Real minX = std::max(_min.X(), other._min.X());
			Real minY = std::max(_min.Y(), other._min.Y());
			Real maxX = std::min(_max.X(), other._max.X());
			Real maxY = std::min(_max.Y(), other._max.Y());
			
			if (minX > maxX || minY > maxY)
				return Box2D(0, 0, 0, 0);  // Empty box
			
			return Box2D(minX, minY, maxX, maxY);
		}

		/// @brief Computes the union of two boxes
		/// @return Smallest box containing both boxes
		Box2D Union(const Box2D& other) const
		{
			return Box2D(std::min(_min.X(), other._min.X()),
			            std::min(_min.Y(), other._min.Y()),
			            std::max(_max.X(), other._max.X()),
			            std::max(_max.Y(), other._max.Y()));
		}

		/// @brief Expands the box to include a point
		/// @param p The point to include
		void ExpandToInclude(const Point2Cartesian& p)
		{
			_min.X() = std::min(_min.X(), p.X());
			_min.Y() = std::min(_min.Y(), p.Y());
			_max.X() = std::max(_max.X(), p.X());
			_max.Y() = std::max(_max.Y(), p.Y());
		}

		/// @brief Creates a box expanded by a uniform margin
		/// @param margin Expansion amount in all directions
		Box2D Expanded(Real margin) const
		{
			return Box2D(_min.X() - margin, _min.Y() - margin,
			            _max.X() + margin, _max.Y() + margin);
		}

		/// @brief Tests if the box is degenerate (zero area)
		/// @param epsilon Tolerance for the test
		bool IsDegenerate(Real epsilon = Constants::GEOMETRY_EPSILON) const
		{
			return Width() < epsilon || Height() < epsilon;
		}

		/// @brief Creates a translated copy of the box
		/// @param v Translation vector
		Box2D Translated(const Vector2Cartesian& v) const
		{
			return Box2D(_min + v, _max + v);
		}

		/// @brief Creates a scaled copy of the box (from center)
		/// @param factor Scale factor
		Box2D Scaled(Real factor) const
		{
			Point2Cartesian c = Center();
			Vector2Cartesian half = HalfExtents();
			return Box2D::FromCenterAndHalfExtents(c, half.X() * factor, half.Y() * factor);
		}

		/// @brief Tests for intersection with a circle
		bool Intersects(const Circle2D& circle) const
		{
			Point2Cartesian closest = ClosestPoint(circle.Center());
			return circle.Center().Dist(closest) <= circle.Radius();
		}
	};
}
#endif
