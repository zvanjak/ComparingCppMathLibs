///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        Geometry3D.h                                                        ///
///  Description: 3D geometry classes (Triangle3D, Plane3D, Line3D)                   ///
///               Surface and curve representations in 3D space                       ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#if !defined MML_GEOMETRY_3D_H
#define MML_GEOMETRY_3D_H

#include "mml/MMLBase.h"

#include "mml/interfaces/IFunction.h"

#include "mml/base/VectorN.h"
#include "mml/base/VectorTypes.h"
#include "mml/base/Geometry/Geometry.h"
#include "mml/base/BaseUtils.h"

namespace MML
{


	// ============================================================================
	// 3D Geometric Primitives
	// ============================================================================

	/// @brief Infinite line in 3D space
	/// @details Represented by a point on the line and a unit direction vector.
	///          Provides operations for point distance, line-line distance,
	///          intersection detection, and perpendicular line construction.
	class Line3D
	{
	private:
		Pnt3Cart  _point;
		Vec3Cart _direction;

	public:
		/// @brief Default constructor
		Line3D() {}
		
		/// @brief Constructs a line from point and direction
		/// @param pnt A point on the line
		/// @param dir Direction vector (will be normalized)
		/// @throws GeometryError if direction is null vector
		Line3D(const Pnt3Cart& pnt, const Vec3Cart dir)
		{
			// check for null vector as direction
			if (dir.X() == 0.0 && dir.Y() == 0.0 && dir.Z() == 0.0)
				throw GeometryError("Line3D ctor - null vector as direction");

			_point = pnt;
			_direction = dir.GetAsUnitVector();
		}
		
		/// @brief Constructs a line through two points
		/// @param a First point
		/// @param b Second point
		/// @throws GeometryError if points are identical
		Line3D(const Pnt3Cart& a, const Pnt3Cart& b)
		{
			// check for same points
			if (a == b)
				throw GeometryError("Line3D ctor - same points");

			Vec3Cart dir(a, b);
			_point = a;
			_direction = dir.GetAsUnitVector();
		}

		/// @brief Gets the reference point on the line (const)
		Pnt3Cart   StartPoint() const { return _point; }
		/// @brief Gets the reference point on the line (mutable)
		Pnt3Cart& StartPoint() { return _point; }

		/// @brief Gets the unit direction vector (const)
		Vec3Cart  Direction() const { return _direction; }
		/// @brief Gets the unit direction vector (mutable)
		Vec3Cart& Direction() { return _direction; }

		/// @brief Gets a point on the line at parameter t
		/// @param t Parameter value (point = startPoint + t * direction)
		Pnt3Cart operator()(Real t) const { return _point + t * _direction; }

		/// @brief Tests if two lines are equal (same geometric line, not just parallel)
		/// @param b The other line
		/// @param eps Tolerance for comparison
		/// @details Two lines are equal if they share the same points (each start point lies
		///          on the other line) AND their directions are either equal or anti-parallel
		///          (opposite directions represent the same geometric line).
		bool AreEqual(const Line3D& b, Real eps = Defaults::Line3DAreEqualTolerance) const
		{
			if (!IsPointOnLine(b.StartPoint()) || !b.IsPointOnLine(StartPoint()))
				return false;
			
			// Check if directions are equal OR anti-parallel (same line, opposite direction)
			Vec3Cart negDir = -b.Direction();
			return Direction().IsEqualTo(b.Direction(), eps) || Direction().IsEqualTo(negDir, eps);
		}
		
		/// @brief Equality operator
		bool operator==(const Line3D& b) const
		{
			return AreEqual(b, Defaults::Line3DAreEqualTolerance);
		}

		/// @brief Tests if this line is perpendicular to another line
		bool IsPerpendicular(const Line3D& b, Real eps = Defaults::Line3DIsPerpendicularTolerance) const
		{
			return ScalarProduct(Direction(), b.Direction()) < eps;
		}
		
		/// @brief Tests if this line is parallel to another line
		/// @details Two lines are parallel if their directions are either equal or anti-parallel
		bool IsParallel(const Line3D& b, Real eps = Defaults::Line3DIsParallelTolerance) const
		{
			Vec3Cart negDir = -b.Direction();
			return Direction().IsEqualTo(b.Direction(), eps) || Direction().IsEqualTo(negDir, eps);
		}

		/// @brief Tests if a point lies on this line
		/// @param pnt The point to test
		/// @param eps Tolerance for the test
		bool IsPointOnLine(const Pnt3Cart& pnt, Real eps = Defaults::Line3DIsPointOnLineTolerance) const
		{
			if (pnt == StartPoint())
				return true;	// point is start point of line

		// check if point is on line by checking if the vector from start point to point is parallel OR anti-parallel to direction vector
		// A line extends infinitely in both directions, so we use cross product which is zero for both parallel and anti-parallel vectors
		Vec3Cart vecFromStartToPnt(_point, pnt);
		Vec3Cart crossProd = VectorProduct(vecFromStartToPnt, _direction);
		return crossProd.NormL2() < eps;
	}

	/// @brief Calculates the distance from a point to this line
	/// @param pnt The point
	/// @return Perpendicular distance from point to line
	Real Dist(const Pnt3Cart& pnt) const
	{
		// Bronshtein 3.394
		const Real a = pnt.X();
		const Real b = pnt.Y();
		const Real c = pnt.Z();

		const Real x1 = StartPoint().X();
		const Real y1 = StartPoint().Y();
		const Real z1 = StartPoint().Z();

		const Real l = Direction().X();
		const Real m = Direction().Y();
		const Real n = Direction().Z();

		Real numer = POW2((a - x1) * m - (b - y1) * l) + POW2((b - y1) * n - (c - z1) * m) + POW2((c - z1) * l - (a - x1) * n);
		Real denom = l * l + m * m + n * n;

		return sqrt(numer / denom);
	}
	
		/// @brief Finds the nearest point on this line to a given point
		/// @param pnt The external point
		/// @return Point on line closest to pnt
		Pnt3Cart NearestPointOnLine(const Pnt3Cart& pnt) const
		{
			// https://math.stackexchange.com/questions/1521128/given-a-line-and-a-point-in-3d-how-to-find-the-closest-point-on-the-line         
			Vec3Cart line_dir = this->Direction();
			Vec3Cart rad_vec_AP(StartPoint(), pnt);

			Real t = rad_vec_AP * line_dir / POW2(line_dir.NormL2());

			return StartPoint() + t * line_dir;
		}

		/// @brief Calculates the distance between two lines
		/// @param line The other line
		/// @return Shortest distance between the lines (0 if they intersect)
		Real Dist(const Line3D& line) const
		{
			// https://math.stackexchange.com/questions/2213165/distance-between-two-lines-in-3d-space
			// https://en.wikipedia.org/wiki/Skew_lines#Nearest_points
			Pnt3Cart  p1 = StartPoint();
			Vec3Cart d1 = Direction();
			Pnt3Cart  p2 = line.StartPoint();
			Vec3Cart d2 = line.Direction();

			Vec3Cart n = VectorProduct(d1, d2);

			if (n.IsNullVec())
			{
				// parallel lines
				return Vec3Cart(p1, p2) * d1 / d2.NormL2();
			}
			else
			{
				// skew lines
				return Abs(n * Vec3Cart(p1, p2)) / n.NormL2();
			}
		}
		
		/// @brief Calculates distance between two lines with nearest points
		/// @param line The other line
		/// @param out_dist Output: shortest distance between lines
		/// @param out_line1_pnt Output: nearest point on this line
		/// @param out_line2_pnt Output: nearest point on other line
		/// @return false if lines are parallel (nearest points undefined)
		bool Dist(const Line3D& line, Real& out_dist, Pnt3Cart& out_line1_pnt, Pnt3Cart& out_line2_pnt) const
		{
			// https://math.stackexchange.com/questions/2213165/distance-between-two-lines-in-3d-space
			// https://en.wikipedia.org/wiki/Skew_lines#Nearest_points
			Pnt3Cart  p1 = StartPoint();
			Vec3Cart d1 = Direction();
			Pnt3Cart  p2 = line.StartPoint();
			Vec3Cart d2 = line.Direction();
			out_dist = 0.0;

			Vec3Cart n = VectorProduct(d1, d2);

			if (n.IsNullVec())				// check for parallel lines
			{
				out_dist = Vec3Cart(p1, p2) * d1 / d2.NormL2();
				return false;
			}
			else
			{
				// skew lines
				out_dist = Abs(n * Vec3Cart(p1, p2)) / n.NormL2();

				Real t1 = (VectorProduct(d2, n) * Vec3Cart(p1, p2)) / POW2(n.NormL2());
				Real t2 = (VectorProduct(d1, n) * Vec3Cart(p1, p2)) / POW2(n.NormL2());

				out_line1_pnt = p1 + t1 * d1;
				out_line2_pnt = p2 + t2 * d2;
			}

			return true;
		}
		
		/// @brief Finds the intersection point of two lines
		/// @param line The other line
		/// @param out_inter_pnt Output: intersection point if exists
		/// @return true if lines intersect, false if parallel or skew
		bool Intersection(const Line3D& line, Pnt3Cart& out_inter_pnt) const
		{
			// https://en.wikipedia.org/wiki/Skew_lines#Nearest_points
			// https://math.stackexchange.com/questions/2213165/distance-between-two-lines-in-3d-space
			Pnt3Cart  p1 = StartPoint();
			Vec3Cart d1 = Direction();
			Pnt3Cart  p2 = line.StartPoint();
			Vec3Cart d2 = line.Direction();
			Real dist = 0.0;

			// Check for parallel lines using tolerance-based comparison
			// Note: IsNullVec() uses exact zero comparison which fails for floating-point noise
			if (IsParallel(line))
			{
				// Lines are parallel - check if they are the same line
				if (AreEqual(line))
				{
					// lines are equal, return any point on the line
					out_inter_pnt = p1;
					return true;
				}
				else
					return false;   // Parallel but distinct lines
			}
			else				// non-parallel lines - may intersect or be skew
			{
				Vec3Cart n = VectorProduct(d1, d2);
				dist = Abs(n * Vec3Cart(p1, p2)) / n.NormL2();

				if (dist > Defaults::Line3DIntersectionTolerance)
					return false;	// lines are skew, no intersection

				Real t1 = (VectorProduct(d2, n) * Vec3Cart(p1, p2)) / POW2(n.NormL2());

				out_inter_pnt = p1 + t1 * d1;
			}

			return true;
		}

		/// @brief Creates a perpendicular line through a given point
		/// @param pnt The point (must not be on this line)
		/// @return Line perpendicular to this line, passing through pnt
		/// @throws GeometryError if point is on the line
		Line3D PerpendicularLineThroughPoint(const Pnt3Cart& pnt) const
		{
			if (IsPointOnLine(pnt))
				throw GeometryError("Line3D::PerpendicularLineThroughPoint - point is on the line");

			return Line3D(pnt, Vec3Cart(pnt, NearestPointOnLine(pnt)).GetAsUnitVector());
		}
	};

	/// @brief Line segment in 3D space
	/// @details Represents a finite line segment defined by two endpoints.
	///          Provides length, direction, and point-to-segment distance calculations.
	class SegmentLine3D
	{
	private:
		Pnt3Cart _point1;
		Pnt3Cart _point2;

	public:
		/// @brief Constructs a segment from two points
		/// @param pnt1 Start point
		/// @param pnt2 End point
		SegmentLine3D(Pnt3Cart pnt1, Pnt3Cart pnt2) : _point1(pnt1), _point2(pnt2)
		{
		}
		
		/// @brief Constructs a segment from point, direction, and length
		/// @param pnt1 Start point
		/// @param direction Direction vector
		/// @param t Length along direction
		SegmentLine3D(Pnt3Cart pnt1, Vec3Cart direction, Real t)
		{
			_point1 = pnt1;
			_point2 = pnt1 + t * direction;
		}

		/// @brief Gets the start point (const)
		Pnt3Cart   StartPoint() const { return _point1; }
		/// @brief Gets the start point (mutable)
		Pnt3Cart& StartPoint() { return _point1; }

		/// @brief Gets the end point (const)
		Pnt3Cart   EndPoint() const { return _point2; }
		/// @brief Gets the end point (mutable)
		Pnt3Cart& EndPoint() { return _point2; }

		/// @brief Gets a point on the segment at parameter t
		/// @param t Parameter in [0, 1]
		/// @throws GeometryError if t is outside [0, 1]
		Pnt3Cart		operator()(Real t) const
		{
			if (t < 0.0 || t > 1.0)
				throw GeometryError("SegmentLine3D::PointOnSegment - t not in [0,1]");

			return _point1 + t * Direction();
		}

		/// @brief Gets the length of the segment
		Real              Length()    const { return _point1.Dist(_point2); }
		/// @brief Gets the direction vector from start to end
		Vec3Cart  Direction() const { return Vec3Cart(_point1, _point2); }

	/// @brief Calculates the distance from a point to this segment
	/// @param pnt The point
	/// @return Shortest distance from point to segment
	Real Dist(const Pnt3Cart& pnt) const
	{
		Vec3Cart segDir = Direction();
		Real segLength = Length();
		
		if (segLength == 0.0)
			return _point1.Dist(pnt);  // degenerate segment
		
		// Project point onto line containing segment
		Vec3Cart vecToPnt(_point1, pnt);
		Real t = (vecToPnt * segDir) / (segLength * segLength);
		
		// Clamp t to [0, 1] to stay on segment
		if (t < 0.0)
			return _point1.Dist(pnt);  // closest to start point
		else if (t > 1.0)
			return _point2.Dist(pnt);  // closest to end point
		else
		{
			// Closest point is on the segment
			Pnt3Cart closestPoint = _point1 + t * segDir;
			return closestPoint.Dist(pnt);
		}
	}
	};

	/// @brief Plane in 3D space
	/// @details Represented in general form Ax + By + Cz + D = 0 where (A,B,C) is the unit normal.
	///          Provides multiple construction methods, point/line/plane operations,
	///          distance calculations, and intersection computations.
	class Plane3D
	{
	private:
		Real _A, _B, _C, _D;

	public:
		/// @brief Constructs a plane from a point and normal vector
		/// @param a A point on the plane
		/// @param normal The plane normal (will be normalized)
		/// @throws GeometryError if normal is null vector
		Plane3D(const Pnt3Cart& a, const Vec3Cart& normal)
		{
			if (normal.IsNullVec())
				throw GeometryError("Plane3D ctor - normal is null vector");

			Vec3Cart unitNormal = normal.GetAsUnitVector();

			_A = unitNormal.X();
			_B = unitNormal.Y();
			_C = unitNormal.Z();
			_D = -(a.X() * unitNormal.X() + a.Y() * unitNormal.Y() + a.Z() * unitNormal.Z());
		}
		
		/// @brief Constructs a plane from three points
		/// @param a First point
		/// @param b Second point
		/// @param c Third point
		Plane3D(const Pnt3Cart& a, const Pnt3Cart& b, const Pnt3Cart& c)
			: Plane3D(a, VectorProduct(Vec3Cart(a, b), Vec3Cart(a, c)))
		{
		}
		
		/// @brief Constructs a plane in Hesse normal form
		/// @param alpha Direction cosine angle for x
		/// @param beta Direction cosine angle for y
		/// @param gamma Direction cosine angle for z
		/// @param d Distance from origin
		Plane3D(Real alpha, Real beta, Real gamma, Real d)
		{
			_A = cos(alpha);
			_B = cos(beta);
			_C = cos(gamma);
			_D = -d;
		}
		
		/// @brief Constructs a plane from intercepts on coordinate axes
		/// @param seg_x X-axis intercept
		/// @param seg_y Y-axis intercept
		/// @param seg_z Z-axis intercept
		/// @throws GeometryError if any intercept is zero
		Plane3D(Real seg_x, Real seg_y, Real seg_z)
		{
			if (seg_x == 0 || seg_y == 0 || seg_z == 0)
				throw GeometryError("Plane3D ctor - zero segment");

			_A = 1 / seg_x;
			_B = 1 / seg_y;
			_C = 1 / seg_z;
			_D = -1;
		}

		/// @brief Gets the XY plane (z = 0)
		static Plane3D GetXYPlane() { return Plane3D(Pnt3Cart(0, 0, 0), Vec3Cart(0, 0, 1)); }
		/// @brief Gets the XZ plane (y = 0)
		static Plane3D GetXZPlane() { return Plane3D(Pnt3Cart(0, 0, 0), Vec3Cart(0, 1, 0)); }
		/// @brief Gets the YZ plane (x = 0)
		static Plane3D GetYZPlane() { return Plane3D(Pnt3Cart(0, 0, 0), Vec3Cart(1, 0, 0)); }

		/// @brief Gets coefficient A (const)
		Real  A() const { return _A; }
		/// @brief Gets coefficient A (mutable)
		Real& A() { return _A; }
		/// @brief Gets coefficient B (const)
		Real  B() const { return _B; }
		/// @brief Gets coefficient B (mutable)
		Real& B() { return _B; }
		/// @brief Gets coefficient C (const)
		Real  C() const { return _C; }
		/// @brief Gets coefficient C (mutable)
		Real& C() { return _C; }
		/// @brief Gets coefficient D (const)
		Real  D() const { return _D; }
		/// @brief Gets coefficient D (mutable)
		Real& D() { return _D; }

		/// @brief Gets the unit normal vector
		Vec3Cart	Normal() const { return Vec3Cart(_A, _B, _C); }
		
		/// @brief Gets an arbitrary point on the plane
		Pnt3Cart	GetPointOnPlane() const {
			if (_A != 0.0)
				return Pnt3Cart(-_D / _A, 0, 0);
			else  if (_B != 0.0)
				return Pnt3Cart(0, -_D / _B, 0);
			else
				return Pnt3Cart(0, 0, -_D / _C);
		}

		/// @brief Gets the intercepts on coordinate axes
		/// @param outseg_x Output: X-axis intercept (PosInf if parallel)
		/// @param outseg_y Output: Y-axis intercept (PosInf if parallel)
		/// @param outseg_z Output: Z-axis intercept (PosInf if parallel)
		void GetCoordAxisSegments(Real& outseg_x, Real& outseg_y, Real& outseg_z) const
		{
			if (_A != 0.0)
				outseg_x = -_D / _A;
			else
				outseg_x = Constants::PosInf;

			if (_B != 0.0)
				outseg_y = -_D / _B;
			else
				outseg_y = Constants::PosInf;

			if (_C != 0.0)
				outseg_z = -_D / _C;
			else
				outseg_z = Constants::PosInf;
		}

		/// @brief Tests if a point lies on this plane
		/// @param pnt The point to test
		/// @param defEps Tolerance for the test
		bool IsPointOnPlane(const Pnt3Cart& pnt, Real defEps = Defaults::Plane3DIsPointOnPlaneTolerance) const
		{
			return std::abs(_A * pnt.X() + _B * pnt.Y() + _C * pnt.Z() + _D) < defEps;
		}
		
		/// @brief Calculates the distance from a point to this plane
		Real DistToPoint(const Pnt3Cart& pnt) const
		{
			Real a = _A * pnt.X() + _B * pnt.Y() + _C * pnt.Z() + _D;
			Real b = sqrt(_A * _A + _B * _B + _C * _C);

			return std::abs(a / b);
		}

		/// @brief Projects a point onto this plane
		/// @param pnt The point to project
		/// @return The projected point on the plane
		/// @throws GeometryError if plane normal is zero
		Pnt3Cart ProjectionToPlane(const Pnt3Cart& pnt) const
		{
			// Plane: n·x + D = 0
			// Projection: p_proj = pnt - n * (n·pnt + D) / |n|^2
			Vec3Cart n = Normal();
			
			Real n_norm2 = n.NormL2() * n.NormL2();
			if (n_norm2 == 0.0)
				throw GeometryError("ProjectionToPlane: plane normal is zero vector");

			Real dist = (n * pnt + D()) / n_norm2;
			
			return pnt - n * dist;
		}

		/// @brief Tests if a line lies entirely on this plane
		bool IsLineOnPlane(const Line3D& line) const
		{
			// get two points
			const Pnt3Cart pnt1 = line.StartPoint();
			const Pnt3Cart pnt2 = line(1.0);

			if (IsPointOnPlane(pnt1) && IsPointOnPlane(pnt2))
				return true;
			else
				return false;
		}
		
		/// @brief Calculates the angle between a line and this plane
		/// @return Angle in radians
		Real AngleToLine(const Line3D& line) const
		{
			// angle between line and normal to plane
			return Constants::PI / 2.0 - line.Direction().AngleToVector(this->Normal());
		}
		
		/// @brief Finds the intersection point of a line with this plane
		/// @param line The line
		/// @param out_inter_pnt Output: intersection point if exists
		/// @return false if line is parallel to plane
		bool IntersectionWithLine(const Line3D& line, Pnt3Cart& out_inter_pnt) const
		{
			Vec3Cart line_dir = line.Direction();
			Vec3Cart plane_normal = Normal();

			// Check if the line is parallel to the plane
			if (ScalarProduct(line_dir, plane_normal) == 0) {
				return false;
			}

			// Calculate the distance between the point on the line and the plane
			double t = -(plane_normal * line.StartPoint() + D()) / ScalarProduct(line_dir, plane_normal);
			Pnt3Cart inter_pnt = line.StartPoint() + line_dir * t;
			out_inter_pnt = inter_pnt;
			
			return true;
		}

		/// @brief Tests if this plane is parallel to another plane
		bool IsParallelToPlane(const Plane3D& plane) const
		{
			Vec3Cart norm1(_A, _B, _C);
			Vec3Cart norm2(plane._A, plane._B, plane._C);

			return norm1.IsParallelTo(norm2);
		}
		
		/// @brief Tests if this plane is perpendicular to another plane
		bool IsPerpendicularToPlane(const Plane3D& plane) const
		{
			Vec3Cart norm1(_A, _B, _C);
			Vec3Cart norm2(plane._A, plane._B, plane._C);

			return norm1.IsPerpendicularTo(norm2);
		}
		
		/// @brief Calculates the angle between two planes
		/// @return Angle in radians
		Real AngleToPlane(const Plane3D& plane) const
		{
			// angle between normals of two planes
			return this->Normal().AngleToVector(plane.Normal());
		}
		
		/// @brief Calculates the distance between two planes
		/// @return Distance (0 if planes intersect)
		Real DistToPlane(const Plane3D& plane) const
		{
			if (IsParallelToPlane(plane))
			{
				// distance between two parallel planes is the distance between any point on one plane and the other plane
				return DistToPoint(plane.GetPointOnPlane());
			}
			else
				return 0.0;
		}

		/// @brief Finds the intersection line of two planes
		/// @param plane The other plane
		/// @param out_inter_line Output: intersection line if exists
		/// @return false if planes are parallel
		bool IntersectionWithPlane(const Plane3D& plane, Line3D& out_inter_line) const
		{
			Vec3Cart n1 = Normal();
			Vec3Cart n2 = plane.Normal();
			Vec3Cart dir = VectorProduct(n1, n2);

			if (dir.NormL2() == 0.0) {
				// Planes are parallel
				return false;
			}

			// Solve for a point on the intersection line:
			// x = ( (d2 n1 - d1 n2) x (n1 x n2) ) / |n1 x n2|^2
			double d1 = -D();
			double d2 = -plane.D();

			Vec3Cart n1xn2 = dir;
			Vec3Cart p = VectorProduct((d2 * n1 - d1 * n2), n1xn2) / POW2(n1xn2.NormL2());

			out_inter_line = Line3D(Pnt3Cart(p.X(), p.Y(), p.Z()), dir.GetAsUnitVector());
			return true;
		}
	};

	/// @brief Triangle in 3D space
	/// @details Represents a triangle defined by three vertices in 3D space.
	///          Provides side lengths, area calculation, triangle classification,
	///          centroid, and point containment testing using barycentric coordinates.
	class Triangle3D
	{
	protected:
		Pnt3Cart _pnt1, _pnt2, _pnt3;
	public:
		/// @brief Default constructor
		Triangle3D() {}
		
		/// @brief Constructs a triangle from three vertices
		Triangle3D(Pnt3Cart pnt1, Pnt3Cart pnt2, Pnt3Cart pnt3)
			: _pnt1(pnt1), _pnt2(pnt2), _pnt3(pnt3)
		{
		}

		/// @brief Gets side length A (from pnt1 to pnt2)
		Real A() const { return _pnt1.Dist(_pnt2); }
		/// @brief Gets side length B (from pnt2 to pnt3)
		Real B() const { return _pnt2.Dist(_pnt3); }
		/// @brief Gets side length C (from pnt3 to pnt1)
		Real C() const { return _pnt3.Dist(_pnt1); }

		/// @brief Gets vertex 1 (const)
		Pnt3Cart	Pnt1() const { return _pnt1; }
		/// @brief Gets vertex 1 (mutable)
		Pnt3Cart& Pnt1()			 { return _pnt1; }
		/// @brief Gets vertex 2 (const)
		Pnt3Cart	Pnt2() const { return _pnt2; }
		/// @brief Gets vertex 2 (mutable)
		Pnt3Cart& Pnt2()			 { return _pnt2; }
		/// @brief Gets vertex 3 (const)
		Pnt3Cart	Pnt3() const { return _pnt3; }
		/// @brief Gets vertex 3 (mutable)
		Pnt3Cart& Pnt3()			 { return _pnt3; }

		/// @brief Calculates the area using Heron's formula
		Real Area() const
		{
			Real s = (A() + B() + C()) / 2.0;
			return sqrt(s * (s - A()) * (s - B()) * (s - C()));
		}

		/// @brief Tests if this is a right triangle
    bool IsRight(Real eps = Defaults::Triangle3DIsRightTolerance) const
    {
      // Check if a^2 + b^2 = c^2 (Pythagorean theorem) with tolerance
      Real a = A(), b = B(), c = C();
      return (std::abs(a*a + b*b - c*c) < eps) || 
            (std::abs(a*a + c*c - b*b) < eps) || 
            (std::abs(b*b + c*c - a*a) < eps);
    }
    
    /// @brief Tests if this is an isosceles triangle (two equal sides)
    bool IsIsosceles(Real eps = Defaults::Triangle3DIsIsoscelesTolerance) const
    {
      Real a = A(), b = B(), c = C();
      return (std::abs(a - b) < eps) || (std::abs(a - c) < eps) || (std::abs(b - c) < eps);
    }
    
    /// @brief Tests if this is an equilateral triangle (all sides equal)
    bool IsEquilateral(Real eps = Defaults::Triangle3DIsEquilateralTolerance) const
    {
      Real a = A(), b = B(), c = C();
      return (std::abs(a - b) < eps) && (std::abs(a - c) < eps);
    }

    /// @brief Gets the centroid (center of mass)
    Pnt3Cart Centroid() const
    {
      return (_pnt1 + _pnt2 + _pnt3) / 3.0;
    }

    /// @brief Gets the plane containing this triangle
    Plane3D getDefinedPlane() const
    {
			return Plane3D(_pnt1, _pnt2, _pnt3);
		}

		/// @brief Tests if a point is inside the triangle
		/// @param pnt The point to test
		/// @param eps Tolerance for boundary cases
		/// @details Uses barycentric coordinates for containment testing
		bool IsPointInside(const Pnt3Cart& pnt, Real eps = Defaults::Triangle3DIsPointInsideTolerance) const
		{
			// check if point is inside triangle using barycentric coordinates
			Vec3Cart v0 = Vec3Cart(_pnt1, _pnt2);
			Vec3Cart v1 = Vec3Cart(_pnt1, _pnt3);
			Vec3Cart v2 = Vec3Cart(_pnt1, pnt);
			
			Real d00 = ScalarProduct(v0, v0);
			Real d01 = ScalarProduct(v0, v1);
			Real d11 = ScalarProduct(v1, v1);
			Real d20 = ScalarProduct(v2, v0);
			Real d21 = ScalarProduct(v2, v1);
			Real denom = d00 * d11 - d01 * d01;
			
			if (denom == 0.0)
				return false; // degenerate triangle
			
			Real v = (d11 * d20 - d01 * d21) / denom;
			
			if (v < 0.0 || v > 1.0)
				return false;
			
			Real w = (d00 * d21 - d01 * d20) / denom;
			
			if (w < 0.0 || w > 1.0)
				return false;
			
			return (v + w <= 1.0 + eps); // allow for small numerical errors
		}
	};

	/// @brief Triangular parametric surface in 3D
	/// @details Extends Triangle3D to implement IParametricSurface interface.
	///          Establishes a local coordinate system for parametric mapping.
	///          The longest side is used as the base for the local x-axis.
	class TriangleSurface3D : public Triangle3D, IParametricSurface<3>
	{
	public:
		Real _minX, _maxX, _minY, _maxY;
		Pnt3Cart _origin;
		Pnt3Cart _center;
		Vec3Cart _localX, _localY;
		Vec3Cart _normal;
		Real _pnt3XCoord;

		/// @brief Constructs a triangular surface from three vertices
		/// @details Automatically reorders vertices so the longest side becomes the base.
		/// @param pnt1 First vertex
		/// @param pnt2 Second vertex
		/// @param pnt3 Third vertex
		TriangleSurface3D(Pnt3Cart pnt1, Pnt3Cart pnt2, Pnt3Cart pnt3)
		{
			// CHECK THAT 1-2 side is THE LONGEST ONE!!!
			Real a = pnt1.Dist(pnt2);
			Real b = pnt2.Dist(pnt3);
			Real c = pnt3.Dist(pnt1);

			if (a >= b && a >= c)
			{
				; // nice, we are all good
			}
			else if (b >= a && b >= c)
			{
				// rotate points one place, so that 'b' side (pnt2-pnt3) is at the beginning
				Pnt3Cart tmp = pnt1;
				pnt1 = pnt2;
				pnt2 = pnt3;
				pnt3 = tmp;
			}
			else
			{
				// rotate points two places (c is longest, so pnt3-pnt1 becomes new pnt1-pnt2)
				Pnt3Cart tmp = pnt1;
				pnt1 = pnt3;
				pnt3 = pnt2;
				pnt2 = tmp;
			}

			_pnt1 = pnt1;		// initializing points in base Triangle3D class
			_pnt2 = pnt2;
			_pnt3 = pnt3;

			// calculate min and max
			// calculate center
			_center = (pnt1 + pnt2 + pnt3) / 3.0;

			// calculate local coordinate system
			// we will take x-axis to be from pnt1 to pnt2
			_localX = Vec3Cart(pnt1, pnt2).GetAsUnitVector();

			// we will calculate y-axis as following
			// calculate perpendicular vector to x-axis, that goes through pnt3
			Line3D	 lineX(pnt1, pnt2);
			Pnt3Cart pntOnLine = lineX.NearestPointOnLine(pnt3);

			_localY = Vec3Cart(pntOnLine, pnt3).GetAsUnitVector();

			_minX = 0.0;
			_maxX = pnt1.Dist(pnt2);
			_minY = 0.0;
			_maxY = pntOnLine.Dist(pnt3);
			_pnt3XCoord = pntOnLine.Dist(pnt1);

			_normal = VectorProduct(_localX, _localY).GetAsUnitVector();
		}

		/// @brief Gets minimum u parameter
		virtual Real getMinU() const { return _minX; }
		/// @brief Gets maximum u parameter
		virtual Real getMaxU() const { return _maxX; }
		/// @brief Gets minimum w parameter for given u
		virtual Real getMinW(Real u) const { return _minY; }
		/// @brief Gets maximum w parameter for given u (varies with u due to triangle shape)
		virtual Real getMaxW(Real u) const
		{
			// this depends on value of u (which is localX)
			if (u < _pnt3XCoord)
				return _minY + (u / _pnt3XCoord) * (_maxY - _minY);
			else
				return _minY + ((_maxX - u) / (_maxX - _pnt3XCoord)) * (_maxY - _minY);
		}

		/// @brief Evaluates the surface at parameters (u, w)
		/// @param u First parameter (along local x-axis)
		/// @param w Second parameter (along local y-axis)
		/// @return 3D point on the surface
		VectorN<Real, 3> operator()(Real u, Real w) const
		{
			Pnt3Cart ret = _origin + u * _localX + w * _localY;
			return VectorN<Real, 3>({ ret.X(), ret.Y(), ret.Z() });
		}
	};

	/// @brief Rectangular parametric surface in 3D
	/// @details Represents a planar rectangular region in 3D space.
	///          Implements IParametricSurfaceRect interface for integration and analysis.
	///          All four corners must be coplanar.
	class RectSurface3D : public IParametricSurfaceRect<3>
	{
	public:
		// all constructors are expected to set properly these values
		Pnt3Cart _pnt1, _pnt2, _pnt3, _pnt4;
		Real _minX, _maxX, _minY, _maxY;
		Pnt3Cart _center;
		Vec3Cart _localX, _localY;

		/// @brief Default constructor
		RectSurface3D() {}
		
		/// @brief Constructs a rectangular surface from four coplanar corners
		/// @param pnt1 First corner
		/// @param pnt2 Second corner (along x-direction from pnt1)
		/// @param pnt3 Third corner (diagonal from pnt1)
		/// @param pnt4 Fourth corner (along y-direction from pnt1)
		/// @throws GeometryError if points are not coplanar
		RectSurface3D(Pnt3Cart pnt1, Pnt3Cart pnt2, Pnt3Cart pnt3, Pnt3Cart pnt4)
			: _pnt1(pnt1), _pnt2(pnt2), _pnt3(pnt3), _pnt4(pnt4)
		{
			// Validate coplanarity: all 4 points must lie in the same plane
			Plane3D plane(pnt1, pnt2, pnt3);
			if (!plane.IsPointOnPlane(pnt4))
				throw GeometryError("RectSurface3D ctor - points are not coplanar");

			// podesiti min i max
			Real lenX = _pnt1.Dist(_pnt2);
			Real lenY = _pnt1.Dist(_pnt4);
			_minX = -lenX / 2;
			_maxX = lenX / 2;
			_minY = -lenY / 2;
			_maxY = lenY / 2;

			// calculate center
			_center = (_pnt1 + _pnt2 + _pnt3 + _pnt4) / 4.0;

			// calculate local coordinate system
			_localX = Vec3Cart(_pnt1, _pnt2).GetAsUnitVector();
			_localY = Vec3Cart(_pnt1, _pnt4).GetAsUnitVector();
		}

		/// @brief Gets minimum u parameter
		virtual Real getMinU() const { return _minX; }
		/// @brief Gets maximum u parameter
		virtual Real getMaxU() const { return _maxX; }
		/// @brief Gets minimum w parameter
		virtual Real getMinW() const { return _minY; }
		/// @brief Gets maximum w parameter
		virtual Real getMaxW() const { return _maxY; }

		/// @brief Gets the surface normal vector
		Vec3Cart getNormal() const {
			return VectorProduct(Vec3Cart(_pnt1, _pnt2), Vec3Cart(_pnt1, _pnt4)).GetAsUnitVector();
		}
		
		/// @brief Gets the center point
		Pnt3Cart getCenter() const { return _center; }

		/// @brief Gets the area of the rectangle
		Real getArea() const {
			return VectorProduct(Vec3Cart(_pnt1, _pnt2), Vec3Cart(_pnt1, _pnt4)).NormL2();
		}
		
		/// @brief Evaluates the surface at parameters (u, w)
		/// @param u First parameter (along local x-axis)
		/// @param w Second parameter (along local y-axis)
		/// @return 3D point on the surface
		VectorN<Real, 3> operator()(Real u, Real w) const {
			Pnt3Cart ret = _center + u * _localX + w * _localY;
			return VectorN<Real, 3>({ ret.X(), ret.Y(), ret.Z() });
		}
	};

}


#endif
