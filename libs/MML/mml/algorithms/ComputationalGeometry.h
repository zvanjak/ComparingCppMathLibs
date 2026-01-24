///////////////////////////////////////////////////////////////////////////////////////////
///                         MinimalMathLibrary (MML)                                  ///
///                                                                                   ///
///  File:        ComputationalGeometry.h                                             ///
///  Description: Aggregate header for computational geometry algorithms              ///
///               Includes all split headers and provides backward compatibility      ///
///                                                                                   ///
///  Copyright:   (c) 2024-2026 Zvonimir Vanjak                                       ///
///  License:     Licensed under MML dual-license (see LICENSE.md)                    ///
///               - Free for non-commercial use                                       ///
///               - Commercial license available                                      ///
///////////////////////////////////////////////////////////////////////////////////////////
#ifndef MML_COMPUTATIONAL_GEOMETRY_H
#define MML_COMPUTATIONAL_GEOMETRY_H

// Include all split computational geometry headers
#include "mml/algorithms/CompGeometry/CompGeometryTypes.h"
#include "mml/algorithms/CompGeometry/ConvexHull.h"
#include "mml/algorithms/CompGeometry/Intersections.h"
#include "mml/algorithms/CompGeometry/Circles.h"
#include "mml/algorithms/CompGeometry/Triangulation.h"
#include "mml/algorithms/CompGeometry/PolygonOps.h"
#include "mml/algorithms/CompGeometry/VoronoiDiagram.h"
#include "mml/algorithms/CompGeometry/ConvexHull3D.h"

namespace MML {

// ============================================================================
// Backward Compatibility Layer
// ============================================================================
// The following class and functions maintain full backward compatibility
// with existing code that uses ComputationalGeometry class methods.
// ============================================================================

/// @brief Backward-compatible wrapper providing the original ComputationalGeometry interface
/// @details All methods delegate to the new modular classes in MML::CompGeometry namespace
class ComputationalGeometry {
public:
    // ========================================================================
    // Convex Hull
    // ========================================================================
    
    static Polygon2D ConvexHull(std::vector<Point2Cartesian> points) {
        return CompGeometry::ConvexHull2D::Compute(std::move(points));
    }
    
    static Polygon2D ConvexHull(const Polygon2D& polygon) {
        return CompGeometry::ConvexHull2D::Compute(polygon);
    }
    
    // ========================================================================
    // Segment Intersection
    // ========================================================================
    
    static SegmentIntersection IntersectSegments(
        const Point2Cartesian& p1, const Point2Cartesian& q1,
        const Point2Cartesian& p2, const Point2Cartesian& q2) {
        return CompGeometry::Intersections::IntersectSegments(p1, q1, p2, q2);
    }
    
    static SegmentIntersection IntersectSegments(const SegmentLine2D& seg1, const SegmentLine2D& seg2) {
        return CompGeometry::Intersections::IntersectSegments(seg1, seg2);
    }
    
    // ========================================================================
    // Line Intersection (2D)
    // ========================================================================
    
    static LineIntersection2D IntersectLines2D(
        const Point2Cartesian& p1, const Vector2Cartesian& d1,
        const Point2Cartesian& p2, const Vector2Cartesian& d2) {
        return CompGeometry::Intersections::IntersectLines2D(p1, d1, p2, d2);
    }
    
    static LineIntersection2D IntersectLines2D(const Line2D& line1, const Line2D& line2) {
        return CompGeometry::Intersections::IntersectLines2D(line1, line2);
    }
    
    // ========================================================================
    // Line Intersection (3D)
    // ========================================================================
    
    static LineIntersection3D IntersectLines3D(
        const Point3Cartesian& p1, const Vector3Cartesian& d1,
        const Point3Cartesian& p2, const Vector3Cartesian& d2) {
        return CompGeometry::Intersections::IntersectLines3D(p1, d1, p2, d2);
    }
    
    static LineIntersection3D IntersectLines3D(const Line3D& line1, const Line3D& line2) {
        return CompGeometry::Intersections::IntersectLines3D(line1, line2);
    }
    
    // ========================================================================
    // Ray-Triangle Intersection
    // ========================================================================
    
    static RayTriangleHit IntersectRayTriangle(
        const Point3Cartesian& rayOrigin, const Vector3Cartesian& rayDir,
        const Point3Cartesian& v0, const Point3Cartesian& v1, const Point3Cartesian& v2,
        bool cullBackface = false) {
        return CompGeometry::Intersections::IntersectRayTriangle(rayOrigin, rayDir, v0, v1, v2, cullBackface);
    }
    
    static RayTriangleHit IntersectRayTriangle(
        const Point3Cartesian& rayOrigin, const Vector3Cartesian& rayDir,
        const Triangle3D& triangle, bool cullBackface = false) {
        return CompGeometry::Intersections::IntersectRayTriangle(rayOrigin, rayDir, triangle, cullBackface);
    }
    
    static RayTriangleHit IntersectRayTriangle(
        const Line3D& ray, const Point3Cartesian& v0, const Point3Cartesian& v1, const Point3Cartesian& v2,
        bool cullBackface = false) {
        return CompGeometry::Intersections::IntersectRayTriangle(ray, v0, v1, v2, cullBackface);
    }
    
    static RayTriangleHit IntersectRayTriangle(
        const Line3D& ray, const Triangle3D& triangle, bool cullBackface = false) {
        return CompGeometry::Intersections::IntersectRayTriangle(ray, triangle, cullBackface);
    }
    
    // ========================================================================
    // Circle Algorithms
    // ========================================================================
    
    static Circle2D MinimumEnclosingCircle(std::vector<Point2Cartesian> points) {
        return CompGeometry::Circles::MinimumEnclosingCircle(std::move(points));
    }
    
    static Circle2D MinimumEnclosingCircle(const Polygon2D& polygon) {
        return CompGeometry::Circles::MinimumEnclosingCircle(polygon);
    }
    
    static ClosestPairResult ClosestPair(std::vector<Point2Cartesian> points) {
        return CompGeometry::Circles::ClosestPair(std::move(points));
    }
    
    // ========================================================================
    // Triangulation
    // ========================================================================
    
    static std::vector<Triangle2D> EarClipTriangulation(const Polygon2D& polygon) {
        return CompGeometry::Triangulation::EarClipTriangulation(polygon);
    }
    
    // Import DelaunayTriangulation type
    using DelaunayTriangulation = CompGeometry::DelaunayTriangulation;
    
    static DelaunayTriangulation ComputeDelaunay(std::vector<Point2Cartesian> points) {
        return CompGeometry::Triangulation::ComputeDelaunay(std::move(points));
    }
    
    static std::vector<Triangle2D> DelaunayTriangulate(const std::vector<Point2Cartesian>& points) {
        return CompGeometry::Triangulation::DelaunayTriangulate(points);
    }
    
    // ========================================================================
    // Polygon Operations
    // ========================================================================
    
    static Polygon2D ClipPolygon(const Polygon2D& subject, const Polygon2D& clipRegion) {
        return CompGeometry::PolygonOps::ClipPolygon(subject, clipRegion);
    }
    
    static Polygon2D ClipToRect(const Polygon2D& subject, Real minX, Real minY, Real maxX, Real maxY) {
        return CompGeometry::PolygonOps::ClipToRect(subject, minX, minY, maxX, maxY);
    }
    
    static std::vector<Polygon2D> PolygonIntersectionApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
        return CompGeometry::PolygonOps::PolygonIntersectionApprox(polyA, polyB);
    }
    
    static std::vector<Polygon2D> PolygonUnionApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
        return CompGeometry::PolygonOps::PolygonUnionApprox(polyA, polyB);
    }
    
    static std::vector<Polygon2D> PolygonDifferenceApprox(const Polygon2D& polyA, const Polygon2D& polyB) {
        return CompGeometry::PolygonOps::PolygonDifferenceApprox(polyA, polyB);
    }
    
    // Deprecated backward compatibility
    [[ deprecated("Use PolygonIntersectionApprox")]]
    static std::vector<Polygon2D> PolygonIntersection(const Polygon2D& polyA, const Polygon2D& polyB) {
        return PolygonIntersectionApprox(polyA, polyB);
    }
    
    [[deprecated("Use PolygonUnionApprox")]]
    static std::vector<Polygon2D> PolygonUnion(const Polygon2D& polyA, const Polygon2D& polyB) {
        return PolygonUnionApprox(polyA, polyB);
    }
    
    [[deprecated("Use PolygonDifferenceApprox")]]
    static std::vector<Polygon2D> PolygonDifference(const Polygon2D& polyA, const Polygon2D& polyB) {
        return PolygonDifferenceApprox(polyA, polyB);
    }
    
    // ========================================================================
    // Voronoi Diagram
    // ========================================================================
    
    using VoronoiEdge = CompGeometry::VoronoiEdge;
    using VoronoiDiagram = CompGeometry::VoronoiDiagram;
    
    static VoronoiDiagram ComputeVoronoi(std::vector<Point2Cartesian> points) {
        return CompGeometry::Voronoi::ComputeVoronoi(std::move(points));
    }
    
    // ========================================================================
    // 3D Convex Hull
    // ========================================================================
    
    using ConvexHull3D = CompGeometry::ConvexHull3D;
    
    static ConvexHull3D ComputeConvexHull3D(std::vector<Point3Cartesian> points) {
        return CompGeometry::ConvexHull3DComputer::Compute(std::move(points));
    }
};

// ============================================================================
// Type Aliases at namespace level
// ============================================================================

using DelaunayTriangulation = CompGeometry::DelaunayTriangulation;
using VoronoiDiagram = CompGeometry::VoronoiDiagram;
using VoronoiEdge = CompGeometry::VoronoiEdge;
using ConvexHull3D = CompGeometry::ConvexHull3D;

// ============================================================================
// Convenience namespace-level functions
// ============================================================================

inline Polygon2D ConvexHull(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::ConvexHull(std::vector<Point2Cartesian>(points));
}

inline Polygon2D ConvexHull(const Polygon2D& polygon) {
    return ComputationalGeometry::ConvexHull(polygon);
}

inline SegmentIntersection IntersectSegments(const SegmentLine2D& seg1, const SegmentLine2D& seg2) {
    return ComputationalGeometry::IntersectSegments(seg1, seg2);
}

inline SegmentIntersection IntersectSegments(
    const Point2Cartesian& p1, const Point2Cartesian& q1,
    const Point2Cartesian& p2, const Point2Cartesian& q2) {
    return ComputationalGeometry::IntersectSegments(p1, q1, p2, q2);
}

inline std::vector<Triangle2D> EarClipTriangulation(const Polygon2D& polygon) {
    return ComputationalGeometry::EarClipTriangulation(polygon);
}

inline Circle2D MinimumEnclosingCircle(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::MinimumEnclosingCircle(std::vector<Point2Cartesian>(points));
}

inline Circle2D MinimumEnclosingCircle(const Polygon2D& polygon) {
    return ComputationalGeometry::MinimumEnclosingCircle(polygon);
}

// Note: ClosestPairResult, LineIntersectionType2D, LineIntersection2D,
// LineIntersectionType3D, LineIntersection3D are already defined in MML namespace
// (via CompGeometryTypes.h include) - no aliases needed

inline ClosestPairResult FindClosestPair(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::ClosestPair(std::vector<Point2Cartesian>(points));
}

inline LineIntersection2D IntersectLines(
    const Point2Cartesian& p1, const Vector2Cartesian& d1,
    const Point2Cartesian& p2, const Vector2Cartesian& d2) {
    return ComputationalGeometry::IntersectLines2D(p1, d1, p2, d2);
}

inline LineIntersection2D IntersectLines(const Line2D& line1, const Line2D& line2) {
    return ComputationalGeometry::IntersectLines2D(line1, line2);
}

inline LineIntersection3D IntersectLines(
    const Point3Cartesian& p1, const Vector3Cartesian& d1,
    const Point3Cartesian& p2, const Vector3Cartesian& d2) {
    return ComputationalGeometry::IntersectLines3D(p1, d1, p2, d2);
}

inline LineIntersection3D IntersectLines(const Line3D& line1, const Line3D& line2) {
    return ComputationalGeometry::IntersectLines3D(line1, line2);
}

inline Polygon2D ClipPolygon(const Polygon2D& subject, const Polygon2D& clipRegion) {
    return ComputationalGeometry::ClipPolygon(subject, clipRegion);
}

inline Polygon2D ClipToRect(const Polygon2D& subject, Real minX, Real minY, Real maxX, Real maxY) {
    return ComputationalGeometry::ClipToRect(subject, minX, minY, maxX, maxY);
}

// APPROXIMATE Boolean Polygon Operations
inline std::vector<Polygon2D> PolygonIntersectionApprox(const Polygon2D& a, const Polygon2D& b) {
    return ComputationalGeometry::PolygonIntersectionApprox(a, b);
}

inline std::vector<Polygon2D> PolygonUnionApprox(const Polygon2D& a, const Polygon2D& b) {
    return ComputationalGeometry::PolygonUnionApprox(a, b);
}

inline std::vector<Polygon2D> PolygonDifferenceApprox(const Polygon2D& a, const Polygon2D& b) {
    return ComputationalGeometry::PolygonDifferenceApprox(a, b);
}

// DEPRECATED backward compatibility
[[deprecated("Use PolygonIntersectionApprox")]]
inline std::vector<Polygon2D> PolygonIntersection(const Polygon2D& a, const Polygon2D& b) {
    return PolygonIntersectionApprox(a, b);
}

[[deprecated("Use PolygonUnionApprox")]]
inline std::vector<Polygon2D> PolygonUnion(const Polygon2D& a, const Polygon2D& b) {
    return PolygonUnionApprox(a, b);
}

[[deprecated("Use PolygonDifferenceApprox")]]
inline std::vector<Polygon2D> PolygonDifference(const Polygon2D& a, const Polygon2D& b) {
    return PolygonDifferenceApprox(a, b);
}

// Ray-Triangle Intersection convenience functions
inline RayTriangleHit IntersectRayTriangle(
    const Point3Cartesian& rayOrigin, const Vector3Cartesian& rayDir,
    const Point3Cartesian& v0, const Point3Cartesian& v1, const Point3Cartesian& v2,
    bool cullBackface = false) {
    return ComputationalGeometry::IntersectRayTriangle(rayOrigin, rayDir, v0, v1, v2, cullBackface);
}

inline RayTriangleHit IntersectRayTriangle(
    const Point3Cartesian& rayOrigin, const Vector3Cartesian& rayDir,
    const Triangle3D& triangle, bool cullBackface = false) {
    return ComputationalGeometry::IntersectRayTriangle(rayOrigin, rayDir, triangle, cullBackface);
}

inline RayTriangleHit IntersectRayTriangle(
    const Line3D& ray, const Point3Cartesian& v0, const Point3Cartesian& v1, const Point3Cartesian& v2,
    bool cullBackface = false) {
    return ComputationalGeometry::IntersectRayTriangle(ray, v0, v1, v2, cullBackface);
}

inline RayTriangleHit IntersectRayTriangle(
    const Line3D& ray, const Triangle3D& triangle, bool cullBackface = false) {
    return ComputationalGeometry::IntersectRayTriangle(ray, triangle, cullBackface);
}

// Delaunay Triangulation convenience functions
inline DelaunayTriangulation ComputeDelaunay(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::ComputeDelaunay(std::vector<Point2Cartesian>(points));
}

inline std::vector<Triangle2D> DelaunayTriangulate(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::DelaunayTriangulate(points);
}

// Voronoi Diagram convenience functions
inline VoronoiDiagram ComputeVoronoi(const std::vector<Point2Cartesian>& points) {
    return ComputationalGeometry::ComputeVoronoi(std::vector<Point2Cartesian>(points));
}

// 3D Convex Hull convenience functions
inline ConvexHull3D ComputeConvexHull3D(const std::vector<Point3Cartesian>& points) {
    return ComputationalGeometry::ComputeConvexHull3D(std::vector<Point3Cartesian>(points));
}

} // namespace MML

#endif // MML_COMPUTATIONAL_GEOMETRY_H
