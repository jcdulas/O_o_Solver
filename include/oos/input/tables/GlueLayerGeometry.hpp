#pragma once

#include "oos/base/math/Vec3.hpp"
#include "oos/input/tables/GlueFace.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

// The points of the interface layer between two glued surfaces (GlueLayerTable): where the layer compares the motions
// of the two bodies, face by face, and the area each point stands for.
//
// Two faces that lie on one another meet over their common part. Both are projected on the tangent plane of the first
// at its centre, where the common part of the two polygons through their corners is a convex polygon (the clipping of
// Sutherland and Hodgman, "Reentrant polygon clipping", Communications of the ACM 17, 1974); a quadrilateral takes a
// product rule, another polygon one on each triangle of its fan. The faces of a mesh share their corners, so that the
// common parts of one face with those of the other body cover it once, without a gap or an overlap, whatever the two
// meshes. The rule has points on the sides of the parts where one of the faces is that of a shell (Gauss-Lobatto, 4
// points: a sheet is then held at its very edge, where it is clamped or loaded, instead of standing past the last point
// as a small cantilever), and inside them between two solids (Gauss, 3 points; one more on quadratic faces and on
// triangles).
//
// A shell that ends on the other body, by an edge no other shell of its body has, meets it by the section of that edge,
// its length by its thickness: a web standing on a skin, two sheets end to end. The rule has 4 points along the common
// length and 2 through the thickness (Gauss), so that the layer passes a moment about the edge.
//
// A design changes the thickness and the offset of the shells, and the bodies stay glued where they are in the model:
// the distances that say whether a point is of the layer are measured between the shells as the layer was found
// (GlueLayerFace::halfThicknessFound, offsetFound), the points placed on the shells as they are. A point is then never
// lost by a design, and the layer depends smoothly on it.

namespace oos::input
{

// A face of a glued surface with what the layer reads of its element.
struct GlueLayerFace : GlueFace
{
    std::int32_t elementId = 0;
    std::int32_t batch = -1;    // of the element, among the element batches of the snapshot
    std::int64_t batchRow = -1; // and its row there
    bool isShell = false;
    // Of a shell: bit k is set when no other shell of the body has its edge from corner k to corner k + 1.
    std::uint8_t freeEdges = 0;
    // Of a shell: its half thickness and its offset in the model the layer was found in.
    double halfThicknessFound = 0.0;
    double offsetFound = 0.0;

    // The face with the shell where it was when the layer was found.
    [[nodiscard]] GlueLayerFace asFound() const noexcept;
    [[nodiscard]] bool isFreeEdge(std::size_t edge) const noexcept { return ((freeEdges >> edge) & 1U) != 0; }
    [[nodiscard]] FaceCoordinates centre() const noexcept;
    // The local coordinates of the point at the fraction u of an edge, from its first corner.
    [[nodiscard]] FaceCoordinates onEdge(std::size_t edge, double u) const noexcept;
    // The mean of the corners, and the largest distance of a corner to it.
    [[nodiscard]] base::Vec3 middle() const noexcept;
    [[nodiscard]] double radius() const noexcept;
    // The longest side.
    [[nodiscard]] double size() const noexcept;
};

// How two faces meet.
enum class GlueContact : std::uint8_t
{
    FaceOnFace, // over their common part
    EdgeOnFace, // the first shell ends on the second face
    EdgeOnEdge  // two shells end to end
};

// One point of the layer.
struct GlueLayerPoint
{
    std::array<FaceCoordinates, 2> at; // on the first face and on the second
    base::Vec3 position;               // where the motions of the two bodies are compared (basic)
    base::Vec3 normal;                 // of the second face there: the direction of the normal stiffness
    double weight = 0.0;               // its area
};

// The distance between two surfaces under which a point of the layer is taken: the position tolerance of the pair,
// measured between the skins (a shell stands for its thickness), and that along the surface past the edge of a face.
struct GlueLayerTolerances
{
    double position = 0.0;
    double inPlane = 0.0;
};

// The points of two faces that lie on one another: none when they do not face each other or are too far apart.
void appendFacePoints(const GlueLayerFace& first, const GlueLayerFace& second, const GlueLayerTolerances& tolerances,
                      std::vector<GlueLayerPoint>& points);

// Whether the shell `first` ends on `second` by its free edge `edge`: the edge runs along the surface of `second`, the
// shell standing on it, and its middle surface comes within the tolerance of the skin.
[[nodiscard]] bool edgeStandsOn(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second,
                                const GlueLayerTolerances& tolerances);
// The points of that edge on `second`. The line of points at each depth of the thickness is cut at the sides of
// `second`; a free edge of `second` holds what stands past it by no more than half the thickness of `first` (a web on
// the very edge of a skin). With `leavesSharedEnds`, the points that stand at a free edge of `second` are left out: the
// two shells meet by an edge of each, and the edge of the other one has them already.
void appendEdgePoints(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second,
                      const GlueLayerTolerances& tolerances, bool leavesSharedEnds,
                      std::vector<GlueLayerPoint>& points);

// The points of two shells end to end by the free edges `edge` and `secondEdge`: none when the shells do not continue
// each other or the edges are apart.
void appendButtPoints(const GlueLayerFace& first, std::size_t edge, const GlueLayerFace& second, std::size_t secondEdge,
                      const GlueLayerTolerances& tolerances, std::vector<GlueLayerPoint>& points);

} // namespace oos::input
