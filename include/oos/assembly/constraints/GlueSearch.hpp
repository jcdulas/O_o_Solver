#pragma once

#include "oos/base/math/Vec3.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/input/tables/GlueFace.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <span>

namespace oos::assembly
{

using input::FaceCoordinates;
using input::FaceShapeValues;
using input::GlueFace;
using input::MAX_GLUE_FACE_POINTS;

// The two distances of the tie of a secondary point (CalculiX *TIE, see GlueSearch).
struct GlueTolerances
{
    double position = 0.0; // the largest orthogonal distance from the point to the face
    double inPlane = 0.0;  // the largest distance, parallel to the face, of the projection outside the face
    // Half the thickness of the shell of the secondary point (0 for a point of a solid), which is a point of the middle
    // surface of that shell. The orthogonal distance measured against `position` is that between the surfaces: from the
    // point to the middle surface of the face (GlueFace::offset), less this and the half thickness of the face, as the
    // contact search of the model measures it.
    double pointHalfThickness = 0.0;
};

// Where a secondary grid point is tied: the face, the local coordinates of the tied point on it and the values of the
// face's shape functions there, and the distances.
struct GlueProjection
{
    std::int32_t face = -1; // index of the face; −1: no face within the tolerances
    FaceCoordinates coordinates;
    FaceShapeValues shape;
    double normalDistance = 0.0;   // from the point to its foot on the face's surface
    double inPlaneDistance = 0.0;  // from the foot to the face (0 for a foot inside the face)
    // The distance from the point to the nearest point of the nearest face looked at, tied or not, from middle surface
    // to middle surface (infinity when no face was near enough to be looked at): how far a point left untied is.
    double nearestDistance = std::numeric_limits<double>::infinity();
};

// The mean length of the corner-to-corner edges of the faces: the "typical element size" of the tie's default
// tolerance (GlueSearch). 0 for no face.
[[nodiscard]] double typicalElementSize(std::span<const GlueFace> faces);

// The node-to-surface search of the tie of the open-source solver CalculiX (G. Dhondt, CalculiX CrunchiX User's Manual,
// version 2.21, 2023, section 7.132 *TIE, "tied contact"): a secondary (slave) point is tied to a face of the primary
// (master) surface when its orthogonal distance to the face is at most the position tolerance and its projection lies
// within the face or, measured parallel to the face, no farther from it than the default tolerance (2.5 % of the
// typical element size). The orthogonal distance is that of the surfaces of the shells on either side: with h the
// height of the point over the face, along its normal, and o the offset of the face, the middle surfaces are |h − o|
// apart, and two sheets laid on one another touch when that is the sum of their half thicknesses. Of the faces that
// qualify, the one whose nearest point is nearest the point, their middle surfaces compared, is taken (the lowest face
// index between distances equal to the rounding: the result does not depend on the order of the cells).
//
// The projection: the foot of the point on the surface of the face, x(ξ, η) = Σ N_i(ξ, η)·x_i, by Gauss-Newton on the
// squared distance (exact in one step on a flat parallelogram; a few steps on a warped or quadratic face), the normal
// distance |x_s − x(ξ, η)|; then the local coordinates brought back onto the face (clampToFace), whose point is the
// tied point, the in-plane distance its distance to the foot. The weights of the tie are the shape functions at the
// tied point: within the face, so that no weight is extrapolated. (CalculiX triangulates the master surface to find
// the face; this search looks at the faces themselves through a grid of cells: the faces near a point are those
// registered in its cell.)
//
// Thread-safety: immutable once built; project() may run from several threads. Ownership: copies the faces' cells
// (budgeted), views the faces, which must outlive it.
class GlueSearch
{
public:
    // `searchRadius`: the largest distance from a point to the nearest point of a face that may qualify (the position
    // and in-plane tolerances, the half thicknesses and the offsets). Throws MemoryBudgetError.
    GlueSearch(std::span<const GlueFace> faces, double searchRadius, base::MemoryBudget& budget);

    // `point`: the secondary grid point, moved to the middle surface of its shell when that is offset.
    [[nodiscard]] GlueProjection project(base::Vec3 point, const GlueTolerances& tolerances) const;
    // The same on a face already chosen, whatever the distances: `tied`, a projection that took a face, for the point
    // moved to `point`. Unchanged where the face is degenerate.
    [[nodiscard]] GlueProjection movedTo(const GlueProjection& tied, base::Vec3 point) const;

private:
    // One face registered in one cell of the grid (cell = (ix·ny + iy)·nz + iz).
    struct CellEntry
    {
        std::int64_t cell = 0;
        std::int32_t face = 0;
    };

    // The box of a face: that of its grid points, grown by the search radius (and the bulge of a quadratic face).
    struct Box
    {
        base::Vec3 low;
        base::Vec3 high;
    };

    [[nodiscard]] std::array<std::int64_t, 3> cellOf(base::Vec3 point) const;
    [[nodiscard]] std::int64_t keyOf(const std::array<std::int64_t, 3>& index) const noexcept;

    std::span<const GlueFace> m_faces;
    base::BudgetedBuffer<CellEntry> m_entries; // sorted by cell, then face
    base::BudgetedBuffer<Box> m_boxes;         // of each face
    base::Vec3 m_origin{};
    double m_cellSize = 1.0;
    std::array<std::int64_t, 3> m_cellCounts{1, 1, 1};
};

} // namespace oos::assembly
