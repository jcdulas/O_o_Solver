#include "oos/assembly/constraints/GlueSearch.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
#include <variant>

namespace oos::assembly
{

namespace
{

// The share of the size of the faces under which two distances are the same one. The facets of a curved surface meet at
// an angle: over their common edge there is a wedge of points whose closest point on either facet is the same point of
// that edge, and the rounding of the two distances chose the facet. An element of a formulation with unknowns besides
// its grid points is then read on one side or the other, carried on to the point: the displacements of a shell glued on
// a curved solid moved by 1e-6 of themselves, and a support force by 1e-3, for an offset changed by 1e-14 of itself.
constexpr double SAME_DISTANCE_SHARE = 1.0e-9;

// How far a quadratic face may pass the box of its grid points, as a share of the cells of the search: between a
// corner and the middle of a doubly curved face, as much as its mid-side points already rise over its corners.
constexpr double QUADRATIC_BULGE = 0.25;

} // namespace

double typicalElementSize(std::span<const GlueFace> faces)
{
    double total = 0.0;
    std::size_t edgeCount = 0;
    for (const GlueFace& face : faces)
    {
        const std::size_t corners = face.cornerCount();
        for (std::size_t k = 0; k < corners; ++k)
            total += base::norm(face.positions[(k + 1) % corners] - face.positions[k]);
        edgeCount += corners;
    }
    return edgeCount > 0 ? total / static_cast<double>(edgeCount) : 0.0;
}

GlueSearch::GlueSearch(std::span<const GlueFace> faces, double searchRadius, base::MemoryBudget& budget)
    : m_faces(faces)
{
    if (faces.empty())
        return;
    // The box of each face (its grid points; a quadratic face bulges no farther than its mid-side points place it, to
    // the approximation of the search), grown by the search radius. The cells are as large as the largest grown box, so
    // that a box spans at most two cells per axis.
    const auto boxOf = [&](const GlueFace& face)
    {
        base::Vec3 low = face.positions[0];
        base::Vec3 high = face.positions[0];
        for (std::size_t k = 1; k < static_cast<std::size_t>(face.pointCount); ++k)
        {
            if (face.gridIds[k] == 0)
                continue;
            for (std::size_t axis = 0; axis < 3; ++axis)
            {
                low[axis] = std::min(low[axis], face.positions[k][axis]);
                high[axis] = std::max(high[axis], face.positions[k][axis]);
            }
        }
        const base::Vec3 grow{searchRadius, searchRadius, searchRadius};
        return std::make_pair(low - grow, high + grow);
    };
    base::Vec3 low = boxOf(faces[0]).first;
    base::Vec3 high = boxOf(faces[0]).second;
    double largest = 0.0;
    for (const GlueFace& face : faces)
    {
        const auto [faceLow, faceHigh] = boxOf(face);
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            low[axis] = std::min(low[axis], faceLow[axis]);
            high[axis] = std::max(high[axis], faceHigh[axis]);
            largest = std::max(largest, faceHigh[axis] - faceLow[axis]);
        }
    }
    m_origin = low;
    m_cellSize = largest > 0.0 ? largest : 1.0;
    for (std::size_t axis = 0; axis < 3; ++axis)
        m_cellCounts[axis] = static_cast<std::int64_t>(std::floor((high[axis] - low[axis]) / m_cellSize)) + 1;

    // Each face in every cell its grown box overlaps: counted, then written, then sorted by cell.
    const auto forEachCell = [&](const GlueFace& face, auto visit)
    {
        const auto [faceLow, faceHigh] = boxOf(face);
        const std::array<std::int64_t, 3> first = cellOf(faceLow);
        const std::array<std::int64_t, 3> last = cellOf(faceHigh);
        for (std::int64_t i = first[0]; i <= last[0]; ++i)
            for (std::int64_t j = first[1]; j <= last[1]; ++j)
                for (std::int64_t k = first[2]; k <= last[2]; ++k)
                    visit(keyOf({i, j, k}));
    };
    std::size_t entryCount = 0;
    for (const GlueFace& face : faces)
        forEachCell(face, [&](std::int64_t) { ++entryCount; });
    m_entries = base::BudgetedBuffer<CellEntry>(budget, entryCount, "glue: search cells");
    std::size_t next = 0;
    for (std::size_t f = 0; f < faces.size(); ++f)
        forEachCell(faces[f], [&](std::int64_t cell) { m_entries[next++] = {cell, static_cast<std::int32_t>(f)}; });
    std::sort(m_entries.data(), m_entries.data() + entryCount, [](const CellEntry& a, const CellEntry& b)
              { return a.cell != b.cell ? a.cell < b.cell : a.face < b.face; });

    m_boxes = base::BudgetedBuffer<Box>(budget, faces.size(), "glue: search boxes");
    for (std::size_t f = 0; f < faces.size(); ++f)
    {
        auto [faceLow, faceHigh] = boxOf(faces[f]);
        if (faces[f].cornerCount() != static_cast<std::size_t>(faces[f].pointCount))
            for (std::size_t axis = 0; axis < 3; ++axis)
            {
                faceLow[axis] -= QUADRATIC_BULGE * m_cellSize;
                faceHigh[axis] += QUADRATIC_BULGE * m_cellSize;
            }
        m_boxes[f] = {faceLow, faceHigh};
    }
}

std::array<std::int64_t, 3> GlueSearch::cellOf(base::Vec3 point) const
{
    std::array<std::int64_t, 3> index{};
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
        // −1 and the cell count stand for "before the first cell" and "after the last" (a point far outside).
        const double at = std::floor((point[axis] - m_origin[axis]) / m_cellSize);
        index[axis] = static_cast<std::int64_t>(std::clamp(at, -1.0, static_cast<double>(m_cellCounts[axis])));
    }
    return index;
}

std::int64_t GlueSearch::keyOf(const std::array<std::int64_t, 3>& index) const noexcept
{
    return (index[0] * m_cellCounts[1] + index[1]) * m_cellCounts[2] + index[2];
}

GlueProjection GlueSearch::project(base::Vec3 point, const GlueTolerances& tolerances) const
{
    GlueProjection best;
    if (m_faces.empty())
        return best;
    const std::array<std::int64_t, 3> index = cellOf(point);
    for (std::size_t axis = 0; axis < 3; ++axis)
        if (index[axis] < 0 || index[axis] >= m_cellCounts[axis])
            return best; // outside every grown box: no face is near
    const std::int64_t cell = keyOf(index);
    const auto first = std::lower_bound(m_entries.data(), m_entries.data() + m_entries.size(), cell,
                                        [](const CellEntry& entry, std::int64_t key) { return entry.cell < key; });
    double bestDistance = std::numeric_limits<double>::infinity();
    // Of the faces at the same distance, the first one (SAME_DISTANCE_SHARE).
    const double sameDistance = SAME_DISTANCE_SHARE * m_cellSize;
    // The faces whose box holds the point first: no other can take it. The others are looked at only when none does,
    // for the distance of the nearest one, which the report of the points left untied gives. PERFORMANCE: a cell is as
    // large as the largest face, so tens of faces are registered in it, and the projection on a face is iterative: on
    // every one of them, it took most of the time of the ties of a glued shell of the mixed hybrid formulation.
    const auto look = [&](const CellEntry* entry)
    {
        const GlueFace& face = m_faces[static_cast<std::size_t>(entry->face)];
        const std::optional<FaceCoordinates> foot = face.footOf(point);
        if (!foot)
            return;
        const FaceCoordinates onFace = clampToFace(static_cast<std::size_t>(face.pointCount), *foot);
        const base::Vec3 footPoint = face.pointAt(*foot);
        const base::Vec3 tiedPoint = face.pointAt(onFace);
        // The middle surface of the face is its offset away from it: the point is moved the other way instead.
        const base::Vec3 overFace = face.offset != 0.0 ? point - face.offset * face.normalAt(onFace) : point;
        const double distance = base::norm(overFace - tiedPoint);
        best.nearestDistance = std::min(best.nearestDistance, distance);
        const double normalDistance = base::norm(point - footPoint);
        const double inPlaneDistance = base::norm(footPoint - tiedPoint);
        // The distance between the surfaces: the shells on either side are that much thicker than their mid-surfaces.
        const double surfaceDistance =
            base::norm(overFace - footPoint) - face.halfThickness - tolerances.pointHalfThickness;
        if (surfaceDistance > tolerances.position || inPlaneDistance > tolerances.inPlane ||
            !(distance < bestDistance - sameDistance))
            return;
        bestDistance = distance;
        best.face = entry->face;
        best.coordinates = onFace;
        best.shape = face.shapeAt(onFace);
        best.normalDistance = normalDistance;
        best.inPlaneDistance = inPlaneDistance;
    };
    const auto isInBox = [&](std::int32_t face)
    {
        const Box& box = m_boxes[static_cast<std::size_t>(face)];
        for (std::size_t axis = 0; axis < 3; ++axis)
            if (point[axis] < box.low[axis] || point[axis] > box.high[axis])
                return false;
        return true;
    };
    const CellEntry* last = first;
    while (last != m_entries.data() + m_entries.size() && last->cell == cell)
        ++last;
    for (const CellEntry* entry = first; entry != last; ++entry)
        if (isInBox(entry->face))
            look(entry);
    if (best.face < 0)
        for (const CellEntry* entry = first; entry != last; ++entry)
            if (!isInBox(entry->face))
                look(entry);
    return best;
}

GlueProjection GlueSearch::movedTo(const GlueProjection& tied, base::Vec3 point) const
{
    const GlueFace& face = m_faces[static_cast<std::size_t>(tied.face)];
    const std::optional<FaceCoordinates> foot = face.footOf(point);
    if (!foot)
        return tied;
    GlueProjection result = tied;
    result.coordinates = clampToFace(static_cast<std::size_t>(face.pointCount), *foot);
    result.shape = face.shapeAt(result.coordinates);
    result.normalDistance = base::norm(point - face.pointAt(*foot));
    result.inPlaneDistance = base::norm(face.pointAt(*foot) - face.pointAt(result.coordinates));
    return result;
}

} // namespace oos::assembly
