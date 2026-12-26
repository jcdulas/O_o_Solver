// The checks of the search of the glued contact (assembly::GlueSearch) and of the rows of the edges and faces of its
// surfaces (assembly::GlueBoundaryRows): the search looks at the faces near a point only, and gives the face that a
// look at every face gives; the pieces the threads make are joined in their order.

#include "CheckRunner.hpp"
#include "oos/assembly/constraints/GlueBoundaryRows.hpp"
#include "oos/assembly/constraints/GlueSearch.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace
{

using oos::assembly::ConstraintTerm;
using oos::assembly::GlueBoundaryRows;
using oos::assembly::GlueFace;
using oos::assembly::GlueProjection;
using oos::assembly::GlueSearch;
using oos::assembly::GlueTolerances;
using oos::base::DofIndex;
using oos::base::Vec3;

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr double RADIUS = 50.0;
constexpr GlueTolerances TOLERANCES{0.4, 0.2, 0.0};
constexpr double SEARCH_RADIUS = 0.6; // the two tolerances

// The point of a cylinder at the arc length s, the length z and the height h over it.
Vec3 onCylinder(double s, double z, double h)
{
    const double angle = s / RADIUS;
    return {(RADIUS + h) * std::sin(angle), z, (RADIUS + h) * std::cos(angle)};
}

// Cells of 8 × 6 on the cylinder, 9 × 7 of them, of four grid points or of eight.
std::vector<GlueFace> cylinderFaces(bool isQuadratic)
{
    constexpr std::array<std::array<double, 2>, 8> PLACES{
        {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {0.5, 0.0}, {1.0, 0.5}, {0.5, 1.0}, {0.0, 0.5}}};
    std::vector<GlueFace> faces;
    for (int j = 0; j < 7; ++j)
        for (int i = 0; i < 9; ++i)
        {
            GlueFace face;
            face.pointCount = isQuadratic ? 8 : 4;
            for (std::size_t k = 0; k < static_cast<std::size_t>(face.pointCount); ++k)
            {
                face.gridIds[k] = 1; // present; the search reads the positions
                face.positions[k] = onCylinder(8.0 * (i + PLACES[k][0]), 6.0 * (j + PLACES[k][1]), 0.0);
            }
            faces.push_back(face);
        }
    return faces;
}

// The distance from the point to the nearest point of the faces within the tolerances, each face looked at.
double nearestOf(const std::vector<GlueFace>& faces, Vec3 point)
{
    double nearest = std::numeric_limits<double>::infinity();
    for (const GlueFace& face : faces)
    {
        const std::optional<oos::assembly::FaceCoordinates> foot = face.footOf(point);
        if (!foot)
            continue;
        const Vec3 footPoint = face.pointAt(*foot);
        const Vec3 tied = face.pointAt(oos::input::clampToFace(static_cast<std::size_t>(face.pointCount), *foot));
        if (oos::base::norm(point - footPoint) <= TOLERANCES.position &&
            oos::base::norm(footPoint - tied) <= TOLERANCES.inPlane)
            nearest = std::min(nearest, oos::base::norm(point - tied));
    }
    return nearest;
}

} // namespace

CHECK_CASE("glue search: the face taken is the nearest of all of them")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    for (const bool isQuadratic : {false, true})
    {
        const std::vector<GlueFace> faces = cylinderFaces(isQuadratic);
        const GlueSearch search(faces, SEARCH_RADIUS, budget);
        std::size_t tiedCount = 0;
        std::size_t looseCount = 0;
        std::size_t wrongCount = 0;
        for (int j = 0; j < 23; ++j)
            for (int i = 0; i < 41; ++i)
            {
                // from before the first cell to after the last one, at heights in and out of the tolerance
                const double height = 0.15 * ((3 * i + 5 * j) % 9 - 4);
                const Vec3 point = onCylinder(-2.0 + 1.9 * i, -1.5 + 2.05 * j, height);
                const double nearest = nearestOf(faces, point);
                const GlueProjection found = search.project(point, TOLERANCES);
                const bool isTied = std::isfinite(nearest);
                ++(isTied ? tiedCount : looseCount);
                if (isTied != (found.face >= 0))
                    ++wrongCount;
                else if (isTied)
                {
                    const GlueFace& face = faces[static_cast<std::size_t>(found.face)];
                    const double distance = oos::base::norm(point - face.pointAt(found.coordinates));
                    // faces at one distance: the first one, to 1e-9 of the size of the cells of the search
                    wrongCount += std::fabs(distance - nearest) < 1e-7 ? 0 : 1;
                }
            }
        runner.expect(tiedCount > 100 && looseCount > 100, "points within the tolerances and out of them");
        runner.expect(wrongCount == 0, "every point is tied to the nearest face within the tolerances, or to none");
    }
}

CHECK_CASE("glue search: a point no face takes has the distance of the nearest face looked at")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<GlueFace> faces = cylinderFaces(true);
    const GlueSearch search(faces, SEARCH_RADIUS, budget);
    // over the middle of a cell, out of the box of every face, and near none
    const GlueProjection over = search.project(onCylinder(36.0, 21.0, 2.0), TOLERANCES);
    runner.expect(over.face < 0, "no face within the tolerances");
    runner.expect(std::fabs(over.nearestDistance - 2.0) < 1e-2, "at 2 from the surface");
    const GlueProjection far = search.project(onCylinder(36.0, 21.0, 200.0), TOLERANCES);
    runner.expect(far.face < 0 && !std::isfinite(far.nearestDistance), "far from every face: no distance");
}

CHECK_CASE("glue search: a point that moves keeps its face")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<GlueFace> faces = cylinderFaces(false);
    const GlueSearch search(faces, SEARCH_RADIUS, budget);
    const GlueProjection tied = search.project(onCylinder(36.0, 21.0, 0.2), TOLERANCES);
    runner.expect(tied.face >= 0, "the point is tied");
    // out of the tolerance of every face, and over the same face
    const Vec3 away = onCylinder(37.0, 20.0, 5.0);
    runner.expect(search.project(away, TOLERANCES).face < 0, "a point there alone is not tied");
    const GlueProjection moved = search.movedTo(tied, away);
    const GlueFace& face = faces[static_cast<std::size_t>(tied.face)];
    const std::optional<oos::assembly::FaceCoordinates> foot = face.footOf(away);
    runner.expect(moved.face == tied.face, "the face is kept");
    runner.expect(foot && oos::base::norm(face.pointAt(moved.coordinates) - face.pointAt(*foot)) < 1e-12,
                  "at the foot of the point as it is now");
    // past the edge of the face: the tied point stays on the face
    const GlueProjection beyond = search.movedTo(tied, onCylinder(44.0, 21.0, 0.2));
    runner.expect(beyond.face == tied.face && std::fabs(beyond.coordinates.xi) <= 1.0 && beyond.inPlaneDistance > 1.0,
                  "no farther than the edge of its face");
}

CHECK_CASE("glue boundary rows: the pieces follow one another")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    // Two edges, the first off the faces, then nothing, then a face of two rows.
    std::vector<GlueBoundaryRows::Piece> pieces(3);
    pieces[0].boundaries = {{0, 1, 2, 0}, {0, 0, 4, 1}};
    pieces[0].gridRows = {10, 11, 11, 12};
    pieces[0].dependents = {100};
    pieces[0].isRotation = {1};
    pieces[0].termEnds = {2};
    pieces[0].terms = {{1, 0.5}, {2, 0.25}};
    pieces[2].boundaries = {{1, 0, 3, 2}};
    pieces[2].gridRows = {20, 21, 22};
    pieces[2].dependents = {200, 201};
    pieces[2].isRotation = {0, 0};
    pieces[2].termEnds = {1, 1};
    pieces[2].terms = {{7, -1.0}};
    const std::array<DofIndex, 3> unknowns{100, 200, 201};
    const GlueBoundaryRows rows(unknowns, std::move(pieces), budget);
    runner.expect(rows.boundaryCount() == 3 && rows.rowCount() == 3 && rows.unknowns().size() == 3, "the counts");
    runner.expect(rows.boundary(0).isOffFaces == 1 && rows.firstRowOf(0) == 0 && rows.firstRowOf(1) == 0,
                  "the edge off the faces has no row");
    runner.expect(rows.firstRowOf(2) == 1 && rows.firstRowOf(3) == 3 && rows.boundary(2).pairIndex == 1,
                  "the face has the last two");
    runner.expect(rows.gridRowsOf(1).size() == 2 && rows.gridRowsOf(1)[1] == 12 && rows.gridRowsOf(2).size() == 3 &&
                      rows.gridRowsOf(2)[0] == 20,
                  "the grid points of each");
    runner.expect(
        rows.dependentDof(0) == 100 && rows.isRotation(0) && rows.row(0).size() == 2 && rows.row(0)[1].dof == 2,
        "the row of the edge");
    runner.expect(rows.dependentDof(1) == 200 && !rows.isRotation(1) && rows.row(1).size() == 1 &&
                      rows.row(1)[0].coefficient == -1.0,
                  "the first row of the face");
    runner.expect(rows.dependentDof(2) == 201 && rows.row(2).empty(), "a row without a term");
}
