// Flattened triangles in the reading of the surface (docs/mixed-hybrid-formulation-spec.md section 4.4): the plane of
// three grids that are nearly along one line of a curved surface is not the tangent plane, and the reading takes the
// normal of the elements around such a triangle where it needs one. None of it is in the reference: the expected
// values are those of the geometry (a plane, a cylinder, two planes at a right angle).

#include "CheckRunner.hpp"
#include "GeometryCheckMeshes.hpp"
#include "oos/elements/mixedHybrid/geometry/ElementSurface.hpp"
#include "oos/elements/mixedHybrid/geometry/MeshTopology.hpp"
#include "oos/elements/mixedHybrid/geometry/Surface.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <string>
#include <vector>

namespace mh = oos::elements::mixedHybrid;
namespace geo = oos::checks::geometry;

namespace
{

using mh::Vector3;

constexpr double PI = std::numbers::pi;
constexpr double DEGREE = PI / 180.0;
constexpr double FOLD_ANGLE = 20.0 * DEGREE;
// The angle (radians) under which the normals read are those of the cylinder: 7e-9 to 4e-8 on these meshes, where the
// defects these checks guard against leave 3e-3 (a fit taken for the surface) to a refusal.
constexpr double NORMAL_TOLERANCE = 1e-6;

using PointOf = std::function<Vector3(double, double)>;

// A quarter of a cylinder of radius 1 about the axis x: s along the axis, t along the circle.
Vector3 cylinderPoint(double s, double t)
{
    return {s, std::sin(0.5 * PI * t), std::cos(0.5 * PI * t)};
}

Vector3 cylinderNormal(const Vector3& x)
{
    return mh::unit3(Vector3{0.0, x[1], x[2]});
}

// Rows of isosceles triangles on the map `point` of the unit square: `rows` rows along s, each of `cells` triangles
// whose long sides run along t. The grids of the odd rows stand at the middles of those of the even rows, so that
// every triangle has its apex over the middle of its long side: an angle of 2 atan(rows / (2 cells)) there on a
// square.
mh::MeshReadingInput rowsOfTriangles(std::size_t cells, std::size_t rows, const PointOf& point)
{
    mh::MeshReadingInput input;
    std::vector<std::vector<std::size_t>> gridsOfRow;
    for (std::size_t j = 0; j <= rows; ++j)
    {
        std::vector<double> places;
        if (j % 2 == 0)
            for (std::size_t i = 0; i <= cells; ++i)
                places.push_back(static_cast<double>(i) / static_cast<double>(cells));
        else
        {
            places.push_back(0.0);
            for (std::size_t i = 0; i < cells; ++i)
                places.push_back((static_cast<double>(i) + 0.5) / static_cast<double>(cells));
            places.push_back(1.0);
        }
        std::vector<std::size_t> row;
        for (const double t : places)
        {
            row.push_back(input.grids.size());
            input.grids.push_back(point(static_cast<double>(j) / static_cast<double>(rows), t));
        }
        gridsOfRow.push_back(std::move(row));
    }
    // the grids of a triangle turn from s to t: the normal of the cylinder points outwards
    const auto add = [&](std::size_t a, std::size_t b, std::size_t c)
    { input.shells.push_back(mh::ShellCorners::triangle(a, c, b)); };
    for (std::size_t j = 0; j < rows; ++j)
    {
        const std::vector<std::size_t>& even = j % 2 == 0 ? gridsOfRow[j] : gridsOfRow[j + 1];
        const std::vector<std::size_t>& odd = j % 2 == 0 ? gridsOfRow[j + 1] : gridsOfRow[j];
        for (std::size_t i = 0; i <= cells; ++i)
        {
            if (j % 2 == 0)
            {
                if (i < cells)
                    add(even[i], even[i + 1], odd[i + 1]);
                add(even[i], odd[i + 1], odd[i]);
            }
            else
            {
                add(odd[i], odd[i + 1], even[i]);
                if (i < cells)
                    add(odd[i + 1], even[i + 1], even[i]);
            }
        }
    }
    return input;
}

// n × n cells on the map `point`, each cut in two triangles along one diagonal; grid (i, j) has index i (n + 1) + j.
// The grid (i, j) is moved to (s, t) when `moved` names it.
struct MovedGrid
{
    std::size_t i = 0;
    std::size_t j = 0;
    double s = 0.0;
    double t = 0.0;
};

mh::MeshReadingInput cutCells(std::size_t n, const PointOf& point, const MovedGrid* moved,
                              geo::CellPattern pattern = geo::CellPattern::FirstDiagonal)
{
    mh::MeshReadingInput input = geo::cellMesh(n, n, point, pattern);
    if (moved != nullptr)
        input.grids[moved->i * (n + 1) + moved->j] = point(moved->s, moved->t);
    return input;
}

// The angle (radians) between two directions whatever their senses.
double angleBetween(const Vector3& a, const Vector3& b)
{
    return std::atan2(mh::norm3(mh::cross3(a, b)), std::abs(mh::dot3(a, b)));
}

// The largest angle between the normal of the patches at their corners and normal(X).
double largestCornerError(const mh::MeshReadingInput& input, const mh::Topology& topology,
                          const std::function<Vector3(const Vector3&)>& normal)
{
    double worst = 0.0;
    for (const mh::ElementSurface& surface : geo::surfacesOf(input, topology))
        for (std::size_t k = 0; k < surface.patch.cornerCount(); ++k)
        {
            const mh::ReferencePoint c = mh::referenceCorner(surface.patch.cornerCount(), k);
            const mh::SurfacePointFrame<double> f = mh::frame(surface.patch, c[0], c[1]);
            worst = std::fmax(worst, angleBetween(f.normal, normal(f.position)));
        }
    return worst;
}

std::size_t countOf(const std::vector<bool>& flags)
{
    return static_cast<std::size_t>(std::count(flags.begin(), flags.end(), true));
}

Vector3 centroidOf(const mh::MeshReadingInput& input, const mh::ShellCorners& shell)
{
    Vector3 sum{};
    for (const std::size_t g : shell.view())
        sum = mh::add3(sum, mh::scl3(input.grids[g], 1.0 / static_cast<double>(shell.count)));
    return sum;
}

// The plane of the grids of a triangle.
Vector3 planeNormal(const mh::MeshReadingInput& input, const mh::ShellCorners& shell)
{
    const Vector3& x0 = input.grids[shell.grids[0]];
    return mh::unit3(mh::cross3(mh::sub3(input.grids[shell.grids[1]], x0), mh::sub3(input.grids[shell.grids[2]], x0)));
}

} // namespace

// The shape that makes a triangle flattened: tan α + tan β under FLATTENED_TRIANGLE_TANGENTS on its longest side.
CHECK_CASE("flattened triangles: the shape is that of the two angles on the longest side")
{
    const Vector3 z{0.0, 0.0, 1.0};
    const auto isFlattened = [&](const Vector3& apex, const Vector3& normal)
    {
        const std::vector<Vector3> grids{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, apex};
        return mh::isFlattenedTriangle(grids, mh::ShellCorners::triangle(0, 1, 2), normal);
    };
    // isosceles triangles: tan α + tan β = 4 h on a side of length 1
    runner.expect(!isFlattened({0.5, 0.11, 0.0}, z), "155 degrees at the apex: not flattened");
    runner.expect(isFlattened({0.5, 0.09, 0.0}, z), "160 degrees at the apex: flattened");
    // a thin triangle with a right angle keeps its plane: tan β is large
    runner.expect(!isFlattened({1.0, 0.001, 0.0}, z), "a needle with a right angle is not flattened");
    runner.expect(!isFlattened({0.9, 0.05, 0.0}, z), "nor a thin triangle whose third grid is near an end");
    // Three grids of one circle of a cylinder: a triangle in space, whose height is the rise of the arc, and no
    // triangle on the cylinder. Seen along the normal of the cylinder it is flattened; seen along its own plane it
    // is not.
    const double half = 22.5 * DEGREE;
    const std::vector<Vector3> onCircle{{0.0, -std::sin(half), std::cos(half)},
                                        {0.0, std::sin(half), std::cos(half)},
                                        {0.01, 0.0, 1.0}};
    const mh::ShellCorners triangle = mh::ShellCorners::triangle(0, 1, 2);
    const Vector3 ownPlane =
        mh::unit3(mh::cross3(mh::sub3(onCircle[1], onCircle[0]), mh::sub3(onCircle[2], onCircle[0])));
    runner.expect(!mh::isFlattenedTriangle(onCircle, triangle, ownPlane),
                  "in its own plane the rise of the arc is a height");
    runner.expect(mh::isFlattenedTriangle(onCircle, triangle, z), "along the normal of the cylinder it is flattened");
    runner.expect(!mh::isFlattenedTriangle(onCircle, mh::ShellCorners::quadrilateral(0, 1, 2, 2), z),
                  "a quadrilateral is never one");
}

// Rows of flattened triangles along the circles of a cylinder: their planes lean one way and the other, far from the
// surface, and the reading is that of the cylinder all the same.
CHECK_CASE("flattened triangles: rows along the circles of a cylinder are read as the cylinder")
{
    // 8 triangles over a quarter of a circle (11 degrees each), 128 rows along the axis: 169 degrees at the apex
    mh::MeshReadingInput input = rowsOfTriangles(8, 128, cylinderPoint);
    input.foldAngle = FOLD_ANGLE;
    const mh::Topology topology = mh::Topology::fromMesh(input);
    // all but the two half triangles at the ends of each row, which have a right angle
    runner.expect(countOf(topology.isFlattened) == 128 * (2 * 8 - 1), "every whole triangle is flattened");
    double leastLean = PI;
    double largestOff = 0.0;
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        if (!topology.isFlattened[ie])
            continue;
        const Vector3 exact = cylinderNormal(centroidOf(input, input.shells[ie]));
        leastLean = std::fmin(leastLean, angleBetween(planeNormal(input, input.shells[ie]), exact));
        largestOff = std::fmax(largestOff, angleBetween(topology.normals[ie], exact));
        runner.expect(mh::dot3(topology.normals[ie], exact) > 0.0, "the normal keeps the side of the triangle");
    }
    // the plane of a triangle leans by atan(rise of the arc / height along the axis): 31.6 degrees here
    runner.expect(leastLean > 30.0 * DEGREE, "the planes lean by " + std::to_string(leastLean / DEGREE) + " degrees");
    // inside the mesh the elements around lean both ways alike; on the outline the three elements around a grid do
    // not, and the normal keeps a part of the lean
    runner.expect(largestOff < 12.0 * DEGREE,
                  "the normals of the elements around are within " + std::to_string(largestOff / DEGREE) + " degrees");
    // no fold by the angle, though the planes of two neighbours differ by 63 degrees
    for (std::size_t e = 0; e < topology.edges.size(); ++e)
        runner.expect(topology.states[e].state == mh::EdgeState::Smooth, "every edge is smooth");
    runner.expect(mh::degenerateCorners(input, topology).empty(), "no closed corner");
    const double error = largestCornerError(input, topology, cylinderNormal);
    runner.expect(error < NORMAL_TOLERANCE, "the normals of the cylinder to " + std::to_string(error * 1e9) + "e-9");
}

// One grid of a regular mesh moved next to the diagonal it faces: one flattened triangle among sound ones.
CHECK_CASE("flattened triangles: one flattened triangle in a regular mesh of a cylinder")
{
    constexpr std::size_t N = 8;
    // the grid (5, 4) at a hundredth of its distance from the middle of the diagonal of the cell (4, 4)
    const double epsilon = 0.01;
    const MovedGrid moved{5, 4, (4.5 + 0.5 * epsilon) / N, (4.5 - 0.5 * epsilon) / N};
    mh::MeshReadingInput input = cutCells(N, cylinderPoint, &moved);
    input.foldAngle = FOLD_ANGLE;
    const mh::Topology topology = mh::Topology::fromMesh(input);
    runner.expect(countOf(topology.isFlattened) == 1, "one flattened triangle");
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        if (!topology.isFlattened[ie])
            continue;
        const Vector3 exact = cylinderNormal(centroidOf(input, input.shells[ie]));
        const double lean = angleBetween(planeNormal(input, input.shells[ie]), exact);
        runner.expect(lean > 70.0 * DEGREE, "its plane stands " + std::to_string(lean / DEGREE) + " degrees off");
        runner.expect(angleBetween(topology.normals[ie], exact) < 2.0 * DEGREE,
                      "its normal is that of the elements around");
    }
    for (std::size_t e = 0; e < topology.edges.size(); ++e)
        runner.expect(topology.states[e].state != mh::EdgeState::Sharp, "no fold by the angle");
    runner.expect(mh::degenerateCorners(input, topology).empty(), "no closed corner");
    const double error = largestCornerError(input, topology, cylinderNormal);
    runner.expect(error < NORMAL_TOLERANCE, "the normals of the cylinder to " + std::to_string(error * 1e9) + "e-9");
}

// On a plane the normal of the elements around a flattened triangle is that of its own plane, and the axes of the
// element are those of its grids.
CHECK_CASE("flattened triangles: on a plane the normal and the axes are those of the grids")
{
    constexpr std::size_t N = 4;
    const PointOf plane = [](double s, double t) { return Vector3{s, t, 0.0}; };
    const MovedGrid moved{3, 2, (2.5 + 0.5 * 0.05) / N, (2.5 - 0.5 * 0.05) / N};
    const mh::MeshReadingInput input = cutCells(N, plane, &moved);
    const mh::Topology topology = mh::Topology::fromMesh(input);
    runner.expect(countOf(topology.isFlattened) == 1, "one flattened triangle");
    const std::vector<mh::ElementSurface> surfaces = geo::surfacesOf(input, topology);
    for (std::size_t ie = 0; ie < input.shells.size(); ++ie)
    {
        if (!topology.isFlattened[ie])
            continue;
        runner.expectNear(mh::norm3(mh::sub3(topology.normals[ie], planeNormal(input, input.shells[ie]))), 0.0, 1e-14,
                          "the normal of the plane");
        const mh::ShellCorners& shell = input.shells[ie];
        const mh::ElementAxes own = mh::elementAxesTriangle(
            {input.grids[shell.grids[0]], input.grids[shell.grids[1]], input.grids[shell.grids[2]]});
        for (std::size_t axis = 0; axis < 2; ++axis)
            runner.expectNear(mh::norm3(mh::sub3(surfaces[ie].axes[axis], own.axes[axis])), 0.0, 1e-14,
                              "the axes of the grids");
    }
}

// The axes of a flattened triangle are carried by the normal it is given.
CHECK_CASE("flattened triangles: the element axes follow the normal given")
{
    const std::array<Vector3, 3> corners{{{0.0, 0.0, 0.0}, {2.0, 0.0, 1.0}, {1.0, 0.1, 0.5}}};
    const Vector3 normal{0.0, 0.0, 1.0};
    const mh::ElementAxes axes = mh::elementAxesTriangle(corners, normal);
    runner.expectNear(mh::norm3(mh::sub3(axes.axes[2], normal)), 0.0, 1e-15, "z along the normal");
    runner.expectNear(mh::norm3(mh::sub3(axes.axes[0], Vector3{1.0, 0.0, 0.0})), 0.0, 1e-15,
                      "x along the side G1-G2 less its part along the normal");
    runner.expectNear(mh::norm3(mh::sub3(axes.axes[1], Vector3{0.0, 1.0, 0.0})), 0.0, 1e-15, "y = z × x");
}

// A fold stays a fold beside a flattened triangle: two planes at a right angle, the triangle in the first with its
// long side on the fold.
CHECK_CASE("flattened triangles: a fold along the long side of a flattened triangle stays sharp")
{
    constexpr std::size_t N = 4;
    // s < 1/2: the plane z = 0; beyond: the plane x = 1/2 (a right angle along the line s = 1/2)
    const PointOf folded = [](double s, double t)
    { return s <= 0.5 ? Vector3{s, t, 0.0} : Vector3{0.5, t, s - 0.5}; };
    // the cells are cut along their second diagonal, and the grid (1, 2) is moved next to the middle of the edge of
    // the fold from (2, 1) to (2, 2): the triangle of these three grids is flattened, in the first plane
    const MovedGrid moved{1, 2, 0.5 - 0.004, 1.5 / N};
    mh::MeshReadingInput input = cutCells(N, folded, &moved, geo::CellPattern::SecondDiagonal);
    input.foldAngle = FOLD_ANGLE;
    const mh::Topology topology = mh::Topology::fromMesh(input);
    runner.expect(countOf(topology.isFlattened) >= 1, "a flattened triangle beside the fold");
    for (std::size_t j = 0; j < N; ++j)
    {
        const std::size_t edge = topology.indexOf(2 * (N + 1) + j, 2 * (N + 1) + j + 1);
        runner.expect(topology.states[edge].state == mh::EdgeState::Sharp,
                      "the edge " + std::to_string(j) + " of the fold is sharp");
        runner.expect(topology.states[edge].angle > 45.0 * DEGREE,
                      "by " + std::to_string(topology.states[edge].angle / DEGREE) + " degrees");
    }
}

// A thin triangle three elements from a corner of the outline makes the mesh lines there uncertain. The quadric
// fitted at the grids next to the corner is not determined by its grids (three values of each coordinate on a mesh
// along the lines of the cylinder): it must take no weight.
CHECK_CASE("flattened triangles: a fit that its grids do not determine takes no weight")
{
    constexpr std::size_t N = 8;
    // the grid (5, 4) moved along the axis to a tenth of a cell from the grid (4, 4): a thin triangle
    const MovedGrid moved{5, 4, 4.1 / N, 4.0 / N};
    const mh::MeshReadingInput input = cutCells(N, cylinderPoint, &moved);
    const mh::Topology topology = mh::Topology::fromMesh(input);
    // 0.18 degree off at a grid of the outline when the fit took the weight there
    const double error = largestCornerError(input, topology, cylinderNormal);
    runner.expect(error < NORMAL_TOLERANCE, "the normals of the cylinder to " + std::to_string(error * 1e9) + "e-9");
}
