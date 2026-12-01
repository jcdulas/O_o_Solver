// The normals of the surface declared at grids (docs/mixed-hybrid-formulation-spec.md section 4.4): what the reading
// makes of them on a surface it cannot read exactly, on the sides of a fold, and when they cannot be applied. None of
// it is in the reference: the expected values are those of the geometry (a torus, a sphere, a square tube, a plane).

#include "CheckRunner.hpp"
#include "GeometryCheckMeshes.hpp"
#include "oos/elements/mixedHybrid/geometry/ElementSurface.hpp"
#include "oos/elements/mixedHybrid/geometry/MeshTopology.hpp"
#include "oos/elements/mixedHybrid/geometry/Surface.hpp"
#include "oos/input/snapshot/ModelSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace mh = oos::elements::mixedHybrid;
namespace geo = oos::checks::geometry;

namespace
{

using geo::CellPattern;
using mh::DeclaredNormalProblem;
using mh::Vector3;

constexpr double PI = std::numbers::pi;
constexpr double DEGREE = PI / 180.0;
constexpr double FOLD_ANGLE = 20.0 * DEGREE;
// The points per edge of the geometry report: 2k + 4 at k = 4.
constexpr std::size_t REPORT_POINTS = 12;
constexpr std::size_t WHOLE_GRID = mh::MeshReadingInput::WHOLE_GRID;

using NormalAt = std::function<Vector3(const Vector3&)>;

// A mesh, its topology and the surfaces of its elements.
struct ReadMesh
{
    mh::MeshReadingInput input;
    mh::Topology topology;
    std::vector<mh::ElementSurface> surfaces;
};

ReadMesh read(mh::MeshReadingInput input)
{
    ReadMesh out{std::move(input), {}, {}};
    out.topology = mh::Topology::fromMesh(out.input);
    out.surfaces = geo::surfacesOf(out.input, out.topology);
    return out;
}

// The mesh with the normal of the surface declared at every grid, for the whole grid.
mh::MeshReadingInput withNormals(mh::MeshReadingInput input, const NormalAt& normal)
{
    for (std::size_t g = 0; g < input.grids.size(); ++g)
        input.declaredNormals[g].push_back({WHOLE_GRID, normal(input.grids[g])});
    return input;
}

// The largest angle between the normal of the patches and normal(X): at the corners of the elements, and at the
// points of a 7 × 7 grid of the reference square (those inside the reference triangle).
struct NormalError
{
    double atGrids = 0.0;
    double inside = 0.0;
};

NormalError normalError(const ReadMesh& mesh, const NormalAt& normal)
{
    NormalError out;
    const auto angleAt = [&](const mh::Patch& patch, double u, double v)
    {
        const mh::SurfacePointFrame<double> f = mh::frame(patch, u, v);
        return mh::norm3(mh::cross3(f.normal, normal(f.position)));
    };
    for (const mh::ElementSurface& s : mesh.surfaces)
    {
        const std::size_t corners = s.patch.cornerCount();
        for (std::size_t k = 0; k < corners; ++k)
        {
            const mh::ReferencePoint c = mh::referenceCorner(corners, k);
            out.atGrids = std::fmax(out.atGrids, angleAt(s.patch, c[0], c[1]));
        }
        for (int i = 0; i <= 6; ++i)
            for (int j = 0; j <= 6; ++j)
            {
                const double u = -1.0 + i / 3.0;
                const double v = -1.0 + j / 3.0;
                if (corners == 4 || u + v <= 1e-12)
                    out.inside = std::fmax(out.inside, angleAt(s.patch, u, v));
            }
    }
    return out;
}

// A patch of a torus of radii 3 and 1 about the axis z through (−3, 0, 0), a third of a quarter of a turn about the
// axis and a quarter of a turn of the tube, in n × n cells whose interior grids are moved on the surface by up to
// `distort` of a cell.
mh::MeshReadingInput torusMesh(std::size_t n, double distort, CellPattern pattern)
{
    const auto point = [](double s, double t)
    {
        const double phi = 0.5 * PI * s / 3.0;
        const double theta = 0.5 * PI * t;
        const double r = 3.0 + std::cos(theta);
        return Vector3{r * std::cos(phi) - 3.0, r * std::sin(phi), std::sin(theta)};
    };
    geo::QuadMesh mesh = geo::mappedMesh(n, n, point);
    const double cells = static_cast<double>(n);
    for (std::size_t i = 1; i < n; ++i)
        for (std::size_t j = 1; j < n; ++j)
        {
            const double a = std::sin(1.7 * static_cast<double>(i) + 0.9 * static_cast<double>(j));
            const double b = std::cos(2.3 * static_cast<double>(i) - 1.3 * static_cast<double>(j));
            mesh.grids[i * (n + 1) + j] = point((static_cast<double>(i) + distort * a) / cells,
                                                (static_cast<double>(j) + distort * b) / cells);
        }
    mh::MeshReadingInput input;
    input.grids = mesh.grids;
    input.shells = geo::cellShells(n, mesh.quads, pattern);
    return input;
}

Vector3 torusNormal(const Vector3& x)
{
    const double rho = std::hypot(x[0] + 3.0, x[1]);
    return mh::unit3(Vector3{(x[0] + 3.0) * (1.0 - 3.0 / rho), x[1] * (1.0 - 3.0 / rho), x[2]});
}

// A square tube along x of side 1 and length 2, two quadrilaterals per side and two along it: grid (i, j) has index
// 8 i + j, element (i, j) index 8 i + j; the four folds run along the grids j = 0, 2, 4, 6. The fold j = 0 parts the
// face z = −1/2 (elements j = 0 and 1) from the face y = −1/2 (elements j = 6 and 7).
mh::MeshReadingInput squareTube()
{
    constexpr std::size_t AROUND = 8;
    constexpr std::array<std::array<double, 2>, AROUND> SECTION{
        {{-0.5, -0.5}, {0.0, -0.5}, {0.5, -0.5}, {0.5, 0.0}, {0.5, 0.5}, {0.0, 0.5}, {-0.5, 0.5}, {-0.5, 0.0}}};
    mh::MeshReadingInput input;
    for (std::size_t i = 0; i <= 2; ++i)
        for (std::size_t j = 0; j < AROUND; ++j)
            input.grids.push_back({static_cast<double>(i), SECTION[j][0], SECTION[j][1]});
    const auto id = [](std::size_t i, std::size_t j) { return AROUND * i + j % AROUND; };
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < AROUND; ++j)
            input.shells.push_back(
                mh::ShellCorners::quadrilateral(id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1)));
    input.foldAngle = FOLD_ANGLE;
    return input;
}

// The problems of the declared normals of a mesh read, as the kinds in their order.
std::vector<DeclaredNormalProblem::Kind> problemKinds(const mh::MeshReadingInput& input)
{
    std::vector<DeclaredNormalProblem::Kind> out;
    for (const DeclaredNormalProblem& problem : mh::Topology::fromMesh(input).declaredNormalProblems)
        out.push_back(problem.kind);
    return out;
}

} // namespace

// On a torus the mesh lines of an irregular mesh are no circles and the quadric fitted at a grid is not the surface:
// the normals read are off by 2e-2 radian on 16 × 16 cells moved by 0.3 cell, and the elements kink by as much along
// their edges. With the normals of the torus declared at the grids the normals of the surface read are within
// 0.7e-3 radian of the torus in quadrilaterals and 2e-3 in triangles (the curve of an edge shares the difference of
// its two end slopes where they are uncertain, endSlopeBulge), and the kinks are 1e-3 and 3e-3 radian.
CHECK_CASE("declared normals: an irregular mesh of a torus takes the normals of the torus")
{
    for (const CellPattern pattern : {CellPattern::Quadrilaterals, CellPattern::FirstDiagonal})
    {
        const std::string name = pattern == CellPattern::Quadrilaterals ? "quadrilaterals" : "triangles";
        const mh::MeshReadingInput mesh = torusMesh(16, 0.3, pattern);
        const ReadMesh undeclared = read(mesh);
        const NormalError fromMesh = normalError(undeclared, torusNormal);
        const ReadMesh declared = read(withNormals(mesh, torusNormal));
        const NormalError given = normalError(declared, torusNormal);
        runner.expect(declared.topology.declaredNormalProblems.empty(), name + ": every normal is applied");
        runner.expect(given.atGrids < 0.1 * fromMesh.atGrids, name + ": normals at the grids, from " +
                                                                 std::to_string(fromMesh.atGrids) + " to " +
                                                                 std::to_string(given.atGrids));
        runner.expect(given.inside < 0.1 * fromMesh.inside, name + ": normals inside, from " +
                                                               std::to_string(fromMesh.inside) + " to " +
                                                               std::to_string(given.inside));
        const double kinkFromMesh = geo::largestKink(
            mh::geometryReport(undeclared.input, undeclared.topology, undeclared.surfaces, REPORT_POINTS));
        const double kink = geo::largestKink(
            mh::geometryReport(declared.input, declared.topology, declared.surfaces, REPORT_POINTS));
        runner.expect(kink < 0.2 * kinkFromMesh,
                      name + ": kinks, from " + std::to_string(kinkFromMesh) + " to " + std::to_string(kink));
        // every corner of a shell takes the normal of its grid, a few degrees from the normal of the shell there
        // (the cells turn by 5.6 degrees about the tube)
        const std::size_t corners = (pattern == CellPattern::Quadrilaterals ? 4 : 6) * 16 * 16;
        runner.expect(declared.topology.declaredNormals.size() == corners, name + ": every corner takes its normal");
        double farthest = 0.0;
        for (const auto& [corner, normal] : declared.topology.declaredNormals)
            farthest = std::fmax(farthest, normal.angleFromShell);
        runner.expect(farthest > 2.0 * DEGREE && farthest < 12.0 * DEGREE,
                      name + ": angle to the normals of the shells " + std::to_string(farthest / DEGREE));
    }
}

// A sphere meshed along its parallels and meridians is read exactly: declaring its normals changes nothing.
CHECK_CASE("declared normals: nothing changes where the reading is exact")
{
    const auto point = [](double s, double t)
    {
        const double phi = (18.0 + 72.0 * s) * DEGREE;
        const double theta = 90.0 * t * DEGREE;
        return Vector3{std::sin(phi) * std::cos(theta), std::sin(phi) * std::sin(theta), std::cos(phi)};
    };
    const auto normal = [](const Vector3& x) { return mh::unit3(x); };
    const mh::MeshReadingInput mesh = geo::cellMesh(6, 6, point, CellPattern::Quadrilaterals);
    const mh::Topology fromMesh = mh::Topology::fromMesh(mesh);
    const mh::Topology declared = mh::Topology::fromMesh(withNormals(mesh, normal));
    runner.expect(fromMesh.declaredNormals.empty(), "no declaration: no declared normal");
    double difference = 0.0;
    for (std::size_t e = 0; e < fromMesh.edges.size(); ++e)
        difference = std::fmax(difference, mh::norm3(mh::sub3(fromMesh.bulges[e], declared.bulges[e])));
    runner.expect(difference < 1e-12, "the same edge curves: " + std::to_string(difference));
}

// The sense of a declared normal plays no part: each shell takes it on its own side.
CHECK_CASE("declared normals: the sense of a normal plays no part")
{
    const mh::MeshReadingInput mesh = torusMesh(8, 0.3, CellPattern::Quadrilaterals);
    const mh::Topology outward = mh::Topology::fromMesh(withNormals(mesh, torusNormal));
    const mh::Topology inward =
        mh::Topology::fromMesh(withNormals(mesh, [](const Vector3& x) { return mh::scl3(torusNormal(x), -1.0); }));
    double difference = 0.0;
    for (std::size_t e = 0; e < outward.edges.size(); ++e)
        difference = std::fmax(difference, mh::norm3(mh::sub3(outward.bulges[e], inward.bulges[e])));
    runner.expect(difference == 0.0, "the same edge curves: " + std::to_string(difference));
}

// At a grid of a fold the surface has one normal per side. A normal for the whole grid is refused there; a normal
// named for a shell holds for the shells of its side, those that no sharp edge parts from it at the grid.
CHECK_CASE("declared normals: the sides of a fold take their own normals")
{
    // grid 8 (i = 1, j = 0) is on the fold between the elements j = 0 (face z = −1/2) and j = 7 (face y = −1/2)
    constexpr std::size_t FOLD_GRID = 8;
    constexpr std::size_t FACE_GRID = 9; // (i = 1, j = 1), inside the face z = −1/2
    const Vector3 z{0.0, 0.0, 1.0};
    const Vector3 y{0.0, 1.0, 0.0};

    mh::MeshReadingInput whole = squareTube();
    whole.declaredNormals[FOLD_GRID].push_back({WHOLE_GRID, z});
    runner.expect(problemKinds(whole) == std::vector{DeclaredNormalProblem::Kind::SeveralSheets},
                  "one normal for the two sides of a fold is refused");

    mh::MeshReadingInput sides = squareTube();
    sides.declaredNormals[FOLD_GRID].push_back({0, z}); // element (0, 0), on the face z = −1/2
    sides.declaredNormals[FOLD_GRID].push_back({7, y}); // element (0, 7), on the face y = −1/2
    sides.declaredNormals[FACE_GRID].push_back({WHOLE_GRID, z});
    const mh::Topology topology = mh::Topology::fromMesh(sides);
    runner.expect(topology.declaredNormalProblems.empty(), "one normal per side is applied");
    // at the fold grid: the elements (0, 0) and (1, 0) on one face, (0, 7) and (1, 7) on the other
    for (const std::size_t shell : {std::size_t{0}, std::size_t{8}})
        runner.expect(std::abs(std::abs(topology.declaredNormals.at({shell, FOLD_GRID}).normal[2]) - 1.0) < 1e-15,
                      "the side of the face z takes the normal z");
    for (const std::size_t shell : {std::size_t{7}, std::size_t{15}})
        runner.expect(std::abs(std::abs(topology.declaredNormals.at({shell, FOLD_GRID}).normal[1]) - 1.0) < 1e-15,
                      "the side of the face y takes the normal y");
    runner.expect(topology.declaredNormals.size() == 8, "four shells at each of the two grids");
    for (const auto& [corner, reading] : topology.declaredNormals)
        runner.expect(reading.angleFromShell < 1e-12, "flat faces: the normal of the shell is the declared one");

    mh::MeshReadingInput twice = squareTube();
    twice.declaredNormals[FACE_GRID].push_back({0, z});
    twice.declaredNormals[FACE_GRID].push_back({1, mh::unit3(Vector3{0.0, 0.1, 1.0})});
    runner.expect(problemKinds(twice) == std::vector{DeclaredNormalProblem::Kind::TwoNormals},
                  "two normals for one side are refused");

    mh::MeshReadingInput same = squareTube();
    same.declaredNormals[FACE_GRID].push_back({0, z});
    same.declaredNormals[FACE_GRID].push_back({1, mh::scl3(z, -1.0)});
    runner.expect(problemKinds(same).empty(), "the same normal given twice, in either sense, is one normal");

    // a normal 60 degrees from the face it is declared for (another grid, another coordinate system)
    mh::MeshReadingInput against = squareTube();
    against.declaredNormals[FACE_GRID].push_back(
        {WHOLE_GRID, Vector3{0.0, std::sin(60.0 * DEGREE), std::cos(60.0 * DEGREE)}});
    const mh::Topology refused = mh::Topology::fromMesh(against);
    runner.expect(refused.declaredNormalProblems.size() == 4 && refused.declaredNormals.empty(),
                  "a normal far from the shells of its side is refused for each of them");
    for (const DeclaredNormalProblem& problem : refused.declaredNormalProblems)
    {
        runner.expect(problem.kind == DeclaredNormalProblem::Kind::AgainstShell, "against the shell");
        runner.expectNear(problem.angle, 60.0 * DEGREE, 1e-12, "the angle to the normal of the shell");
    }
}

// A declared normal that is not the one of the shells at its grid is used, and the difference is measured: a normal
// tilted by two degrees at one grid of a flat mesh, which the edges of that grid then leave by a slope.
CHECK_CASE("declared normals: the angle to the normal of the shell is measured")
{
    constexpr std::size_t N = 4;
    constexpr std::size_t MIDDLE = 2 * (N + 1) + 2;
    const double tilt = 2.0 * DEGREE;
    mh::MeshReadingInput input = geo::cellMesh(
        N, N, [](double s, double t) { return Vector3{s, t, 0.0}; }, CellPattern::Quadrilaterals);
    input.declaredNormals[MIDDLE].push_back({WHOLE_GRID, Vector3{std::sin(tilt), 0.0, std::cos(tilt)}});
    const ReadMesh mesh = read(input);
    runner.expect(mesh.topology.declaredNormals.size() == 4, "the four elements of the grid take the normal");
    for (const auto& [corner, reading] : mesh.topology.declaredNormals)
        runner.expectNear(reading.angleFromShell, tilt, 1e-12, "two degrees from the normal of the plane");
    // The edges along x at that grid leave it in the declared plane; those along y are in it already. The curve of
    // an edge whose other end is flat keeps three quarters of the slope (endSlopeBulge holds its control point within
    // the middle half of the chord).
    const double bulgeAlongX = mh::norm3(mesh.topology.bulges[mesh.topology.indexOf(MIDDLE, MIDDLE + N + 1)]);
    const double bulgeAlongY = mh::norm3(mesh.topology.bulges[mesh.topology.indexOf(MIDDLE, MIDDLE + 1)]);
    runner.expect(bulgeAlongX > 1e-4, "the edge across the tilt is curved: " + std::to_string(bulgeAlongX));
    runner.expect(bulgeAlongY < 1e-15, "the edge along the axis of the tilt is straight");
    for (std::size_t ie = 0; ie < mesh.surfaces.size(); ++ie)
        for (std::size_t k = 0; k < 4; ++k)
        {
            if (mesh.input.shells[ie].grids[k] != MIDDLE)
                continue;
            const mh::ReferencePoint c = mh::referenceCorner(4, k);
            const mh::SurfacePointFrame<double> f = mh::frame(mesh.surfaces[ie].patch, c[0], c[1]);
            runner.expectNear(std::abs(f.normal[0]), 0.75 * std::tan(tilt), 1e-4, "the normal of the patch there");
        }
}

// The declarations of the program: a normal is scaled to unit length, given twice it is kept once, and a zero vector
// is refused.
CHECK_CASE("declared normals: the declarations are scaled, sorted and checked")
{
    oos::input::FormulationGeometry geometry;
    geometry.normals = {{12, 0, {0.0, 0.0, 2.0}}, {7, 31, {3.0, 0.0, 4.0}}, {12, 0, {0.0, 0.0, 2.0}}};
    geometry.normalise();
    runner.expect(geometry.normals.size() == 2, "a normal given twice is kept once");
    runner.expect(geometry.normals[0].gridId == 7 && geometry.normals[0].elementId == 31, "sorted by grid point");
    runner.expectNear(geometry.normals[0].direction[0], 0.6, 1e-15, "scaled to unit length");
    runner.expectNear(geometry.normals[1].direction[2], 1.0, 1e-15, "scaled to unit length");

    oos::input::FormulationGeometry zero;
    zero.normals = {{12, 0, {0.0, 0.0, 0.0}}};
    bool isRefused = false;
    try
    {
        zero.normalise();
    }
    catch (const std::invalid_argument&)
    {
        isRefused = true;
    }
    runner.expect(isRefused, "a zero normal is refused");
}

// One normal declared for a whole grid says that the surface does not fold there. On a mesh coarse for its curvature
// (four elements over a quarter of a circle turn by 22.5 degrees each, more than the fold angle) the angle alone
// makes every edge along the axis sharp, and a normal for the whole grid was then refused for a grid of several
// sides: the normals of the surface could not be given to the very meshes that need them most.
CHECK_CASE("declared normals: a normal for a whole grid makes smooth the edges the angle alone would fold")
{
    constexpr std::size_t N = 4;
    const auto cylinder = [](double s, double t)
    { return Vector3{s, std::sin(0.5 * PI * t), std::cos(0.5 * PI * t)}; };
    const auto cylinderNormal = [](const Vector3& x) { return mh::unit3(Vector3{0.0, x[1], x[2]}); };
    mh::MeshReadingInput mesh = geo::cellMesh(N, N, cylinder, CellPattern::Quadrilaterals);
    mesh.foldAngle = FOLD_ANGLE;
    const auto sharpCount = [](const mh::Topology& topology)
    {
        return std::count_if(topology.states.begin(), topology.states.end(),
                             [](const mh::EdgeReading& e) { return e.state == mh::EdgeState::Sharp; });
    };
    // without normals: the N - 1 lines of edges along the axis between two rows of elements are sharp by the angle
    const mh::Topology byAngle = mh::Topology::fromMesh(mesh);
    runner.expect(sharpCount(byAngle) == static_cast<std::ptrdiff_t>(N * (N - 1)), "the angle folds the coarse mesh");
    // with the normal of the cylinder at every grid: no fold, no refusal, every corner takes its normal
    const ReadMesh declared = read(withNormals(mesh, cylinderNormal));
    runner.expect(sharpCount(declared.topology) == 0, "no edge is sharp");
    runner.expect(declared.topology.declaredNormalProblems.empty(), "no normal is refused");
    runner.expect(declared.topology.declaredNormals.size() == 4 * N * N, "every corner takes its normal");
    for (std::size_t e = 0; e < declared.topology.edges.size(); ++e)
        if (declared.topology.edgeElements[e].size() == 2)
            runner.expect(declared.topology.states[e].origin == mh::EdgeStateOrigin::Declared,
                          "the edges between two elements are smooth by declaration");
    runner.expectNear(normalError(declared, cylinderNormal).atGrids, 0.0, 1e-12, "the normals of the cylinder");
    // a normal at one grid only: the edges at that grid are smooth, the others stay with the angle
    mh::MeshReadingInput one = mesh;
    one.declaredNormals[2 * (N + 1) + 2].push_back({WHOLE_GRID, cylinderNormal(mesh.grids[2 * (N + 1) + 2])});
    const mh::Topology partly = mh::Topology::fromMesh(one);
    runner.expect(partly.declaredNormalProblems.empty(), "the normal of one grid is taken");
    runner.expect(sharpCount(partly) == static_cast<std::ptrdiff_t>(N * (N - 1) - 2), "two edges less are sharp");
}
