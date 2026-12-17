// Checks of the forces at the grids of the solids read as tractions over the faces of their skin
// (SolidPart::forcesOverFaces), and of the skin of a faceted tube.

#include "CheckRunner.hpp"
#include "mixedHybrid/SolidPartCheckSupport.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <numeric>
#include <string>
#include <vector>

namespace
{

using namespace oos::checks::solidpart;

using Gradient = std::array<std::array<double, 3>, 3>;

// The loads of one case on the global vector of the checks (three translations per grid, then the entity DOFs).
mh::Vector globalLoads(const mh::SolidPart& part, const std::vector<mh::SolidTerm>& terms, std::size_t size)
{
    mh::Vector out(size, 0.0);
    for (const mh::SolidTerm& term : terms)
        out[term.unknown.onGrid ? 3 * term.unknown.index + term.unknown.component
                                : 3 * part.gridPositions().size() + part.dofOffset(term.unknown.index) +
                                      term.unknown.component] += term.coefficient;
    return out;
}

double workOf(const mh::Vector& loads, const mh::Vector& motion)
{
    return std::inner_product(loads.begin(), loads.end(), motion.begin(), 0.0);
}

// The rotation ω × x as a gradient.
Gradient rotationOf(std::size_t axis)
{
    Gradient a{};
    const std::size_t i = (axis + 1) % 3;
    const std::size_t j = (axis + 2) % 3;
    a[j][i] = 1.0;
    a[i][j] = -1.0;
    return a;
}

// The skin of `input`: every face that one solid only has, with its area vector (outward, on its corners).
struct SkinArea
{
    std::vector<std::size_t> grids;
    mh::SolidPoint area{};
};
std::vector<SkinArea> skinAreas(const mh::SolidPart& part)
{
    const std::span<const mh::SolidPoint> x = part.gridPositions();
    std::vector<SkinArea> out;
    for (const mh::SolidPartFace& face : part.faces())
    {
        if (!face.onSkin())
            continue;
        SkinArea skin;
        skin.grids.assign(face.view().begin(), face.view().end());
        const mh::SolidPoint& x0 = x[skin.grids[0]];
        skin.area = face.count == 3
                        ? mh::cross3(mh::sub3(x[skin.grids[1]], x0), mh::sub3(x[skin.grids[2]], x0))
                        : mh::cross3(mh::sub3(x[skin.grids[2]], x0), mh::sub3(x[skin.grids[3]], x[skin.grids[1]]));
        mh::SolidPoint centre{};
        const std::vector<std::size_t>& corners = part.solid(face.solids.front()).corners;
        for (const std::size_t g : corners)
            centre = mh::add3(centre, mh::scl3(x[g], 1.0 / static_cast<double>(corners.size())));
        skin.area = mh::scl3(skin.area, mh::dot3(skin.area, mh::sub3(x0, centre)) < 0.0 ? -0.5 : 0.5);
        out.push_back(std::move(skin));
    }
    return out;
}

} // namespace

CHECK_CASE("solidpart: forces read over the faces keep their resultant force and moment")
{
    // Forces of no pattern at every grid, on flat and on curved skins, with and without mid-side grids: the work of
    // the loads in each rigid motion is that of the forces.
    struct Case
    {
        std::string name;
        Mesh mesh;
    };
    const std::vector<Case> cases{{"hexahedra", hexaBlock(2, 4)},       {"tetrahedra", tetraBlock(2, 4)},
                                  {"hexahedra, degree 2", hexaBlock(2, 2)}, {"sector", sectorMesh(4)},
                                  {"dome", domeMesh(4)},                {"curved mid-side block", curvedMidSideBlock(4)}};
    for (const Case& c : cases)
    {
        const mh::SolidPart part(c.mesh.input);
        const std::span<const mh::SolidPoint> x = part.gridPositions();
        std::vector<std::size_t> grids(x.size());
        std::iota(grids.begin(), grids.end(), std::size_t{0});
        std::vector<std::vector<mh::SolidPoint>> forces(2);
        for (std::size_t i = 0; i < grids.size(); ++i)
        {
            const double k = static_cast<double>(i);
            forces[0].push_back({std::sin(1.0 + 3.0 * k), std::cos(5.0 * k), std::sin(2.0 + 7.0 * k)});
            forces[1].push_back(mh::scl3(forces[0].back(), -2.0));
        }
        const mh::SolidFaceForces read = part.forcesOverFaces(grids, forces);
        runner.expect(read.faceCount == skinAreas(part).size(), c.name + ": every face of the skin is read");
        double largest = 0.0;
        double error = 0.0;
        for (std::size_t motion = 0; motion < 6; ++motion)
        {
            mh::SolidPoint b{};
            Gradient a{};
            if (motion < 3)
                b[motion] = 1.0;
            else
                a = rotationOf(motion - 3);
            const mh::Vector rigid = affineVector(part, Kind::Static, a, b);
            const mh::Vector loads = globalLoads(part, read.loads[0], rigid.size());
            double expected = 0.0;
            double size = 0.0;
            for (std::size_t i = 0; i < grids.size(); ++i)
            {
                if (!read.isTaken[i])
                    continue;
                for (std::size_t r = 0; r < 3; ++r)
                {
                    double u = b[r];
                    for (std::size_t s = 0; s < 3; ++s)
                        u += a[r][s] * x[grids[i]][s];
                    expected += forces[0][i][r] * u;
                    size += std::fabs(forces[0][i][r] * u);
                }
            }
            largest = std::max(largest, size);
            error = std::max(error, std::fabs(workOf(loads, rigid) - expected));
        }
        runner.expect(error <= 1e-12 * largest, c.name + ": resultants off by " + std::to_string(error));
        // linear in the forces
        double difference = 0.0;
        double scale = 0.0;
        runner.expect(read.loads[0].size() == read.loads[1].size(), c.name + ": the loads of two cases");
        for (std::size_t t = 0; t < std::min(read.loads[0].size(), read.loads[1].size()); ++t)
        {
            difference = std::max(difference,
                                  std::fabs(read.loads[1][t].coefficient + 2.0 * read.loads[0][t].coefficient));
            scale = std::max(scale, std::fabs(read.loads[0][t].coefficient));
        }
        runner.expect(difference <= 1e-12 * scale, c.name + ": linear in the forces");
    }
}

CHECK_CASE("solidpart: the consistent forces of a uniform stress are read back as its tractions")
{
    // The tractions σ n on the whole skin of a block: their work in u = A x is V σ : A, and in no field of the skin
    // else than theirs: the loads are those of the faces themselves (faceTractionLoad).
    const std::array<mh::SolidPoint, 3> sigma{{{100.0, 30.0, -20.0}, {30.0, -40.0, 10.0}, {-20.0, 10.0, 60.0}}};
    for (const auto& [name, mesh] :
         {std::pair<std::string, Mesh>{"hexahedra", hexaBlock(2, 4)}, {"tetrahedra", tetraBlock(2, 4)}})
    {
        const mh::SolidPart part(mesh.input);
        std::vector<std::size_t> grids(part.gridPositions().size());
        std::iota(grids.begin(), grids.end(), std::size_t{0});
        std::vector<std::vector<mh::SolidPoint>> forces(1, std::vector<mh::SolidPoint>(grids.size()));
        const mh::Vector zero = affineVector(part, Kind::Static, Gradient{}, mh::SolidPoint{});
        mh::Vector expected(zero.size(), 0.0);
        for (const SkinArea& face : skinAreas(part))
        {
            mh::SolidPoint force{};
            for (std::size_t r = 0; r < 3; ++r)
                force[r] = mh::dot3(sigma[r], face.area);
            // (the faces of these blocks are parallelograms and triangles: equal shares at their corners)
            for (const std::size_t g : face.grids)
                forces[0][g] =
                    mh::add3(forces[0][g], mh::scl3(force, 1.0 / static_cast<double>(face.grids.size())));
            const auto [solid, localFace] = *part.solidFaceOf(face.grids);
            const auto kernel = part.kernelOf(solid, Kind::Static, mh::SolidPart::SolidKernelRequest{});
            const double area = mh::norm3(face.area);
            const mh::Vector load =
                part.faceTractionLoad(*std::get<mh::SolidPart::SharedKernel>(kernel), localFace,
                                      [&](const mh::SolidPoint&) { return mh::scl3(force, 1.0 / area); });
            const std::vector<mh::SolidLocalUnknown> unknowns = part.localUnknowns(solid, Kind::Static);
            std::vector<mh::SolidTerm> terms;
            for (std::size_t u = 0; u < load.size(); ++u)
                terms.push_back({unknowns[u], load[u]});
            const mh::Vector global = globalLoads(part, terms, expected.size());
            for (std::size_t i = 0; i < expected.size(); ++i)
                expected[i] += global[i];
        }
        const mh::SolidFaceForces read = part.forcesOverFaces(grids, forces);
        const mh::Vector loads = globalLoads(part, read.loads[0], expected.size());
        double error = 0.0;
        for (std::size_t i = 0; i < expected.size(); ++i)
            error = std::max(error, std::fabs(loads[i] - expected[i]));
        runner.expect(error <= 1e-11 * maxAbsOf(expected), name + ": tractions off by " + std::to_string(error));
    }
}

CHECK_CASE("solidpart: the skin of a faceted tube is the polyhedron of its grids")
{
    // A quarter of a thick tube in hexahedra, its facets 30 degrees apart (sharp by a fold angle of 20 degrees), in
    // three layers: every edge of the skin is straight, on the flat ends as on the facets.
    const std::size_t layers = 3;
    const std::size_t around = 3;
    Mesh tube = hexaBlock(1, 4);
    tube.input.gridPositions.clear();
    tube.input.gridIds.clear();
    const mh::SolidPartElement sample = tube.input.solids.front();
    tube.input.solids.clear();
    const auto idOf = [&](std::size_t i, std::size_t j, std::size_t k) { return (i * (around + 1) + j) * 3 + k; };
    for (std::size_t i = 0; i <= layers; ++i)
        for (std::size_t j = 0; j <= around; ++j)
            for (std::size_t k = 0; k <= 2; ++k)
            {
                const double r = 1.0 + 0.1 * static_cast<double>(i);
                const double angle = 0.5 * std::numbers::pi * static_cast<double>(j) / static_cast<double>(around);
                tube.input.gridPositions.push_back(
                    {r * std::cos(angle), r * std::sin(angle), 0.4 * static_cast<double>(k)});
                tube.input.gridIds.push_back(static_cast<std::int32_t>(tube.input.gridIds.size() + 1));
            }
    for (std::size_t i = 0; i < layers; ++i)
        for (std::size_t j = 0; j < around; ++j)
            for (std::size_t k = 0; k < 2; ++k)
            {
                mh::SolidPartElement solid = sample;
                solid.elementId = static_cast<std::int32_t>(tube.input.solids.size() + 1);
                solid.corners = {idOf(i, j, k),         idOf(i + 1, j, k),         idOf(i + 1, j + 1, k),
                                 idOf(i, j + 1, k),     idOf(i, j, k + 1),         idOf(i + 1, j, k + 1),
                                 idOf(i + 1, j + 1, k + 1), idOf(i, j + 1, k + 1)};
                tube.input.solids.push_back(solid);
            }
    tube.input.sharpEdges.clear();
    tube.input.smoothEdges.clear();
    tube.input.foldAngle = std::numbers::pi / 9.0;
    const mh::SolidPart part(tube.input);
    double largest = 0.0;
    for (const mh::SolidPartEdge& edge : part.edges())
        for (const mh::SolidPoint& g : edge.geometry)
            largest = std::max(largest, mh::norm3(g));
    for (const mh::SolidPartFace& face : part.faces())
        for (const mh::SolidPoint& g : face.geometry)
            largest = std::max(largest, mh::norm3(g));
    runner.expect(largest <= 1e-13, "curves of " + std::to_string(largest) + " on a polyhedron");
    // Read smooth between the facets, the ends follow the circle: the rule holds back no curve that is meant.
    tube.input.foldAngle = std::numbers::pi / 4.0;
    const mh::SolidPart smooth(tube.input);
    double bulge = 0.0;
    for (const mh::SolidPartEdge& edge : smooth.edges())
        for (const mh::SolidPoint& g : edge.geometry)
            bulge = std::max(bulge, mh::norm3(g));
    runner.expect(bulge > 0.1, "the circles of a smooth tube");
}
