// The checks of the points of the interface layer of a glued contact (input::GlueLayerGeometry): the area of the part
// two faces have in common, the section of an edge that stands on a face or meets another edge, and the faces that do
// not meet.

#include "CheckRunner.hpp"
#include "oos/input/tables/GlueLayerGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace
{

using oos::base::Vec3;
using oos::input::GlueLayerFace;
using oos::input::GlueLayerPoint;
using oos::input::GlueLayerTolerances;

constexpr double HALF_THICKNESS = 0.05;
constexpr double ROUND_OFF = 1.0e-12;
constexpr GlueLayerTolerances TOLERANCES{0.01, 0.01};

// A face of the corners given, a shell of thickness 0.1 with all its edges free, or the face of a solid.
GlueLayerFace faceOf(const std::vector<Vec3>& corners, bool isShell = true)
{
    GlueLayerFace face;
    face.pointCount = static_cast<std::int32_t>(corners.size());
    for (std::size_t k = 0; k < corners.size(); ++k)
    {
        face.gridIds[k] = static_cast<std::int32_t>(k + 1);
        face.positions[k] = corners[k];
    }
    face.isShell = isShell;
    face.halfThickness = isShell ? HALF_THICKNESS : 0.0;
    face.halfThicknessFound = face.halfThickness;
    face.freeEdges = isShell ? 0xF : 0;
    return face;
}

// The rectangle [x0, x1] × [y0, y1] at the height z.
GlueLayerFace rectangle(double x0, double x1, double y0, double y1, double z, bool isShell = true)
{
    return faceOf({{x0, y0, z}, {x1, y0, z}, {x1, y1, z}, {x0, y1, z}}, isShell);
}

double areaOf(const std::vector<GlueLayerPoint>& points)
{
    double area = 0.0;
    for (const GlueLayerPoint& point : points)
        area += point.weight;
    return area;
}

std::vector<GlueLayerPoint> facePoints(const GlueLayerFace& first, const GlueLayerFace& second)
{
    std::vector<GlueLayerPoint> points;
    appendFacePoints(first, second, TOLERANCES, points);
    return points;
}

} // namespace

CHECK_CASE("input: the layer between two faces covers their common part")
{
    const GlueLayerFace lower = rectangle(0.0, 2.0, 0.0, 1.0, 0.0);
    // A rectangle over a corner of the first, a triangle inside it, and a square turned by 45° around its middle that
    // stands past its two long sides: 1 less the two corners cut, of height √½ − ½ each.
    const std::array<GlueLayerFace, 3> uppers{rectangle(1.5, 3.0, 0.25, 2.0, 0.1),
                                              faceOf({{0.5, 0.2, 0.1}, {1.5, 0.2, 0.1}, {0.5, 0.8, 0.1}}),
                                              faceOf({{1.0 - std::sqrt(0.5), 0.5, 0.1},
                                                      {1.0, 0.5 - std::sqrt(0.5), 0.1},
                                                      {1.0 + std::sqrt(0.5), 0.5, 0.1},
                                                      {1.0, 0.5 + std::sqrt(0.5), 0.1}})};
    const double cut = std::sqrt(0.5) - 0.5;
    const std::array<double, 3> areas{0.5 * 0.75, 0.3, 1.0 - 2.0 * cut * cut};
    for (std::size_t k = 0; k < uppers.size(); ++k)
        for (const bool isSwapped : {false, true})
        {
            const std::vector<GlueLayerPoint> points =
                isSwapped ? facePoints(uppers[k], lower) : facePoints(lower, uppers[k]);
            const std::string what = "upper face " + std::to_string(k) + (isSwapped ? " first" : " second");
            runner.expectNear(areaOf(points), areas[k], ROUND_OFF, what + ": the area");
            for (const GlueLayerPoint& point : points)
            {
                runner.expectNear(point.position[2], 0.05, ROUND_OFF, what + ": the points where the skins meet");
                runner.expectNear(std::fabs(point.normal[2]), 1.0, ROUND_OFF, what + ": the normal");
            }
        }
}

// The corner of a shell past the last point of the layer would bend as a small cantilever under a force there.
CHECK_CASE("input: the layer holds a shell at its very corners, on a shell as on a solid")
{
    const GlueLayerFace sheet = rectangle(0.0, 1.0, 0.0, 1.0, 0.0);
    for (const bool isShell : {false, true})
    {
        const GlueLayerFace base = rectangle(-1.0, 2.0, -1.0, 2.0, isShell ? -0.1 : -0.05, isShell);
        double nearest = 1.0;
        for (const GlueLayerPoint& point : facePoints(sheet, base))
            nearest = std::min(nearest, std::hypot(point.position[0], point.position[1]));
        runner.expectNear(nearest, 0.0, ROUND_OFF, isShell ? "on a shell" : "on a solid");
    }
}

CHECK_CASE("input: the layer leaves the faces that do not meet")
{
    const GlueLayerFace lower = rectangle(0.0, 1.0, 0.0, 1.0, 0.0);
    runner.expect(facePoints(lower, rectangle(1.0, 2.0, 0.0, 1.0, 0.1)).empty(), "two faces side by side");
    runner.expect(facePoints(lower, rectangle(0.0, 1.0, 0.0, 1.0, 0.12)).empty(), "skins 0.02 apart, tolerance 0.01");
    runner.expect(!facePoints(lower, rectangle(0.0, 1.0, 0.0, 1.0, 0.105)).empty(), "skins 0.005 apart");
    const GlueLayerFace upright = faceOf({{0.0, 0.5, 0.0}, {1.0, 0.5, 0.0}, {1.0, 0.5, 1.0}, {0.0, 0.5, 1.0}});
    runner.expect(facePoints(lower, upright).empty(), "a face across the other");
    // Two solids touch by faces whose outward normals are opposed: two that look the same way lie one in the other.
    const GlueLayerFace top = rectangle(0.0, 1.0, 0.0, 1.0, 0.0, false);
    const GlueLayerFace bottom = faceOf({{0.0, 1.0, 0.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}, false);
    runner.expectNear(areaOf(facePoints(top, bottom)), 1.0, ROUND_OFF, "the faces of two solids that touch");
    runner.expect(facePoints(top, top).empty(), "two faces of solids that look the same way");
}

// A design that makes a shell thinner leaves it glued: the points stay, between the shells as they are now.
// The gap this leaves between the skins is shared as the thicknesses are.
CHECK_CASE("input: the layer keeps its points when a design changes the thickness of a shell")
{
    const GlueLayerFace lower = rectangle(0.0, 1.0, 0.0, 1.0, 0.0);
    GlueLayerFace upper = rectangle(0.0, 1.0, 0.0, 1.0, 0.1);
    upper.halfThickness = 0.5 * HALF_THICKNESS;
    const std::vector<GlueLayerPoint> points = facePoints(lower, upper);
    runner.expectNear(areaOf(points), 1.0, ROUND_OFF, "the area");
    const double height = 0.1 * HALF_THICKNESS / (HALF_THICKNESS + upper.halfThickness);
    for (const GlueLayerPoint& point : points)
        runner.expectNear(point.position[2], height, ROUND_OFF, "the points between the skins");
    upper.halfThicknessFound = upper.halfThickness;
    runner.expect(facePoints(lower, upper).empty(), "the same shells in a model are apart by more than the tolerance");
}

CHECK_CASE("input: the layer under the edge of a shell is the section of the edge")
{
    const GlueLayerFace skin = rectangle(0.0, 1.0, 0.0, 1.0, 0.0);
    // A web of 1.5 along x that stands on the skin at y = 0.4, two thirds of it over the skin.
    const auto web = [](double y, double bottom)
    { return faceOf({{0.0, y, bottom}, {1.5, y, bottom}, {1.5, y, bottom + 1.0}, {0.0, y, bottom + 1.0}}); };
    const auto edgePoints = [&](const GlueLayerFace& first, std::size_t edge)
    {
        std::vector<GlueLayerPoint> points;
        if (edgeStandsOn(first, edge, skin, TOLERANCES))
            appendEdgePoints(first, edge, skin, TOLERANCES, false, points);
        return points;
    };
    // The bottom of the web on the skin, or on its middle surface: a free edge of the skin holds what stands past it
    // by half the thickness of the web and the tolerance.
    const double length = 1.0 + HALF_THICKNESS + TOLERANCES.inPlane;
    for (const double bottom : {0.05, 0.0})
    {
        const std::vector<GlueLayerPoint> points = edgePoints(web(0.4, bottom), 0);
        runner.expectNear(areaOf(points), length * 0.1, ROUND_OFF, "the section of the web over the skin");
        double moment = 0.0;
        for (const GlueLayerPoint& point : points)
            moment += point.weight * std::pow(point.position[1] - 0.4, 2);
        runner.expectNear(moment, length * std::pow(0.1, 3) / 12.0, ROUND_OFF, "the second moment of its thickness");
    }
    runner.expectNear(areaOf(edgePoints(web(0.0, 0.05), 0)), length * 0.1, ROUND_OFF, "a web on the edge of the skin");
    runner.expect(edgePoints(web(0.4, 0.05), 2).empty(), "the top of the web");
    runner.expect(edgePoints(web(0.4, 0.08), 0).empty(), "a web 0.03 above the skin");
    runner.expect(edgePoints(web(1.2, 0.05), 0).empty(), "a web beside the skin");
}

CHECK_CASE("input: the layer between two shells end to end is the common part of their sections")
{
    const GlueLayerFace left = rectangle(0.0, 1.0, 0.0, 1.0, 0.0);
    const auto buttPoints = [&](const GlueLayerFace& right)
    {
        std::vector<GlueLayerPoint> points;
        for (std::size_t edge = 0; edge < 4; ++edge)
            for (std::size_t other = 0; other < 4; ++other)
                appendButtPoints(left, edge, right, other, TOLERANCES, points);
        return points;
    };
    const std::vector<GlueLayerPoint> points = buttPoints(rectangle(1.0, 2.0, 0.25, 1.5, 0.0));
    runner.expectNear(areaOf(points), 0.75 * 0.1, ROUND_OFF, "the common part of the edges by the thickness");
    for (const GlueLayerPoint& point : points)
        runner.expectNear(point.position[0], 1.0, ROUND_OFF, "the points on the edge");
    runner.expect(buttPoints(rectangle(1.1, 2.0, 0.0, 1.0, 0.0)).empty(), "two edges 0.1 apart");
    runner.expect(buttPoints(rectangle(0.0, 1.0, 0.0, 1.0, 0.1)).empty(), "a sheet over the other");
}
