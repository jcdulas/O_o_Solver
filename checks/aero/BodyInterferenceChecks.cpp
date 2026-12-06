// The checks of the interference of the lifting surfaces with the bodies (aero::BodyInterference): the image of a
// horseshoe vortex closes the tube of the body where the flow is plane, the mean crossflow of an interference element
// is that of a uniform crossflow whatever its angles, and the doublets that answer it close the tube.

#include "CheckRunner.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/DoubletLatticeSteady.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <cmath>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

using oos::aero::AeroBody;
using oos::aero::AeroBox;
using oos::aero::BodyInterference;
using oos::aero::DoubletLatticeSteady;
using oos::aero::InterferenceDof;
using oos::aero::SlenderBodyTheory;
using oos::aero::TubePoint;
using oos::aero::VortexImage;
using oos::base::Vec3;

namespace
{

constexpr double RADIUS = 0.8;
constexpr double DEGREE = std::numbers::pi / 180.0;
constexpr int GROUP = 3;

// A body along x through (y, z) = (0.3, −0.2), with a tube of radius 0.8 of one long interference element read at
// seven angles that are not evenly spaced.
AeroBody bodyOf()
{
    AeroBody body;
    body.id = 500;
    body.groupId = GROUP;
    body.nose = {-1000.0, 0.3, -0.2};
    body.stations = {-1000.0, 0.0, 1000.0};
    body.halfWidths = {RADIUS, RADIUS, RADIUS};
    body.tubeStations = {-1000.0, 1000.0};
    body.tubeRadii = {RADIUS};
    body.tubeAngles = {{10.0 * DEGREE, 45.0 * DEGREE, 90.0 * DEGREE, 135.0 * DEGREE, 200.0 * DEGREE, 260.0 * DEGREE,
                        330.0 * DEGREE}};
    body.isTubeComputed = true;
    return body;
}

// A box of the group of the body whose quarter-chord line runs from `start` to `end`.
AeroBox boxOf(Vec3 start, Vec3 end)
{
    AeroBox box;
    box.id = 100;
    box.boundStart = start;
    box.boundEnd = end;
    box.forcePoint = 0.5 * (start + end);
    box.groupId = GROUP;
    return box;
}

} // namespace

CHECK_CASE("body interference: a horseshoe and its image leave no flow through the tube far behind them")
{
    const AeroBody body = bodyOf();
    // A swept, tilted bound vortex beside the body and above its axis.
    const AeroBox box = boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    const std::optional<VortexImage> image = BodyInterference::imageOf(box, body);
    runner.expect(image.has_value(), "a box of the group of the body has an image");
    if (!image)
        return;
    // Each end of the image is on the radius of the end of the box, at the radius squared over its distance.
    const double distance = std::hypot(box.boundStart.y() - body.nose.y(), box.boundStart.z() - body.nose.z());
    const double imageDistance = std::hypot(image->start.y() - body.nose.y(), image->start.z() - body.nose.z());
    runner.expectNear(imageDistance * distance, RADIUS * RADIUS, 1.0e-14, "the image of an end is at a^2 / rho");
    runner.expectNear(image->start.x(), box.boundStart.x(), 0.0, "at the station of the end");

    // The flow along the outward normal, around the tube far behind the bound vortices: that of the box alone, and
    // that of the box with its image, whose circulation is the opposite.
    constexpr double FAR_BEHIND = 500.0;
    constexpr double NO_CORE = 0.0;
    double alone = 0.0;
    double closed = 0.0;
    for (int k = 0; k < 12; ++k)
    {
        const double angle = (15.0 + 30.0 * k) * DEGREE;
        const Vec3 normal{0.0, std::cos(angle), std::sin(angle)};
        const Vec3 point = Vec3{FAR_BEHIND, body.nose.y(), body.nose.z()} + RADIUS * normal;
        const Vec3 ofBox = DoubletLatticeSteady::horseshoeVelocity(point, box.boundStart, box.boundEnd, NO_CORE);
        const Vec3 ofImage = DoubletLatticeSteady::horseshoeVelocity(point, image->start, image->end, NO_CORE);
        alone = std::max(alone, std::abs(oos::base::dot(normal, ofBox)));
        closed = std::max(closed, std::abs(oos::base::dot(normal, ofBox - ofImage)));
    }
    runner.expect(alone > 1.0e-2, "the box alone sends a flow through the tube: " + std::to_string(alone));
    runner.expect(closed < 1.0e-5 * alone, "its image closes the tube: " + std::to_string(closed / alone));
}

CHECK_CASE("body interference: an end on the tube is its own image, an end inside is refused, another group is "
           "left alone")
{
    const AeroBody body = bodyOf();
    const Vec3 onTube{0.0, body.nose.y() + RADIUS, body.nose.z()};
    const std::optional<VortexImage> image = BodyInterference::imageOf(boxOf(onTube, {0.0, 2.0, -0.2}), body);
    runner.expect(image.has_value() && oos::base::norm(image->start - onTube) < 1.0e-15,
                  "the image of an end on the tube is the end itself");

    bool refused = false;
    try
    {
        (void)BodyInterference::imageOf(boxOf({0.0, 0.5, -0.2}, {0.0, 2.0, -0.2}), body);
    }
    catch (const oos::base::SolverError&)
    {
        refused = true;
    }
    runner.expect(refused, "a box that starts inside the tube is refused");

    AeroBox other = boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    other.groupId = GROUP + 1;
    runner.expect(!BodyInterference::imageOf(other, body).has_value(), "a box of another group has no image");
    // Ahead of the tube and behind it a box has no image either.
    runner.expect(!BodyInterference::imageOf(boxOf({2000.0, 1.4, 0.3}, {2000.0, 2.1, 0.6}), body).has_value(),
                  "a box behind the tube has no image");
}

CHECK_CASE("body interference: the doublets of an interference element close its tube to a uniform crossflow")
{
    const AeroBody body = bodyOf();
    constexpr double CROSSFLOW = 0.05;
    constexpr double BETA = 0.8;
    for (const bool isAlongY : {false, true})
    {
        const std::string along = isAlongY ? "along y" : "along z";
        const InterferenceDof dof{0, 0, isAlongY};
        const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, dof);
        const Vec3 uniform = isAlongY ? Vec3{0.0, CROSSFLOW, 0.0} : Vec3{0.0, 0.0, CROSSFLOW};
        // The mean crossflow of the element is the crossflow itself, for angles that are not evenly spaced.
        double mean = 0.0;
        for (const TubePoint& point : points)
            mean += point.weight * oos::base::dot(point.normal, uniform);
        runner.expectNear(mean, CROSSFLOW, 1.0e-15, "the mean of a uniform crossflow " + along);

        // The doublets that answer it, of strength crossflow / crossflowOfUnitStrength, leave no flow through the
        // tube at any of its points: the line is long, the flow at its middle is plane.
        const double strength = CROSSFLOW / BodyInterference::crossflowOfUnitStrength(body, dof);
        double through = 0.0;
        for (const TubePoint& point : points)
        {
            const Vec3 ofDoublets = SlenderBodyTheory::lineVelocity(body, body.tubeStations[0], body.tubeStations[1],
                                                                    isAlongY, point.point, BETA, 0);
            through = std::max(through, std::abs(oos::base::dot(point.normal, uniform + strength * ofDoublets)));
        }
        runner.expect(through < 1.0e-6 * CROSSFLOW,
                      "the doublets close the tube " + along + ": " + std::to_string(through / CROSSFLOW));
    }
}
