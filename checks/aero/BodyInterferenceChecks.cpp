// The checks of the interference of the lifting surfaces with the bodies (aero::BodyInterference): the image of a
// horseshoe vortex closes the tube of the body where the flow is plane, for a circular section and for an elliptic
// one, the mean crossflow of an interference element is that of a uniform crossflow whatever its angles, and the
// doublets that answer it close the tube.

#include "CheckRunner.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/DoubletLatticeSteady.hpp"
#include "oos/aero/dlm/EllipseImage.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <cmath>
#include <complex>
#include <numbers>
#include <optional>
#include <string>
#include <vector>

using oos::aero::AeroBody;
using oos::aero::AeroBox;
using oos::aero::BodyInterference;
using oos::aero::BoxImage;
using oos::aero::DoubletLatticeSteady;
using oos::aero::EllipseImage;
using oos::aero::ImageDoublets;
using oos::aero::ImageVortex;
using oos::aero::InterferenceDof;
using oos::aero::SlenderBodyTheory;
using oos::aero::TubePoint;
using oos::base::Vec3;

namespace
{

constexpr double RADIUS = 0.8;
constexpr double DEGREE = std::numbers::pi / 180.0;
constexpr int GROUP = 3;
constexpr double NO_CORE = 0.0;
constexpr double INCOMPRESSIBLE = 1.0;
// Far behind the bound vortices the flow is plane.
constexpr double FAR_BEHIND = 5000.0;

// A body along x through (y, z) = (0.3, −0.2), with a tube of half-width 0.8 and of the aspect ratio asked for, of
// one long interference element read at seven angles that are not evenly spaced.
AeroBody bodyOf(double aspectRatio = 1.0)
{
    AeroBody body;
    body.id = 500;
    body.groupId = GROUP;
    body.nose = {-1000.0, 0.3, -0.2};
    body.aspectRatio = aspectRatio;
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

// The velocity at `point` of the image of a box of unit circulation, at Mach 0: its horseshoes and its doublets.
Vec3 imageVelocity(const BoxImage& image, Vec3 point)
{
    Vec3 velocity;
    for (const ImageVortex& vortex : image.vortices)
        velocity = velocity + vortex.circulation *
                                  DoubletLatticeSteady::horseshoeVelocity(point, vortex.start, vortex.end, NO_CORE);
    for (const ImageDoublets& line : image.doublets)
        velocity = velocity +
                   SlenderBodyTheory::trailingLineVelocity(line.start, line.alongY, line.alongZ, point, INCOMPRESSIBLE);
    return velocity;
}

// The largest flow along the outward normal around the tube of the body far behind a box of unit circulation: that
// of the box alone, and that of the box with its image.
struct FlowThroughTube
{
    double alone = 0.0;
    double closed = 0.0;
};

FlowThroughTube flowThroughTube(const AeroBody& body, const AeroBox& box, const BoxImage& image)
{
    const double halfHeight = body.aspectRatio * RADIUS;
    FlowThroughTube flow;
    for (int k = 0; k < 36; ++k)
    {
        const double angle = (5.0 + 10.0 * k) * DEGREE;
        const double arc = std::hypot(RADIUS * std::sin(angle), halfHeight * std::cos(angle));
        const Vec3 normal{0.0, halfHeight * std::cos(angle) / arc, RADIUS * std::sin(angle) / arc};
        const Vec3 point{FAR_BEHIND, body.nose.y() + RADIUS * std::cos(angle),
                         body.nose.z() + halfHeight * std::sin(angle)};
        const Vec3 ofBox = DoubletLatticeSteady::horseshoeVelocity(point, box.boundStart, box.boundEnd, NO_CORE);
        flow.alone = std::max(flow.alone, std::abs(oos::base::dot(normal, ofBox)));
        flow.closed = std::max(flow.closed, std::abs(oos::base::dot(normal, ofBox + imageVelocity(image, point))));
    }
    return flow;
}

} // namespace

CHECK_CASE("body interference: a horseshoe and its image leave no flow through the tube far behind them")
{
    const AeroBody body = bodyOf();
    // A swept, tilted bound vortex beside the body and above its axis.
    const AeroBox box = boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    const std::optional<BoxImage> image = BodyInterference::imageOf(box, body);
    runner.expect(image.has_value(), "a box of the group of the body has an image");
    if (!image)
        return;
    // In a circle the image is one horseshoe, of the opposite circulation, and no doublets. Each of its ends is on
    // the radius of the end of the box, at the radius squared over its distance.
    runner.expect(image->vortices.size() == 1 && image->doublets.empty(), "the image in a circle is one horseshoe");
    if (image->vortices.size() != 1)
        return;
    const ImageVortex& vortex = image->vortices.front();
    runner.expectNear(vortex.circulation, -1.0, 0.0, "of the opposite circulation");
    const double distance = std::hypot(box.boundStart.y() - body.nose.y(), box.boundStart.z() - body.nose.z());
    const double imageDistance = std::hypot(vortex.start.y() - body.nose.y(), vortex.start.z() - body.nose.z());
    runner.expectNear(imageDistance * distance, RADIUS * RADIUS, 1.0e-14, "the image of an end is at a^2 / rho");
    runner.expectNear(vortex.start.x(), box.boundStart.x(), 0.0, "at the station of the end");
    runner.expect(oos::base::norm(image->forceStart - vortex.start) < 1.0e-15 &&
                      oos::base::norm(image->forceEnd - vortex.end) < 1.0e-15,
                  "the force of the image is that on its bound vortex");

    const FlowThroughTube flow = flowThroughTube(body, box, *image);
    runner.expect(flow.alone > 1.0e-2, "the box alone sends a flow through the tube: " + std::to_string(flow.alone));
    runner.expect(flow.closed < 1.0e-6 * flow.alone,
                  "its image closes the tube: " + std::to_string(flow.closed / flow.alone));
}

CHECK_CASE("body interference: the image of a horseshoe closes an elliptic tube far behind it")
{
    // Boxes near the tube and far from it, beside the body and above it, across the flow and swept: their images
    // are a horseshoe between two points, horseshoes to the nodes of the doublets, or doublets alone.
    const std::vector<AeroBox> boxes{
        boxOf({0.0, 1.15, -0.2}, {0.0, 1.35, -0.2}), boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6}),
        boxOf({0.0, 3.5, -0.2}, {0.0, 4.5, -0.1}),   boxOf({0.1, 0.4, 1.6}, {0.3, 0.5, 2.6}),
        boxOf({0.0, 1.3, -0.2}, {0.1, 1.9, -0.2}),   boxOf({0.0, 0.3, 1.5}, {0.0, 0.3, 5.0}),
    };
    for (const double aspectRatio : {0.5, 0.8, 2.0})
    {
        const AeroBody body = bodyOf(aspectRatio);
        const std::string section = "aspect ratio " + std::to_string(aspectRatio);
        double worst = 0.0; // for a unit circulation, in units of the circulation over the half-width
        double worstForce = 0.0;
        bool hasPoints = false;
        bool hasNodes = false;
        bool hasDoubletsAlone = false;
        for (const AeroBox& box : boxes)
        {
            const std::optional<BoxImage> image = BodyInterference::imageOf(box, body);
            runner.expect(image.has_value(), "a box of the group of the body has an image");
            if (!image)
                continue;
            runner.expect(!image->doublets.empty(), "the image in an ellipse has doublets");
            hasPoints = hasPoints || image->vortices.size() == 1;
            hasNodes = hasNodes || image->vortices.size() > 1;
            hasDoubletsAlone = hasDoubletsAlone || image->vortices.empty();
            const FlowThroughTube flow = flowThroughTube(body, box, *image);
            runner.expect(flow.alone > 1.0e-3, "the box alone sends a flow through the tube");
            worst = std::max(worst, flow.closed * RADIUS);
            // The force of the image is that of its parts: far away a horseshoe of circulation c from Z1 to Z2 is the
            // doublet c·(Z2 − Z1), and the whole is the horseshoe of circulation −1 along the force line.
            std::complex<double> parts{};
            for (const ImageVortex& vortex : image->vortices)
                parts += vortex.circulation *
                         std::complex<double>{vortex.end.y() - vortex.start.y(), vortex.end.z() - vortex.start.z()};
            for (const ImageDoublets& line : image->doublets)
                parts += std::complex<double>{line.alongZ, -line.alongY};
            const std::complex<double> forceLine{image->forceEnd.y() - image->forceStart.y(),
                                                 image->forceEnd.z() - image->forceStart.z()};
            worstForce = std::max(worstForce, std::abs(parts + forceLine) / std::abs(forceLine));
        }
        runner.expect(hasPoints && hasNodes && hasDoubletsAlone,
                      "the boxes meet the three kinds of image, " + section);
        // Measured: 2·10⁻⁸ to 9·10⁻⁸.
        runner.expect(worst < 20.0 * EllipseImage::TOLERANCE,
                      "the images close the tube, " + section + ": " + std::to_string(worst));
        runner.expect(worstForce < 1.0e-6,
                      "the force line is that of the parts of the image, " + section + ": " +
                          std::to_string(worstForce));
    }
}

CHECK_CASE("body interference: an elliptic tube that is nearly a circle has the image of the circle")
{
    constexpr double NEARLY = 1.0 + 1.0e-7;
    const AeroBox box = boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    const std::optional<BoxImage> circle = BodyInterference::imageOf(box, bodyOf());
    const std::optional<BoxImage> nearly = BodyInterference::imageOf(box, bodyOf(NEARLY));
    runner.expect(circle.has_value() && nearly.has_value(), "both tubes give the box an image");
    if (!circle || !nearly)
        return;
    runner.expect(!nearly->doublets.empty(), "the tube that is nearly a circle goes through the map of the ellipse");
    runner.expect(oos::base::norm(nearly->forceStart - circle->forceStart) < 1.0e-6 &&
                      oos::base::norm(nearly->forceEnd - circle->forceEnd) < 1.0e-6,
                  "its force line is that of the circle");
    const Vec3 point{3.0, 1.2, 0.9};
    const Vec3 difference = imageVelocity(*nearly, point) - imageVelocity(*circle, point);
    runner.expect(oos::base::norm(difference) < 1.0e-6 * oos::base::norm(imageVelocity(*circle, point)),
                  "its velocity is that of the image in the circle: " + std::to_string(oos::base::norm(difference)));
}

CHECK_CASE("body interference: an end on the tube is its own image, an end inside is refused, another group is "
           "left alone")
{
    for (const double aspectRatio : {1.0, 0.5})
    {
        const AeroBody body = bodyOf(aspectRatio);
        const Vec3 onTube{0.0, body.nose.y() + RADIUS, body.nose.z()};
        const std::optional<BoxImage> image = BodyInterference::imageOf(boxOf(onTube, {0.0, 1.2, -0.2}), body);
        runner.expect(image.has_value() && image->vortices.size() == 1 &&
                          oos::base::norm(image->vortices.front().start - onTube) < 1.0e-14,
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
    }
    // An end above the axis inside a circle of the half-width is outside a flat tube, and inside a tall one.
    const AeroBox above = boxOf({0.0, 0.3, 0.4}, {0.0, 0.3, 2.0});
    runner.expect(BodyInterference::imageOf(above, bodyOf(0.5)).has_value(), "outside the flat tube");
    bool refused = false;
    try
    {
        (void)BodyInterference::imageOf(above, bodyOf(2.0));
    }
    catch (const oos::base::SolverError&)
    {
        refused = true;
    }
    runner.expect(refused, "inside the tall tube");

    const AeroBody body = bodyOf();
    AeroBox other = boxOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    other.groupId = GROUP + 1;
    runner.expect(!BodyInterference::imageOf(other, body).has_value(), "a box of another group has no image");
    // Ahead of the tube and behind it a box has no image either.
    runner.expect(!BodyInterference::imageOf(boxOf({2000.0, 1.4, 0.3}, {2000.0, 2.1, 0.6}), body).has_value(),
                  "a box behind the tube has no image");
}

CHECK_CASE("body interference: the doublets of an interference element close its tube to a uniform crossflow")
{
    constexpr double CROSSFLOW = 0.05;
    constexpr double BETA = 0.8;
    for (const double aspectRatio : {1.0, 0.5, 0.8, 2.0})
    {
        const AeroBody body = bodyOf(aspectRatio);
        // One line on the axis closes a circle; the lines of an ellipse close it to their tolerance.
        const double tolerance = aspectRatio == 1.0 ? 1.0e-6 : 5.0 * SlenderBodyTheory::SECTION_TOLERANCE;
        for (const bool isAlongY : {false, true})
        {
            const std::string along =
                std::string(isAlongY ? "along y" : "along z") + ", aspect ratio " + std::to_string(aspectRatio);
            const InterferenceDof dof{0, 0, isAlongY};
            const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, dof);
            const Vec3 uniform = isAlongY ? Vec3{0.0, CROSSFLOW, 0.0} : Vec3{0.0, 0.0, CROSSFLOW};
            // The mean crossflow of the element is the crossflow itself, for angles that are not evenly spaced.
            double mean = 0.0;
            for (const TubePoint& point : points)
                mean += point.weight * oos::base::dot(point.normal, uniform);
            runner.expectNear(mean, CROSSFLOW, 1.0e-15, "the mean of a uniform crossflow " + along);

            // The doublets that answer it, of strength crossflow / crossflowOfUnitStrength, leave no flow through
            // the tube at any of its points: the line is long, the flow at its middle is plane.
            const double strength = CROSSFLOW / BodyInterference::crossflowOfUnitStrength(body, dof);
            double through = 0.0;
            for (const TubePoint& point : points)
            {
                const Vec3 ofDoublets =
                    SlenderBodyTheory::lineVelocity(body, body.tubeRadii[0], body.tubeStations[0],
                                                    body.tubeStations[1], isAlongY, point.point, BETA, {});
                through = std::max(through, std::abs(oos::base::dot(point.normal, uniform + strength * ofDoublets)));
            }
            runner.expect(through < tolerance * CROSSFLOW,
                          "the doublets close the tube " + along + ": " + std::to_string(through / CROSSFLOW));
        }
    }
}
