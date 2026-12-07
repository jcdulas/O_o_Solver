// The checks of the slender bodies above Mach 1 (aero::SupersonicLineDoublets, aero::SupersonicBodies): the splines
// that carry the strength of the elements of a body, the flow of a line of doublets (nothing ahead of its Mach cone,
// the plane doublet far behind), and the image of a panel of constant pressure, which closes the tube of the body
// where the flow is plane, for a circular section and for an elliptic one, and which follows a swept panel along its
// chord.

#include "CheckRunner.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/EllipseImage.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/supersonic/SupersonicBodies.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using oos::aero::AeroBody;
using oos::aero::AeroBox;
using oos::aero::BodyInterference;
using oos::aero::ConstantPressurePanels;
using oos::aero::EllipseImage;
using oos::aero::ImageLine;
using oos::aero::ImagePanel;
using oos::aero::InterferenceDof;
using oos::aero::SupersonicBodies;
using oos::aero::SupersonicImages;
using oos::aero::SupersonicLineDoublets;
using oos::aero::TubePoint;
using oos::base::Vec3;

namespace
{

constexpr double PI = std::numbers::pi;
constexpr double RADIUS = 0.8;
constexpr double DEGREE = PI / 180.0;
constexpr int GROUP = 3;
constexpr double BETA = 1.2; // Mach 1.56
// Far behind a panel the flow is plane.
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
    body.stations = {-1000.0, 0.0, 10000.0};
    body.halfWidths = {RADIUS, RADIUS, RADIUS};
    body.tubeStations = {-1000.0, 10000.0};
    body.tubeRadii = {RADIUS};
    body.tubeAngles = {{10.0 * DEGREE, 45.0 * DEGREE, 90.0 * DEGREE, 135.0 * DEGREE, 200.0 * DEGREE, 260.0 * DEGREE,
                        330.0 * DEGREE}};
    body.isTubeComputed = true;
    return body;
}

// A swept and tilted panel of the group of the body, between the sides through `start` and `end` (their leading
// edges; the chord of the first side is 0.6), laid out as AeroBoxes lays a supersonic box out.
AeroBox panelOf(Vec3 start, Vec3 end, double endChord = 0.6)
{
    constexpr double START_CHORD = 0.6;
    const double END_CHORD = endChord;
    const Vec3 flow{1.0, 0.0, 0.0};
    AeroBox box;
    box.id = 7;
    box.leadingStart = start;
    box.trailingStart = start + START_CHORD * flow;
    box.leadingEnd = end;
    box.trailingEnd = end + END_CHORD * flow;
    box.boundStart = 0.5 * (box.leadingStart + box.trailingStart);
    box.boundEnd = 0.5 * (box.leadingEnd + box.trailingEnd);
    box.center = 0.5 * (box.boundStart + box.boundEnd);
    box.forcePoint = box.center;
    const Vec3 span{0.0, end.y() - start.y(), end.z() - start.z()};
    box.normal = oos::base::normalized(oos::base::cross(flow, span));
    box.chord = 0.5 * (START_CHORD + END_CHORD);
    box.area = box.chord * oos::base::norm(span);
    box.groupId = GROUP;
    return box;
}

Vec3 velocityOf(const SupersonicImages& images, Vec3 point)
{
    Vec3 velocity;
    for (const ImagePanel& image : images.panels)
        velocity = velocity + image.factor * ConstantPressurePanels::panelVelocity(image.panel, point, BETA);
    for (const ImageLine& line : images.lines)
        velocity = velocity + SupersonicLineDoublets::lineVelocity(line.rise, line.y, line.z, line.alongY,
                                                                   line.alongZ, point, BETA);
    return velocity;
}

// The largest flow through the tube of the body, far behind the panel, of the panel alone and of the panel with its
// image.
struct TubeFlow
{
    double alone = 0.0;
    double closed = 0.0;
};

// The mean crossflow an interference element of the body reads far behind the panel (BodyInterference::tubePointsOf,
// moved to that station), along z or y: of the panel alone and of the panel with its image.
TubeFlow meanThroughTube(const AeroBox& box, const AeroBody& body, const SupersonicImages& images, bool isAlongY)
{
    TubeFlow mean;
    for (const TubePoint& point : BodyInterference::tubePointsOf(body, InterferenceDof{0, 0, isAlongY}))
    {
        const Vec3 at{FAR_BEHIND, point.point.y(), point.point.z()};
        const Vec3 ofBox = ConstantPressurePanels::panelVelocity(box, at, BETA);
        mean.alone += point.weight * oos::base::dot(ofBox, point.normal);
        mean.closed += point.weight * oos::base::dot(ofBox + velocityOf(images, at), point.normal);
    }
    return mean;
}

TubeFlow flowThroughTube(const AeroBox& box, const AeroBody& body, const SupersonicImages& images)
{
    constexpr int ANGLES = 72;
    const double halfHeight = body.aspectRatio * RADIUS;
    TubeFlow flow;
    for (int k = 0; k < ANGLES; ++k)
    {
        const double angle = 2.0 * PI * (static_cast<double>(k) + 0.5) / ANGLES;
        const double arc = std::hypot(RADIUS * std::sin(angle), halfHeight * std::cos(angle));
        const Vec3 normal{0.0, halfHeight * std::cos(angle) / arc, RADIUS * std::sin(angle) / arc};
        const Vec3 point{FAR_BEHIND, body.nose.y() + RADIUS * std::cos(angle),
                         body.nose.z() + halfHeight * std::sin(angle)};
        const Vec3 ofBox = ConstantPressurePanels::panelVelocity(box, point, BETA);
        flow.alone = std::max(flow.alone, std::abs(oos::base::dot(ofBox, normal)));
        flow.closed = std::max(flow.closed, std::abs(oos::base::dot(ofBox + velocityOf(images, point), normal)));
    }
    return flow;
}

} // namespace

CHECK_CASE("supersonic bodies: the splines of the elements of a body sum to one and follow a line")
{
    const std::vector<double> stations{0.0, 1.0, 1.5, 3.0, 3.2, 4.0, 6.0};
    const std::size_t elements = stations.size() - 1;
    // Between the second station and the last but one every spline that acts is there.
    for (const double x : {1.0, 1.2, 1.5, 2.9, 3.1, 3.9, 4.0})
    {
        double sum = 0.0;
        double line = 0.0;
        for (std::size_t e = 0; e < elements; ++e)
        {
            const double strength =
                SupersonicLineDoublets::strengthAt(SupersonicLineDoublets::elementSpline(stations, e), x);
            sum += strength;
            line += 0.5 * (stations[e] + stations[e + 1]) * strength;
        }
        runner.expectNear(sum, 1.0, 1.0e-13, "the splines sum to one at x = " + std::to_string(x));
        runner.expectNear(line, x, 1.0e-13, "strengths that grow evenly give a line at x = " + std::to_string(x));
    }
    for (std::size_t e = 0; e < elements; ++e)
    {
        const SupersonicLineDoublets::ElementSpline spline = SupersonicLineDoublets::elementSpline(stations, e);
        runner.expectNear(SupersonicLineDoublets::strengthAt(spline, spline.back().x + 5.0), 0.0, 1.0e-12,
                          "the spline of an element ends at its last knot");
        // Its integral, by the rule of Simpson on each of its three pieces (exact for a parabola).
        double integral = 0.0;
        for (std::size_t piece = 0; piece + 1 < spline.size(); ++piece)
        {
            const double from = spline[piece].x;
            const double to = spline[piece + 1].x;
            integral += (to - from) / 6.0 *
                        (SupersonicLineDoublets::strengthAt(spline, from) +
                         4.0 * SupersonicLineDoublets::strengthAt(spline, 0.5 * (from + to)) +
                         SupersonicLineDoublets::strengthAt(spline, to));
        }
        runner.expectNear(SupersonicLineDoublets::integralOf(spline), integral, 1.0e-13,
                          "the integral of the spline of element " + std::to_string(e));
    }
    // The end elements have a knot beyond the body, at their own length.
    runner.expectNear(SupersonicLineDoublets::elementSpline(stations, 0).front().x, -1.0, 0.0, "ahead of the nose");
    runner.expectNear(SupersonicLineDoublets::elementSpline(stations, elements - 1).back().x, 8.0, 0.0,
                      "behind the tail");
    const SupersonicLineDoublets::Rise rise = SupersonicLineDoublets::riseOver(2.0, 2.5);
    runner.expectNear(SupersonicLineDoublets::strengthAt(rise, 2.25), 0.5, 1.0e-14, "a rise is half way at its middle");
    runner.expectNear(SupersonicLineDoublets::strengthAt(rise, 40.0), 1.0, 1.0e-12, "and stays at one behind its end");
}

CHECK_CASE("supersonic bodies: a line of doublets acts inside its Mach cone only, as a plane doublet far behind")
{
    const SupersonicLineDoublets::Rise rise = SupersonicLineDoublets::riseOver(0.0, 1.0);
    const double y = 0.3;
    const double z = -0.2;
    const double alongY = 0.4;
    const double alongZ = 1.1;
    const double y0 = 0.7;
    const double z0 = 0.5;
    const double r = std::hypot(y0, z0);
    const auto velocityAt = [&](double x)
    { return SupersonicLineDoublets::lineVelocity(rise, y, z, alongY, alongZ, {x, y + y0, z + z0}, BETA); };
    runner.expectNear(oos::base::norm(velocityAt(BETA * r - 1.0e-9)), 0.0, 0.0, "nothing ahead of the cone");
    // The plane doublet: the gradient of (e·ρ) / (2π·r²).
    const double along = alongY * y0 + alongZ * z0;
    const Vec3 plane{0.0, (alongY - 2.0 * y0 * along / (r * r)) / (2.0 * PI * r * r),
                     (alongZ - 2.0 * z0 * along / (r * r)) / (2.0 * PI * r * r)};
    // Behind the cone the velocity grows as the square root of the distance to it.
    const double justBehind = oos::base::norm(velocityAt(BETA * r + 1.0e-6));
    runner.expect(justBehind < 3.0e-2 * oos::base::norm(plane),
                  "the velocity starts from nothing on the cone: " +
                      std::to_string(justBehind / oos::base::norm(plane)));
    const Vec3 far = velocityAt(FAR_BEHIND);
    runner.expect(oos::base::norm(far - plane) < 1.0e-5 * oos::base::norm(plane),
                  "far behind, the plane doublet: " + std::to_string(oos::base::norm(far - plane)));
    runner.expectNear(oos::base::norm(SupersonicLineDoublets::lineVelocity(rise, y, z, alongY, alongZ, {5.0, y, z},
                                                                           BETA)),
                      0.0, 0.0, "nothing on the line itself");
}

CHECK_CASE("supersonic bodies: a panel of constant pressure and its image close a circular tube far behind them")
{
    const AeroBody body = bodyOf();
    const AeroBox box = panelOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6});
    SupersonicImages images;
    SupersonicBodies::addImage(box, body, images);
    runner.expect(images.panels.size() == 1 && images.lines.empty(), "the image in a circle is one panel");
    if (images.panels.size() != 1)
        return;
    const ImagePanel& image = images.panels.front();
    runner.expectNear(image.factor, -1.0, 0.0, "with the opposite of the pressure of the box along its own normal");
    const double distance = std::hypot(box.leadingStart.y() - body.nose.y(), box.leadingStart.z() - body.nose.z());
    const double imageDistance =
        std::hypot(image.panel.leadingStart.y() - body.nose.y(), image.panel.leadingStart.z() - body.nose.z());
    runner.expectNear(imageDistance * distance, RADIUS * RADIUS, 1.0e-14, "the image of a side is at a^2 / rho");
    runner.expectNear(image.panel.leadingStart.x(), box.leadingStart.x(), 0.0, "its leading edge at the station");
    runner.expectNear(image.panel.trailingEnd.x(), box.trailingEnd.x(), 0.0, "its trailing edge at the station");
    const TubeFlow flow = flowThroughTube(box, body, images);
    runner.expect(flow.alone > 1.0e-3, "the panel alone sends a flow through the tube: " + std::to_string(flow.alone));
    runner.expect(flow.closed < 1.0e-5 * flow.alone,
                  "its image closes the tube: " + std::to_string(flow.closed / flow.alone));

    // A tapered panel sheds vorticity between its sides, whose image lies on a curve: one straight image panel
    // would leave 1.4 % of the flow of this one (a span of 0.95 radius, chords of 0.6 and 0.5). Its image is made
    // of strips: measured, 7 strips that leave 0.03 %.
    const AeroBox tapered = panelOf({0.0, 1.4, 0.3}, {0.2, 2.1, 0.6}, 0.5);
    SupersonicImages taperedImages;
    SupersonicBodies::addImage(tapered, body, taperedImages);
    runner.expect(taperedImages.panels.size() > 1, "the image of a tapered panel is made of strips");
    const TubeFlow taperedFlow = flowThroughTube(tapered, body, taperedImages);
    runner.expect(taperedFlow.closed < 1.0e-3 * taperedFlow.alone,
                  "the image of a tapered panel closes the tube: " +
                      std::to_string(taperedFlow.closed / taperedFlow.alone * 1.0e6) + "e-6 with " +
                      std::to_string(taperedImages.panels.size()) + " strips");
    // What the interference elements read of it far behind is cancelled by doublets on the axis.
    runner.expect(taperedImages.lines.size() == 1, "one line of doublets closes the mean flow of a tapered panel");
    const TubeFlow mean = meanThroughTube(tapered, body, taperedImages, false);
    runner.expect(std::abs(mean.closed) < 1.0e-5 * taperedFlow.alone,
                  "the mean flow through the tube is closed: " +
                      std::to_string(mean.closed / taperedFlow.alone * 1.0e9) + "e-9");
}

CHECK_CASE("supersonic bodies: the image of a panel closes an elliptic tube far behind it")
{
    for (const double aspectRatio : {0.5, 0.8, 2.0})
    {
        AeroBody body = bodyOf(aspectRatio);
        body.movesAlongY = true;
        // Panels near the tube and away from it: the three kinds of image of EllipseImage.
        for (const double away : {0.0, 0.6, 3.0})
        {
            const AeroBox box = panelOf({0.0, 1.4 + away, 0.3 + 2.0 * away}, {0.2, 2.1 + away, 0.6 + 2.0 * away});
            SupersonicImages images;
            SupersonicBodies::addImage(box, body, images);
            const TubeFlow flow = flowThroughTube(box, body, images);
            const std::string name =
                "aspect ratio " + std::to_string(aspectRatio) + ", panel away by " + std::to_string(away);
            // The plane image leaves EllipseImage::TOLERANCE of the circulation over the half-width; the circulation
            // of the panel is half its chord for a unit pressure.
            runner.expect(flow.closed * RADIUS < 20.0 * EllipseImage::TOLERANCE,
                          name + ": the image closes the tube: " + std::to_string(flow.closed * RADIUS / 1.0e-8) +
                              "e-8 for " + std::to_string(flow.alone * RADIUS));
            // The same panel, tapered: its image by strips, with the doublets of the sheet between its sides.
            // Measured: 0.02 to 0.09 % of the flow of the panel through the tube is left for the panels near the
            // tube, 0.3 to 0.4 % of the small flow of the distant one (one strip); without the doublets of the
            // sheet, 5 to 180 %.
            const AeroBox tapered =
                panelOf({0.0, 1.4 + away, 0.3 + 2.0 * away}, {0.2, 2.1 + away, 0.6 + 2.0 * away}, 0.5);
            SupersonicImages taperedImages;
            SupersonicBodies::addImage(tapered, body, taperedImages);
            const TubeFlow taperedFlow = flowThroughTube(tapered, body, taperedImages);
            runner.expect(taperedFlow.closed < (away > 1.0 ? 5.0e-3 : 1.5e-3) * taperedFlow.alone,
                          name + ": the image of the tapered panel closes the tube: " +
                              std::to_string(taperedFlow.closed / taperedFlow.alone * 1.0e6) + "e-6");
            for (const bool isAlongY : {false, true})
            {
                const TubeFlow mean = meanThroughTube(tapered, body, taperedImages, isAlongY);
                runner.expect(std::abs(mean.closed) < 1.0e-5 * taperedFlow.alone,
                              name + ": the mean flow of the tapered panel along " + (isAlongY ? "y" : "z") +
                                  " is closed: " + std::to_string(mean.closed / taperedFlow.alone * 1.0e9) + "e-9");
            }
        }
    }
}

CHECK_CASE("supersonic bodies: beside an elliptic tube the image of a swept panel follows the panel along its chord")
{
    // The two sides of a swept or tapered panel do not carry the same circulation at a station inside its chord: the
    // lines of its image carry the mean of the two (SupersonicBodies). With each side on its own circulation, the
    // difference stood at the centre of the section, and the mean flow through the tube, which an interference
    // element answers, rose to several times that of the same panel unswept.
    AeroBody body = bodyOf(0.5);
    body.tubeAngles[0].clear();
    for (int k = 0; k < 24; ++k)
        body.tubeAngles[0].push_back((7.5 + 15.0 * k) * DEGREE);
    const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, InterferenceDof{0, 0, false});
    // The largest mean flow through the tube of a panel with its image, at the stations beside the panel.
    const auto largestMeanOf = [&](const AeroBox& box)
    {
        SupersonicImages images;
        SupersonicBodies::addImage(box, body, images);
        double largest = 0.0;
        for (int station = 0; station < 110; ++station)
        {
            const double x = -0.2 + 0.02 * station;
            double mean = 0.0;
            for (const TubePoint& point : points)
            {
                const Vec3 at{x, point.point.y(), point.point.z()};
                const Vec3 velocity = ConstantPressurePanels::panelVelocity(box, at, BETA) + velocityOf(images, at);
                mean += point.weight * oos::base::dot(velocity, point.normal);
            }
            largest = std::max(largest, std::abs(mean));
        }
        return largest;
    };
    // In the plane of the axis of the body, from 1.2 to 1.6 from it; the leading edge swept by three quarters of
    // the span.
    const Vec3 start{0.0, 1.5, -0.2};
    const double unswept = largestMeanOf(panelOf(start, {0.0, 1.9, -0.2}));
    const double swept = largestMeanOf(panelOf(start, {0.3, 1.9, -0.2}));
    const double tapered = largestMeanOf(panelOf(start, {0.3, 1.9, -0.2}, 0.45));
    runner.expect(unswept > 0.0, "a panel beside the tube sends a flow through it: " + std::to_string(unswept));
    runner.expect(swept < 1.5 * unswept, "swept: " + std::to_string(swept / unswept) + " times the unswept panel");
    runner.expect(tapered < 1.5 * unswept,
                  "swept and tapered: " + std::to_string(tapered / unswept) + " times the unswept panel");
}
