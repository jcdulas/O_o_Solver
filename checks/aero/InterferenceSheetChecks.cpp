// The checks of what reads the lift of a body by the pressure on its tube above Mach 1: the potential of a panel of
// constant pressure and of a line of doublets, whose gradient across the stream is their velocity, and the sheet of
// sources on the wall of an interference element (aero::InterferenceSheet): its plane densities on a circle, its
// velocity, the gradient of its potential, and the plane doublet of its strength far behind.

#include "CheckRunner.hpp"
#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/supersonic/ConstantPressurePanels.hpp"
#include "oos/aero/supersonic/InterferenceSheet.hpp"
#include "oos/aero/supersonic/SupersonicLineDoublets.hpp"
#include "oos/base/memory/MemoryBudget.hpp"

#include <cmath>
#include <numbers>
#include <string>
#include <vector>

using oos::aero::AeroBody;
using oos::aero::BodyInterference;
using oos::aero::ConstantPressurePanels;
using oos::aero::InterferenceDof;
using oos::aero::InterferenceSheet;
using oos::aero::PressurePanel;
using oos::aero::SupersonicLineDoublets;
using oos::aero::TubePoint;
using oos::base::Vec3;

namespace
{

constexpr double PI = std::numbers::pi;
constexpr double BETA = 1.2; // Mach 1.56
constexpr double STEP = 1.0e-5;
constexpr double ANGLES = 24;
constexpr std::size_t BUDGET_BYTES = std::size_t{64} << 20;

// The gradient across the stream of `potential` at `point`, by central differences.
template <typename Potential> Vec3 gradientOf(const Potential& potential, Vec3 point)
{
    const Vec3 alongY{0.0, STEP, 0.0};
    const Vec3 alongZ{0.0, 0.0, STEP};
    return {0.0, (potential(point + alongY) - potential(point - alongY)) / (2.0 * STEP),
            (potential(point + alongZ) - potential(point - alongZ)) / (2.0 * STEP)};
}

// A body along x through (y, z) = (0.3, −0.2), with a tube of half-width `radius` and of the aspect ratio asked for,
// of one long interference element read at 24 angles evenly spaced.
AeroBody bodyOf(double radius, double aspectRatio)
{
    AeroBody body;
    body.id = 500;
    body.nose = {-1000.0, 0.3, -0.2};
    body.aspectRatio = aspectRatio;
    body.stations = {-1000.0, 0.0, 10000.0};
    body.halfWidths = {radius, radius, radius};
    body.tubeStations = {-1.0, 0.0, 1.0, 2.0};
    body.tubeRadii = {radius, radius, radius};
    std::vector<double> angles;
    for (int k = 0; k < ANGLES; ++k)
        angles.push_back(2.0 * PI * (static_cast<double>(k) + 0.5) / ANGLES);
    body.tubeAngles = {angles, angles, angles};
    body.isTubeComputed = true;
    return body;
}

} // namespace

CHECK_CASE("interference sheet: the gradient of the potential of a panel of constant pressure is its velocity")
{
    // A swept and tilted panel whose leading edge is supersonic (dx/ds 0.29 below B) and whose trailing edge is
    // subsonic (1.44, above B), read off its plane, inside and beside its cones.
    const PressurePanel panel{{0.0, 1.0, 0.2}, {0.5, 1.0, 0.2}, {0.3, 2.0, 0.5}, {2.0, 2.0, 0.5}};
    for (const Vec3 point : {Vec3{2.0, 1.4, 0.9}, Vec3{3.5, 0.6, -0.4}, Vec3{2.5, 2.4, 0.1}, Vec3{6.0, 1.2, 1.5},
                             Vec3{1.4, 1.5, 0.45}})
    {
        const auto potential = [&](Vec3 p) { return ConstantPressurePanels::panelPotential(panel, p, BETA); };
        const Vec3 velocity = ConstantPressurePanels::panelVelocity(panel, point, BETA);
        const Vec3 gradient = gradientOf(potential, point);
        runner.expect(oos::base::norm(gradient - velocity) < 1.0e-6 * (1.0 + oos::base::norm(velocity)),
                      "at (" + std::to_string(point.x()) + ", " + std::to_string(point.y()) + ", " +
                          std::to_string(point.z()) + "): gradient " + std::to_string(gradient.y()) + ", " +
                          std::to_string(gradient.z()) + " for " + std::to_string(velocity.y()) + ", " +
                          std::to_string(velocity.z()));
    }
    // Above an endless unswept panel the potential is γ0·(x − x_le) / 2 = Δcp·(x − x_le) / 4 over U, where the
    // pressure is low: the lift is up.
    const PressurePanel endless{{0.0, -500.0, 0.0}, {1000.0, -500.0, 0.0}, {0.0, 500.0, 0.0}, {1000.0, 500.0, 0.0}};
    runner.expectNear(ConstantPressurePanels::panelPotential(endless, {2.0, 0.0, 0.1}, BETA), 0.25 * (2.0 - BETA * 0.1),
                      1.0e-9, "above an endless panel, behind the Mach line of its leading edge");
    runner.expectNear(ConstantPressurePanels::panelPotential(endless, {2.0, 0.0, 0.0}, BETA), 0.0, 0.0,
                      "in its plane, the mean of its two sides");
}

CHECK_CASE("interference sheet: the gradient of the potential of a line of doublets is its velocity")
{
    const SupersonicLineDoublets::Rise rise = SupersonicLineDoublets::riseOver(0.0, 1.0);
    const auto potential = [&](Vec3 p)
    { return SupersonicLineDoublets::linePotential(rise, 0.3, -0.2, 0.4, 1.1, p, BETA); };
    for (const Vec3 point : {Vec3{1.5, 0.9, 0.4}, Vec3{0.8, 0.1, -0.5}, Vec3{40.0, -1.0, 2.0}})
    {
        const Vec3 velocity = SupersonicLineDoublets::lineVelocity(rise, 0.3, -0.2, 0.4, 1.1, point, BETA);
        const Vec3 gradient = gradientOf(potential, point);
        runner.expect(oos::base::norm(gradient - velocity) < 1.0e-6 * (1.0 + oos::base::norm(velocity)),
                      "gradient " + std::to_string(gradient.y()) + ", " + std::to_string(gradient.z()) + " for " +
                          std::to_string(velocity.y()) + ", " + std::to_string(velocity.z()));
    }
}

CHECK_CASE("interference sheet: on a circle its plane densities are those of a doublet, 2 sin θ / (2π a²)")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    constexpr double RADIUS = 0.8;
    const AeroBody body = bodyOf(RADIUS, 1.0);
    for (const bool isAlongY : {false, true})
    {
        const InterferenceDof dof{0, 1, isAlongY};
        const std::vector<InterferenceSheet::Line> lines = InterferenceSheet::linesOf(body, dof, budget);
        const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, dof);
        double largest = 0.0;
        for (std::size_t k = 0; k < lines.size(); ++k)
        {
            // σ = −2·(e·n) for a unit crossflow, over the strength 2π·a² of the doublet that answers it.
            const double along = isAlongY ? points[k].normal.y() : points[k].normal.z();
            const double expected = -2.0 * along / (2.0 * PI * RADIUS * RADIUS);
            largest = std::max(largest, std::abs(lines[k].strength / lines[k].arc - expected));
        }
        runner.expect(largest < 1.0e-12 / (RADIUS * RADIUS),
                      std::string("along ") + (isAlongY ? "y" : "z") + ": " + std::to_string(largest));
    }
}

CHECK_CASE("interference sheet: its velocity is the gradient of its potential, and far behind the plane doublet")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    for (const double aspectRatio : {1.0, 0.5})
    {
        const AeroBody body = bodyOf(0.8, aspectRatio);
        const InterferenceDof dof{0, 1, false};
        const std::vector<InterferenceSheet::Line> lines = InterferenceSheet::linesOf(body, dof, budget);
        const SupersonicLineDoublets::ElementSpline spline =
            SupersonicLineDoublets::elementSpline(body.tubeStations, dof.element);
        const auto potential = [&](Vec3 p)
        { return InterferenceSheet::potential(body, lines, spline, p, BETA, {}); };
        for (const Vec3 point : {Vec3{1.5, 1.6, 0.4}, Vec3{3.0, -0.1, 1.2}})
        {
            const Vec3 velocity = InterferenceSheet::velocity(body, lines, spline, point, BETA, {}, false);
            const Vec3 gradient = gradientOf(potential, point);
            runner.expect(oos::base::norm(gradient - velocity) < 1.0e-6 * (1.0 + oos::base::norm(velocity)),
                          "aspect ratio " + std::to_string(aspectRatio) + ": gradient " + std::to_string(gradient.z()) +
                              " for " + std::to_string(velocity.z()));
        }
        // A long tube of equal elements, each of unit strength: their splines sum to one inside it (Schoenberg), and
        // far behind its start, and far enough from its axis for the plane flow of the section to be its doublet, the
        // sheet is the plane doublet of unit strength along z, the gradient of z0 / (2π·r²).
        std::vector<double> stations;
        for (int k = 0; k <= 40; ++k)
            stations.push_back(5.0 * static_cast<double>(k));
        AeroBody tube = body;
        tube.tubeStations = stations;
        tube.tubeRadii.assign(stations.size() - 1, 0.8);
        tube.tubeAngles.assign(stations.size() - 1, body.tubeAngles.front());
        constexpr double READ_AT = 150.0;
        const double y0 = 4.8;
        const double z0 = 6.4;
        const double r2 = y0 * y0 + z0 * z0;
        double sum = 0.0;
        Vec3 velocity;
        for (std::size_t e = 0; e + 1 < stations.size(); ++e)
        {
            const SupersonicLineDoublets::ElementSpline each = SupersonicLineDoublets::elementSpline(stations, e);
            const std::vector<InterferenceSheet::Line> ofEach =
                InterferenceSheet::linesOf(tube, InterferenceDof{0, e, false}, budget);
            velocity = velocity + InterferenceSheet::velocity(tube, ofEach, each, {READ_AT, 0.3 + y0, -0.2 + z0}, BETA,
                                                              {}, false);
            sum += SupersonicLineDoublets::strengthAt(each, READ_AT);
        }
        const Vec3 plane{0.0, -2.0 * y0 * z0 / (2.0 * PI * r2 * r2), (1.0 - 2.0 * z0 * z0 / r2) / (2.0 * PI * r2)};
        runner.expectNear(sum, 1.0, 1.0e-12, "the strengths sum to one inside the tube");
        runner.expect(oos::base::norm(velocity - plane) < 2.0e-2 * oos::base::norm(plane),
                      "aspect ratio " + std::to_string(aspectRatio) + ": the plane doublet, " +
                          std::to_string(velocity.y()) + ", " + std::to_string(velocity.z()) + " for " +
                          std::to_string(plane.y()) + ", " + std::to_string(plane.z()));
    }
}
