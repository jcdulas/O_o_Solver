#include "oos/aero/dlm/BodyInterference.hpp"

#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <string>

namespace oos::aero
{

namespace
{

constexpr double PI = std::numbers::pi;
constexpr double TWO_PI = 2.0 * std::numbers::pi;
// The angles of an element see the flow along a direction when the sum of sin² θ·Δθ (π for angles all around) is
// above this share of π.
constexpr double SMALLEST_SEEN_SHARE = 1.0e-6;
// The couple of an interference element is that of twice its doublet strength at each end (BodyInterference).
constexpr double COUPLE_FACTOR = 2.0;

// The image in the tube of radius `radius` of an end of the bound vortex of a box: on the same radius, at a²/ρ.
base::Vec3 imageOfEnd(base::Vec3 end, const AeroBox& box, const AeroBody& body, double radius)
{
    const double y0 = end.y() - body.nose.y();
    const double z0 = end.z() - body.nose.z();
    const double squaredDistance = y0 * y0 + z0 * z0;
    const double onTube = radius * (1.0 - BodyInterference::ON_TUBE_RATIO);
    if (squaredDistance < onTube * onTube)
        throw base::SolverError(base::concatenate(
            {"AeroBody2 ", std::to_string(body.id), ": the box ", std::to_string(box.id),
             " of its interference group has an end of its quarter-chord line inside the interference tube of the "
             "body, at the distance ",
             std::to_string(std::sqrt(squaredDistance)), " from its axis for a radius of ", std::to_string(radius),
             " (the image of a vortex inside the tube would be outside it); start the lifting surface on the tube, "
             "or bring the radius of the tube (AeroBodyProp2.width or its list of half-widths) down to it"}));
    const double ratio = radius * radius / squaredDistance;
    return {end.x(), body.nose.y() + ratio * y0, body.nose.z() + ratio * z0};
}

// The share of the circle each angle stands for: half the way to its two neighbours around the circle.
std::vector<double> angleSteps(const std::vector<double>& angles)
{
    const std::size_t count = angles.size();
    std::vector<double> turned(count);
    for (std::size_t k = 0; k < count; ++k)
    {
        turned[k] = std::fmod(angles[k], TWO_PI);
        if (turned[k] < 0.0)
            turned[k] += TWO_PI;
    }
    std::vector<std::size_t> order(count);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return turned[a] < turned[b]; });
    std::vector<double> steps(count);
    for (std::size_t place = 0; place < count; ++place)
    {
        const double previous = turned[order[(place + count - 1) % count]] - (place == 0 ? TWO_PI : 0.0);
        const double next = turned[order[(place + 1) % count]] + (place + 1 == count ? TWO_PI : 0.0);
        steps[order[place]] = 0.5 * (next - previous);
    }
    return steps;
}

// The share of the image forces of a box a body carries along z, or along y. A body on the plane of symmetry of a
// half model takes the images of the box and of its mirror, and the model carries half of it: the two add along z and
// cancel along y for a symmetric motion (key +1), the reverse for an antisymmetric one.
double imageForceShare(const AeroBody& body, int symmetryXz, bool isAlongY)
{
    if (!SlenderBodyTheory::isOnSymmetryPlane(body, symmetryXz))
        return 1.0;
    return 0.5 * (1.0 + (isAlongY ? -1.0 : 1.0) * static_cast<double>(symmetryXz));
}

} // namespace

std::optional<VortexImage> BodyInterference::imageOf(const AeroBox& box, const AeroBody& body)
{
    if (!body.hasInterference() || box.groupId != body.groupId)
        return std::nullopt;
    const std::optional<std::size_t> element = body.tubeElementAt(box.forcePoint.x());
    if (!element)
        return std::nullopt;
    const double radius = body.tubeRadii[*element];
    return VortexImage{imageOfEnd(box.boundStart, box, body, radius), imageOfEnd(box.boundEnd, box, body, radius)};
}

std::vector<TubePoint> BodyInterference::tubePointsOf(const AeroBody& body, const InterferenceDof& dof)
{
    const std::vector<double>& angles = body.tubeAngles[dof.element];
    const std::vector<double> steps = angleSteps(angles);
    const double radius = body.tubeRadii[dof.element];
    const double x = 0.5 * (body.tubeStations[dof.element] + body.tubeStations[dof.element + 1]);
    std::vector<TubePoint> points;
    double seen = 0.0;
    for (std::size_t k = 0; k < angles.size(); ++k)
    {
        const base::Vec3 normal{0.0, std::cos(angles[k]), std::sin(angles[k])};
        const double along = dof.isAlongY ? normal.y() : normal.z();
        points.push_back({base::Vec3{x, body.nose.y(), body.nose.z()} + radius * normal, normal, along * steps[k]});
        seen += along * along * steps[k];
    }
    if (seen < SMALLEST_SEEN_SHARE * PI)
        throw base::SolverError(base::concatenate(
            {"AeroBody2 ", std::to_string(body.id), ": the angles of its interference element ",
             std::to_string(dof.element + 1), " do not see the flow along ", dof.isAlongY ? "y" : "z",
             " (they are all on the ", dof.isAlongY ? "z" : "y",
             " axis); give angles around the tube in the AeroFactorList of AeroBodyProp2.angleListId1 or "
             "angleListId2"}));
    for (TubePoint& point : points)
        point.weight /= seen;
    return points;
}

double BodyInterference::crossflowOfUnitStrength(const AeroBody& body, const InterferenceDof& dof)
{
    const double radius = body.tubeRadii[dof.element];
    return 1.0 / (TWO_PI * radius * radius);
}

std::vector<WeightTerm> BodyInterference::forceTerms(const AeroBoxes& boxes, int symmetryXz)
{
    std::vector<WeightTerm> terms;
    const AeroBodies& bodies = boxes.bodies();
    const std::size_t lifting = boxes.liftingCount();
    // The force `value` times the force of the box `source`, along z or y at the station x of the body `b`: a force
    // and its moment at the center of the slender element there. A body that does not move that way takes none.
    const auto addForce = [&](std::size_t b, bool isAlongY, double x, std::size_t source, double value)
    {
        const std::optional<std::size_t> dof = bodies.slenderDofAt(b, x, isAlongY);
        if (!dof || value == 0.0)
            return;
        const std::size_t target = lifting + *dof;
        terms.push_back({2 * target, 2 * source, value});
        terms.push_back({2 * target + 1, 2 * source, value * (x - boxes[target].center.x())});
    };
    // The bound vortices of the images: F_z = −(c/A)·l'_y·F and F_y = +(c/A)·l'_z·F at the station of the vortex.
    for (std::size_t b = 0; b < bodies.bodies().size(); ++b)
    {
        const AeroBody& body = bodies.bodies()[b];
        for (std::size_t j = 0; j < lifting; ++j)
        {
            const std::optional<VortexImage> image = imageOf(boxes[j], body);
            if (!image)
                continue;
            const base::Vec3 line = image->end - image->start;
            const double perForce = boxes[j].chord / boxes[j].area;
            const double x = 0.5 * (image->start.x() + image->end.x());
            addForce(b, false, x, j, -perForce * line.y() * imageForceShare(body, symmetryXz, false));
            addForce(b, true, x, j, perForce * line.z() * imageForceShare(body, symmetryXz, true));
        }
    }
    // The couples of the interference elements: the moment −2·μ·Δx on the slope of the slender element at their
    // middle.
    const std::vector<InterferenceDof>& tubes = bodies.interferenceDofs();
    for (std::size_t t = 0; t < tubes.size(); ++t)
    {
        const AeroBody& body = bodies.bodies()[tubes[t].body];
        const double x1 = body.tubeStations[tubes[t].element];
        const double x2 = body.tubeStations[tubes[t].element + 1];
        const std::optional<std::size_t> dof = bodies.slenderDofAt(tubes[t].body, 0.5 * (x1 + x2), tubes[t].isAlongY);
        if (!dof)
            continue;
        const double share = SlenderBodyTheory::loadShareOf(body, symmetryXz);
        terms.push_back({2 * (lifting + *dof) + 1, 2 * (boxes.firstInterferenceBox() + t),
                         -COUPLE_FACTOR * (x2 - x1) * share});
    }
    return terms;
}

} // namespace oos::aero
