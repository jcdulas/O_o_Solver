#include "oos/aero/dlm/BodyInterference.hpp"

#include "oos/aero/dlm/EllipseImage.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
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

// An end of the bound vortex of a box as y + i·z from the axis of the body, for the tube of half-width `halfWidth`
// and half-height `halfHeight`. Throws SolverError when it is inside the tube.
std::complex<double> fromAxisOf(base::Vec3 end, const AeroBox& box, const AeroBody& body, double halfWidth,
                                double halfHeight)
{
    const std::complex<double> fromAxis{end.y() - body.nose.y(), end.z() - body.nose.z()};
    if (EllipseImage::levelOf(halfWidth, halfHeight, fromAxis) < 1.0 - BodyInterference::ON_TUBE_RATIO)
        throw base::SolverError(base::concatenate(
            {"AeroBody2 ", std::to_string(body.id), ": the box ", std::to_string(box.id),
             " of its interference group has an end of its quarter-chord line inside the interference tube of the "
             "body, at ",
             std::to_string(fromAxis.real()), " along y and ", std::to_string(fromAxis.imag()),
             " along z from its axis for a tube of half-width ", std::to_string(halfWidth), " and half-height ",
             std::to_string(halfHeight),
             " (the image of a vortex inside the tube would be outside it); start the lifting surface on the tube, "
             "or bring the tube (AeroBodyProp2.width or its list of half-widths) down to it"}));
    return fromAxis;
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

} // namespace

std::optional<BoxImage> BodyInterference::imageOf(const AeroBox& box, const AeroBody& body, bool legsApart)
{
    if (!body.hasInterference() || box.groupId != body.groupId)
        return std::nullopt;
    const std::optional<std::size_t> element = body.tubeElementAt(box.forcePoint.x());
    if (!element)
        return std::nullopt;
    const double halfWidth = body.tubeRadii[*element];
    const double halfHeight = body.aspectRatio * halfWidth;
    const std::array<base::Vec3, 2> ends{box.boundStart, box.boundEnd};
    const EllipseImage plane(halfWidth, halfHeight, fromAxisOf(ends[0], box, body, halfWidth, halfHeight),
                             fromAxisOf(ends[1], box, body, halfWidth, halfHeight));
    // A point of the section at the station of a leg.
    const auto pointOf = [&](std::size_t leg, std::complex<double> place) -> base::Vec3
    {
        return {ends[leg].x(), body.nose.y() + place.real(), body.nose.z() + place.imag()};
    };
    const EllipseImage::Leg& first = plane.legs()[0];
    const EllipseImage::Leg& second = plane.legs()[1];
    const std::vector<std::complex<double>>& nodes = plane.nodes();
    BoxImage image;
    image.forceStart = pointOf(0, first.forcePoint);
    image.forceEnd = pointOf(1, second.forcePoint);
    // The horseshoes: their legs are the image vortices, opposite to the legs of the box.
    const double share = nodes.empty() ? 0.0 : 1.0 / static_cast<double>(nodes.size());
    if (first.point && second.point)
        image.vortices.push_back({pointOf(0, *first.point), pointOf(1, *second.point), -1.0});
    else if (first.point)
        for (const std::complex<double> node : nodes)
            image.vortices.push_back({pointOf(0, *first.point), pointOf(1, node), -share});
    else if (second.point)
        for (const std::complex<double> node : nodes)
            image.vortices.push_back({pointOf(0, node), pointOf(1, *second.point), -share});
    // The lines of doublets: a doublet D of the plane image is the strengths 2π·Re D along y and 2π·Im D along z.
    const bool isAcrossFlow = !legsApart && ends[0].x() == ends[1].x();
    for (std::size_t k = 0; k < nodes.size(); ++k)
    {
        if (isAcrossFlow)
        {
            const std::complex<double> both = first.doublets[k] + second.doublets[k];
            image.doublets.push_back({pointOf(0, nodes[k]), TWO_PI * both.real(), TWO_PI * both.imag(), 0});
            continue;
        }
        image.doublets.push_back(
            {pointOf(0, nodes[k]), TWO_PI * first.doublets[k].real(), TWO_PI * first.doublets[k].imag(), 0});
        image.doublets.push_back(
            {pointOf(1, nodes[k]), TWO_PI * second.doublets[k].real(), TWO_PI * second.doublets[k].imag(), 1});
    }
    return image;
}

std::vector<TubePoint> BodyInterference::tubePointsOf(const AeroBody& body, const InterferenceDof& dof)
{
    const std::vector<double>& angles = body.tubeAngles[dof.element];
    const std::vector<double> steps = angleSteps(angles);
    const double halfWidth = body.tubeRadii[dof.element];
    const double halfHeight = body.aspectRatio * halfWidth;
    const double x = 0.5 * (body.tubeStations[dof.element] + body.tubeStations[dof.element + 1]);
    std::vector<TubePoint> points;
    double seen = 0.0;
    for (std::size_t k = 0; k < angles.size(); ++k)
    {
        const double cosine = std::cos(angles[k]);
        const double sine = std::sin(angles[k]);
        // The length of the arc of the ellipse per unit angle, and its outward normal.
        const double arc = std::hypot(halfWidth * sine, halfHeight * cosine);
        const base::Vec3 normal{0.0, halfHeight * cosine / arc, halfWidth * sine / arc};
        const double along = dof.isAlongY ? cosine : sine;
        // The curvature of the ellipse at the angle θ: a·b / (a²·sin² θ + b²·cos² θ)^(3/2).
        const double curvature = halfWidth * halfHeight / (arc * arc * arc);
        points.push_back({base::Vec3{x, body.nose.y() + halfWidth * cosine, body.nose.z() + halfHeight * sine},
                          normal, along * arc * steps[k], arc * steps[k], curvature});
        seen += along * along * steps[k];
    }
    if (seen < SMALLEST_SEEN_SHARE * PI)
        throw base::SolverError(base::concatenate(
            {"AeroBody2 ", std::to_string(body.id), ": the angles of its interference element ",
             std::to_string(dof.element + 1), " do not see the flow along ", dof.isAlongY ? "y" : "z",
             " (they are all on the ", dof.isAlongY ? "z" : "y",
             " axis); give angles around the tube in the AeroFactorList of AeroBodyProp2.angleListId1 or "
             "angleListId2"}));
    // A uniform crossflow ε gives v_n·(ds/dθ) = ε·a·sin θ along z, ε·b·cos θ along y.
    const double across = dof.isAlongY ? halfHeight : halfWidth;
    for (TubePoint& point : points)
        point.weight /= across * seen;
    return points;
}

double BodyInterference::crossflowOfUnitStrength(const AeroBody& body, const InterferenceDof& dof)
{
    return 1.0 / SlenderBodyTheory::sectionStrength(body.tubeRadii[dof.element], body.aspectRatio, dof.isAlongY);
}

std::vector<BodyInterference::CarriedForce> BodyInterference::carriedForces(const AeroBoxes& boxes, SymmetryKeys keys)
{
    std::vector<CarriedForce> forces; // bounded by the images: the lifting boxes times the bodies and their copies
    const AeroBodies& bodies = boxes.bodies();
    // The bound vortex of the force of each image: F_z = −(c/A)·l'_y·F and F_y = +(c/A)·l'_z·F at its station. In a
    // half or quarter model the body also takes the images of the mirrors of the box: the image of the mirror of a box
    // in the body is the mirror, times its factor, of the image of the box in the copy of the body in that mirror. A
    // body on a plane is its own copy there, and the model carries its share of the sum.
    std::vector<PlaneMirror> operations{PlaneMirror{}}; // the model itself, then its mirrors
    const std::vector<PlaneMirror> mirrors = planeMirrorsOf(keys);
    operations.insert(operations.end(), mirrors.begin(), mirrors.end());
    for (std::size_t b = 0; b < bodies.bodies().size(); ++b)
    {
        const AeroBody& body = bodies.bodies()[b];
        const double share = SlenderBodyTheory::loadShareOf(body, keys);
        for (const PlaneMirror& operation : operations)
        {
            const AeroBody copy = SlenderBodyTheory::mirroredBody(body, operation);
            for (std::size_t j = 0; j < boxes.liftingCount(); ++j)
            {
                const std::optional<BoxImage> image = imageOf(boxes[j], copy);
                if (!image)
                    continue;
                const base::Vec3 line = image->forceEnd - image->forceStart;
                const double perForce = boxes[j].chord / boxes[j].area;
                const base::Vec3 onCopy{0.0, perForce * line.z(), -perForce * line.y()};
                const base::Vec3 onBody = (operation.factor * share) * operation.of(onCopy);
                forces.push_back({b, j, 0.5 * (image->forceStart.x() + image->forceEnd.x()), onBody.y(), onBody.z()});
            }
        }
    }
    return forces;
}

std::vector<WeightTerm> BodyInterference::forceTerms(const AeroBoxes& boxes, SymmetryKeys keys)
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
    for (const CarriedForce& force : carriedForces(boxes, keys))
    {
        addForce(force.body, false, force.x, force.box, force.alongZ);
        addForce(force.body, true, force.x, force.box, force.alongY);
    }
    // The couples of the interference elements: the moment −2·μ·Δx on the slope of the slender element at their
    // middle, Δx the length of the element.
    const std::vector<InterferenceDof>& tubes = bodies.interferenceDofs();
    for (std::size_t t = 0; t < tubes.size(); ++t)
    {
        const AeroBody& body = bodies.bodies()[tubes[t].body];
        const double x1 = body.tubeStations[tubes[t].element];
        const double x2 = body.tubeStations[tubes[t].element + 1];
        const std::optional<std::size_t> dof = bodies.slenderDofAt(tubes[t].body, 0.5 * (x1 + x2), tubes[t].isAlongY);
        if (!dof)
            continue;
        const double share = SlenderBodyTheory::loadShareOf(body, keys);
        terms.push_back({2 * (lifting + *dof) + 1, 2 * (boxes.firstInterferenceBox() + t),
                         -COUPLE_FACTOR * (x2 - x1) * share});
    }
    return terms;
}

} // namespace oos::aero
