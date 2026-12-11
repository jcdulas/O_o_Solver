#include "oos/aero/dlm/DoubletLatticeSteady.hpp"

#include "oos/aero/dlm/BodyInterference.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::aero
{

namespace
{

constexpr double FOUR_PI = 4.0 * std::numbers::pi;
const base::Vec3 FLOW{1.0, 0.0, 0.0};

// The velocity of a straight vortex of unit circulation from a to b at p (Biot-Savart, Katz & Plotkin, Low-Speed
// Aerodynamics, eq. 10.115): v = (r1 × r2) / (4π |r1 × r2|²) · r0 · (r1/|r1| − r2/|r2|), r0 = b − a, r1 = p − a,
// r2 = p − b.
base::Vec3 segmentVelocity(base::Vec3 p, base::Vec3 a, base::Vec3 b, double coreLength)
{
    const base::Vec3 r0 = b - a;
    const base::Vec3 r1 = p - a;
    const base::Vec3 r2 = p - b;
    const base::Vec3 normal = base::cross(r1, r2);
    const double normalSquared = base::dot(normal, normal);
    const double lengthSquared = base::dot(r0, r0);
    // |r1 × r2| = |r0| · the distance from p to the line.
    if (normalSquared <= coreLength * coreLength * lengthSquared)
        return {};
    const double r1Length = base::norm(r1);
    const double r2Length = base::norm(r2);
    if (r1Length <= coreLength || r2Length <= coreLength)
        return {};
    const double projection = base::dot(r0, r1 / r1Length - r2 / r2Length);
    return (projection / (FOUR_PI * normalSquared)) * normal;
}

// The velocity of a straight vortex of unit circulation from a to +∞ along the flow at p: the limit of segmentVelocity
// for b = a + L x as L → ∞, v = (x × r) (1 + x·r/|r|) / (4π |x × r|²), r = p − a.
base::Vec3 trailingVelocity(base::Vec3 p, base::Vec3 a, double coreLength)
{
    const base::Vec3 r = p - a;
    const base::Vec3 normal = base::cross(FLOW, r);
    const double normalSquared = base::dot(normal, normal);
    if (normalSquared <= coreLength * coreLength)
        return {};
    const double rLength = base::norm(r);
    return ((1.0 + base::dot(FLOW, r) / rLength) / (FOUR_PI * normalSquared)) * normal;
}

base::Vec3 mirroredXz(base::Vec3 p)
{
    return {p.x(), -p.y(), p.z()};
}

base::Vec3 mirroredXy(base::Vec3 p)
{
    return {p.x(), p.y(), -p.z()};
}

base::Vec3 stretched(base::Vec3 p, double beta)
{
    return {p.x() / beta, p.y(), p.z()};
}

// A horseshoe vortex in the stretched geometry, with the length below which a point is on one of its lines.
struct Horseshoe
{
    base::Vec3 start;
    base::Vec3 end;
    double coreLength = 0.0;
};

// A horseshoe of the image of a box, with its circulation for a unit circulation of the box.
struct ImageHorseshoe
{
    Horseshoe line;
    double circulation = 0.0;
};

// The vortices of a box: its horseshoe, and the images of it in the tubes of the bodies of its interference group
// (BodyInterference): horseshoes and, in the tubes that are not circles, lines of doublets, in the stretched
// geometry.
struct BoxVortices
{
    Horseshoe own;
    std::vector<ImageHorseshoe> images;       // bounded by the bodies of the group times EllipseImage::MOST_NODES
    std::vector<ImageDoublets> imageDoublets; // the same, twice
};

Horseshoe stretchedHorseshoe(base::Vec3 start, base::Vec3 end, double beta)
{
    return {stretched(start, beta), stretched(end, beta),
            DoubletLatticeSteady::VORTEX_CORE_RATIO * base::norm(end - start)};
}

// The bodies a box has an image in: those of the model and their copies in the mirrors of the keys
// (SlenderBodyTheory::mirrorsOf).
std::vector<AeroBody> imageBodiesOf(const AeroBoxes& boxes, SymmetryKeys keys)
{
    std::vector<AeroBody> bodies; // bounded by four times the bodies
    for (const AeroBody& body : boxes.bodies().bodies())
    {
        bodies.push_back(body);
        for (const PlaneMirror& mirror : SlenderBodyTheory::mirrorsOf(body, keys))
            bodies.push_back(SlenderBodyTheory::mirroredBody(body, mirror));
    }
    return bodies;
}

BoxVortices vorticesOf(const AeroBoxes& boxes, std::size_t box, double beta, const std::vector<AeroBody>& imageBodies)
{
    const AeroBox& source = boxes[box];
    BoxVortices vortices;
    vortices.own = stretchedHorseshoe(source.boundStart, source.boundEnd, beta);
    for (const AeroBody& body : imageBodies)
        if (const std::optional<BoxImage> image = BodyInterference::imageOf(source, body))
        {
            for (const ImageVortex& vortex : image->vortices)
                vortices.images.push_back({stretchedHorseshoe(vortex.start, vortex.end, beta), vortex.circulation});
            for (const ImageDoublets& line : image->doublets)
                vortices.imageDoublets.push_back({stretched(line.start, beta), line.alongY, line.alongZ});
        }
    return vortices;
}

// The velocity at `point` of a horseshoe of unit circulation with its mirrors in the planes of symmetry: −s·v of the
// mirrored horseshoe in each plane, sXZ·sXY·v in both.
base::Vec3 velocityWithMirrors(base::Vec3 point, const Horseshoe& horseshoe, std::int32_t symmetryXz,
                               std::int32_t symmetryXy)
{
    const base::Vec3 start = horseshoe.start;
    const base::Vec3 end = horseshoe.end;
    const double coreLength = horseshoe.coreLength;
    base::Vec3 velocity = DoubletLatticeSteady::horseshoeVelocity(point, start, end, coreLength);
    if (symmetryXz != 0)
        velocity = velocity - static_cast<double>(symmetryXz) *
                                  DoubletLatticeSteady::horseshoeVelocity(point, mirroredXz(start), mirroredXz(end),
                                                                          coreLength);
    if (symmetryXy != 0)
        velocity = velocity - static_cast<double>(symmetryXy) *
                                  DoubletLatticeSteady::horseshoeVelocity(point, mirroredXy(start), mirroredXy(end),
                                                                          coreLength);
    if (symmetryXz != 0 && symmetryXy != 0)
        velocity = velocity + static_cast<double>(symmetryXz * symmetryXy) *
                                  DoubletLatticeSteady::horseshoeVelocity(point, mirroredXy(mirroredXz(start)),
                                                                          mirroredXy(mirroredXz(end)), coreLength);
    return velocity;
}

// The velocity at `point` of a line of doublets of the image of a box (stretched geometry, where the flow is that of
// Mach 0) with its mirrors (PlaneMirror): the line mirrored, with the axis of its doublets mirrored and times the
// factor of the mirror. The mirror of a horseshoe, −s times the horseshoe between the mirrored ends, is the same: in
// the xz plane it turns a horseshoe along y over, so that doublets along z are those of the line times s and doublets
// along y times −s; in the xy plane the reverse.
base::Vec3 doubletsWithMirrors(base::Vec3 point, const ImageDoublets& line, const std::vector<PlaneMirror>& mirrors)
{
    constexpr double INCOMPRESSIBLE = 1.0;
    base::Vec3 velocity =
        SlenderBodyTheory::trailingLineVelocity(line.start, line.alongY, line.alongZ, point, INCOMPRESSIBLE);
    for (const PlaneMirror& mirror : mirrors)
    {
        const base::Vec3 doublet = mirror.factor * mirror.of(base::Vec3{0.0, line.alongY, line.alongZ});
        velocity = velocity + SlenderBodyTheory::trailingLineVelocity(mirror.of(line.start), doublet.y(), doublet.z(),
                                                                      point, INCOMPRESSIBLE);
    }
    return velocity;
}

// The symmetry of a model: its keys, and the mirrors they give (planeMirrorsOf).
struct Symmetry
{
    SymmetryKeys keys;
    std::vector<PlaneMirror> mirrors; // three at most
};

// The velocity at `point` (stretched geometry) of the vortices of a box carrying a unit circulation.
base::Vec3 velocityOf(const BoxVortices& vortices, base::Vec3 point, const Symmetry& symmetry)
{
    const SymmetryKeys keys = symmetry.keys;
    base::Vec3 velocity = velocityWithMirrors(point, vortices.own, keys.xz, keys.xy);
    for (const ImageHorseshoe& image : vortices.images)
        velocity = velocity + image.circulation * velocityWithMirrors(point, image.line, keys.xz, keys.xy);
    for (const ImageDoublets& line : vortices.imageDoublets)
        velocity = velocity + doubletsWithMirrors(point, line, symmetry.mirrors);
    return velocity;
}

// The rows of the interference elements (BodyInterference): the crossflow angle the doublets of the element answer,
// less the mean crossflow through its tube of the boxes of its group with their images and mirrors, of the slender and
// interference doublets of the other bodies of the group and of the mirrors of its own body.
void fillTubeRows(const AeroBoxes& boxes, const std::vector<BoxVortices>& vortices, double beta,
                  const Symmetry& symmetry, linalg::DenseMatrix& d)
{
    const AeroBodies& bodies = boxes.bodies();
    const std::size_t lifting = boxes.liftingCount();
    const std::size_t firstTube = boxes.firstInterferenceBox();
    for (std::size_t row = firstTube; row < boxes.size(); ++row)
    {
        const InterferenceDof& dof = boxes.interferenceDofOf(row);
        const AeroBody& body = bodies.bodies()[dof.body];
        const std::vector<TubePoint> points = BodyInterference::tubePointsOf(body, dof);
        const auto meanOf = [&points](const auto& velocityAt)
        {
            double mean = 0.0;
            for (const TubePoint& point : points)
                mean += point.weight * base::dot(point.normal, velocityAt(point.point));
            return mean;
        };
        // The doublets of a section of another body of the group, or the mirrors of those of this body.
        const auto meanOfLine = [&](std::size_t sourceBody, double halfWidth, double x1, double x2, bool isAlongY)
        {
            const AeroBody& source = bodies.bodies()[sourceBody];
            return meanOf([&](base::Vec3 point) {
                return SlenderBodyTheory::lineVelocity(source, halfWidth, x1, x2, isAlongY, point, beta,
                                                       symmetry.keys, sourceBody != dof.body);
            });
        };
        for (std::size_t j = 0; j < lifting; ++j)
            if (boxes[j].groupId == body.groupId)
                d(row, j) = -0.5 * boxes[j].chord * meanOf([&](base::Vec3 point) {
                    return velocityOf(vortices[j], stretched(point, beta), symmetry);
                });
        for (std::size_t j = lifting; j < firstTube; ++j)
        {
            if (boxes[j].groupId != body.groupId)
                continue;
            const SlenderDof& source = boxes.slenderDofOf(j);
            const AeroBody& sourceBody = bodies.bodyOf(source);
            // The doublet strength of a slender element is minus that of a unit angle times its normalwash.
            d(row, j) = SlenderBodyTheory::doubletStrength(bodies, source) *
                        meanOfLine(source.body, sourceBody.halfWidthOf(source.element),
                                   sourceBody.stations[source.element], sourceBody.stations[source.element + 1],
                                   source.isAlongY);
        }
        for (std::size_t j = firstTube; j < boxes.size(); ++j)
        {
            if (boxes[j].groupId != body.groupId)
                continue;
            const InterferenceDof& source = boxes.interferenceDofOf(j);
            const AeroBody& sourceBody = bodies.bodies()[source.body];
            d(row, j) = -meanOfLine(source.body, sourceBody.tubeRadii[source.element],
                                    sourceBody.tubeStations[source.element],
                                    sourceBody.tubeStations[source.element + 1], source.isAlongY);
        }
        d(row, row) += BodyInterference::crossflowOfUnitStrength(body, dof);
    }
}

} // namespace

base::Vec3 DoubletLatticeSteady::horseshoeVelocity(base::Vec3 point, base::Vec3 start, base::Vec3 end,
                                                   double coreLength)
{
    // From +∞ to start (the opposite of a vortex from start to +∞), start to end, end to +∞.
    return segmentVelocity(point, start, end, coreLength) - trailingVelocity(point, start, coreLength) +
           trailingVelocity(point, end, coreLength);
}

linalg::DenseMatrix DoubletLatticeSteady::normalwashFactors(const AeroBoxes& boxes, double mach,
                                                            std::int32_t symmetryXz, std::int32_t symmetryXy,
                                                            base::MemoryBudget& budget)
{
    if (!(mach >= 0.0 && mach < 1.0))
        throw std::invalid_argument(base::concatenate(
            {"DoubletLatticeSteady: expected a subsonic Mach number in [0, 1), found ", std::to_string(mach)}));
    for (const std::int32_t key : {symmetryXz, symmetryXy})
        if (key < -1 || key > 1)
            throw std::invalid_argument(base::concatenate(
                {"DoubletLatticeSteady: expected symmetry keys of -1, 0 or 1, found ", std::to_string(key)}));
    const double beta = std::sqrt(1.0 - mach * mach);
    // The lifting boxes, then the slender degrees of freedom of the bodies, then their interference elements
    // (AeroBoxes). Boxes and bodies of different interference groups do not act on each other.
    const std::size_t lifting = boxes.liftingCount();
    const std::size_t firstTube = boxes.firstInterferenceBox();
    const std::size_t n = boxes.size();
    const Symmetry symmetry{{symmetryXz, symmetryXy}, planeMirrorsOf({symmetryXz, symmetryXy})};
    linalg::DenseMatrix d(budget, n, n, "doublet-lattice normalwash factors");
    // A slender element is its own normalwash (its doublet strength is known from it), and the velocity v it induces
    // at a box is more onset flow there: the boxes must induce w − n·v / U, so the row of the box gains n·v / U. The
    // crossflow angle of the element is minus its normalwash, so its doublet strength is minus the strength of a unit
    // angle times the normalwash (SlenderBodyTheory).
    for (std::size_t j = lifting; j < firstTube; ++j)
    {
        const SlenderDof& dof = boxes.slenderDofOf(j);
        const double strength = -SlenderBodyTheory::doubletStrength(boxes.bodies(), dof);
        d(j, j) = 1.0;
        for (std::size_t i = 0; i < lifting; ++i)
            if (boxes[i].groupId == boxes[j].groupId)
                d(i, j) = strength * base::dot(boxes[i].normal,
                                               SlenderBodyTheory::inducedVelocity(boxes.bodies(), dof,
                                                                                  boxes[i].controlPoint, beta,
                                                                                  symmetry.keys));
    }
    // The doublets of an interference element, whose strength is an unknown, add their velocity at the boxes in the
    // same way.
    for (std::size_t j = firstTube; j < n; ++j)
    {
        const InterferenceDof& dof = boxes.interferenceDofOf(j);
        const AeroBody& body = boxes.bodies().bodies()[dof.body];
        for (std::size_t i = 0; i < lifting; ++i)
            if (boxes[i].groupId == boxes[j].groupId)
                d(i, j) = base::dot(boxes[i].normal,
                                    SlenderBodyTheory::lineVelocity(body, body.tubeRadii[dof.element],
                                                                    body.tubeStations[dof.element],
                                                                    body.tubeStations[dof.element + 1], dof.isAlongY,
                                                                    boxes[i].controlPoint, beta, symmetry.keys));
    }
    // The horseshoe of each box, with its mirrors and its images in the tubes of the bodies of its group and of their
    // copies in the mirrors.
    const std::vector<AeroBody> imageBodies = imageBodiesOf(boxes, symmetry.keys);
    std::vector<BoxVortices> vortices; // one per lifting box
    vortices.reserve(lifting);
    for (std::size_t j = 0; j < lifting; ++j)
        vortices.push_back(vorticesOf(boxes, j, beta, imageBodies));
    for (std::size_t j = 0; j < lifting; ++j)
    {
        const double halfChord = 0.5 * boxes[j].chord;
        for (std::size_t i = 0; i < lifting; ++i)
        {
            const AeroBox& receiver = boxes[i];
            if (receiver.groupId != boxes[j].groupId)
                continue;
            const base::Vec3 point = stretched(receiver.controlPoint, beta);
            d(i, j) = halfChord * base::dot(receiver.normal, velocityOf(vortices[j], point, symmetry));
        }
    }
    fillTubeRows(boxes, vortices, beta, symmetry, d);
    return d;
}

void solvePressures(const linalg::DenseLu& factor, linalg::DenseMatrixView normalwash)
{
    if (factor.isSingular())
        throw base::SolverError(base::concatenate({"the aerodynamic influence matrix is singular at box row ",
                                                   std::to_string(factor.singularColumn()),
                                                   ": two boxes are at the same place or a box has no area; check the "
                                                   "AeroLiftingPanel1 panels for overlaps"}));
    factor.solve(normalwash);
}

} // namespace oos::aero
