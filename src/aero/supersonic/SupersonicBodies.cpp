#include "oos/aero/supersonic/SupersonicBodies.hpp"

#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include <array>
#include <optional>

namespace oos::aero
{

namespace
{

const base::Vec3 FLOW{1.0, 0.0, 0.0};
// The circulation of the trailing vortex of a side, over U and per unit Δcp, is this share of the chord of the side
// (the vorticity of a pressure jump is U·Δcp / 2 per unit chord).
constexpr double CIRCULATION_PER_CHORD = 0.5;

base::Vec3 acrossFlow(base::Vec3 v)
{
    return {0.0, v.y(), v.z()};
}

// The corners of the two sides of a box, the first the side of the start of its bound line.
struct BoxSides
{
    std::array<base::Vec3, 2> leading;
    std::array<base::Vec3, 2> trailing;
};

BoxSides sidesOf(const AeroBox& box)
{
    const bool isTurned =
        base::dot(acrossFlow(box.boundEnd - box.boundStart), acrossFlow(box.leadingEnd - box.leadingStart)) < 0.0;
    if (isTurned)
        return {{box.leadingEnd, box.leadingStart}, {box.trailingEnd, box.trailingStart}};
    return {{box.leadingStart, box.leadingEnd}, {box.trailingStart, box.trailingEnd}};
}

// A point of the section of a body at the station of a corner.
base::Vec3 atStationOf(base::Vec3 corner, base::Vec3 inSection)
{
    return {corner.x(), inSection.y(), inSection.z()};
}

// The mean over the points of a tube equation of the flow through the tube of the velocity `velocityAt` gives.
template <typename VelocityAt> double meanThrough(const std::vector<TubePoint>& points, const VelocityAt& velocityAt)
{
    double mean = 0.0;
    for (const TubePoint& point : points)
        mean += point.weight * base::dot(point.normal, velocityAt(point.point));
    return mean;
}

} // namespace

void SupersonicBodies::addImage(const AeroBox& box, const AeroBody& body, SupersonicImages& images)
{
    const std::optional<BoxImage> image = BodyInterference::imageOf(box, body, true);
    if (!image)
        return;
    const BoxSides sides = sidesOf(box);
    // The pressure of the box is along its normal: +1 when that is the normal x × s of its bound line.
    const base::Vec3 boundNormal = base::cross(FLOW, acrossFlow(box.boundEnd - box.boundStart));
    const double sense = base::dot(boundNormal, box.normal) < 0.0 ? -1.0 : 1.0;
    for (const ImageVortex& vortex : image->vortices)
    {
        PressurePanel panel;
        panel.leadingStart = atStationOf(sides.leading[0], vortex.start);
        panel.trailingStart = atStationOf(sides.trailing[0], vortex.start);
        panel.leadingEnd = atStationOf(sides.leading[1], vortex.end);
        panel.trailingEnd = atStationOf(sides.trailing[1], vortex.end);
        images.panels.push_back({panel, sense * vortex.circulation});
    }
    for (const ImageDoublets& line : image->doublets)
    {
        const double start = sides.leading[line.leg].x();
        const double end = sides.trailing[line.leg].x();
        // A side without chord sheds no vortex.
        if (!(end > start))
            continue;
        const double circulation = sense * CIRCULATION_PER_CHORD * (end - start);
        images.lines.push_back({line.start.y(), line.start.z(), SupersonicLineDoublets::riseOver(start, end),
                                circulation * line.alongY, circulation * line.alongZ});
    }
}

SupersonicImages SupersonicBodies::imagesOf(const AeroBoxes& boxes, std::size_t box)
{
    SupersonicImages images;
    for (const AeroBody& body : boxes.bodies().bodies())
        addImage(boxes[box], body, images);
    return images;
}

std::vector<std::vector<TubePoint>> SupersonicBodies::tubePoints(const AeroBoxes& boxes)
{
    const AeroBodies& bodies = boxes.bodies();
    std::vector<std::vector<TubePoint>> points; // one list per interference element
    points.reserve(bodies.interferenceDofs().size());
    for (const InterferenceDof& dof : bodies.interferenceDofs())
        points.push_back(BodyInterference::tubePointsOf(bodies.bodies()[dof.body], dof));
    return points;
}

void SupersonicBodies::fillBodyTerms(const AeroBoxes& boxes, const std::vector<std::vector<TubePoint>>& tubePoints,
                                     double beta, int symmetryXz, linalg::DenseMatrix& d)
{
    const AeroBodies& bodies = boxes.bodies();
    const std::size_t lifting = boxes.liftingCount();
    const std::size_t firstTube = boxes.firstInterferenceBox();
    // The velocity at a point of the doublets of a column of the bodies, per unit of its unknown: a slender element
    // (its normalwash: minus the strength of a unit angle) or an interference element (its strength).
    for (std::size_t j = lifting; j < boxes.size(); ++j)
    {
        const bool isSlender = j < firstTube;
        const std::size_t bodyIndex = isSlender ? boxes.slenderDofOf(j).body : boxes.interferenceDofOf(j).body;
        const std::size_t element = isSlender ? boxes.slenderDofOf(j).element : boxes.interferenceDofOf(j).element;
        const bool isAlongY = isSlender ? boxes.slenderDofOf(j).isAlongY : boxes.interferenceDofOf(j).isAlongY;
        const AeroBody& body = bodies.bodies()[bodyIndex];
        const SupersonicLineDoublets::ElementSpline spline =
            SupersonicLineDoublets::elementSpline(isSlender ? body.stations : body.tubeStations, element);
        const double halfWidth = isSlender ? body.halfWidthOf(element) : body.tubeRadii[element];
        const double strength =
            isSlender ? -SlenderBodyTheory::sectionStrength(halfWidth, body.aspectRatio, isAlongY) : 1.0;
        const auto velocityAt = [&](base::Vec3 point, bool withBodyItself)
        {
            return strength * SupersonicLineDoublets::sectionVelocity(body, halfWidth, spline, isAlongY, point, beta,
                                                                      symmetryXz, withBodyItself);
        };
        if (isSlender)
            d(j, j) = 1.0;
        // The velocity is more onset flow at a box: its row gains n·v / U (DoubletLatticeSteady).
        for (std::size_t i = 0; i < lifting; ++i)
            if (boxes[i].groupId == boxes[j].groupId)
                d(i, j) = base::dot(boxes[i].normal, velocityAt(boxes[i].controlPoint, true));
        // The equation of an interference element: the crossflow its doublets answer at its middle, less the mean
        // crossflow through its tube. The doublets of its own body are left out of the mean; their mirror is not.
        for (std::size_t t = 0; t < tubePoints.size(); ++t)
        {
            const std::size_t row = firstTube + t;
            if (boxes[row].groupId != boxes[j].groupId)
                continue;
            const InterferenceDof& tube = boxes.interferenceDofOf(row);
            const bool isOfItsBody = tube.body == bodyIndex;
            d(row, j) = -meanThrough(tubePoints[t], [&](base::Vec3 point) { return velocityAt(point, !isOfItsBody); });
            if (isSlender || !isOfItsBody || tube.isAlongY != isAlongY)
                continue;
            const double middle = 0.5 * (body.tubeStations[tube.element] + body.tubeStations[tube.element + 1]);
            d(row, j) += SupersonicLineDoublets::strengthAt(spline, middle) *
                         BodyInterference::crossflowOfUnitStrength(body, tube);
        }
    }
}

} // namespace oos::aero
