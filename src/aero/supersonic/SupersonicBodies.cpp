#include "oos/aero/supersonic/SupersonicBodies.hpp"

#include "oos/aero/dlm/EllipseImage.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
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

// The strips of a tapered box for its image (SupersonicBodies): each no wider than this share of the distance of the
// box from the axis of the body, and no more than this many.
constexpr double STRIP_SHARE = 0.1;
constexpr std::size_t MOST_STRIPS = 16;
// Two sides whose chords differ by less than this share of the longer are of the same chord.
constexpr double SAME_CHORD_RATIO = 1.0e-9;
// The flow of a box is plane this many times the distance from the body to the box behind its trailing edge (what
// is left of the flow along the stream goes as the inverse square).
constexpr double PLANE_FLOW_RATIO = 1.0e4;

double chordOf(const BoxSides& sides, std::size_t side)
{
    return sides.trailing[side].x() - sides.leading[side].x();
}

// The part of a box between the shares `from` and `to` of its span, counted from its first side. Its force point
// stays that of the box, so that its image is taken in the same element of the tube.
AeroBox stripOf(const AeroBox& box, const BoxSides& sides, double from, double to)
{
    const auto at = [](base::Vec3 first, base::Vec3 second, double share) { return first + share * (second - first); };
    AeroBox strip = box;
    strip.leadingStart = at(sides.leading[0], sides.leading[1], from);
    strip.trailingStart = at(sides.trailing[0], sides.trailing[1], from);
    strip.leadingEnd = at(sides.leading[0], sides.leading[1], to);
    strip.trailingEnd = at(sides.trailing[0], sides.trailing[1], to);
    strip.boundStart = 0.5 * (strip.leadingStart + strip.trailingStart);
    strip.boundEnd = 0.5 * (strip.leadingEnd + strip.trailingEnd);
    return strip;
}

// How many strips the image of a tapered box in the tube of a body is made of (one for a box that would have a strip
// inside the tube), and none for a box whose two sides have the same chord: its image between its sides is exact
// where the flow is plane.
std::size_t stripCountOf(const AeroBox& box, const BoxSides& sides, const AeroBody& body)
{
    const double firstChord = chordOf(sides, 0);
    const double secondChord = chordOf(sides, 1);
    const bool hasOneChord = std::abs(firstChord - secondChord) <= SAME_CHORD_RATIO * std::max(firstChord, secondChord);
    const std::optional<std::size_t> element = body.tubeElementAt(box.forcePoint.x());
    if (hasOneChord || !body.hasInterference() || !element)
        return 0;
    const auto fromAxis = [&body](base::Vec3 point) -> std::complex<double>
    {
        return {point.y() - body.nose.y(), point.z() - body.nose.z()};
    };
    const double nearest = std::min(std::abs(fromAxis(box.boundStart)), std::abs(fromAxis(box.boundEnd)));
    const double span = base::norm(acrossFlow(box.boundEnd - box.boundStart));
    if (!(nearest > 0.0))
        return 1;
    const double wanted = std::ceil(span / (STRIP_SHARE * nearest));
    const std::size_t count = static_cast<std::size_t>(std::clamp(wanted, 1.0, static_cast<double>(MOST_STRIPS)));
    const double halfWidth = body.tubeRadii[*element];
    for (std::size_t cut = 1; cut < count; ++cut)
    {
        const double share = static_cast<double>(cut) / static_cast<double>(count);
        const base::Vec3 end = box.boundStart + share * (box.boundEnd - box.boundStart);
        if (EllipseImage::levelOf(halfWidth, body.aspectRatio * halfWidth, fromAxis(end)) < 1.0)
            return 1;
    }
    return count;
}

// Adds to `images` the image of a box, or of a strip of one, between the image points of its two sides: the panels of
// its image vortices, whose corners are at the stations of those of the box, and its lines of doublets (an elliptic
// tube).
//
// The strength of the lines. The lines of a side are the image of its trailing vortex with the opposite vortex at
// the centre of the section (EllipseImage): the two sides together are the image of the pair only where they carry
// the same circulation. They do not at every station of a box that is swept or tapered: the circulation of a side
// grows along its own chord, and what the two sides do not share is shed between them, along the span. Half of that
// sheet is taken at each side (the rule of the trapezoid): the lines of both sides carry, at each station, the mean
// of the circulations of the two sides there. With each side on its own circulation instead, the difference stood at
// the centre of the section all along the chord: for a box from y = 1.5 to 1.75 whose chord goes from 0.25 to 0.22
// and whose leading edge is swept by half its span, beside a tube of half-width 1 half as high as wide at Mach 1.41,
// the mean flow through the tube rose to 0.033 per unit of pressure, for 0.0066 with the mean (0.0071 for the same
// box unswept), and its sum along the tube, which is nothing for an exact image, was a tenth of the sum of its size.
void addImageBetweenSides(const AeroBox& box, const AeroBody& body, SupersonicImages& images)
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
    const double longer = std::max(chordOf(sides, 0), chordOf(sides, 1));
    const bool riseTogether = std::abs(chordOf(sides, 0) - chordOf(sides, 1)) <= SAME_CHORD_RATIO * longer &&
                              std::abs(sides.leading[0].x() - sides.leading[1].x()) <= SAME_CHORD_RATIO * longer;
    for (const ImageDoublets& line : image->doublets)
        for (std::size_t side = 0; side < 2; ++side)
        {
            // Two sides that rise together are one rise; a side without chord has no circulation.
            const double chord = chordOf(sides, side);
            if ((riseTogether && side == 1) || !(chord > 0.0))
                continue;
            const double share = riseTogether ? 1.0 : 0.5;
            const double circulation = sense * share * CIRCULATION_PER_CHORD * chord;
            images.lines.push_back({line.start.y(), line.start.z(),
                                    SupersonicLineDoublets::riseOver(sides.leading[side].x(), sides.trailing[side].x()),
                                    circulation * line.alongY, circulation * line.alongZ});
        }
}

// The velocity of a line of doublets far behind its rise, at the offsets (y0, z0) from it: the plane doublet, the
// gradient of (alongY·y0 + alongZ·z0) / (2π·r²).
base::Vec3 planeDoubletVelocity(double y0, double z0, double alongY, double alongZ)
{
    const double r2 = y0 * y0 + z0 * z0;
    const double along = alongY * y0 + alongZ * z0;
    const double scale = 1.0 / (2.0 * std::numbers::pi * r2);
    return {0.0, scale * (alongY - 2.0 * y0 * along / r2), scale * (alongZ - 2.0 * z0 * along / r2)};
}

// The lines of the section of a body in the tube element `element`, with a unit strength along y or z in all.
std::vector<ImageLine> unitSectionLines(const AeroBody& body, std::size_t element, bool isAlongY,
                                        const SupersonicLineDoublets::Rise& rise)
{
    const SlenderBodyTheory::SectionLines section =
        SlenderBodyTheory::sectionLines(body.tubeRadii[element], body.aspectRatio);
    std::vector<ImageLine> lines;
    lines.reserve(section.count);
    for (std::size_t k = 0; k < section.count; ++k)
    {
        const double y = body.nose.y() + (section.isAlongZ ? 0.0 : section.places[k]);
        const double z = body.nose.z() + (section.isAlongZ ? section.places[k] : 0.0);
        lines.push_back({y, z, rise, isAlongY ? section.shares[k] : 0.0, isAlongY ? 0.0 : section.shares[k]});
    }
    return lines;
}

base::Vec3 planeVelocityOf(const std::vector<ImageLine>& lines, base::Vec3 point)
{
    base::Vec3 velocity;
    for (const ImageLine& line : lines)
        velocity =
            velocity + planeDoubletVelocity(point.y() - line.y, point.z() - line.z, line.alongY, line.alongZ);
    return velocity;
}

// The image of a tapered box is not exact where the flow is plane (its sheet of vorticity is taken by strips): far
// behind the box, a little flow is left through the tube, and its mean would be answered by every interference
// element down to the end of the tube, each with a couple on the body. Doublets of the section of the body, along
// the directions of its interference elements, are added to the image to cancel that mean: `images` holds the image
// of the box in the body, from `firstPanel` and `firstLine` on.
void closeMeanFarBehind(const AeroBox& box, const BoxSides& sides, const AeroBody& body, std::size_t element,
                        std::size_t firstPanel, std::size_t firstLine, SupersonicImages& images)
{
    constexpr double BETA = 1.0; // the plane flow does not depend on the Mach number
    const double halfWidth = body.tubeRadii[element];
    const auto fromAxis = [&body](base::Vec3 point)
    { return std::hypot(point.y() - body.nose.y(), point.z() - body.nose.z()); };
    const double reach =
        std::max(fromAxis(box.boundStart), fromAxis(box.boundEnd)) + halfWidth * std::max(1.0, body.aspectRatio);
    const double behind = std::max(sides.trailing[0].x(), sides.trailing[1].x());
    const double farStation = behind + PLANE_FLOW_RATIO * BETA * reach;
    const auto leftAt = [&](base::Vec3 point)
    {
        const base::Vec3 far{farStation, point.y(), point.z()};
        base::Vec3 velocity = ConstantPressurePanels::panelVelocity(box, far, BETA);
        for (std::size_t k = firstPanel; k < images.panels.size(); ++k)
        {
            const ImagePanel& image = images.panels[k];
            velocity = velocity + image.factor * ConstantPressurePanels::panelVelocity(image.panel, far, BETA);
        }
        for (std::size_t k = firstLine; k < images.lines.size(); ++k)
            velocity = velocity + planeDoubletVelocity(point.y() - images.lines[k].y, point.z() - images.lines[k].z,
                                                       images.lines[k].alongY, images.lines[k].alongZ);
        return velocity;
    };
    const SupersonicLineDoublets::Rise rise = SupersonicLineDoublets::riseOver(
        std::min(sides.leading[0].x(), sides.leading[1].x()), behind);
    // The directions of the interference elements of the body, and the doublets of a unit strength along each.
    std::vector<bool> alongY;
    if (body.movesAlongZ)
        alongY.push_back(false);
    if (body.movesAlongY)
        alongY.push_back(true);
    std::vector<std::vector<TubePoint>> points;
    std::vector<std::vector<ImageLine>> units;
    for (const bool isAlongY : alongY)
    {
        points.push_back(BodyInterference::tubePointsOf(body, InterferenceDof{0, element, isAlongY}));
        units.push_back(unitSectionLines(body, element, isAlongY, rise));
    }
    // The strengths s with Σ_c mean_d(unit c)·s_c = −mean_d(what is left), for one or two directions.
    const auto meanOfUnit = [&](std::size_t d, std::size_t c)
    { return meanThrough(points[d], [&](base::Vec3 point) { return planeVelocityOf(units[c], point); }); };
    std::array<double, 2> strengths{0.0, 0.0};
    if (alongY.size() == 1)
        strengths[0] = -meanThrough(points[0], leftAt) / meanOfUnit(0, 0);
    else
    {
        const double a = meanOfUnit(0, 0);
        const double b = meanOfUnit(0, 1);
        const double c = meanOfUnit(1, 0);
        const double d = meanOfUnit(1, 1);
        const double first = -meanThrough(points[0], leftAt);
        const double second = -meanThrough(points[1], leftAt);
        const double determinant = a * d - b * c;
        strengths = {(first * d - b * second) / determinant, (a * second - first * c) / determinant};
    }
    for (std::size_t c = 0; c < alongY.size(); ++c)
        for (ImageLine line : units[c])
        {
            line.alongY *= strengths[c];
            line.alongZ *= strengths[c];
            images.lines.push_back(line);
        }
}

} // namespace

void SupersonicBodies::addImage(const AeroBox& box, const AeroBody& body, SupersonicImages& images)
{
    const BoxSides sides = sidesOf(box);
    const std::size_t strips = stripCountOf(box, sides, body);
    if (strips == 0)
    {
        addImageBetweenSides(box, body, images);
        return;
    }
    const std::size_t firstPanel = images.panels.size();
    const std::size_t firstLine = images.lines.size();
    for (std::size_t strip = 0; strip < strips; ++strip)
    {
        const double from = static_cast<double>(strip) / static_cast<double>(strips);
        const double to = static_cast<double>(strip + 1) / static_cast<double>(strips);
        addImageBetweenSides(stripOf(box, sides, from, to), body, images);
    }
    const std::optional<std::size_t> element = body.tubeElementAt(box.forcePoint.x());
    if (element && (images.panels.size() > firstPanel || images.lines.size() > firstLine))
        closeMeanFarBehind(box, sides, body, *element, firstPanel, firstLine, images);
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
        // The equation of an interference element: the crossflow the strength of its doublets answers, less the
        // mean crossflow through its tube at its middle. That strength is the one of the element itself, not the
        // value of the spline at its middle (which mixes it with its two neighbours: the class comment). The
        // doublets of its own body are left out of the mean; their mirror is not.
        for (std::size_t t = 0; t < tubePoints.size(); ++t)
        {
            const std::size_t row = firstTube + t;
            if (boxes[row].groupId != boxes[j].groupId)
                continue;
            const InterferenceDof& tube = boxes.interferenceDofOf(row);
            const bool isOfItsBody = tube.body == bodyIndex;
            d(row, j) = -meanThrough(tubePoints[t], [&](base::Vec3 point) { return velocityAt(point, !isOfItsBody); });
            if (!isSlender && isOfItsBody && tube.isAlongY == isAlongY && tube.element == element)
                d(row, j) += BodyInterference::crossflowOfUnitStrength(body, tube);
        }
    }
}

} // namespace oos::aero
