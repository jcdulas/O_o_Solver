#include "oos/aero/supersonic/SupersonicBodies.hpp"

#include "oos/aero/dlm/EllipseImage.hpp"
#include "oos/aero/dlm/SlenderBodyTheory.hpp"
#include "oos/aero/supersonic/InterferenceSheet.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <optional>
#include <span>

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

// The lift of a body up to the station x over q is 2·∮ (φ / U)·(e·n) ds over its section: the linearised pressure
// −2·q·φ_x / U summed along it, from where nothing has reached it yet.
constexpr double LIFT_FACTOR = 2.0;
// A body whose last station is behind the end of its tube by less than this share of its length ends with it.
constexpr double SAME_STATION_RATIO = 1.0e-9;

// The flow of a column of the bodies per unit of its unknown: a slender element (doublets on the lines of its
// section, of minus the strength of a unit angle: its unknown is its normalwash) or an interference element (the sheet
// of sources on its wall: InterferenceSheet).
struct ColumnFlow
{
    std::size_t body = 0;
    std::size_t element = 0;
    bool isAlongY = false;
    bool isSheet = false;
    const AeroBody* of = nullptr;
    SupersonicLineDoublets::ElementSpline spline{};
    double halfWidth = 0.0;                     // of a slender element
    double strength = 0.0;                      // of a slender element, per unit of its unknown
    std::vector<InterferenceSheet::Line> lines; // of a sheet, bounded by the angles of its element

    // The velocity over U at `point`. `isOfItsBody`: the point is on the wall of the body of the column, where the
    // doublets of a slender element are left out (their mirrors kept) and the lines of a sheet through the point too;
    // without `withSheetItself`, the copies of a sheet in the mirrors alone.
    [[nodiscard]] base::Vec3 velocity(base::Vec3 point, bool isOfItsBody, double beta, SymmetryKeys keys,
                                      bool withSheetItself = true) const
    {
        if (isSheet)
            return InterferenceSheet::velocity(*of, lines, spline, point, beta, keys, isOfItsBody, withSheetItself);
        return strength * SupersonicLineDoublets::sectionVelocity(*of, halfWidth, spline, isAlongY, point, beta, keys,
                                                                  !isOfItsBody);
    }
    // The potential over U at `point`, with the same doublets left out.
    [[nodiscard]] double potential(base::Vec3 point, bool isOfItsBody, double beta, SymmetryKeys keys) const
    {
        if (isSheet)
            return InterferenceSheet::potential(*of, lines, spline, point, beta, keys);
        return strength * SupersonicLineDoublets::sectionPotential(*of, halfWidth, spline, isAlongY, point, beta, keys,
                                                                   !isOfItsBody);
    }
};

ColumnFlow columnFlowOf(const AeroBoxes& boxes, std::size_t j, base::MemoryBudget& budget)
{
    ColumnFlow column;
    column.isSheet = j >= boxes.firstInterferenceBox();
    if (column.isSheet)
    {
        const InterferenceDof& dof = boxes.interferenceDofOf(j);
        column.body = dof.body;
        column.element = dof.element;
        column.isAlongY = dof.isAlongY;
    }
    else
    {
        const SlenderDof& dof = boxes.slenderDofOf(j);
        column.body = dof.body;
        column.element = dof.element;
        column.isAlongY = dof.isAlongY;
    }
    column.of = &boxes.bodies().bodies()[column.body];
    const AeroBody& body = *column.of;
    column.spline =
        SupersonicLineDoublets::elementSpline(column.isSheet ? body.tubeStations : body.stations, column.element);
    if (column.isSheet)
        column.lines = InterferenceSheet::linesOf(body, boxes.interferenceDofOf(j), budget);
    else
    {
        column.halfWidth = body.halfWidthOf(column.element);
        column.strength = -SlenderBodyTheory::sectionStrength(column.halfWidth, body.aspectRatio, column.isAlongY);
    }
    return column;
}

// The force and the moment on the slender elements of the body `b`, along z or y, of the lift of the column `j` read
// along its tube (`values`: up to the middle of each element of the tube, per unit force of the unknown). The lift is
// nothing at the start of the tube and linear between the middles; from the last middle it stays. A body that goes on
// behind its tube takes there what the plane flow far behind still gives (`plane` less the last value), so that the
// whole is the lift the images carry over (BodyInterference); a body that ends with its tube does not: what has not
// reached it by its end goes by. Each slender element takes the lift that comes along its length and its moment
// about its middle, on the slope (a force behind the middle turns it nose down).
void addLiftTerms(const AeroBoxes& boxes, std::size_t b, bool isAlongY, std::span<const double> values, double plane,
                  std::size_t j, std::vector<WeightTerm>& terms)
{
    const AeroBody& body = boxes.bodies().bodies()[b];
    const std::size_t elements = body.elementCount();
    std::vector<std::array<double, 2>> loads(elements, {0.0, 0.0}); // force and moment, bounded by the elements
    const auto middleOf = [&](std::size_t e) { return 0.5 * (body.stations[e] + body.stations[e + 1]); };
    // The element whose length holds x, the first and the last reaching ahead of the body and behind it; at a
    // station, the element behind it.
    const auto elementFrom = [&](double x)
    {
        std::size_t e = 0;
        while (e + 1 < elements && x >= body.stations[e + 1])
            ++e;
        return e;
    };
    // A piece of lift growing evenly from v1 at x1 to v2 at x2, over the elements it crosses.
    const auto addPiece = [&](double x1, double v1, double x2, double v2)
    {
        if (!(x2 > x1) || v1 == v2)
            return;
        const double slope = (v2 - v1) / (x2 - x1);
        for (double from = x1; from < x2;)
        {
            const std::size_t e = elementFrom(from);
            const double to = e + 1 < elements ? std::min(x2, body.stations[e + 1]) : x2;
            const double middle = middleOf(e);
            loads[e][0] += slope * (to - from);
            loads[e][1] += 0.5 * slope * ((to - middle) * (to - middle) - (from - middle) * (from - middle));
            from = to;
        }
    };
    const std::size_t count = values.size();
    const auto tubeMiddleOf = [&](std::size_t k) { return 0.5 * (body.tubeStations[k] + body.tubeStations[k + 1]); };
    addPiece(body.tubeStations.front(), 0.0, tubeMiddleOf(0), values[0]);
    for (std::size_t k = 0; k + 1 < count; ++k)
        addPiece(tubeMiddleOf(k), values[k], tubeMiddleOf(k + 1), values[k + 1]);
    const double end = body.tubeStations.back();
    const double length = body.stations.back() - body.stations.front();
    if (body.stations.back() > end + SAME_STATION_RATIO * length)
    {
        const std::size_t atEnd = body.elementAt(end);
        loads[atEnd][0] += plane - values[count - 1];
        loads[atEnd][1] += (plane - values[count - 1]) * (end - middleOf(atEnd));
    }
    const std::size_t lifting = boxes.liftingCount();
    const AeroBodies& bodies = boxes.bodies();
    for (std::size_t e = 0; e < elements; ++e)
    {
        if (loads[e][0] == 0.0 && loads[e][1] == 0.0)
            continue;
        const std::size_t target = lifting + bodies.indexOf(SlenderDof{b, 0, isAlongY}, e);
        terms.push_back({2 * target, 2 * j, loads[e][0]});
        terms.push_back({2 * target + 1, 2 * j, loads[e][1]});
    }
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

SupersonicImages SupersonicBodies::imagesOf(const AeroBoxes& boxes, std::size_t box, SymmetryKeys keys)
{
    SupersonicImages images;
    for (const AeroBody& body : boxes.bodies().bodies())
    {
        addImage(boxes[box], body, images);
        for (const PlaneMirror& mirror : SlenderBodyTheory::mirrorsOf(body, keys))
            addImage(boxes[box], SlenderBodyTheory::mirroredBody(body, mirror), images);
    }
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
                                     double beta, SymmetryKeys keys, linalg::DenseMatrix& d,
                                     base::MemoryBudget& budget)
{
    const std::size_t lifting = boxes.liftingCount();
    const std::size_t firstTube = boxes.firstInterferenceBox();
    for (std::size_t j = lifting; j < boxes.size(); ++j)
    {
        const ColumnFlow column = columnFlowOf(boxes, j, budget);
        if (j < firstTube)
            d(j, j) = 1.0;
        // The velocity is more onset flow at a box: its row gains n·v / U (DoubletLatticeSteady).
        for (std::size_t i = 0; i < lifting; ++i)
            if (boxes[i].groupId == boxes[j].groupId)
                d(i, j) = base::dot(boxes[i].normal, column.velocity(boxes[i].controlPoint, false, beta, keys));
        // The equation of an interference element: the mean flow through its tube at its middle, of everything but the
        // doublets of the slender elements of its own body, is nothing (minus that mean, as the boxes write it in
        // ConstantPressurePanels). The sheet of its own body acts on the points of its wall by its jump there, for the
        // strength of the element itself (not the value of the spline at its middle, which mixes it with its two
        // neighbours: the class comment), and by its lines elsewhere; the elements of its own sheet behind it do not
        // act on it, so that nothing acts ahead of a Mach cone (their copies in the mirrors do, as another body would).
        for (std::size_t t = 0; t < tubePoints.size(); ++t)
        {
            const std::size_t row = firstTube + t;
            if (boxes[row].groupId != boxes[j].groupId)
                continue;
            const InterferenceDof& tube = boxes.interferenceDofOf(row);
            const bool isOfItsBody = tube.body == column.body;
            const bool isBehind = column.isSheet && isOfItsBody && column.element > tube.element;
            double mean = meanThrough(tubePoints[t], [&](base::Vec3 point)
                                      { return column.velocity(point, isOfItsBody, beta, keys, !isBehind); });
            if (column.isSheet && isOfItsBody && column.element == tube.element)
                for (std::size_t k = 0; k < tubePoints[t].size(); ++k)
                    mean += tubePoints[t][k].weight * column.lines[k].local;
            d(row, j) = -mean;
        }
    }
}

std::vector<WeightTerm> SupersonicBodies::forceTerms(const AeroBoxes& boxes, double mach, SymmetryKeys keys,
                                                     base::MemoryBudget& budget)
{
    const AeroBodies& bodies = boxes.bodies();
    const double beta = std::sqrt(mach * mach - 1.0);
    const std::size_t lifting = boxes.liftingCount();
    // The sums of the lift: one for each element of each tube in each direction its body moves, read at the points
    // of the middle of the element, with the weight 2·ds·(e·n) times the share of the loads the model carries.
    struct LiftSum
    {
        std::size_t body = 0;
        bool isAlongY = false;
        std::size_t element = 0;
    };
    std::vector<LiftSum> sums;                                       // bounded by the interference elements
    std::vector<ConstantPressurePanels::PotentialSample> samples; // bounded by their points
    for (std::size_t b = 0; b < bodies.bodies().size(); ++b)
    {
        const AeroBody& body = bodies.bodies()[b];
        if (!body.hasInterference())
            continue;
        const double share = SlenderBodyTheory::loadShareOf(body, keys);
        for (const bool isAlongY : {false, true})
        {
            if (isAlongY ? !body.movesAlongY : !body.movesAlongZ)
                continue;
            for (std::size_t element = 0; element < body.tubeElementCount(); ++element)
            {
                for (const TubePoint& point : BodyInterference::tubePointsOf(body, {b, element, isAlongY}))
                {
                    const double along = isAlongY ? point.normal.y() : point.normal.z();
                    samples.push_back({point.point, sums.size(), LIFT_FACTOR * share * point.arc * along,
                                       body.groupId});
                }
                sums.push_back({b, isAlongY, element});
            }
        }
    }
    if (sums.empty())
        return {};
    // L (sums × unknowns): the lift up to the middle of each element per unit force of each unknown (the force of a
    // lifting box, q·Δcp·A; that of a slender or an interference element, q times its unknown).
    linalg::DenseMatrix lift(budget, sums.size(), boxes.size(), "lift of the bodies along their tubes");
    {
        const linalg::DenseMatrix ofBoxes = ConstantPressurePanels::potentialSums(
            boxes, samples, sums.size(), mach, keys.xz, keys.xy, budget);
        for (std::size_t s = 0; s < sums.size(); ++s)
            for (std::size_t j = 0; j < lifting; ++j)
                lift(s, j) = ofBoxes(s, j) / boxes[j].area;
    }
    for (std::size_t j = lifting; j < boxes.size(); ++j)
    {
        const ColumnFlow column = columnFlowOf(boxes, j, budget);
        for (const ConstantPressurePanels::PotentialSample& sample : samples)
        {
            if (sample.groupId != boxes[j].groupId)
                continue;
            // The doublets of the slender elements of a body are left out of its own lift, as out of its tube
            // equation: the slender body theory gives their forces.
            const bool isOfItsBody = sums[sample.sum].body == column.body;
            lift(sample.sum, j) += sample.weight * column.potential(sample.point, isOfItsBody, beta, keys);
        }
    }
    // The plane flow far behind: what the images of each box carry over to each body, which the lift that has not
    // come along the tube by its end comes to.
    std::vector<std::vector<std::array<double, 2>>> carried(
        bodies.bodies().size(), std::vector<std::array<double, 2>>(lifting, {0.0, 0.0})); // [body][box]{z, y}
    for (const BodyInterference::CarriedForce& force : BodyInterference::carriedForces(boxes, keys))
    {
        carried[force.body][force.box][0] += force.alongZ;
        carried[force.body][force.box][1] += force.alongY;
    }
    std::vector<WeightTerm> terms;
    std::size_t first = 0;
    while (first < sums.size())
    {
        // The elements of one tube in one direction.
        std::size_t last = first;
        while (last + 1 < sums.size() && sums[last + 1].body == sums[first].body &&
               sums[last + 1].isAlongY == sums[first].isAlongY)
            ++last;
        const std::size_t b = sums[first].body;
        const bool isAlongY = sums[first].isAlongY;
        for (std::size_t j = 0; j < boxes.size(); ++j)
        {
            std::vector<double> values; // the lift up to the middle of each element, bounded by them
            for (std::size_t s = first; s <= last; ++s)
                values.push_back(lift(s, j));
            const double plane = j < lifting ? carried[b][j][isAlongY ? 1 : 0] : 0.0;
            addLiftTerms(boxes, b, isAlongY, values, plane, j, terms);
        }
        first = last + 1;
    }
    return terms;
}

} // namespace oos::aero
