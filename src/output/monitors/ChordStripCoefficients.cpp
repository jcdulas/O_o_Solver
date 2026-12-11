#include "oos/output/monitors/ChordStripCoefficients.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"

#include <algorithm>
#include <limits>
#include <optional>
#include <string>

namespace oos::output
{

namespace
{

// The flow, the x axis of the aerodynamic frame.
const base::Vec3 FLOW{1.0, 0.0, 0.0};
// The share of the chord of a box within which a corner of a box and a corner of the box behind it are one: the boxes
// of a panel share their corners to the rounding of their divisions, and two panels whose edges meet give the same
// coordinates to the rounding of their own corners.
constexpr double EDGE_MATCH_TOLERANCE = 1.0e-6;
constexpr std::size_t NONE = std::numeric_limits<std::size_t>::max();

// Whether the trailing edge of `front` is the leading edge of `back`.
bool continuesInto(const aero::AeroBox& front, const aero::AeroBox& back)
{
    const double tolerance = EDGE_MATCH_TOLERANCE * std::max(front.chord, back.chord);
    return base::norm(front.trailingStart - back.leadingStart) <= tolerance &&
           base::norm(front.trailingEnd - back.leadingEnd) <= tolerance;
}

} // namespace

ChordStripCoefficients::ChordStripCoefficients(const ChordCoefficientsDefinition& definition,
                                               const aero::AeroBoxes& boxes)
    : m_definition(definition), m_boxes(&boxes)
{
    // The boxes in the order of AeroBoxes: by panel, then span strip, then chordwise.
    std::vector<std::size_t> positions; // bounded by the boxes of the panels
    for (const std::int32_t id : definition.boxIds)
    {
        const std::optional<std::size_t> found = boxes.find(id);
        if (!found)
            throw base::SolverError(base::concatenate(
                {"MonitorChordNormalCoeffs ", definition.name, ": its panels have the box ", std::to_string(id),
                 ", which no AeroLiftingPanel1 of the model has; correct the panel IDs of the card"}));
        if (*found < boxes.liftingCount())
            positions.push_back(*found);
    }
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());

    // The strips of each panel: the boxes that follow one another chordwise.
    std::vector<std::vector<std::size_t>> runs; // bounded by the span stations of the panels
    for (const std::size_t position : positions)
    {
        if (!runs.empty() && continuesInto(boxes[runs.back().back()], boxes[position]))
            runs.back().push_back(position);
        else
            runs.push_back({position});
    }
    // A strip that ends where another begins (a control surface panel behind a wing panel) continues in it.
    std::vector<std::size_t> next(runs.size(), NONE);
    std::vector<bool> isContinuation(runs.size(), false);
    for (std::size_t a = 0; a < runs.size(); ++a)
        for (std::size_t b = 0; b < runs.size(); ++b)
            if (b != a && !isContinuation[b] && continuesInto(boxes[runs[a].back()], boxes[runs[b].front()]))
            {
                next[a] = b;
                isContinuation[b] = true;
                break;
            }
    for (std::size_t first = 0; first < runs.size(); ++first)
    {
        if (isContinuation[first])
            continue;
        ChordStrip strip;
        // At most every run once: the trailing edges lie behind the leading edges, so a chain does not loop.
        for (std::size_t run = first, count = 0; run != NONE && count < runs.size(); run = next[run], ++count)
            strip.boxes.insert(strip.boxes.end(), runs[run].begin(), runs[run].end());
        const aero::AeroBox& leading = boxes[strip.boxes.front()];
        strip.leadingEdge = 0.5 * (leading.leadingStart + leading.leadingEnd);
        for (const std::size_t position : strip.boxes)
        {
            strip.boxIds.push_back(boxes[position].id);
            strip.chord += boxes[position].chord;
            strip.area += boxes[position].area;
        }
        strip.momentPoint = strip.leadingEdge + (definition.momentChordFraction * strip.chord) * FLOW;
        m_strips.push_back(std::move(strip));
    }
}

std::vector<double> ChordStripCoefficients::coefficientsOf(std::span<const double> centerForces,
                                                           std::span<const double> centerMoments,
                                                           double dynamicPressure) const
{
    std::vector<double> coefficients; // two per strip
    coefficients.reserve(2 * m_strips.size());
    for (const ChordStrip& strip : m_strips)
    {
        double force = 0.0;
        double moment = 0.0;
        for (const std::size_t j : strip.boxes)
        {
            force += centerForces[j];
            moment += centerForces[j] * base::dot(strip.momentPoint - (*m_boxes)[j].center, FLOW) + centerMoments[j];
        }
        const double scale = dynamicPressure * strip.area;
        const bool hasScale = scale != 0.0 && strip.chord != 0.0;
        coefficients.push_back(hasScale ? force / scale : std::numeric_limits<double>::quiet_NaN());
        coefficients.push_back(hasScale ? moment / (scale * strip.chord) : std::numeric_limits<double>::quiet_NaN());
    }
    return coefficients;
}

} // namespace oos::output
