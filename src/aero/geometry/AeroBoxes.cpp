#include "oos/aero/geometry/AeroBoxes.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/errors/UnsupportedCardError.hpp"
#include "oos/input/contract/TableRole.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <string_view>
#include <utility>

namespace oos::aero
{

namespace
{

// The panels the doublet-lattice boxes come from (AeroLiftingPanel1) and the slender bodies (AeroBody2: AeroBodies);
// the others are refused.
constexpr std::string_view LIFTING_SURFACE_CARD = "AeroLiftingPanel1";
constexpr std::string_view BODY_CARD = "AeroBody2";
// The quarter chord, where the doublet line (the bound vortex) of a box lies (Albano & Rodden 1969).
constexpr double DOUBLET_LINE_CHORD_FRACTION = 0.25;
// Where the boundary condition of a panel of constant pressure is met along its chord at mid span, and the largest
// share of its size (the larger of its span and its chord) a side may leave the flow by (ConstantPressurePanels).
constexpr double SUPERSONIC_CONTROL_CHORD_FRACTION = 0.95;
constexpr double SIDE_ALONG_FLOW_TOLERANCE = 1.0e-6;

// The part of a vector across the flow (x in the aerodynamic frame).
base::Vec3 acrossFlow(base::Vec3 v)
{
    return {0.0, v.y(), v.z()};
}

// Lays a box out as a panel of constant pressure: the control point at 95 % of its chord at mid span, the force at
// the middle of that chord (its center), and the bound line, which carries the force of the box and of its images in
// the tubes of the bodies, from the middle of one side to the middle of the other. Throws SolverError for a side that
// is not along the flow or a box without span.
void layOutForSupersonicFlow(AeroBox& box)
{
    const double span = base::norm(acrossFlow(box.leadingEnd - box.leadingStart));
    const double size = std::max(span, box.chord);
    const double offFlow = std::max(base::norm(acrossFlow(box.trailingStart - box.leadingStart)),
                                    base::norm(acrossFlow(box.trailingEnd - box.leadingEnd)));
    if (!(span > 0.0) || offFlow > SIDE_ALONG_FLOW_TOLERANCE * size)
        throw base::SolverError(base::concatenate(
            {"AeroLiftingPanel1 box ", std::to_string(box.id),
             ": the supersonic method (panels of constant pressure) expects a box with a span and its two sides along "
             "the flow, the x axis of the aerodynamic coordinate system; found a span of ",
             std::to_string(span), " and a side that leaves the flow by ", std::to_string(offFlow),
             "; define the chords of the panel along the x axis of AeroStaticParams.aeroCoordId"}));
    const base::Vec3 leadingMiddle = 0.5 * (box.leadingStart + box.leadingEnd);
    const base::Vec3 trailingMiddle = 0.5 * (box.trailingStart + box.trailingEnd);
    box.controlPoint = leadingMiddle + SUPERSONIC_CONTROL_CHORD_FRACTION * (trailingMiddle - leadingMiddle);
    box.forcePoint = box.center;
    // The bound line keeps its sense, n × x: its start is on the side its quarter-chord start was on.
    const bool isTurned =
        base::dot(acrossFlow(box.boundEnd - box.boundStart), acrossFlow(box.leadingEnd - box.leadingStart)) < 0.0;
    const base::Vec3 startMiddle = 0.5 * (box.leadingStart + box.trailingStart);
    const base::Vec3 endMiddle = 0.5 * (box.leadingEnd + box.trailingEnd);
    box.boundStart = isTurned ? endMiddle : startMiddle;
    box.boundEnd = isTurned ? startMiddle : endMiddle;
}

void checkPanels(const input::ModelSnapshot& snapshot)
{
    if (!snapshot.hasTable(input::TableRole::AeroPanels))
        return;
    const base::ContractReader& panels = snapshot.aeroTable(input::TableRole::AeroPanels);
    const std::span<const std::int32_t> elementIds = panels.values<std::int32_t>("elementId");
    const base::DictionaryView types = panels.dictionaryTexts("type");
    const base::ValidityView hasBoxes = panels.validity("boxCount");
    for (std::int64_t row = 0; row < panels.rowCount(); ++row)
    {
        const std::string elementId = std::to_string(elementIds[static_cast<std::size_t>(row)]);
        if (types[row] == BODY_CARD)
            continue;
        if (types[row] != LIFTING_SURFACE_CARD)
            throw base::UnsupportedCardError(base::concatenate(
                {std::string(types[row]), " ", elementId,
                 ": expected AeroLiftingPanel1 lifting surfaces or AeroBody2 bodies (the doublet-lattice method; "
                 "Mach boxes and strip theory come later), found this panel; model the surface with "
                 "AeroLiftingPanel1 panels"}));
        if (!hasBoxes.isValid(row))
            throw base::SolverError(
                base::concatenate({"AeroLiftingPanel1 ", elementId,
                                   ": expected its boxes, found none (an AeroFactorList of its "
                                   "divisions is missing or has fewer than two "
                                   "points); add the AeroFactorList or give AeroLiftingPanel1.spanBoxCount and "
                                   "AeroLiftingPanel1.chordBoxCount"}));
    }
}

// The interference group of each panel of the model, by the ID of the panel (0 for a panel that gives none).
std::vector<std::pair<std::int32_t, std::int32_t>> panelGroups(const input::ModelSnapshot& snapshot)
{
    std::vector<std::pair<std::int32_t, std::int32_t>> groups; // bounded by the panels
    if (!snapshot.hasTable(input::TableRole::AeroPanels))
        return groups;
    const base::ContractReader& panels = snapshot.aeroTable(input::TableRole::AeroPanels);
    if (!panels.hasColumn("interferenceGroupId"))
        return groups;
    const std::span<const std::int32_t> elementIds = panels.values<std::int32_t>("elementId");
    const std::span<const std::int32_t> groupIds = panels.values<std::int32_t>("interferenceGroupId");
    const base::ValidityView hasGroup = panels.validity("interferenceGroupId");
    for (std::int64_t row = 0; row < panels.rowCount(); ++row)
        if (hasGroup.isValid(row))
            groups.emplace_back(elementIds[static_cast<std::size_t>(row)], groupIds[static_cast<std::size_t>(row)]);
    return groups;
}

std::int32_t groupOf(const std::vector<std::pair<std::int32_t, std::int32_t>>& groups, std::int32_t panelId)
{
    for (const auto& [panel, group] : groups)
        if (panel == panelId)
            return group;
    return 0;
}

} // namespace

AeroBoxes::AeroBoxes(const input::ModelSnapshot& snapshot, const AeroReference& reference, base::MemoryBudget& budget,
                     FlowRegime regime)
    : m_regime(regime)
{
    if (!snapshot.hasTable(input::TableRole::AeroBoxes))
        throw base::SolverError(
            "a static aeroelastic analysis needs the aerodynamic boxes (aeroBoxesTable of "
            "O_o_Model), and the snapshot has none; add AeroLiftingPanel1 panels to the "
            "model or take the snapshot with its aero tables");
    checkPanels(snapshot);
    const base::ContractReader& table = snapshot.aeroTable(input::TableRole::AeroBoxes);
    const auto column = [&](const char* name) { return table.values<double>(name); };
    const std::span<const std::int32_t> ids = table.values<std::int32_t>("boxId");
    const auto pointOf = [&](const char* x, const char* y, const char* z, std::size_t row)
    { return base::Vec3{column(x)[row], column(y)[row], column(z)[row]}; };
    m_bodies = AeroBodies(snapshot, reference);
    m_liftingCount = static_cast<std::size_t>(table.rowCount());
    m_boxes = base::BudgetedBuffer<AeroBox>(
        budget, m_liftingCount + m_bodies.dofs().size() + m_bodies.interferenceDofs().size(), "aerodynamic boxes");
    const base::Vec3 flow{1.0, 0.0, 0.0};
    const std::span<const std::int32_t> panelIds = table.values<std::int32_t>("elementId");
    const std::vector<std::pair<std::int32_t, std::int32_t>> groups = panelGroups(snapshot);
    for (std::size_t row = 0; row < m_liftingCount; ++row)
    {
        AeroBox box;
        box.id = ids[row];
        // Corners 1 and 2 on the inboard edge (leading, trailing), 3 and 4 on the outboard edge (trailing, leading).
        const base::Vec3 corner1 = reference.pointInAeroFrame(pointOf("corner1X", "corner1Y", "corner1Z", row));
        const base::Vec3 corner2 = reference.pointInAeroFrame(pointOf("corner2X", "corner2Y", "corner2Z", row));
        const base::Vec3 corner3 = reference.pointInAeroFrame(pointOf("corner3X", "corner3Y", "corner3Z", row));
        const base::Vec3 corner4 = reference.pointInAeroFrame(pointOf("corner4X", "corner4Y", "corner4Z", row));
        box.leadingStart = corner1;
        box.trailingStart = corner2;
        box.trailingEnd = corner3;
        box.leadingEnd = corner4;
        box.boundStart = corner1 + DOUBLET_LINE_CHORD_FRACTION * (corner2 - corner1);
        box.boundEnd = corner4 + DOUBLET_LINE_CHORD_FRACTION * (corner3 - corner4);
        box.controlPoint = reference.pointInAeroFrame(pointOf("controlX", "controlY", "controlZ", row));
        box.normal = base::normalized(reference.directionInAeroFrame(pointOf("normalX", "normalY", "normalZ", row)));
        box.forcePoint = 0.5 * (box.boundStart + box.boundEnd);
        box.center = reference.pointInAeroFrame(pointOf("centerX", "centerY", "centerZ", row));
        box.area = column("area")[row];
        box.chord = column("chord")[row];
        box.groupId = groupOf(groups, panelIds[row]);
        // The quarter-chord line along n × x: a positive Δcp then lifts the box along n (Kutta-Joukowski, F = ρ V × Γ).
        if (base::dot(box.boundEnd - box.boundStart, base::cross(box.normal, flow)) < 0.0)
            std::swap(box.boundStart, box.boundEnd);
        if (regime == FlowRegime::Supersonic)
            layOutForSupersonicFlow(box);
        m_boxes[row] = box;
    }
    // The slender degrees of freedom of the bodies, as boxes of area 1 at the middle of their elements.
    for (std::size_t d = 0; d < m_bodies.dofs().size(); ++d)
    {
        const SlenderDof& dof = m_bodies.dofs()[d];
        const AeroBody& body = m_bodies.bodyOf(dof);
        AeroBox box;
        box.id = body.id + static_cast<std::int32_t>(dof.element);
        box.center = {0.5 * (body.stations[dof.element] + body.stations[dof.element + 1]), body.nose.y(),
                      body.nose.z()};
        box.boundStart = box.center;
        box.boundEnd = box.center;
        box.controlPoint = box.center;
        box.forcePoint = box.center;
        box.normal = dof.isAlongY ? base::Vec3{0.0, 1.0, 0.0} : base::Vec3{0.0, 0.0, 1.0};
        box.area = 1.0;
        box.chord = body.stations[dof.element + 1] - body.stations[dof.element];
        box.groupId = body.groupId;
        m_boxes[m_liftingCount + d] = box;
    }
    // The interference elements, as boxes without a normal at the middle of their elements.
    for (std::size_t t = 0; t < m_bodies.interferenceDofs().size(); ++t)
    {
        const InterferenceDof& dof = m_bodies.interferenceDofs()[t];
        const AeroBody& body = m_bodies.bodies()[dof.body];
        AeroBox box;
        box.id = body.id + static_cast<std::int32_t>(body.elementCount() + dof.element);
        box.center = {0.5 * (body.tubeStations[dof.element] + body.tubeStations[dof.element + 1]), body.nose.y(),
                      body.nose.z()};
        box.boundStart = box.center;
        box.boundEnd = box.center;
        box.controlPoint = box.center;
        box.forcePoint = box.center;
        box.area = 1.0;
        box.chord = body.tubeStations[dof.element + 1] - body.tubeStations[dof.element];
        box.groupId = body.groupId;
        m_boxes[firstInterferenceBox() + t] = box;
    }
}

AeroBoxes::AeroBoxes(std::span<const AeroBox> boxes, base::MemoryBudget& budget, FlowRegime regime)
    : m_boxes(budget, boxes.size(), "aerodynamic boxes"), m_liftingCount(boxes.size()), m_regime(regime)
{
    std::copy(boxes.begin(), boxes.end(), m_boxes.data());
}

std::optional<std::size_t> AeroBoxes::find(std::int32_t id) const
{
    for (std::size_t i = 0; i < m_boxes.size(); ++i)
        if (m_boxes[i].id == id)
            return i;
    return std::nullopt;
}

std::vector<std::size_t> AeroBoxes::findAll(std::int32_t id) const
{
    std::vector<std::size_t> places;
    for (std::size_t i = 0; i < m_boxes.size(); ++i)
        if (m_boxes[i].id == id)
            places.push_back(i);
    return places;
}

double AeroBoxes::projectedAreaOf(std::size_t box) const noexcept
{
    const SlenderDof& dof = slenderDofOf(box);
    const AeroBody& body = m_bodies.bodyOf(dof);
    // The section is an ellipse of half-width a (along y) and half-height AR·a (along z): seen along z it is 2a wide,
    // seen along y 2·AR·a high.
    const double extent = 2.0 * body.halfWidthOf(dof.element) * (dof.isAlongY ? body.aspectRatio : 1.0);
    return m_boxes[box].chord * extent;
}

} // namespace oos::aero
