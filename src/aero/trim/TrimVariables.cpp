#include "oos/aero/trim/TrimVariables.hpp"

#include "oos/aero/trim/TrimCase.hpp"
#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/SolverError.hpp"
#include "oos/base/math/TableInterpolation.hpp"
#include "oos/input/contract/TableRole.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace oos::aero
{

namespace
{

// The rigid-body variables of AERODYNAMIC_RIGID_BODY_LABELS, one by one.
constexpr std::string_view ANGLE_OF_ATTACK = AERODYNAMIC_RIGID_BODY_LABELS[0];
constexpr std::string_view SIDE_SLIP = AERODYNAMIC_RIGID_BODY_LABELS[1];
constexpr std::string_view ROLL_RATE = AERODYNAMIC_RIGID_BODY_LABELS[2];
constexpr std::string_view PITCH_RATE = AERODYNAMIC_RIGID_BODY_LABELS[3];
constexpr std::string_view YAW_RATE = AERODYNAMIC_RIGID_BODY_LABELS[4];
const base::Vec3 FLOW{1.0, 0.0, 0.0};

// The box IDs of an AeroBoxList of the snapshot (its THRU runs expanded), sorted; nothing when the snapshot does not
// have the list.
std::optional<std::vector<std::int32_t>> boxListItems(const input::ModelSnapshot& snapshot, std::int32_t listId)
{
    const input::CardTable* table = snapshot.findAeroCardTable("AeroBoxList");
    if (table == nullptr)
        return std::nullopt;
    const std::span<const std::int32_t> ids = table->ids();
    const auto found = std::find(ids.begin(), ids.end(), listId);
    if (found == ids.end())
        return std::nullopt;
    const auto row = static_cast<std::int64_t>(found - ids.begin());
    const base::NestedListView<std::int32_t> runs = table->reader().nestedLists<std::int32_t>("runs");
    std::vector<std::int32_t> items;
    for (std::int64_t k = 0; k < runs.itemCount(row); ++k)
    {
        const std::span<const std::int32_t> run = runs.item(row, k);
        for (std::int32_t id = run[0]; id <= run[1]; ++id)
            items.push_back(id);
    }
    std::sort(items.begin(), items.end());
    return items;
}

// The card of the tables of the position limits, and the code of a logarithmic axis on it (TableAxis of O_o_Model).
constexpr const char* LIMIT_TABLE_CARD = "TableDynamic";
constexpr std::uint8_t LOG_AXIS = 1;

// The table of a position limit of the AeroControlSurface `label`: the TableDynamic `tableId` of the snapshot
// (`field` names the limit in the messages). Throws SolverError when the snapshot has no such table: this version
// reads the limits of a TableDynamic only.
TrimVariables::LimitTable limitTableOf(const input::ModelSnapshot& snapshot, std::int32_t tableId,
                                       const std::string& label, const char* field)
{
    const input::CardTable* table = snapshot.findAeroCardTable(LIMIT_TABLE_CARD);
    const std::span<const std::int32_t> ids = table != nullptr ? table->ids() : std::span<const std::int32_t>{};
    const auto found = std::find(ids.begin(), ids.end(), tableId);
    if (found == ids.end())
        throw base::SolverError(base::concatenate(
            {"AeroControlSurface ", label, ": expected the TableDynamic ", std::to_string(tableId), " of its ", field,
             " among the card tables of the model, found none; a table of a position limit is a "
             "TableDynamic in this version: add the card, or give the limit as a value"}));
    const auto row = static_cast<std::size_t>(found - ids.begin());
    const base::ContractReader& reader = table->reader();
    TrimVariables::LimitTable limit;
    limit.id = tableId;
    const std::span<const double> pressures = reader.lists<double>("x")[static_cast<std::int64_t>(row)];
    const std::span<const double> limits = reader.lists<double>("y")[static_cast<std::int64_t>(row)];
    limit.pressures.assign(pressures.begin(), pressures.end());
    limit.limits.assign(limits.begin(), limits.end());
    limit.isLogPressure = reader.values<std::uint8_t>("xAxisKind", base::NullPolicy::Allow)[row] == LOG_AXIS;
    limit.isLogLimit = reader.values<std::uint8_t>("yAxisKind", base::NullPolicy::Allow)[row] == LOG_AXIS;
    return limit;
}

// The hinge line of a component of an AeroControlSurface: the y axis of its rectangular system `frameId` (`field`
// names it in the messages), in the aerodynamic frame, and its origin.
struct HingeLine
{
    base::Vec3 direction;
    base::Vec3 origin;
};

HingeLine hingeLineOf(const input::ModelSnapshot& snapshot, const AeroReference& reference, std::int32_t frameId,
                      const std::string& label, const char* field)
{
    const std::string card = base::concatenate({"AeroControlSurface AeroControlSurface.", field});
    const input::CoordinateFrame frame = frameOf(snapshot, frameId, card.c_str());
    if (frame.kind != input::CoordinateFrame::Kind::Rectangular)
        throw base::SolverError(base::concatenate(
            {"AeroControlSurface ", label, ": expected a rectangular AeroControlSurface.", field,
             " (its y axis is the hinge line), found a cylindrical or spherical system; use a RectFrameByPoints"}));
    return {base::normalized(reference.directionInAeroFrame(
                base::Vec3{frame.axes(0, 1), frame.axes(1, 1), frame.axes(2, 1)})),
            reference.pointInAeroFrame(frame.origin)};
}

bool isAerodynamicRigidBody(std::string_view label)
{
    return std::find(AERODYNAMIC_RIGID_BODY_LABELS.begin(), AERODYNAMIC_RIGID_BODY_LABELS.end(), label) !=
           AERODYNAMIC_RIGID_BODY_LABELS.end();
}

} // namespace

std::pair<double, double> TrimVariables::ControlSurface::positionLimitsAt(double dynamicPressure) const
{
    const auto valueOf = [&](const std::optional<LimitTable>& limitTable, double constant)
    {
        if (!limitTable)
            return constant;
        std::string problem;
        const std::optional<double> value =
            base::interpolatedTable(limitTable->pressures, limitTable->limits, dynamicPressure,
                                    limitTable->isLogPressure, limitTable->isLogLimit, problem);
        if (!value)
            throw base::SolverError(
                base::concatenate({"AeroControlSurface ", label, ": the TableDynamic ", std::to_string(limitTable->id),
                                   " of a position limit has no value at the dynamic pressure ",
                                   std::to_string(dynamicPressure), ": ", problem}));
        return *value;
    };
    return {valueOf(positionLowerTable, positionLower), valueOf(positionUpperTable, positionUpper)};
}

TrimVariables::TrimVariables(const input::ModelSnapshot& snapshot, const AeroReference& reference,
                             const AeroBoxes& boxes)
    : m_boxes(&boxes), m_reference(reference)
{
    if (snapshot.hasTable(input::TableRole::ControlSurfaces))
    {
        const base::ContractReader& table = snapshot.aeroTable(input::TableRole::ControlSurfaces);
        const base::Utf8View labels = table.texts("label");
        const std::span<const std::int32_t> frameIds = table.values<std::int32_t>("frameId1");
        const std::span<const double> effectiveness = table.values<double>("effectiveness", base::NullPolicy::Allow);
        const base::ValidityView hasEffectiveness = table.validity("effectiveness");
        const bool hasReferences = table.hasColumn("refChord") && table.hasColumn("refArea");
        const std::span<const double> chords =
            hasReferences ? table.values<double>("refChord", base::NullPolicy::Allow) : std::span<const double>{};
        const std::span<const double> areas =
            hasReferences ? table.values<double>("refArea", base::NullPolicy::Allow) : std::span<const double>{};
        const base::ValidityView hasChord = hasReferences ? table.validity("refChord") : base::ValidityView{};
        const base::ValidityView hasArea = hasReferences ? table.validity("refArea") : base::ValidityView{};
        const std::span<const std::int32_t> ids = table.values<std::int32_t>("id");
        // A limit column, or nothing for a table without it.
        const auto limitColumn = [&](const char* name)
        {
            return table.hasColumn(name) ? table.values<double>(name, base::NullPolicy::Allow)
                                         : std::span<const double>{};
        };
        const auto limitValidity = [&](const char* name)
        { return table.hasColumn(name) ? table.validity(name) : base::ValidityView{}; };
        const std::span<const double> lowerPositions = limitColumn("positionLower");
        const std::span<const double> upperPositions = limitColumn("positionUpper");
        const std::span<const double> lowerMoments = limitColumn("hingeMomentLower");
        const std::span<const double> upperMoments = limitColumn("hingeMomentUpper");
        const base::ValidityView hasLowerPosition = limitValidity("positionLower");
        const base::ValidityView hasUpperPosition = limitValidity("positionUpper");
        const base::ValidityView hasLowerMoment = limitValidity("hingeMomentLower");
        const base::ValidityView hasUpperMoment = limitValidity("hingeMomentUpper");
        // The IDs of the tables of the position limits (TQLLIM, TQULIM), in the tables that give them; 0 for none.
        const auto tableIdOf = [&](const char* name, std::int64_t row) -> std::int32_t
        {
            if (!table.hasColumn(name) || !table.validity(name).isValid(row))
                return 0;
            return table.values<std::int32_t>(name, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
        };
        // A value of a limit column when the row has one (a NaN, O_o_Model's blank real, counts as none).
        const auto limitOf = [](std::span<const double> column, const base::ValidityView& validity,
                                std::int64_t row) -> std::optional<double>
        {
            if (column.empty() || !validity.isValid(row) || std::isnan(column[static_cast<std::size_t>(row)]))
                return std::nullopt;
            return column[static_cast<std::size_t>(row)];
        };
        const base::ValidityView hasSecond = table.validity("aeroListId2");
        const std::span<const std::int32_t> secondFrames =
            table.values<std::int32_t>("frameId2", base::NullPolicy::Allow);
        const std::span<const std::int32_t> secondLists =
            table.values<std::int32_t>("aeroListId2", base::NullPolicy::Allow);
        const base::ListView<std::int32_t> boxIds = table.lists<std::int32_t>("boxes", base::NullPolicy::Allow);
        const base::ValidityView hasBoxes = table.validity("boxes");
        // The structural grid points of the components (AeroControlSurfaceNodes), in the tables that give them.
        const bool hasNodes = table.hasColumn("structureNodes1") && table.hasColumn("structureNodes2") &&
                              table.hasColumn("structureNodeCount");
        const auto nodeLists = [&](const char* name)
        { return hasNodes ? table.lists<std::int32_t>(name) : base::ListView<std::int32_t>{}; };
        const base::ListView<std::int32_t> firstNodes = nodeLists("structureNodes1");
        const base::ListView<std::int32_t> secondNodes = nodeLists("structureNodes2");
        const base::ValidityView hasNodeCount = hasNodes ? table.validity("structureNodeCount") : base::ValidityView{};
        for (std::int64_t row = 0; row < table.rowCount(); ++row)
        {
            const auto index = static_cast<std::size_t>(row);
            ControlSurface surface;
            surface.id = ids[index];
            surface.frameId1 = frameIds[index];
            if (table.hasColumn("aeroListId1"))
                surface.aeroListId1 = table.values<std::int32_t>("aeroListId1", base::NullPolicy::Allow)[index];
            surface.label = std::string(labels[row]);
            surface.positionLower = limitOf(lowerPositions, hasLowerPosition, row).value_or(-DEFAULT_POSITION_LIMIT);
            surface.positionUpper = limitOf(upperPositions, hasUpperPosition, row).value_or(DEFAULT_POSITION_LIMIT);
            surface.hingeMomentLower = limitOf(lowerMoments, hasLowerMoment, row);
            surface.hingeMomentUpper = limitOf(upperMoments, hasUpperMoment, row);
            if (const std::int32_t tableId = tableIdOf("positionLowerTableId", row); tableId != 0)
                surface.positionLowerTable =
                    limitTableOf(snapshot, tableId, surface.label, "lower position limit (lowerLimitTableId)");
            if (const std::int32_t tableId = tableIdOf("positionUpperTableId", row); tableId != 0)
                surface.positionUpperTable =
                    limitTableOf(snapshot, tableId, surface.label, "upper position limit (upperLimitTableId)");
            const HingeLine firstLine = hingeLineOf(snapshot, reference, frameIds[index], surface.label, "frameId1");
            surface.hinge = firstLine.direction;
            surface.hingeOrigin = firstLine.origin;
            // The second component: the boxes of its own list, which turn about the hinge line of its own system.
            std::vector<std::int32_t> secondItems;
            if (hasSecond.isValid(row) && secondLists[index] != 0)
            {
                surface.frameId2 = secondFrames[index];
                surface.aeroListId2 = secondLists[index];
                const HingeLine secondLine =
                    hingeLineOf(snapshot, reference, surface.frameId2, surface.label, "frameId2");
                surface.secondHinge = secondLine.direction;
                surface.secondHingeOrigin = secondLine.origin;
                std::optional<std::vector<std::int32_t>> items = boxListItems(snapshot, surface.aeroListId2);
                if (!items)
                    throw base::SolverError(base::concatenate(
                        {"AeroControlSurface ", surface.label, ": expected the AeroBoxList ",
                         std::to_string(surface.aeroListId2),
                         " of its second component (AeroControlSurface.boxListId2) among the card tables of the "
                         "model, found none; add the AeroBoxList card"}));
                secondItems = std::move(*items);
                if (surface.aeroListId1 != 0)
                    if (const auto firstItems = boxListItems(snapshot, surface.aeroListId1))
                        for (const std::int32_t id : *firstItems)
                            if (std::binary_search(secondItems.begin(), secondItems.end(), id))
                                throw base::SolverError(base::concatenate(
                                    {"AeroControlSurface ", surface.label, ": box ", std::to_string(id),
                                     " is in the lists of both components (AeroControlSurface.boxListId1 and "
                                     "boxListId2), which turn about different hinge lines; keep it in one"}));
            }
            surface.effectiveness = hasEffectiveness.isValid(row) ? effectiveness[index] : 1.0;
            // AeroControlSurface: CREFC and CREFS default to 1.0.
            if (hasReferences && hasChord.isValid(row))
                surface.referenceChord = chords[index];
            if (hasReferences && hasArea.isValid(row))
                surface.referenceArea = areas[index];
            if (hasNodes)
            {
                const std::span<const std::int32_t> first = firstNodes[row];
                const std::span<const std::int32_t> second = secondNodes[row];
                surface.structureNodes1.assign(first.begin(), first.end());
                surface.structureNodes2.assign(second.begin(), second.end());
                surface.hasAllStructureNodes = hasNodeCount.isValid(row);
            }
            surface.structureSetId1 = tableIdOf("structureSetId1", row);
            surface.structureSetId2 = tableIdOf("structureSetId2", row);
            // The boxes of the first component, then those of the second.
            for (const bool ofSecond : {false, true})
            {
                if (ofSecond)
                    surface.secondBegin = surface.boxes.size();
                if (!hasBoxes.isValid(row))
                    continue;
                for (const std::int32_t id : boxIds[row])
                    if (std::binary_search(secondItems.begin(), secondItems.end(), id) == ofSecond)
                        if (const std::optional<std::size_t> box = boxes.find(id))
                            surface.boxes.push_back(*box);
            }
            m_variables.push_back({surface.label, true});
            m_surfaces.push_back(std::move(surface));
        }
    }
    // The rigid-body variables the model declares (AeroRigidTrimVariable, in the trim cases), all of them without a
    // TRIM.
    std::vector<std::string> declared;
    if (snapshot.hasTable(input::TableRole::TrimCases))
    {
        const base::ContractReader& table = snapshot.aeroTable(input::TableRole::TrimCases);
        const base::Utf8View labels = table.texts("variable");
        for (std::int64_t row = 0; row < table.rowCount(); ++row)
        {
            std::string label = std::string(labels[row]);
            if (isAerodynamicRigidBody(label) && std::find(declared.begin(), declared.end(), label) == declared.end())
                declared.push_back(std::move(label));
        }
    }
    for (const std::string_view label : AERODYNAMIC_RIGID_BODY_LABELS)
        if (declared.empty() || std::find(declared.begin(), declared.end(), label) != declared.end())
            m_variables.push_back({std::string(label), false});
    // The AeroRigidTrimVariable and AeroController IDs, for the results (they give the trim variables by ID, and the
    // design responses name them so).
    for (const char* card : {"AeroRigidTrimVariable", "AeroController"})
        if (const input::CardTable* declarations = snapshot.findAeroCardTable(card))
        {
            const base::ContractReader& reader = declarations->reader();
            if (!reader.hasColumn("id") || !reader.hasColumn("label"))
                continue;
            const std::span<const std::int32_t> ids = reader.values<std::int32_t>("id");
            const base::Utf8View labels = reader.texts("label");
            for (std::int64_t row = 0; row < reader.rowCount(); ++row)
                m_statisticIds.emplace_back(std::string(labels[row]), ids[static_cast<std::size_t>(row)]);
        }
}

std::int32_t TrimVariables::idOf(std::string_view label) const
{
    for (const ControlSurface& surface : m_surfaces)
        if (surface.label == label)
            return surface.id;
    for (const auto& [name, id] : m_statisticIds)
        if (name == label)
            return id;
    return 0;
}

void TrimVariables::normalwashOf(std::string_view labelName, std::span<double> normalwash) const
{
    const std::string label = std::string(labelName);
    const AeroBoxes& boxes = *m_boxes;
    if (normalwash.size() != boxes.size())
        throw std::invalid_argument(
            base::concatenate({"TrimVariables::normalwashOf: expected one value per box (",
                               std::to_string(boxes.size()), "), found ", std::to_string(normalwash.size())}));
    std::fill(normalwash.begin(), normalwash.end(), 0.0);
    for (const ControlSurface& surface : m_surfaces)
    {
        if (surface.label != label)
            continue;
        for (std::size_t position = 0; position < surface.boxes.size(); ++position)
        {
            const std::size_t box = surface.boxes[position];
            const base::Vec3 axis = base::cross(FLOW, surface.hingeAt(position));
            normalwash[box] = -surface.effectiveness * base::dot(axis, boxes[box].normal);
        }
        return;
    }
    if (label == ANGLE_OF_ATTACK || label == SIDE_SLIP)
    {
        for (std::size_t j = 0; j < boxes.size(); ++j)
            normalwash[j] = label == ANGLE_OF_ATTACK ? -boxes[j].normal.z() : boxes[j].normal.y();
        return;
    }
    // ω / V of a unit rate about the reference axes, in the aerodynamic frame.
    base::Vec3 rateInReference;
    if (label == ROLL_RATE)
        rateInReference = {2.0 / m_reference.span, 0.0, 0.0};
    else if (label == PITCH_RATE)
        rateInReference = {0.0, 2.0 / m_reference.chord, 0.0};
    else if (label == YAW_RATE)
        rateInReference = {0.0, 0.0, 2.0 / m_reference.span};
    else
        throw std::invalid_argument(base::concatenate(
            {"TrimVariables::normalwashOf: expected AngleOfAttack, SideSlip, RollRate, PitchRate, YawRate or an "
             "AeroControlSurface label of the model, "
             "found '",
             labelName, "'"}));
    const base::Vec3 rate = m_reference.directionInAeroFrame(m_reference.referenceFrame.axes * rateInReference);
    const base::Vec3 origin = m_reference.referenceOriginInAeroFrame();
    for (std::size_t j = 0; j < boxes.size(); ++j)
        normalwash[j] = base::dot(base::cross(rate, boxes[j].controlPoint - origin), boxes[j].normal);
}

} // namespace oos::aero
