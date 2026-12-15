#include "oos/output/monitors/MonitorDefinitions.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/input/contract/TableRole.hpp"

#include <algorithm>
#include <span>
#include <string>
#include <string_view>

namespace oos::output
{

namespace
{

// The kinds of the rows of aeroMonitorPointsTable, their cards and why a point of each is left out.
struct PointKind
{
    std::string_view kind;
    const char* card;
    const char* unresolved;
};
constexpr const char* UNRESOLVED_COMPONENT =
    " names a component that the model does not define entirely (an AeroComponent, an AeroComponentUnion or one of "
    "their lists is missing, a union joins boxes with grid points, or the component is one of an aerodynamic mesh)";
constexpr PointKind INTEGRATED_LOAD{"integratedLoad1", "MonitorIntegratedLoad1", UNRESOLVED_COMPONENT};
constexpr PointKind NODE_FORCE_SUM{"nodeForceSum3", "MonitorNodeForceSum3",
                                   " names a set of grid points or of elements that the model does not have"};
constexpr PointKind DISPLACEMENT{"displacement", "MonitorDisplacement", UNRESOLVED_COMPONENT};
constexpr PointKind CHORD_COEFFICIENTS{"chordNormalCoeffs", "MonitorChordNormalCoeffs",
                                       " names an aerodynamic panel that the model does not have or that is not an "
                                       "AeroLiftingPanel1 (or ALL, and the model has none)"};
constexpr PointKind KINDS[]{INTEGRATED_LOAD, NODE_FORCE_SUM, DISPLACEMENT, CHORD_COEFFICIENTS};

// The boxes of the aerodynamic panels `panels` (aeroBoxesTable: the panel of each box), added to `ids`.
void addBoxesOfPanels(const input::ModelSnapshot& snapshot, std::span<const std::int32_t> panels,
                      std::vector<std::int32_t>& ids)
{
    if (panels.empty() || !snapshot.hasTable(input::TableRole::AeroBoxes))
        return;
    const base::ContractReader& boxes = snapshot.aeroTable(input::TableRole::AeroBoxes);
    const std::span<const std::int32_t> boxIds = boxes.values<std::int32_t>("boxId");
    const std::span<const std::int32_t> panelIds = boxes.values<std::int32_t>("elementId");
    for (std::size_t row = 0; row < boxIds.size(); ++row)
        if (std::find(panels.begin(), panels.end(), panelIds[row]) != panels.end())
            ids.push_back(boxIds[row]);
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
}

} // namespace

MonitorDefinitions monitorDefinitionsOf(const input::ModelSnapshot& snapshot, base::DiagnosticSink& sink)
{
    MonitorDefinitions definitions;
    if (!snapshot.hasTable(input::TableRole::MonitorPoints))
        return definitions;
    const base::ContractReader& table = snapshot.aeroTable(input::TableRole::MonitorPoints);
    const base::DictionaryView kinds = table.dictionaryTexts("kind");
    const base::Utf8View names = table.texts("name");
    const base::Utf8View labels = table.texts("label");
    const std::span<const std::int32_t> axes = table.values<std::int32_t>("outputAxes");
    const base::Utf8View components = table.texts("component", base::NullPolicy::Allow);
    const base::ValidityView hasComponent = table.validity("component");
    const base::BooleanView isAerodynamic = table.booleans("isAerodynamic");
    const base::BooleanView isResolved = table.booleans("isResolved");
    const base::ListView<std::int32_t> ids = table.lists<std::int32_t>("ids");
    const base::ListView<std::int32_t> panels = table.lists<std::int32_t>("panelIds");
    const base::ListView<std::int32_t> elements = table.lists<std::int32_t>("elementIds");
    const std::span<const std::int32_t> positionFrames = table.values<std::int32_t>("positionFrameId");
    const std::span<const double> x = table.values<double>("x");
    const std::span<const double> y = table.values<double>("y");
    const std::span<const double> z = table.values<double>("z");
    const std::span<const std::int32_t> displacementFrames = table.values<std::int32_t>("displacementFrameId");
    const base::Utf8View excluded = table.texts("excludedForces");
    // The columns of one kind of point each, null on the other rows (a table of an older O_o_Model has neither).
    const bool hasSampled = table.hasColumn("sampledComponents");
    const std::span<const std::int32_t> sampled =
        hasSampled ? table.values<std::int32_t>("sampledComponents", base::NullPolicy::Allow)
                   : std::span<const std::int32_t>{};
    const base::ValidityView hasSampledValue = hasSampled ? table.validity("sampledComponents") : base::ValidityView{};
    const bool hasFraction = table.hasColumn("momentChordFraction");
    const std::span<const double> fractions =
        hasFraction ? table.values<double>("momentChordFraction", base::NullPolicy::Allow) : std::span<const double>{};
    const base::ValidityView hasFractionValue =
        hasFraction ? table.validity("momentChordFraction") : base::ValidityView{};
    // The sets of a MonitorNodeForceSum3, in a table that gives them (data contract 78).
    const auto setIdOf = [&table](const char* column, std::int64_t row) -> std::int32_t
    {
        if (!table.hasColumn(column) || !table.validity(column).isValid(row))
            return 0;
        return table.values<std::int32_t>(column, base::NullPolicy::Allow)[static_cast<std::size_t>(row)];
    };

    for (std::int64_t row = 0; row < table.rowCount(); ++row)
    {
        const auto index = static_cast<std::size_t>(row);
        const std::string_view kindName = kinds[row];
        const auto kind = std::find_if(std::begin(KINDS), std::end(KINDS),
                                       [kindName](const PointKind& known) { return known.kind == kindName; });
        const std::string name(names[row]);
        if (kind == std::end(KINDS) || !isResolved[row])
        {
            base::Diagnostic diagnostic;
            diagnostic.severity = base::Severity::Warning;
            diagnostic.code = "monitor-unresolved";
            diagnostic.card = kind == std::end(KINDS) ? std::string(kindName) : std::string(kind->card);
            diagnostic.message =
                kind == std::end(KINDS)
                    ? base::concatenate({"the monitor point ", name, " is of the kind ", std::string(kindName),
                                         ", which this version does not read; the point is left out"})
                    : base::concatenate({"the monitor point ", name, kind->unresolved,
                                         "; the point is left out: correct the card or what it names"});
            sink.report(std::move(diagnostic));
            continue;
        }
        const base::Vec3 point{x[index], y[index], z[index]};
        const std::span<const std::int32_t> rowIds = ids[row];
        if (kind->kind == DISPLACEMENT.kind)
        {
            MonitorDisplacementDefinition definition;
            definition.name = name;
            definition.label = std::string(labels[row]);
            definition.component = hasComponent.isValid(row) ? std::string(components[row]) : std::string();
            definition.axes = axes[index];
            definition.isAerodynamic = isAerodynamic[row];
            definition.ids.assign(rowIds.begin(), rowIds.end());
            if (definition.isAerodynamic)
                addBoxesOfPanels(snapshot, panels[row], definition.ids);
            definition.positionFrameId = positionFrames[index];
            definition.pointInPositionFrame = point;
            definition.displacementFrameId = displacementFrames[index];
            if (hasSampled && hasSampledValue.isValid(row))
                definition.sampledComponents = sampled[index];
            definitions.displacements.push_back(std::move(definition));
            continue;
        }
        if (kind->kind == CHORD_COEFFICIENTS.kind)
        {
            ChordCoefficientsDefinition definition;
            definition.name = name;
            definition.label = std::string(labels[row]);
            if (hasFraction && hasFractionValue.isValid(row))
                definition.momentChordFraction = fractions[index];
            addBoxesOfPanels(snapshot, panels[row], definition.boxIds);
            definitions.chordCoefficients.push_back(std::move(definition));
            continue;
        }
        if (kind->kind == INTEGRATED_LOAD.kind)
        {
            MonitorPoint1Definition definition;
            definition.name = name;
            definition.label = std::string(labels[row]);
            definition.component = hasComponent.isValid(row) ? std::string(components[row]) : std::string();
            definition.axes = axes[index];
            definition.isAerodynamic = isAerodynamic[row];
            definition.ids.assign(rowIds.begin(), rowIds.end());
            if (definition.isAerodynamic)
                addBoxesOfPanels(snapshot, panels[row], definition.ids);
            definition.positionFrameId = positionFrames[index];
            definition.pointInPositionFrame = point;
            definition.displacementFrameId = displacementFrames[index];
            definitions.integratedLoads.push_back(std::move(definition));
            continue;
        }
        MonitorPoint3Definition definition;
        definition.name = name;
        definition.label = std::string(labels[row]);
        definition.axes = axes[index];
        definition.grids.assign(rowIds.begin(), rowIds.end());
        const std::span<const std::int32_t> rowElements = elements[row];
        definition.elements.assign(rowElements.begin(), rowElements.end());
        definition.positionFrameId = positionFrames[index];
        definition.pointInPositionFrame = point;
        definition.displacementFrameId = displacementFrames[index];
        definition.excluded = std::string(excluded[row]);
        definition.gridSetId = setIdOf("nodeSetId", row);
        definition.elementSetId = setIdOf("elementSetId", row);
        definitions.nodeForceSums.push_back(std::move(definition));
    }
    return definitions;
}

} // namespace oos::output
