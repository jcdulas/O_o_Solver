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

constexpr std::string_view INTEGRATED_LOAD_KIND = "integratedLoad1";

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

    for (std::int64_t row = 0; row < table.rowCount(); ++row)
    {
        const auto index = static_cast<std::size_t>(row);
        const bool isIntegratedLoad = kinds[row] == INTEGRATED_LOAD_KIND;
        const std::string name(names[row]);
        if (!isResolved[row])
        {
            base::Diagnostic diagnostic;
            diagnostic.severity = base::Severity::Warning;
            diagnostic.code = "monitor-unresolved";
            diagnostic.card = isIntegratedLoad ? "MonitorIntegratedLoad1" : "MonitorNodeForceSum3";
            diagnostic.message = base::concatenate(
                {"the monitor point ", name,
                 isIntegratedLoad ? " names a component that the model does not define entirely (an AeroComponent, an "
                                    "AeroComponentUnion or one of their lists is missing, a union joins boxes with "
                                    "grid points, or the component is one of an aerodynamic mesh)"
                                  : " names a set of grid points or of elements that the model does not have",
                 "; the point is left out: correct its component or its sets"});
            sink.report(std::move(diagnostic));
            continue;
        }
        const base::Vec3 point{x[index], y[index], z[index]};
        const std::span<const std::int32_t> rowIds = ids[row];
        if (isIntegratedLoad)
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
        definitions.nodeForceSums.push_back(std::move(definition));
    }
    return definitions;
}

} // namespace oos::output
