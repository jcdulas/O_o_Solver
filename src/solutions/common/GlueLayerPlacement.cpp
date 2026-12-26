#include "GlueLayerPlacement.hpp"

#include "oos/input/tables/GlueLayerTable.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <set>
#include <utility>

namespace oos::solutions
{

namespace
{

// The unit of a node, by its index in the unit set.
constexpr std::int32_t NO_UNIT = -1;
constexpr std::int32_t SEVERAL_UNITS = -2;

using UnitPair = std::pair<std::int32_t, std::int32_t>; // the lower index first

// The elements of the layer with the nodes of their matrices and the units they join.
class Placement
{
public:
    Placement(const GlueLayerPlacementInputs& inputs, const reduction::UnitSet& units,
              const reduction::PlanRequest& request)
        : m_inputs(inputs),
          m_units(units),
          m_request(request),
          m_layer(*inputs.snapshot->glueLayer()),
          m_layerIds(inputs.snapshot->findElementBatch(input::GLUE_LAYER_CARD)->ids())
    {
        readNodes();
        joinUnits();
    }

    std::vector<reduction::PlacedElement> run()
    {
        const std::size_t count = m_layerIds.size();
        std::vector<std::int32_t> unitOf(count, NO_UNIT);
        std::vector<std::optional<UnitPair>> between(count);
        std::map<UnitPair, std::array<std::set<std::int32_t>, 2>> interiors; // the nodes of each side
        for (std::size_t e = 0; e < count; ++e)
        {
            if (const std::optional<std::int32_t> full = fullUnitOf(e))
            {
                unitOf[e] = *full;
                continue;
            }
            const std::vector<std::int32_t> interior = interiorUnitsOf(e);
            if (interior.size() < 2)
            {
                unitOf[e] = interior.empty() ? m_joined[e][m_joined[e][0] == NO_UNIT ? 1 : 0] : interior.front();
                continue;
            }
            between[e] = UnitPair{interior[0], interior[1]};
            for (const std::int32_t node : m_nodes[e])
                for (std::size_t side = 0; side < 2; ++side)
                    if (m_unitOfNode[static_cast<std::size_t>(node)] == interior[side])
                        interiors[*between[e]][side].insert(node);
        }
        std::map<UnitPair, std::int32_t> chosen;
        for (const auto& [pair, nodes] : interiors)
            chosen[pair] = dofsOf(nodes[1]) > dofsOf(nodes[0]) ? pair.second : pair.first;
        std::vector<reduction::PlacedElement> placed;
        for (std::size_t e = 0; e < count; ++e)
        {
            const std::int32_t unit = between[e] ? chosen[*between[e]] : unitOf[e];
            if (unit != NO_UNIT)
                placed.push_back(placedIn(e, unit));
        }
        return placed;
    }

private:
    [[nodiscard]] std::int32_t indexOfElement(base::EntityId elementId) const
    {
        const std::optional<std::int64_t> unit = m_units.unitOfElement(elementId);
        return unit ? static_cast<std::int32_t>(*m_units.indexOf(*unit)) : NO_UNIT;
    }

    // The nodes of each element of the layer, and the unit of each node by the other elements.
    void readNodes()
    {
        const linalg::NodeGroupList groups = m_inputs.connectivity->groups();
        const std::span<const std::int32_t> elementIds = m_inputs.connectivity->groupElementIds();
        m_unitOfNode.assign(m_inputs.nodeIds.size(), NO_UNIT);
        m_nodes.resize(m_layerIds.size());
        for (std::size_t g = 0; g < groups.groupCount(); ++g)
        {
            // (the IDs of the layer follow one another after those of the model)
            const std::int32_t elementId = elementIds[g];
            if (elementId >= m_layerIds.front())
            {
                std::vector<std::int32_t>& nodes = m_nodes[static_cast<std::size_t>(elementId - m_layerIds.front())];
                nodes.insert(nodes.end(), groups.group(g).begin(), groups.group(g).end());
                continue;
            }
            const std::int32_t unit = indexOfElement(elementId);
            for (const std::int32_t node : groups.group(g))
                hold(node, unit);
        }
        for (const assembly::ElementConnectivity::PointElement& element : m_inputs.connectivity->pointElements())
            hold(element.node, indexOfElement(element.elementId));
    }

    void hold(std::int32_t node, std::int32_t unit)
    {
        std::int32_t& holder = m_unitOfNode[static_cast<std::size_t>(node)];
        if (unit != NO_UNIT && holder != unit)
            holder = holder == NO_UNIT ? unit : SEVERAL_UNITS;
    }

    // The units of the two elements each element of the layer joins.
    void joinUnits()
    {
        m_joined.reserve(m_layerIds.size());
        for (const input::GlueLayerContact& contact : m_layer.contacts())
        {
            const auto unitOfFace = [&](std::int32_t face)
            { return indexOfElement(m_layer.faces()[static_cast<std::size_t>(face)].elementId); };
            m_joined.push_back({unitOfFace(contact.firstFace), unitOfFace(contact.secondFace)});
        }
    }

    [[nodiscard]] std::optional<std::int32_t> fullUnitOf(std::size_t element) const
    {
        for (const std::int32_t unit : m_joined[element])
        {
            if (unit == NO_UNIT)
                continue;
            const std::int64_t unitId = m_units.units()[static_cast<std::size_t>(unit)].id;
            if (std::find(m_request.fullUnits.begin(), m_request.fullUnits.end(), unitId) != m_request.fullUnits.end())
                return unit;
        }
        return std::nullopt;
    }

    // The units that hold some node of the element alone, increasing.
    [[nodiscard]] std::vector<std::int32_t> interiorUnitsOf(std::size_t element) const
    {
        std::vector<std::int32_t> interior;
        for (const std::int32_t node : m_nodes[element])
            if (const std::int32_t unit = m_unitOfNode[static_cast<std::size_t>(node)]; unit >= 0)
                interior.push_back(unit);
        std::sort(interior.begin(), interior.end());
        interior.erase(std::unique(interior.begin(), interior.end()), interior.end());
        return interior;
    }

    [[nodiscard]] std::int64_t dofsOf(const std::set<std::int32_t>& nodes) const
    {
        std::int64_t count = 0;
        for (const std::int32_t node : nodes)
            count += m_inputs.dofCounts[static_cast<std::size_t>(node)];
        return count;
    }

    [[nodiscard]] reduction::PlacedElement placedIn(std::size_t element, std::int32_t unit) const
    {
        reduction::PlacedElement placed;
        placed.elementId = m_layerIds[element];
        placed.unitId = m_units.units()[static_cast<std::size_t>(unit)].id;
        for (const std::int32_t node : m_nodes[element])
            if (m_inputs.nodeIds[static_cast<std::size_t>(node)] > 0) // the entities follow the elements of the unit
                placed.nodeIds.push_back(m_inputs.nodeIds[static_cast<std::size_t>(node)]);
        for (const std::int32_t joined : m_joined[element])
            if (joined != unit && joined != NO_UNIT)
                placed.readUnits.push_back(m_units.units()[static_cast<std::size_t>(joined)].id);
        return placed;
    }

    const GlueLayerPlacementInputs& m_inputs;
    const reduction::UnitSet& m_units;
    const reduction::PlanRequest& m_request;
    const input::GlueLayerTable& m_layer;
    std::span<const std::int32_t> m_layerIds;
    std::vector<std::vector<std::int32_t>> m_nodes;    // per element of the layer
    std::vector<std::array<std::int32_t, 2>> m_joined; // per element of the layer
    std::vector<std::int32_t> m_unitOfNode;            // per node of the DOF map
};

} // namespace

std::vector<reduction::PlacedElement> placeGlueLayer(const GlueLayerPlacementInputs& inputs,
                                                     const reduction::UnitSet& units,
                                                     const reduction::PlanRequest& request)
{
    const input::GlueLayerTable* layer = inputs.snapshot->glueLayer();
    if (layer == nullptr || layer->contacts().empty())
        return {};
    return Placement(inputs, units, request).run();
}

} // namespace oos::solutions
