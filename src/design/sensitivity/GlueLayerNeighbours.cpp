#include "GlueLayerNeighbours.hpp"

#include "oos/input/tables/GlueLayerTable.hpp"

#include <algorithm>
#include <string_view>
#include <tuple>

namespace oos::design
{

GlueLayerNeighbours::GlueLayerNeighbours(const assembly::ElementSet& set)
{
    const input::ModelSnapshot& snapshot = set.index().snapshot();
    const input::GlueLayerTable* layer = snapshot.glueLayer();
    if (layer == nullptr || layer->contacts().empty())
        return;
    const auto batchOf = [&](std::string_view card)
    {
        for (std::size_t b = 0; b < set.batches().size(); ++b)
            if (set.batches()[b].view.card() == card)
                return std::optional<std::size_t>(b);
        return std::optional<std::size_t>();
    };
    m_batch = batchOf(input::GLUE_LAYER_CARD);
    if (!m_batch)
        return;
    // The batch of the set of each element batch of the snapshot, by its card.
    std::vector<std::size_t> batches;
    for (const input::ElementBatch& batch : snapshot.elementBatches())
        batches.push_back(batchOf(batch.card()).value_or(set.batches().size()));
    const auto elementOf = [&](std::int32_t face)
    {
        const input::GlueLayerFace& joined = layer->faces()[static_cast<std::size_t>(face)];
        return ElementRef{batches[static_cast<std::size_t>(joined.batch)], joined.batchRow};
    };
    std::int64_t row = 0;
    for (const input::GlueLayerContact& contact : layer->contacts())
    {
        m_joined.push_back({elementOf(contact.firstFace), elementOf(contact.secondFace)});
        for (const ElementRef& element : m_joined.back())
            m_sides.push_back({element, row});
        ++row;
    }
    std::sort(m_sides.begin(), m_sides.end(), [](const Side& a, const Side& b)
              { return std::tie(a.element, a.layerRow) < std::tie(b.element, b.layerRow); });
}

void GlueLayerNeighbours::appendLayerOf(std::vector<ElementRef>& elements) const
{
    if (!m_batch)
        return;
    const std::size_t count = elements.size();
    for (std::size_t e = 0; e < count; ++e)
    {
        const ElementRef element = elements[e];
        for (auto side = std::lower_bound(m_sides.begin(), m_sides.end(), element,
                                          [](const Side& a, const ElementRef& b) { return a.element < b; });
             side != m_sides.end() && side->element == element; ++side)
            elements.push_back({*m_batch, side->layerRow});
    }
}

} // namespace oos::design
