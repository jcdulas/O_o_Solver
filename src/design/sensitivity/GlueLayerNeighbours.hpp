#pragma once

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/design/sensitivity/AffectedElements.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace oos::design
{

// The elements of the interface layer of a glued contact (elements/glue/GlueLayerElement) and those whose faces each
// joins. The layer has no field of its own: a field that reaches an element, or a shape that moves what it reads,
// reaches the elements of the layer on its faces.
//
// Thread-safety: immutable once built. Ownership: owns its lists (bounded by the elements of the layer).
class GlueLayerNeighbours
{
public:
    // Nothing for a set without an interface layer.
    explicit GlueLayerNeighbours(const assembly::ElementSet& set);

    // The batch of the layer in the set, when it has one.
    [[nodiscard]] const std::optional<std::size_t>& batch() const noexcept { return m_batch; }
    // The elements joined by each row of the layer: the one of its first face, the one of its second face.
    [[nodiscard]] const std::vector<std::array<ElementRef, 2>>& joined() const noexcept { return m_joined; }
    // Appends the elements of the layer on the faces of the elements of `elements`.
    void appendLayerOf(std::vector<ElementRef>& elements) const;

private:
    // A joined element and a row of the layer on one of its faces.
    struct Side
    {
        ElementRef element;
        std::int64_t layerRow = 0;
    };

    std::optional<std::size_t> m_batch;
    std::vector<std::array<ElementRef, 2>> m_joined;
    std::vector<Side> m_sides; // sorted by element
};

} // namespace oos::design
