#pragma once

#include "oos/elements/core/ElementBatchView.hpp"
#include "oos/elements/shells/ShellSection.hpp"

#include <cstdint>
#include <optional>
#include <span>

namespace oos::elements
{

// Where the material of a shell is across it: half its thickness, and the distance from the reference surface its grid
// points describe to its middle surface, along its normal (the offset of the element plus that of its laminate). The
// glued contact reads it: two sheets laid on one another touch with their middle surfaces the sum of their half
// thicknesses apart.
struct ShellPlace
{
    double halfThickness = 0.0;
    double offset = 0.0;
};

// The columns of a shell batch that give the place of its elements, read once.
//
// Thread-safety: immutable; concurrent reads are safe. Ownership: none (the view outlives it).
class ShellPlaceColumns
{
public:
    explicit ShellPlaceColumns(const ElementBatchView& view);

    // The place of the element of a row, `section` its section. The thickness is the mean of its corners (a corner as
    // given, a fraction of T under TFLAG 1, T when blank) where its card gives them, else T; nothing for a section
    // without a thickness, which the element itself refuses.
    [[nodiscard]] std::optional<ShellPlace> of(std::int64_t row, const ShellSection& section) const;

private:
    bool m_hasCorners = false;
    std::span<const std::int32_t> m_flags;
    base::FixedListView<double> m_corners;
    std::span<const double> m_offsets;
    base::ValidityView m_isOffsetGiven;
};

} // namespace oos::elements
