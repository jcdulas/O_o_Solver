#include "oos/elements/shells/ShellPlace.hpp"

#include <cmath>
#include <cstddef>

namespace oos::elements
{

namespace
{

// The offset of a shell under this share of its thickness is the rounding of the sum of its plies: a laminate centred
// on its grid points is glued as one that has no offset.
constexpr double ROUNDED_OFFSET_SHARE = 1.0e-12;

} // namespace

ShellPlaceColumns::ShellPlaceColumns(const ElementBatchView& view)
{
    const base::ContractReader& reader = view.columns();
    m_hasCorners = reader.hasColumn("cornerThickness") && reader.hasColumn("thicknessFlag");
    if (m_hasCorners)
    {
        m_flags = reader.values<std::int32_t>("thicknessFlag");
        m_corners = reader.fixedLists<double>("cornerThickness");
    }
    m_offsets = reader.values<double>("offset", base::NullPolicy::Allow);
    m_isOffsetGiven = reader.validity("offset");
}

std::optional<ShellPlace> ShellPlaceColumns::of(std::int64_t row, const ShellSection& section) const
{
    if (!section.hasThickness)
        return std::nullopt;
    const double nominal = section.thickness;
    double thickness = nominal;
    if (m_hasCorners && section.laminate == nullptr)
    {
        const std::int32_t flag = m_flags[static_cast<std::size_t>(row)];
        double sum = 0.0;
        std::size_t count = 0;
        for (const double corner : m_corners[row])
        {
            sum += corner < 0.0 ? nominal : (flag == 1 ? corner * nominal : corner);
            ++count;
        }
        if (count > 0)
            thickness = sum / static_cast<double>(count);
    }
    if (!(thickness > 0.0))
        return std::nullopt;
    const double elementOffset = m_isOffsetGiven.isValid(row) ? m_offsets[static_cast<std::size_t>(row)] : 0.0;
    const double offset = elementOffset + section.middleOffset();
    return ShellPlace{0.5 * thickness, std::fabs(offset) > ROUNDED_OFFSET_SHARE * thickness ? offset : 0.0};
}

} // namespace oos::elements
