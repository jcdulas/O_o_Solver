#include "oos/linalg/supernodal/FrontSource.hpp"

#include <algorithm>

namespace oos::linalg
{

std::int32_t FrontTerms::positionOf(std::int32_t equation) const noexcept
{
    if (equation >= firstColumn && equation < firstColumn + columnCount)
        return equation - firstColumn;
    const auto found = std::lower_bound(rows.begin(), rows.end(), equation);
    if (found == rows.end() || *found != equation)
        return -1;
    return columnCount + static_cast<std::int32_t>(found - rows.begin());
}

} // namespace oos::linalg
