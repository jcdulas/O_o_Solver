#include "oos/linalg/sparse/SavedBlocks.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

SavedBlocks::SavedBlocks(const BlockSparseMatrix& matrix, std::span<const std::uint8_t> isSaved,
                         base::MemoryBudget& budget, const std::string& label)
{
    const SparsePattern& pattern = matrix.pattern();
    const auto blockCount = static_cast<std::size_t>(pattern.blockCount());
    if (isSaved.size() != blockCount)
        throw std::invalid_argument(
            base::concatenate({"SavedBlocks: expected one flag per block of the matrix (", std::to_string(blockCount),
                               "), found ", std::to_string(isSaved.size())}));
    std::size_t savedCount = 0;
    std::size_t valueCount = 0;
    for (std::size_t block = 0; block < blockCount; ++block)
        if (isSaved[block] != 0)
        {
            ++savedCount;
            valueCount += matrix.blockValues(static_cast<std::int64_t>(block)).size();
        }
    m_blocks = base::BudgetedBuffer<std::int64_t>(budget, savedCount, label + " (blocks)", base::FOR_OVERWRITE);
    m_valueOffsets =
        base::BudgetedBuffer<std::int64_t>(budget, savedCount + 1, label + " (offsets)", base::FOR_OVERWRITE);
    m_values = base::BudgetedBuffer<double>(budget, valueCount, label, base::FOR_OVERWRITE);
    std::size_t position = 0;
    std::size_t offset = 0;
    for (std::size_t block = 0; block < blockCount; ++block)
    {
        if (isSaved[block] == 0)
            continue;
        const std::span<const double> values = matrix.blockValues(static_cast<std::int64_t>(block));
        std::copy(values.begin(), values.end(), m_values.data() + offset);
        m_blocks[position] = static_cast<std::int64_t>(block);
        m_valueOffsets[position] = static_cast<std::int64_t>(offset);
        ++position;
        offset += values.size();
    }
    m_valueOffsets[savedCount] = static_cast<std::int64_t>(offset);
}

std::size_t SavedBlocks::positionOf(std::int64_t block) const noexcept
{
    const std::span<const std::int64_t> blocks = m_blocks.span();
    const auto at = std::lower_bound(blocks.begin(), blocks.end(), block);
    return at != blocks.end() && *at == block ? static_cast<std::size_t>(at - blocks.begin()) : blocks.size();
}

} // namespace oos::linalg
