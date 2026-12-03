#include "oos/linalg/sparse/OwnedBlocks.hpp"

#include "oos/base/errors/ErrorMessage.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

namespace
{

void requireMatchingSelection(const SparsePattern& pattern, const DofSelection& selection)
{
    bool isMatching = selection.nodeCount() == pattern.nodeCount();
    for (std::int32_t node = 0; isMatching && node <= pattern.nodeCount(); ++node)
        isMatching =
            selection.firstDof(node) == (node < pattern.nodeCount() ? pattern.firstDof(node) : pattern.dofCount());
    if (!isMatching)
        throw std::invalid_argument(base::concatenate(
            {"the DOF selection (", std::to_string(selection.nodeCount()),
             " nodes) was not made for the pattern of the matrix (", std::to_string(pattern.nodeCount()),
             " nodes, other DOF counts); build it from the same node DOF counts"}));
}

} // namespace

OwnedBlocks::OwnedBlocks(const SparsePattern& pattern, const DofSelection& selection, base::MemoryBudget& budget)
    : m_pattern(&pattern), m_selection(&selection)
{
    requireMatchingSelection(pattern, selection);
    const auto nodeCount = static_cast<std::size_t>(pattern.nodeCount());
    m_firstEquation = base::BudgetedBuffer<std::int32_t>(budget, nodeCount, "owned blocks: node equations",
                                                         base::FOR_OVERWRITE);
    std::size_t ownerCount = 0;
    for (std::size_t node = 0; node < nodeCount; ++node)
    {
        m_firstEquation[node] = NO_EQUATION;
        for (int c = 0; c < pattern.nodeDofCount(static_cast<std::int32_t>(node)); ++c)
            if (const std::int32_t q = selection.equation(static_cast<std::int32_t>(node), c);
                q != DofSelection::ELIMINATED)
            {
                m_firstEquation[node] = q;
                ++ownerCount;
                break;
            }
    }
    // The owners in the order of their equations (their first equations are distinct: the order is total).
    m_owners = base::BudgetedBuffer<std::int32_t>(budget, ownerCount, "owned blocks: owners", base::FOR_OVERWRITE);
    std::size_t filled = 0;
    for (std::size_t node = 0; node < nodeCount; ++node)
        if (m_firstEquation[node] != NO_EQUATION)
            m_owners[filled++] = static_cast<std::int32_t>(node);
    std::sort(m_owners.data(), m_owners.data() + ownerCount, [this](std::int32_t a, std::int32_t b)
              { return m_firstEquation[static_cast<std::size_t>(a)] < m_firstEquation[static_cast<std::size_t>(b)]; });
    // The blocks of each owner, in block order: counted, then placed.
    const auto ownerOf = [&](std::int32_t row, std::int32_t column)
    {
        const std::int32_t rowFirst = m_firstEquation[static_cast<std::size_t>(row)];
        const std::int32_t columnFirst = m_firstEquation[static_cast<std::size_t>(column)];
        if (rowFirst == NO_EQUATION || columnFirst == NO_EQUATION)
            return NO_EQUATION;
        return row == column || columnFirst < rowFirst ? column : row;
    };
    m_blockStart = base::BudgetedBuffer<std::int64_t>(budget, nodeCount + 1, "owned blocks: blocks by owner");
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
            if (const std::int32_t owner = ownerOf(pattern.blockRow(block), column); owner != NO_EQUATION)
                ++m_blockStart[static_cast<std::size_t>(owner) + 1];
    for (std::size_t node = 0; node < nodeCount; ++node)
        m_blockStart[node + 1] += m_blockStart[node];
    const auto ownedCount = static_cast<std::size_t>(m_blockStart[nodeCount]);
    m_blocks = base::BudgetedBuffer<std::int64_t>(budget, ownedCount, "owned blocks: blocks by owner",
                                                  base::FOR_OVERWRITE);
    m_blockColumns = base::BudgetedBuffer<std::int32_t>(budget, ownedCount, "owned blocks: blocks by owner",
                                                        base::FOR_OVERWRITE);
    base::BudgetedBuffer<std::int64_t> next(budget, nodeCount, "owned blocks: blocks by owner", base::FOR_OVERWRITE);
    std::copy_n(m_blockStart.data(), nodeCount, next.data());
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
            if (const std::int32_t owner = ownerOf(pattern.blockRow(block), column); owner != NO_EQUATION)
            {
                const auto at = static_cast<std::size_t>(next[static_cast<std::size_t>(owner)]++);
                m_blocks[at] = block;
                m_blockColumns[at] = column;
            }
}

base::BudgetedBuffer<double> OwnedBlocks::diagonalOf(const BlockSparseMatrix& matrix, base::MemoryBudget& budget) const
{
    base::BudgetedBuffer<double> diagonal(budget, static_cast<std::size_t>(m_selection->keptDofCount()),
                                          "matrix in blocks: diagonal");
    for (const std::int32_t owner : m_owners.span())
    {
        // The diagonal block of a node is the first of its column, square and column-major: term (c, c) is at
        // c·(count + 1).
        const std::span<const double> block = matrix.blockValues(m_pattern->columnBegin(owner));
        const auto count = static_cast<std::size_t>(m_pattern->nodeDofCount(owner));
        for (std::size_t c = 0; c < count; ++c)
            if (const std::int32_t equation = m_selection->equation(owner, static_cast<int>(c));
                equation != DofSelection::ELIMINATED)
                diagonal[static_cast<std::size_t>(equation)] = block[c * (count + 1)];
    }
    return diagonal;
}

std::span<const std::int32_t> OwnedBlocks::ownersOf(std::int32_t first, std::int32_t end) const noexcept
{
    const std::span<const std::int32_t> owners = m_owners.span();
    const auto firstEquationBelow = [this](std::int32_t owner, std::int32_t equation)
    { return m_firstEquation[static_cast<std::size_t>(owner)] < equation; };
    const auto begin = std::lower_bound(owners.begin(), owners.end(), first, firstEquationBelow);
    const auto stop = std::lower_bound(begin, owners.end(), end, firstEquationBelow);
    return owners.subspan(static_cast<std::size_t>(begin - owners.begin()), static_cast<std::size_t>(stop - begin));
}

} // namespace oos::linalg
