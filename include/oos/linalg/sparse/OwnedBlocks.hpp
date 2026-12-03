#pragma once

#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace oos::linalg
{

// The blocks of a matrix in node blocks, sorted by the node that owns their terms on the equations of a DofSelection.
//
// The kept DOFs of a node are consecutive equations (DofSelection), so the lower-triangle terms of a node block
// (R, C) all fall in the columns of the node whose equations come first, its owner (C for a diagonal block). Each
// owner has its blocks, in block order, and each column of the scalar matrix belongs to one owner: what reads the
// matrix by its equations (the conversion to a SymmetricCsc, a front source) takes the blocks of the owners of its
// columns, and each term once.
//
// Thread-safety: immutable once built. Ownership: owns its index (budgeted: 12 bytes a block and 16 a node);
// references the pattern and the selection, which must outlive it. Movable, not copyable.
class OwnedBlocks
{
public:
    // The first equation of a node that keeps no DOF.
    static constexpr std::int32_t NO_EQUATION = -1;

    // Throws std::invalid_argument when the selection was not made for the pattern (other node DOF counts),
    // MemoryBudgetError when the index does not fit.
    OwnedBlocks(const SparsePattern& pattern, const DofSelection& selection, base::MemoryBudget& budget);

    [[nodiscard]] const SparsePattern& pattern() const noexcept { return *m_pattern; }
    [[nodiscard]] const DofSelection& selection() const noexcept { return *m_selection; }

    // The nodes that own columns (those that keep a DOF), in the order of their equations.
    [[nodiscard]] std::span<const std::int32_t> owners() const noexcept { return m_owners.span(); }
    // The owners whose first equation lies in [first, end): the owners of these columns, when no owner straddles
    // either end (the columns of a supernode: a node is never split between two).
    [[nodiscard]] std::span<const std::int32_t> ownersOf(std::int32_t first, std::int32_t end) const noexcept;
    // The first equation of a node, or NO_EQUATION.
    [[nodiscard]] std::int32_t firstEquation(std::int32_t node) const noexcept
    {
        return m_firstEquation[static_cast<std::size_t>(node)];
    }
    // The blocks of an owner (their indices in the pattern, ascending) and the column node of each.
    [[nodiscard]] std::span<const std::int64_t> blocksOf(std::int32_t owner) const noexcept
    {
        return m_blocks.span().subspan(beginOf(owner), countOf(owner));
    }
    [[nodiscard]] std::span<const std::int32_t> blockColumnsOf(std::int32_t owner) const noexcept
    {
        return m_blockColumns.span().subspan(beginOf(owner), countOf(owner));
    }

    // The diagonal of `matrix` on the equations, one value per equation. Throws MemoryBudgetError.
    [[nodiscard]] base::BudgetedBuffer<double> diagonalOf(const BlockSparseMatrix& matrix,
                                                          base::MemoryBudget& budget) const;

    // Calls visit(row equation, column equation, value) for every kept term of the lower triangle of the blocks of
    // `owner`, in block order; the column equations are the owner's, and each (row, column) comes once.
    template <typename Visit>
    void forEachTerm(const BlockSparseMatrix& matrix, std::int32_t owner, Visit&& visit) const
    {
        std::span<const double> values;
        forEachPlace(
            owner, [&](std::int64_t block) { values = matrix.blockValues(block); },
            [&](std::int32_t row, std::int32_t column, std::size_t at) { visit(row, column, values[at]); });
    }

    // The same terms by their place, for what reads several matrices of the pattern at once: enter(block) at each
    // block of `owner`, then visit(row equation, column equation, at) for each of its kept terms, `at` the position
    // of the term in the values of the block (BlockSparseMatrix::blockValues).
    template <typename Enter, typename Visit>
    void forEachPlace(std::int32_t owner, Enter&& enter, Visit&& visit) const
    {
        const std::span<const std::int64_t> blocks = blocksOf(owner);
        const std::span<const std::int32_t> columns = blockColumnsOf(owner);
        for (std::size_t k = 0; k < blocks.size(); ++k)
        {
            const std::int32_t row = m_pattern->blockRow(blocks[k]);
            const std::int32_t column = columns[k];
            const int columnDofs = m_pattern->nodeDofCount(column);
            const int rowDofs = m_pattern->nodeDofCount(row);
            enter(blocks[k]);
            for (int c = 0; c < columnDofs; ++c)
            {
                const std::int32_t q = m_selection->equation(column, c);
                if (q == DofSelection::ELIMINATED)
                    continue;
                // In a diagonal block, the lower triangle of the node (the DOFs of a node keep their order).
                for (int r = row == column ? c : 0; r < rowDofs; ++r)
                {
                    const std::int32_t p = m_selection->equation(row, r);
                    if (p == DofSelection::ELIMINATED)
                        continue;
                    const auto at = static_cast<std::size_t>(c * rowDofs + r);
                    if (p >= q)
                        visit(p, q, at);
                    else
                        visit(q, p, at);
                }
            }
        }
    }

private:
    [[nodiscard]] std::size_t beginOf(std::int32_t owner) const noexcept
    {
        return static_cast<std::size_t>(m_blockStart[static_cast<std::size_t>(owner)]);
    }
    [[nodiscard]] std::size_t countOf(std::int32_t owner) const noexcept
    {
        return static_cast<std::size_t>(m_blockStart[static_cast<std::size_t>(owner) + 1]) - beginOf(owner);
    }

    const SparsePattern* m_pattern;
    const DofSelection* m_selection;
    base::BudgetedBuffer<std::int32_t> m_firstEquation; // per node
    base::BudgetedBuffer<std::int32_t> m_owners;        // the nodes that keep a DOF, by equation
    base::BudgetedBuffer<std::int64_t> m_blockStart;    // nodeCount + 1: the blocks of each owner
    base::BudgetedBuffer<std::int64_t> m_blocks;
    base::BudgetedBuffer<std::int32_t> m_blockColumns;
};

} // namespace oos::linalg
