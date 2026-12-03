#pragma once

#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>

namespace oos::linalg
{

// The values some blocks of a BlockSparseMatrix had before a change made in place: a copy of those blocks alone, taken
// before the change. The matrix before the change is then read from the changed matrix and these (OriginalMatrix), at
// the cost of the changed blocks instead of a second matrix.
//
// The elimination of the dependent DOFs is such a change (assembly::MsetElimination writes Knn over Kgg): it changes
// the blocks that couple the nodes its relations read, a small share of the blocks of a model whose relations are
// those of rigid elements.
//
// Thread-safety: immutable. Ownership: owns its copies (budgeted; the budget must outlive it). Movable, not copyable.
class SavedBlocks
{
public:
    // No block saved.
    SavedBlocks() = default;
    // The blocks of `matrix` whose flag is not zero in `isSaved` (one flag per block of the pattern of the matrix).
    // Throws std::invalid_argument when the flags are not one per block; MemoryBudgetError when the copies do not
    // fit.
    SavedBlocks(const BlockSparseMatrix& matrix, std::span<const std::uint8_t> isSaved, base::MemoryBudget& budget,
                const std::string& label);

    // The saved blocks, ascending.
    [[nodiscard]] std::span<const std::int64_t> blocks() const noexcept { return m_blocks.span(); }
    // The values of the saved block at `position` of blocks(), as BlockSparseMatrix::blockValues gives them.
    [[nodiscard]] const double* valuesAt(std::size_t position) const noexcept
    {
        return m_values.data() + m_valueOffsets[position];
    }
    // The position of `block` in blocks(), or blocks().size() when it was not saved. O(log of the saved blocks).
    [[nodiscard]] std::size_t positionOf(std::int64_t block) const noexcept;
    // The values saved, all blocks together.
    [[nodiscard]] std::int64_t valueCount() const noexcept { return static_cast<std::int64_t>(m_values.size()); }

private:
    base::BudgetedBuffer<std::int64_t> m_blocks;       // the saved blocks, ascending
    base::BudgetedBuffer<std::int64_t> m_valueOffsets; // where the values of each start, and their end
    base::BudgetedBuffer<double> m_values;
};

} // namespace oos::linalg
