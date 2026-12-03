#include "oos/linalg/supernodal/BlockFrontSource.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/linalg/sparse/DofSelection.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

namespace
{

// A DOF of a node that is not an equation.
constexpr std::int32_t NOT_IN_FRONT = -1;

// A node's DOFs in the front: the equation and the position of each (NOT_IN_FRONT for a DOF that is not an equation).
struct NodeRows
{
    std::array<std::int32_t, SparsePattern::MAX_NODE_DOFS> equations{};
    std::array<std::int32_t, SparsePattern::MAX_NODE_DOFS> positions{};
};

// Whether position `candidate` of the front holds `equation`.
bool holds(const FrontTerms& front, std::int32_t candidate, std::int32_t equation) noexcept
{
    if (candidate < front.columnCount)
        return front.firstColumn + candidate == equation;
    const auto row = static_cast<std::size_t>(candidate - front.columnCount);
    return row < front.rows.size() && front.rows[row] == equation;
}

// The rows of `node` in the front. The equations of a node are consecutive and enter a front together: the position
// of one is tried after that of the one before, and looked up only when it is not there.
NodeRows rowsOf(const FrontTerms& front, const DofSelection& selection, std::int32_t node, int dofCount)
{
    NodeRows rows;
    rows.positions.fill(NOT_IN_FRONT);
    std::int32_t previous = NOT_IN_FRONT;
    for (int component = 0; component < dofCount; ++component)
    {
        const std::int32_t equation = selection.equation(node, component);
        if (equation == DofSelection::ELIMINATED)
            continue;
        std::int32_t position = previous == NOT_IN_FRONT ? NOT_IN_FRONT : previous + 1;
        if (position == NOT_IN_FRONT || !holds(front, position, equation))
            position = front.positionOf(equation);
        if (position < 0)
            throw base::InternalError(base::concatenate(
                {"BlockFrontSource: equation ", std::to_string(equation), " is not in the front of supernode ",
                 std::to_string(front.supernode),
                 " (a matrix outside its symbolic factor's structure: a bug of O_o_Solver, report it)"}));
        rows.equations[static_cast<std::size_t>(component)] = equation;
        rows.positions[static_cast<std::size_t>(component)] = position;
        previous = position;
    }
    return rows;
}

void requireSamePattern(const BlockSparseMatrix& matrix, const OwnedBlocks& blocks)
{
    if (&matrix.pattern() != &blocks.pattern())
        throw std::invalid_argument("BlockFrontSource: the matrix is not on the pattern its blocks were indexed on; "
                                    "index the blocks of the pattern of the matrix");
}

} // namespace

BlockFrontSource::BlockFrontSource(const BlockSparseMatrix& matrix, const OwnedBlocks& blocks,
                                   const SymbolicFactor& symbolic)
    : m_matrix(matrix), m_owned(blocks), m_symbolic(symbolic)
{
    requireSamePattern(matrix, blocks);
    if (blocks.selection().keptDofCount() != symbolic.dofCount())
        throw std::invalid_argument(base::concatenate(
            {"BlockFrontSource: the selection has ", std::to_string(blocks.selection().keptDofCount()),
             " equations and the symbolic factor ", std::to_string(symbolic.dofCount()),
             "; give the selection the symbolic factor was analysed with"}));
}

BlockFrontSource::BlockFrontSource(double alpha, const BlockSparseMatrix& a, double beta, const BlockSparseMatrix& b,
                                   std::span<const double> scale, const OwnedBlocks& blocks,
                                   const SymbolicFactor& symbolic)
    : BlockFrontSource(a, blocks, symbolic)
{
    requireSamePattern(b, blocks);
    if (scale.size() != static_cast<std::size_t>(symbolic.dofCount()))
        throw std::invalid_argument(
            base::concatenate({"BlockFrontSource: expected ", std::to_string(symbolic.dofCount()),
                               " scales (one per equation), found ", std::to_string(scale.size())}));
    m_second = &b;
    m_alpha = alpha;
    m_beta = beta;
    m_scale = scale;
}

void BlockFrontSource::addTerms(FrontTerms& front)
{
    for (const std::int32_t owner : m_owned.ownersOf(front.firstColumn, front.firstColumn + front.columnCount))
    {
        const std::span<const std::int64_t> blocks = m_owned.blocksOf(owner);
        const std::span<const std::int32_t> columns = m_owned.blockColumnsOf(owner);
        for (std::size_t k = 0; k < blocks.size(); ++k)
            addBlock(front, owner, blocks[k], columns[k]);
    }
}

void BlockFrontSource::addBlock(FrontTerms& front, std::int32_t owner, std::int64_t block, std::int32_t column) const
{
    const SparsePattern& pattern = m_owned.pattern();
    const DofSelection& selection = m_owned.selection();
    const std::int32_t row = pattern.blockRow(block);
    // The block couples the owner, whose equations are the columns of its terms, with the other node of the block
    // (itself in its diagonal block), whose equations are their rows.
    const bool isOwnerColumn = owner == column;
    const std::int32_t other = isOwnerColumn ? row : column;
    const int ownerDofs = pattern.nodeDofCount(owner);
    const int otherDofs = pattern.nodeDofCount(other);
    const auto rowDofs = static_cast<std::size_t>(pattern.nodeDofCount(row));
    const NodeRows rows = rowsOf(front, selection, other, otherDofs);
    for (int o = 0; o < ownerDofs; ++o)
    {
        const std::int32_t equation = selection.equation(owner, o);
        if (equation == DofSelection::ELIMINATED)
            continue;
        const std::int32_t frontColumn = equation - front.firstColumn;
        if (frontColumn >= front.columnCount)
            throw base::InternalError(base::concatenate(
                {"BlockFrontSource: the equations of a node lie in two supernodes at supernode ",
                 std::to_string(front.supernode), " (a selection the symbolic factor was not made on: a bug of "
                                                  "O_o_Solver, report it)"}));
        // In a diagonal block, the lower triangle of the node (the DOFs of a node keep their order).
        for (int t = other == owner ? o : 0; t < otherDofs; ++t)
        {
            const std::int32_t position = rows.positions[static_cast<std::size_t>(t)];
            if (position == NOT_IN_FRONT)
                continue;
            // Stored column-major, the rows those of the row node of the block.
            const auto at = isOwnerColumn ? static_cast<std::size_t>(o) * rowDofs + static_cast<std::size_t>(t)
                                          : static_cast<std::size_t>(t) * rowDofs + static_cast<std::size_t>(o);
            front.at(position, frontColumn) += termOf(block, at, rows.equations[static_cast<std::size_t>(t)], equation);
        }
    }
}

void BlockFrontSource::diagonal(std::int32_t supernode, std::span<double> values) const
{
    const SparsePattern& pattern = m_owned.pattern();
    const DofSelection& selection = m_owned.selection();
    const std::int32_t first = m_symbolic.firstColumn(supernode);
    std::fill(values.begin(), values.end(), 0.0);
    for (const std::int32_t owner : m_owned.ownersOf(first, first + static_cast<std::int32_t>(values.size())))
    {
        // The diagonal block of a node is the first of its column, square and column-major: term (c, c) is at
        // c·(count + 1).
        const std::int64_t block = pattern.columnBegin(owner);
        const auto count = static_cast<std::size_t>(pattern.nodeDofCount(owner));
        for (std::size_t c = 0; c < count; ++c)
            if (const std::int32_t equation = selection.equation(owner, static_cast<int>(c));
                equation != DofSelection::ELIMINATED && equation - first < static_cast<std::int32_t>(values.size()))
                values[static_cast<std::size_t>(equation - first)] = termOf(block, c * (count + 1), equation, equation);
    }
}

} // namespace oos::linalg
