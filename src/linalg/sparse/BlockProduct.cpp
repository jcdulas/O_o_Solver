#include "oos/linalg/sparse/BlockProduct.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/linalg/sparse/SymmetricCsc.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <span>
#include <stdexcept>
#include <string>

namespace oos::linalg
{

namespace
{

constexpr std::size_t MAX_NODE_DOFS = SparsePattern::MAX_NODE_DOFS;
// The kept DOFs of the nodes whose blocks have loops of constant size: the six DOFs of a grid point (shells and
// beams), and its three translations (solids, whose rotations carry no stiffness and are eliminated).
constexpr std::size_t GRID_DOFS = 6;
constexpr std::size_t TRANSLATION_DOFS = 3;

// The kept DOFs of a node: the component and the equation of each, in the order of the components.
struct KeptDofs
{
    std::array<std::size_t, MAX_NODE_DOFS> components{};
    std::array<std::size_t, MAX_NODE_DOFS> equations{};
    std::size_t count = 0;
};

// The equations of the nodes, as the product reads them (BlockProduct::m_firstEquation and m_keptComponents).
struct NodeEquations
{
    const SparsePattern& pattern;
    std::span<const std::int32_t> firstEquation;
    std::span<const std::uint8_t> keptComponents;

    [[nodiscard]] bool keepsNone(std::int32_t node) const noexcept
    {
        return keptComponents[static_cast<std::size_t>(node)] == 0;
    }
    // How many components the node keeps when they are its first ones (1, 2, ... with none skipped), else 0: the
    // terms of its kept rows are then side by side in each column of a block.
    [[nodiscard]] std::size_t leadingCount(std::int32_t node) const noexcept
    {
        const unsigned components = keptComponents[static_cast<std::size_t>(node)];
        return (components & (components + 1u)) == 0 ? static_cast<std::size_t>(std::popcount(components)) : 0;
    }
    [[nodiscard]] std::size_t firstOf(std::int32_t node) const noexcept
    {
        return static_cast<std::size_t>(firstEquation[static_cast<std::size_t>(node)]);
    }
    // The kept DOFs of a node: consecutive equations from its first, in the order of the components.
    [[nodiscard]] KeptDofs of(std::int32_t node) const noexcept
    {
        KeptDofs kept;
        const unsigned components = keptComponents[static_cast<std::size_t>(node)];
        const std::size_t first = firstOf(node);
        for (std::size_t component = 0; component < MAX_NODE_DOFS; ++component)
            if ((components >> component) & 1u)
            {
                kept.components[kept.count] = component;
                kept.equations[kept.count] = first + kept.count;
                ++kept.count;
            }
        return kept;
    }
};

// The rows of a group of columns at the equations of a node: one value per kept DOF and per column.
template <std::size_t Width>
using NodeRows = std::array<std::array<double, Width>, MAX_NODE_DOFS>;

// The `count` rows of the columns from equation `first` on (the kept DOFs of a node are consecutive equations).
template <std::size_t Width, typename Columns>
NodeRows<Width> rowsOf(const Columns& columns, std::size_t first, std::size_t count)
{
    NodeRows<Width> rows;
    for (std::size_t a = 0; a < count; ++a)
        for (std::size_t c = 0; c < Width; ++c)
            rows[a][c] = columns[c][first + a];
    return rows;
}

template <std::size_t Width>
void storeRows(const NodeRows<Width>& rows, std::size_t first, std::size_t count,
               const std::array<double*, Width>& columns)
{
    for (std::size_t a = 0; a < count; ++a)
        for (std::size_t c = 0; c < Width; ++c)
            columns[c][first + a] = rows[a][c];
}

// The diagonal block of a node (complete, column-major, `dofCount` rows): each row of Y of the node receives the
// terms of its row of the block in the order of the components, read in the lower triangle.
template <std::size_t Width>
void addOwnBlock(const double* values, std::size_t dofCount, const KeptDofs& own, const NodeRows<Width>& x,
                 NodeRows<Width>& y)
{
    for (std::size_t a = 0; a < own.count; ++a)
        for (std::size_t b = 0; b < own.count; ++b)
        {
            const std::size_t row = std::max(own.components[a], own.components[b]);
            const std::size_t column = std::min(own.components[a], own.components[b]);
            const double value = values[column * dofCount + row];
            for (std::size_t c = 0; c < Width; ++c)
                y[a][c] += value * x[b][c];
        }
}

// A block below the diagonal (column-major, `rowDofs` rows): its terms couple the DOFs of its column node with
// those of its row node, each term once for each of the two rows of Y it adds to. The terms are read in the order
// they are stored in.
template <std::size_t Width>
void addCouplingBlock(const double* values, std::size_t rowDofs, const KeptDofs& column, const KeptDofs& row,
                      const NodeRows<Width>& xColumn, NodeRows<Width>& yColumn, const NodeRows<Width>& xRow,
                      NodeRows<Width>& yRow)
{
    for (std::size_t a = 0; a < column.count; ++a)
    {
        const double* terms = values + column.components[a] * rowDofs;
        for (std::size_t t = 0; t < row.count; ++t)
        {
            const double value = terms[row.components[t]];
            for (std::size_t c = 0; c < Width; ++c)
            {
                yRow[t][c] += value * xColumn[a][c];
                yColumn[a][c] += value * xRow[t][c];
            }
        }
    }
}

// The same block when both nodes keep their first components, ColumnCount and RowCount of them: the terms of the
// kept rows are side by side in each column of the block, and the loops have constant sizes.
//
// PERFORMANCE: the two sums of a column of the block are made one after the other, not term by term: the first (the
// rows of Y of the row node, each its own sum) is a loop over independent rows, which the compiler makes two at a
// time; the second (the row of Y of the column node) is one sum in the order of its terms. Each sum has the terms
// and the order it has term by term (addCouplingBlock): the same bits. Measured on one thread on a grid of
// quadrilaterals with 6 DOFs a node (6.6 M terms, 240 000 equations): one vector from 5.8 ms to 4.2 ms, where the
// product of the scalar copy takes 4.9 ms; two vectors from 7.9 ms to 5.9 ms (7.4 ms).
template <std::size_t Width, std::size_t ColumnCount, std::size_t RowCount>
void addLeadingBlock(const double* values, std::size_t rowDofs, const NodeRows<Width>& xColumn,
                     NodeRows<Width>& yColumn, const NodeRows<Width>& xRow, NodeRows<Width>& yRow)
{
    for (std::size_t a = 0; a < ColumnCount; ++a)
    {
        const double* terms = values + a * rowDofs;
        for (std::size_t t = 0; t < RowCount; ++t)
            for (std::size_t c = 0; c < Width; ++c)
                yRow[t][c] += terms[t] * xColumn[a][c];
        for (std::size_t t = 0; t < RowCount; ++t)
            for (std::size_t c = 0; c < Width; ++c)
                yColumn[a][c] += terms[t] * xRow[t][c];
    }
}

// Columns [first, first + Width) of Y = A·X in one pass over the blocks, in the order they are stored in: the
// columns of the pattern, node after node, each with its diagonal block then the blocks below it.
template <std::size_t Width>
void multiplyColumnsTogether(const BlockSparseMatrix& matrix, const NodeEquations& equations, ConstDenseMatrixView x,
                             DenseMatrixView y, std::size_t first)
{
    const SparsePattern& pattern = equations.pattern;
    std::array<const double*, Width> xColumns;
    std::array<double*, Width> yColumns;
    for (std::size_t c = 0; c < Width; ++c)
    {
        xColumns[c] = x.pointer(0, first + c);
        yColumns[c] = &y(0, first + c);
        std::fill_n(yColumns[c], y.rows, 0.0);
    }
    const double* values = matrix.values().data();
    for (std::int32_t node = 0; node < pattern.nodeCount(); ++node)
    {
        if (equations.keepsNone(node))
            continue;
        const KeptDofs own = equations.of(node);
        const std::size_t ownLeading = equations.leadingCount(node);
        // The rows of X at the equations of the node, and those of Y while the blocks of its column add to them
        // (their rows are those of other nodes, but for the diagonal block).
        const std::size_t ownFirst = own.equations[0];
        const NodeRows<Width> xOwn = rowsOf<Width>(xColumns, ownFirst, own.count);
        NodeRows<Width> yOwn = rowsOf<Width>(yColumns, ownFirst, own.count);
        const std::int64_t begin = pattern.columnBegin(node);
        addOwnBlock<Width>(values + pattern.blockValueOffset(begin),
                           static_cast<std::size_t>(pattern.nodeDofCount(node)), own, xOwn, yOwn);
        for (std::int64_t block = begin + 1; block < pattern.columnBegin(node + 1); ++block)
        {
            const std::int32_t rowNode = pattern.blockRow(block);
            if (equations.keepsNone(rowNode))
                continue;
            const auto rowDofs = static_cast<std::size_t>(pattern.nodeDofCount(rowNode));
            const std::size_t rowFirst = equations.firstOf(rowNode);
            const std::size_t rowLeading = equations.leadingCount(rowNode);
            const double* terms = values + pattern.blockValueOffset(block);
            if (ownLeading == GRID_DOFS && rowLeading == GRID_DOFS)
            {
                const NodeRows<Width> xRows = rowsOf<Width>(xColumns, rowFirst, GRID_DOFS);
                NodeRows<Width> yRows = rowsOf<Width>(yColumns, rowFirst, GRID_DOFS);
                addLeadingBlock<Width, GRID_DOFS, GRID_DOFS>(terms, rowDofs, xOwn, yOwn, xRows, yRows);
                storeRows<Width>(yRows, rowFirst, GRID_DOFS, yColumns);
                continue;
            }
            if (ownLeading == TRANSLATION_DOFS && rowLeading == TRANSLATION_DOFS)
            {
                const NodeRows<Width> xRows = rowsOf<Width>(xColumns, rowFirst, TRANSLATION_DOFS);
                NodeRows<Width> yRows = rowsOf<Width>(yColumns, rowFirst, TRANSLATION_DOFS);
                addLeadingBlock<Width, TRANSLATION_DOFS, TRANSLATION_DOFS>(terms, rowDofs, xOwn, yOwn, xRows, yRows);
                storeRows<Width>(yRows, rowFirst, TRANSLATION_DOFS, yColumns);
                continue;
            }
            const KeptDofs rows = equations.of(rowNode);
            const NodeRows<Width> xRows = rowsOf<Width>(xColumns, rowFirst, rows.count);
            NodeRows<Width> yRows = rowsOf<Width>(yColumns, rowFirst, rows.count);
            addCouplingBlock<Width>(terms, rowDofs, own, rows, xOwn, yOwn, xRows, yRows);
            storeRows<Width>(yRows, rowFirst, rows.count, yColumns);
        }
        storeRows<Width>(yOwn, ownFirst, own.count, yColumns);
    }
}

} // namespace

BlockProduct::BlockProduct(const BlockSparseMatrix& matrix, const DofSelection& selection,
                           base::MemoryBudget& budget)
    : m_matrix(&matrix), m_selection(&selection)
{
    const SparsePattern& pattern = matrix.pattern();
    if (selection.nodeCount() != pattern.nodeCount() || selection.totalDofCount() != pattern.dofCount())
        throw std::invalid_argument(base::concatenate(
            {"BlockProduct: the DOF selection (", std::to_string(selection.nodeCount()), " nodes, ",
             std::to_string(selection.totalDofCount()), " DOFs) was not made for the pattern of the matrix (",
             std::to_string(pattern.nodeCount()), " nodes, ", std::to_string(pattern.dofCount()),
             " DOFs); build it from the same node DOF counts"}));
    const auto nodeCount = static_cast<std::size_t>(pattern.nodeCount());
    m_firstEquation =
        base::BudgetedBuffer<std::int32_t>(budget, nodeCount, "block product: node equations", base::FOR_OVERWRITE);
    m_keptComponents = base::BudgetedBuffer<std::uint8_t>(budget, nodeCount, "block product: node equations");
    for (std::size_t node = 0; node < nodeCount; ++node)
    {
        m_firstEquation[node] = DofSelection::ELIMINATED;
        for (int component = 0; component < pattern.nodeDofCount(static_cast<std::int32_t>(node)); ++component)
        {
            const std::int32_t equation = selection.equation(static_cast<std::int32_t>(node), component);
            if (equation == DofSelection::ELIMINATED)
                continue;
            if (m_keptComponents[node] == 0)
                m_firstEquation[node] = equation;
            m_keptComponents[node] = static_cast<std::uint8_t>(m_keptComponents[node] | (1u << component));
        }
    }
}

void BlockProduct::multiply(std::span<const double> x, std::span<double> y) const
{
    const auto equations = static_cast<std::size_t>(dimension());
    if (x.size() != equations || y.size() != equations)
        throw std::invalid_argument(
            base::concatenate({"BlockProduct::multiply: expected vectors of ", std::to_string(equations),
                               " values, found ", std::to_string(x.size()), " and ", std::to_string(y.size())}));
    if (equations == 0)
        return;
    multiplyGroup(ConstDenseMatrixView(x.data(), equations, 1, equations),
                  DenseMatrixView{y.data(), equations, 1, equations}, 0, 1);
}

void BlockProduct::multiply(ConstDenseMatrixView x, DenseMatrixView y, base::ThreadPool* pool,
                            const base::CancellationToken* cancellation) const
{
    const auto equations = static_cast<std::size_t>(dimension());
    if (x.rows != equations || y.rows != equations || x.columns != y.columns)
        throw std::invalid_argument(base::concatenate(
            {"BlockProduct::multiply: expected blocks of ", std::to_string(equations),
             " rows with the same columns, found ", std::to_string(x.rows), " x ", std::to_string(x.columns), " and ",
             std::to_string(y.rows), " x ", std::to_string(y.columns)}));
    // The groups of SymmetricCsc::multiply: as many as the pool has threads when the block allows, each reading the
    // matrix once.
    const std::size_t threads = pool != nullptr ? std::max<std::size_t>(pool->threadCount(), 1) : 1;
    const std::size_t groupColumns =
        std::clamp<std::size_t>(base::pieceCount(x.columns, threads), 1, SymmetricCsc::MULTIPLY_GROUP_COLUMNS);
    base::parallelFor(
        pool, base::pieceCount(x.columns, groupColumns), 1,
        [&](std::size_t firstGroup, std::size_t endGroup)
        {
            for (std::size_t group = firstGroup; group < endGroup; ++group)
            {
                const std::size_t first = group * groupColumns;
                multiplyGroup(x, y, first, std::min(groupColumns, x.columns - first));
            }
        },
        cancellation);
}

void BlockProduct::multiplyGroup(ConstDenseMatrixView x, DenseMatrixView y, std::size_t first,
                                 std::size_t count) const
{
    const NodeEquations equations{m_matrix->pattern(), m_firstEquation.span(), m_keptComponents.span()};
    // One function per width, so that the sums of the columns of a group are written side by side.
    switch (count)
    {
    case 1:
        return multiplyColumnsTogether<1>(*m_matrix, equations, x, y, first);
    case 2:
        return multiplyColumnsTogether<2>(*m_matrix, equations, x, y, first);
    case 3:
        return multiplyColumnsTogether<3>(*m_matrix, equations, x, y, first);
    case 4:
        return multiplyColumnsTogether<4>(*m_matrix, equations, x, y, first);
    case 5:
        return multiplyColumnsTogether<5>(*m_matrix, equations, x, y, first);
    case 6:
        return multiplyColumnsTogether<6>(*m_matrix, equations, x, y, first);
    case 7:
        return multiplyColumnsTogether<7>(*m_matrix, equations, x, y, first);
    default:
        OOS_ASSERT(count == SymmetricCsc::MULTIPLY_GROUP_COLUMNS);
        return multiplyColumnsTogether<8>(*m_matrix, equations, x, y, first);
    }
}

} // namespace oos::linalg
