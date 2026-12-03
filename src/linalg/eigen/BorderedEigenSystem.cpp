#include "oos/linalg/eigen/BorderedEigenSystem.hpp"

#include "../dense/LdltArithmetic.hpp"
#include "oos/base/errors/SingularityError.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/linalg/dense/DenseMatrix.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodePermutation.hpp"
#include "oos/linalg/sparse/BlockProduct.hpp"
#include "oos/linalg/supernodal/FactorSolve.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace oos::linalg
{
namespace
{

// The two matrices of a pencil as the bordered system reads them: their equations, their stored terms of the lower
// triangle, each once with the value it has in both (forEachTerm calls visit(row, column, first, second), in any
// order), and the products with the second.

// Two scalar matrices of one structure.
class ScalarTerms
{
public:
    ScalarTerms(const SymmetricCsc& first, const SymmetricCsc& second) : m_first(first), m_second(second) {}

    [[nodiscard]] std::size_t dimension() const { return static_cast<std::size_t>(m_first.dimension()); }
    [[nodiscard]] std::size_t termCount() const { return static_cast<std::size_t>(m_first.nonZeroCount()); }
    template <typename Visit>
    void forEachTerm(Visit&& visit) const
    {
        const auto starts = m_first.columnOffsets();
        const auto rows = m_first.rowIndices();
        for (std::size_t j = 0; j + 1 < starts.size(); ++j)
            for (auto k = static_cast<std::size_t>(starts[j]); k < static_cast<std::size_t>(starts[j + 1]); ++k)
                visit(rows[k], static_cast<std::int32_t>(j), m_first.values()[k], m_second.values()[k]);
    }
    void multiplySecond(std::span<const double> x, std::span<double> y) const { m_second.multiply(x, y); }

private:
    const SymmetricCsc& m_first;
    const SymmetricCsc& m_second;
};

// Two matrices in node blocks on one pattern, on the equations of the index of their blocks.
class BlockTerms
{
public:
    BlockTerms(const BlockSparseMatrix& first, const BlockSparseMatrix& second, const OwnedBlocks& blocks,
               base::MemoryBudget& budget)
        : m_first(first), m_second(second), m_blocks(blocks), m_secondProduct(second, blocks.selection(), budget)
    {
    }

    [[nodiscard]] std::size_t dimension() const
    {
        return static_cast<std::size_t>(m_blocks.selection().keptDofCount());
    }
    [[nodiscard]] std::size_t termCount() const
    {
        std::size_t count = 0;
        forEachTerm([&](std::int32_t, std::int32_t, double, double) { ++count; });
        return count;
    }
    template <typename Visit>
    void forEachTerm(Visit&& visit) const
    {
        std::span<const double> first;
        std::span<const double> second;
        for (const std::int32_t owner : m_blocks.owners())
            m_blocks.forEachPlace(
                owner,
                [&](std::int64_t block)
                {
                    first = m_first.blockValues(block);
                    second = m_second.blockValues(block);
                },
                [&](std::int32_t row, std::int32_t column, std::size_t at)
                { visit(row, column, first[at], second[at]); });
    }
    void multiplySecond(std::span<const double> x, std::span<double> y) const { m_secondProduct.multiply(x, y); }

private:
    const BlockSparseMatrix& m_first;
    const BlockSparseMatrix& m_second;
    const OwnedBlocks& m_blocks;
    BlockProduct m_secondProduct;
};

// The graph of the bordered matrix: the equations of the pencil, each next to those of its terms and to the border.
template <typename Terms>
NodeGraph borderedGraph(const Terms& terms, base::MemoryBudget& budget)
{
    const std::size_t n = terms.dimension();
    base::BudgetedBuffer<std::int64_t> offsets(budget, n + 2, "eigenvector border graph offsets");
    std::fill(offsets.span().begin(), offsets.span().end(), 0);
    for (std::size_t j = 0; j < n; ++j)
    {
        ++offsets[j + 1];
        ++offsets[n + 1];
    }
    terms.forEachTerm(
        [&](std::int32_t row, std::int32_t column, double, double)
        {
            if (row != column)
            {
                ++offsets[static_cast<std::size_t>(row) + 1];
                ++offsets[static_cast<std::size_t>(column) + 1];
            }
        });
    for (std::size_t j = 1; j < offsets.size(); ++j)
        offsets[j] += offsets[j - 1];
    base::BudgetedBuffer<std::int32_t> neighbours(budget, static_cast<std::size_t>(offsets[n + 1]),
                                                 "eigenvector border graph edges");
    base::BudgetedBuffer<std::int64_t> next(budget, n + 1, "eigenvector border graph cursors");
    std::copy_n(offsets.data(), n + 1, next.data());
    for (std::size_t j = 0; j < n; ++j)
    {
        neighbours[static_cast<std::size_t>(next[j]++)] = static_cast<std::int32_t>(n);
        neighbours[static_cast<std::size_t>(next[n]++)] = static_cast<std::int32_t>(j);
    }
    terms.forEachTerm(
        [&](std::int32_t row, std::int32_t column, double, double)
        {
            if (row != column)
            {
                neighbours[static_cast<std::size_t>(next[static_cast<std::size_t>(column)]++)] = row;
                neighbours[static_cast<std::size_t>(next[static_cast<std::size_t>(row)]++)] = column;
            }
        });
    for (std::size_t j = 0; j <= n; ++j)
        std::sort(neighbours.data() + offsets[j], neighbours.data() + offsets[j + 1]);
    return NodeGraph::fromAdjacency(static_cast<std::int32_t>(n + 1), offsets.span(), neighbours.span(), budget);
}

struct Entry
{
    std::int32_t row;
    double value;
};

// A truncated extraction can hide a repeated partner. Its pencil residual leaves a tiny, rather than exactly
// zero, pivot in the border. Compare pivots with their original K + |lambda| M diagonal scale, including 2x2
// blocks after pivoting. This costs O(n), without extracting extra roots or factorising a second pencil.
bool hasUnresolvedPivot(const SupernodalFactor& factor, std::span<const double> scale)
{
    constexpr double RELATIVE_PIVOT_TOLERANCE = 1e-10;
    for (std::int32_t node = 0; node < factor.supernodeCount(); ++node)
    {
        const auto panel = factor.panel(node);
        const auto pivots = panel.pivots();
        for (std::size_t i = 0; i < pivots.size; ++i)
        {
            const double firstScale = scale[static_cast<std::size_t>(panel.rows[i])];
            const double a = pivots.diagonal[i * pivots.diagonalStride] / firstScale;
            double smallest = std::abs(a);
            if (startsTwoByTwoBlock(pivots, i))
            {
                const double secondScale = scale[static_cast<std::size_t>(panel.rows[i + 1])];
                const double b = pivots.subdiagonal[i] / std::sqrt(firstScale) / std::sqrt(secondScale);
                const double c = pivots.diagonal[(i + 1) * pivots.diagonalStride] / secondScale;
                const double largest = 0.5 * (std::abs(a + c) + std::hypot(a - c, 2.0 * b));
                smallest = largest > 0.0 ? std::abs(a * c - b * b) / largest : 0.0;
                ++i;
            }
            if (!std::isfinite(smallest) || smallest <= RELATIVE_PIVOT_TOLERANCE)
                return true;
        }
    }
    return false;
}

// The scale of each pivot: the diagonal term |K_ii| + |lambda·M_ii| of its equation, the border's for the border and
// for an equation without one.
template <typename Terms>
base::BudgetedBuffer<double> pivotScales(const Terms& terms, double root, const NodePermutation& order,
                                         double borderScale, base::MemoryBudget& budget)
{
    base::BudgetedBuffer<double> scales(budget, terms.dimension() + 1, "modal derivative pivot scales");
    std::fill(scales.span().begin(), scales.span().end(), borderScale);
    terms.forEachTerm(
        [&](std::int32_t row, std::int32_t column, double first, double second)
        {
            if (row != column)
                return;
            const double value = std::abs(first) + std::abs(root * second);
            if (value > 0.0)
                scales[static_cast<std::size_t>(order.positionOf(column))] = value;
        });
    return scales;
}

// [K − lambda·M, b; bᵀ, 0] in the order of the symbolic factor, its columns sorted by row.
template <typename Terms>
SymmetricCsc borderedMatrix(const Terms& terms, double root, std::span<const double> border,
                            const NodePermutation& order, base::MemoryBudget& budget)
{
    const std::size_t n = terms.dimension();
    const std::size_t count = terms.termCount() + n + 1;
    base::BudgetedBuffer<std::int64_t> offsets(budget, n + 2, "eigenvector border column offsets");
    base::BudgetedBuffer<std::int32_t> rows(budget, count, "eigenvector border rows");
    base::BudgetedBuffer<double> values(budget, count, "eigenvector border values");
    std::fill(offsets.span().begin(), offsets.span().end(), 0);
    const auto visit = [&](const auto& add)
    {
        terms.forEachTerm(
            [&](std::int32_t row, std::int32_t column, double first, double second)
            {
                const std::int32_t r = order.positionOf(row);
                const std::int32_t c = order.positionOf(column);
                add(std::min(r, c), std::max(r, c), first - root * second);
            });
        for (std::size_t j = 0; j < n; ++j)
            add(order.positionOf(static_cast<std::int32_t>(j)), static_cast<std::int32_t>(n), border[j]);
        add(static_cast<std::int32_t>(n), static_cast<std::int32_t>(n), 0.0);
    };
    visit([&](std::int32_t column, std::int32_t, double) { ++offsets[static_cast<std::size_t>(column) + 1]; });
    for (std::size_t j = 1; j < offsets.size(); ++j)
        offsets[j] += offsets[j - 1];
    {
        // The entries of each column, then sorted by row (each row comes once in a column). They are given back
        // before the matrix is made.
        base::BudgetedBuffer<Entry> entries(budget, count, "eigenvector border entries");
        base::BudgetedBuffer<std::int64_t> next(budget, n + 1, "eigenvector border column cursors");
        std::copy_n(offsets.data(), n + 1, next.data());
        visit([&](std::int32_t column, std::int32_t row, double value)
              { entries[static_cast<std::size_t>(next[static_cast<std::size_t>(column)]++)] = {row, value}; });
        for (std::size_t j = 0; j <= n; ++j)
            std::sort(entries.data() + offsets[j], entries.data() + offsets[j + 1],
                      [](const Entry& a, const Entry& b) { return a.row < b.row; });
        for (std::size_t k = 0; k < count; ++k)
        {
            rows[k] = entries[k].row;
            values[k] = entries[k].value;
        }
    }
    return SymmetricCsc::fromCompressedColumns(static_cast<std::int32_t>(n + 1), offsets.span(), rows.span(),
                                               values.span(), budget);
}

} // namespace

BorderedEigenSystem::BorderedEigenSystem(const SymmetricCsc& stiffness, const SymmetricCsc& mass, double root,
                                       std::span<const double> shape, const DenseKernels& kernels,
                                       base::MemoryBudget& budget)
    : m_kernels(kernels), m_budget(budget)
{
    if (!stiffness.hasSameStructure(mass))
        throw std::invalid_argument("eigenvector derivatives require matching nonempty stiffness, mass and shape");
    build(ScalarTerms(stiffness, mass), root, shape);
}

BorderedEigenSystem::BorderedEigenSystem(const BlockSparseMatrix& stiffness, const BlockSparseMatrix& mass,
                                         const OwnedBlocks& blocks, double root, std::span<const double> shape,
                                         const DenseKernels& kernels, base::MemoryBudget& budget)
    : m_kernels(kernels), m_budget(budget)
{
    if (&stiffness.pattern() != &blocks.pattern() || &mass.pattern() != &blocks.pattern())
        throw std::invalid_argument("eigenvector derivatives require the stiffness and the mass on the pattern "
                                    "their blocks were indexed on");
    build(BlockTerms(stiffness, mass, blocks, budget), root, shape);
}

template <typename Terms>
void BorderedEigenSystem::build(const Terms& terms, double root, std::span<const double> shape)
{
    base::MemoryBudget& budget = m_budget;
    const std::size_t n = terms.dimension();
    if (shape.size() != n || n == 0 || n >= static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
        throw std::invalid_argument("eigenvector derivatives require matching nonempty stiffness, mass and shape");
    base::BudgetedBuffer<double> border(budget, n, "eigenvector normalisation border");
    terms.multiplySecond(shape, border.span());
    double largestBorder = 0.0, largestMatrix = 0.0;
    for (const double value : border.span())
        largestBorder = std::max(largestBorder, std::abs(value));
    terms.forEachTerm([&](std::int32_t, std::int32_t, double first, double second)
                      { largestMatrix = std::max(largestMatrix, std::abs(first) + std::abs(root * second)); });
    if (!(largestBorder > 0.0))
        throw std::invalid_argument("eigenvector derivatives require a mode with positive generalised mass");
    // Balance the border against the pencil to avoid a small mass pivot beside a large stiffness pivot.
    m_borderScale = std::max(largestMatrix, largestBorder) / largestBorder;
    for (double& value : border.span())
        value *= m_borderScale;
    const NodeGraph graph = borderedGraph(terms, budget);
    base::BudgetedBuffer<std::int32_t> weights(budget, n + 1, "eigenvector border node weights");
    std::fill(weights.span().begin(), weights.span().end(), 1);
    m_symbolic = SymbolicFactor::analyse(graph, weights.span(), NodePermutation::identity(
        static_cast<std::int32_t>(n + 1), budget), 1, {}, budget);
    const SymmetricCsc matrix = borderedMatrix(terms, root, border.span(), m_symbolic.nodeOrder(), budget);
    FactorOptions options;
    options.pivoting = PivotingMode::Indefinite;
    m_factor = SupernodalFactor::factorise(m_symbolic, matrix, m_kernels, options, budget);
    const auto scales =
        pivotScales(terms, root, m_symbolic.nodeOrder(), std::max(largestMatrix, largestBorder), budget);
    if (m_factor.isSingular() || hasUnresolvedPivot(m_factor, scales.span()))
        throw base::SingularityError(
            "modal derivative border is numerically singular: the selected root is repeated or the pencil "
            "has a mechanism; extract the neighbouring roots to inspect their separation");
}

double BorderedEigenSystem::solve(std::span<const double> weights, std::span<double> adjoint,
                                  double normalisationRate) const
{
    const auto n = static_cast<std::size_t>(m_factor.dimension() - 1);
    if (weights.size() != n || adjoint.size() != n)
        throw std::invalid_argument("eigenvector adjoint has the wrong equation count");
    DenseMatrix right(m_budget, n + 1, 1, "eigenvector adjoint solve");
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto equation = static_cast<std::size_t>(m_symbolic.nodeOrder().positionOf(static_cast<std::int32_t>(i)));
        right(equation, 0) = weights[i];
    }
    right(n, 0) = m_borderScale * normalisationRate;
    FactorSolve(m_factor, m_kernels).solve(right.view());
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto equation = static_cast<std::size_t>(m_symbolic.nodeOrder().positionOf(static_cast<std::int32_t>(i)));
        adjoint[i] = right(equation, 0);
    }
    return m_borderScale * right(n, 0);
}

} // namespace oos::linalg
