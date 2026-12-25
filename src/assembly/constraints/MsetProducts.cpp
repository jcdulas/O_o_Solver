#include "oos/assembly/constraints/MsetProducts.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"
#include "oos/base/threading/ParallelFor.hpp"

#include <algorithm>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::assembly
{

namespace
{

// The nodes with dependent DOFs whose products are made together: enough to share out, few enough to hold (up
// to 30 MB for shells glued at the degree 4 of the mixed hybrid formulation).
constexpr std::size_t NODES_PER_BATCH = 512;
constexpr std::size_t NODES_PER_PIECE = 8;
// The pieces the columns of a batch are shared in, each of about the same work.
constexpr std::size_t COLUMN_PIECES = 64;

// Rows of values on the DOFs of some nodes, one row after the other: the nodes, increasing, and where the DOFs of each
// start in a row (one more: the length of a row).
struct NodeRows
{
    std::span<const std::int32_t> nodes;
    std::span<const std::int32_t> starts;
    const double* values = nullptr;

    [[nodiscard]] std::size_t startOf(std::size_t place) const { return static_cast<std::size_t>(starts[place]); }
    [[nodiscard]] std::size_t length() const { return startOf(nodes.size()); }
};

// The same with its own memory, used again from one node to the next.
struct OwnedNodeRows
{
    std::vector<std::int32_t> nodes;
    std::vector<std::int32_t> starts;
    std::vector<double> values;

    [[nodiscard]] NodeRows view() const { return {nodes, starts, values.data()}; }
    // Where the DOFs of one of the nodes start in a row.
    [[nodiscard]] std::size_t startOfNode(std::int32_t node) const
    {
        const auto place = std::lower_bound(nodes.begin(), nodes.end(), node) - nodes.begin();
        return static_cast<std::size_t>(starts[static_cast<std::size_t>(place)]);
    }
    // Takes the nodes gathered: sorted, each once, their DOFs counted and `rowCount` rows of zeros made.
    void prepare(const linalg::SparsePattern& pattern, std::size_t rowCount)
    {
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        starts.assign(1, 0);
        for (const std::int32_t node : nodes)
            starts.push_back(starts.back() + pattern.nodeDofCount(node));
        values.assign(rowCount * static_cast<std::size_t>(starts.back()), 0.0);
    }
};

// The terms of a matrix between the DOFs of two nodes, whichever of the two is the row node of the block stored: term
// (i, j) is at values[i·rowStride + j·columnStride]; null values when the pattern does not couple the nodes.
struct TermsOfTwoNodes
{
    const double* values = nullptr;
    std::size_t rowStride = 0;
    std::size_t columnStride = 0;
};

TermsOfTwoNodes termsBetween(const linalg::SparsePattern& pattern, std::span<const double> values, std::int32_t node,
                             std::int32_t other)
{
    const std::int64_t block = pattern.findBlock(std::max(node, other), std::min(node, other));
    if (block < 0)
        return {};
    const double* const first = values.data() + pattern.blockValueOffset(block);
    if (node >= other)
        return {first, 1, static_cast<std::size_t>(pattern.nodeDofCount(node))};
    return {first, static_cast<std::size_t>(pattern.nodeDofCount(other)), 1};
}

// A run of nodes whose columns of the matrix one piece writes.
struct ColumnRange
{
    std::int32_t begin = 0;
    std::int32_t end = 0;
};

// What a node with dependent DOFs adds to a matrix: Z and V (MsetProducts.hpp), and what was read for them.
struct NodeProducts
{
    std::vector<std::int32_t> readNodes; // the nodes coupled to it by a term other than zero, or that may be
    OwnedNodeRows coupled;               // Z
    OwnedNodeRows reached;               // V
};

// Calls visit(place, firstRow) for each of the nodes of `columns` in the range, with the first of the nodes of `rows`
// from it on (the blocks stored have their row node there), when there is one.
template <typename Visit>
void forEachColumn(const NodeRows& columns, const NodeRows& rows, ColumnRange range, Visit visit)
{
    const auto begin = columns.nodes.begin();
    const auto end = columns.nodes.end();
    for (auto it = std::lower_bound(begin, end, range.begin); it != end && *it < range.end; ++it)
    {
        const auto row = std::lower_bound(rows.nodes.begin(), rows.nodes.end(), *it);
        if (row != rows.nodes.end())
            visit(static_cast<std::size_t>(it - begin), static_cast<std::size_t>(row - rows.nodes.begin()));
    }
}

// Calls visit(block, place) for the blocks of a column of the matrix on the nodes of `rows` from `firstRow` on; the
// block is empty when the pattern does not have it. Both lists are sorted: the search goes on from the block before.
template <typename Visit>
void forEachBlock(const linalg::SparsePattern& pattern, std::int32_t column, const NodeRows& rows, std::size_t firstRow,
                  Visit visit)
{
    std::int64_t block = pattern.columnBegin(column);
    const std::int64_t end = pattern.columnBegin(column + 1);
    for (std::size_t place = firstRow; place < rows.nodes.size(); ++place)
    {
        const std::int32_t node = rows.nodes[place];
        while (block < end && pattern.blockRow(block) < node)
            ++block;
        const bool isFound = block < end && pattern.blockRow(block) == node;
        visit(isFound ? std::optional<std::int64_t>(block) : std::nullopt, place);
    }
}

// Shares the columns that the nodes of a batch write in runs of about the same work, the terms of their products.
std::vector<ColumnRange> shareColumns(std::span<const NodeProducts> batch, std::span<const NodeRows> relations)
{
    struct ColumnWork
    {
        std::int32_t node = 0;
        std::size_t termCount = 0;
    };
    constexpr ColumnRange ALL{0, std::numeric_limits<std::int32_t>::max()};
    std::vector<ColumnWork> works; // bounded by the relations of a batch
    std::size_t total = 0;
    const auto addWorks = [&](const NodeRows& columns, const NodeRows& rows)
    {
        forEachColumn(columns, rows, ALL,
                      [&](std::size_t place, std::size_t firstRow)
                      {
                          works.push_back({columns.nodes[place], rows.length() - rows.startOf(firstRow)});
                          total += works.back().termCount;
                      });
    };
    for (std::size_t n = 0; n < batch.size(); ++n)
    {
        addWorks(relations[n], batch[n].reached.view());
        addWorks(batch[n].coupled.view(), relations[n]);
    }
    std::sort(works.begin(), works.end(), [](const ColumnWork& a, const ColumnWork& b) { return a.node < b.node; });

    std::vector<ColumnRange> ranges;
    std::size_t done = 0;
    for (std::size_t w = 0; w < works.size();)
    {
        const std::int32_t begin = works[w].node;
        const std::size_t goal = total * (ranges.size() + 1) / COLUMN_PIECES;
        std::int32_t last = begin;
        while (w < works.size() && (done < goal || works[w].node == last))
        {
            last = works[w].node;
            done += works[w++].termCount;
        }
        ranges.push_back({begin, last + 1});
    }
    return ranges;
}

// Writes the products in the columns of the matrix; one for each piece.
class ColumnWriter
{
public:
    ColumnWriter(const linalg::SparsePattern& pattern, std::span<double> values,
                 std::span<const std::uint8_t> changedBlocks)
        : m_pattern(&pattern), m_values(values), m_changedBlocks(changedBlocks)
    {
    }

    // K(i, j) += Σ_d rows(d, i)·columns(d, j) for the DOFs j of the columns of a range and the DOFs i of the blocks
    // stored in them; both matrices have `rowCount` rows d.
    void add(const NodeRows& columns, const NodeRows& rows, std::size_t rowCount, ColumnRange range)
    {
        forEachColumn(columns, rows, range,
                      [&](std::size_t place, std::size_t firstRow)
                      {
                          sumProducts(columns, place, rows, firstRow, rowCount);
                          writeSums(columns.nodes[place], rows, firstRow);
                      });
    }

private:
    // The sums over d for the DOFs of one column node, each on all the DOFs i: the loops the processor vectorises.
    void sumProducts(const NodeRows& columns, std::size_t place, const NodeRows& rows, std::size_t firstRow,
                     std::size_t rowCount)
    {
        const std::size_t firstTerm = rows.startOf(firstRow);
        m_length = rows.length() - firstTerm;
        const std::size_t columnBegin = columns.startOf(place);
        const std::size_t columnCount = columns.startOf(place + 1) - columnBegin;
        m_sums.assign(columnCount * m_length, 0.0);
        for (std::size_t j = 0; j < columnCount; ++j)
            for (std::size_t d = 0; d < rowCount; ++d)
            {
                const double factor = columns.values[d * columns.length() + columnBegin + j];
                if (factor == 0.0)
                    continue;
                const double* const row = rows.values + d * rows.length() + firstTerm;
                double* const sum = m_sums.data() + j * m_length;
                for (std::size_t i = 0; i < m_length; ++i)
                    sum[i] += factor * row[i];
            }
    }

    void writeSums(std::int32_t columnNode, const NodeRows& rows, std::size_t firstRow)
    {
        const std::size_t firstTerm = rows.startOf(firstRow);
        const auto columnCount = static_cast<std::size_t>(m_pattern->nodeDofCount(columnNode));
        forEachBlock(*m_pattern, columnNode, rows, firstRow,
                     [&](std::optional<std::int64_t> block, std::size_t place)
                     {
                         const double* const sums = m_sums.data() + (rows.startOf(place) - firstTerm);
                         const std::size_t count = rows.startOf(place + 1) - rows.startOf(place);
                         if (!isWritable(block, sums, count, columnCount, rows.nodes[place], columnNode))
                             return;
                         double* const values = m_values.data() + m_pattern->blockValueOffset(*block);
                         for (std::size_t j = 0; j < columnCount; ++j)
                             for (std::size_t i = 0; i < count; ++i)
                                 values[i + count * j] += sums[i + m_length * j];
                     });
    }

    // Whether the block can take its sums; when it cannot, sums of zero are left out and others refused.
    [[nodiscard]] bool isWritable(std::optional<std::int64_t> block, const double* sums, std::size_t count,
                                  std::size_t columnCount, std::int32_t rowNode, std::int32_t columnNode) const
    {
        const bool isFlagged =
            block && (m_changedBlocks.empty() || m_changedBlocks[static_cast<std::size_t>(*block)] != 0);
        if (isFlagged)
            return true;
        bool isZero = true;
        for (std::size_t j = 0; j < columnCount; ++j)
            for (std::size_t i = 0; i < count; ++i)
                isZero = isZero && sums[i + m_length * j] == 0.0;
        if (isZero)
            return false;
        if (!block)
            throw std::invalid_argument(base::concatenate(
                {"MsetElimination: a term of nodes ", std::to_string(rowNode), " and ", std::to_string(columnNode),
                 " of Knn is outside the pattern of the stiffness; build the node graph with MsetCouplings"}));
        // The blocks saved from the flags would not give the matrix before the elimination back.
        throw base::InternalError(base::concatenate(
            {"MsetElimination: the elimination of the dependent DOFs writes in block ", std::to_string(*block),
             " of the matrix, which was not saved (a bug of O_o_Solver, report it)"}));
    }

    const linalg::SparsePattern* m_pattern;
    std::span<double> m_values;
    std::span<const std::uint8_t> m_changedBlocks;
    std::vector<double> m_sums; // one row of m_length sums for each DOF of the column node
    std::size_t m_length = 0;
};

} // namespace

// The rows of Gm gathered by node with dependent DOFs, each node's on the nodes that one of them reads.
class MsetProducts::NodeRelations
{
public:
    NodeRelations(const linalg::SparsePattern& pattern, const RelationRows& relations, base::MemoryBudget& budget,
                  base::ThreadPool* pool)
        : m_placeOfNode(budget, static_cast<std::size_t>(pattern.nodeCount()), LABEL),
          m_components(budget, relations.dependents.size(), LABEL)
    {
        findDependentNodes(pattern, relations, budget);
        findTargets(pattern, relations, budget, pool);
        base::parallelFor(pool, count(), NODES_PER_PIECE,
                          [&](std::size_t begin, std::size_t end)
                          {
                              for (std::size_t n = begin; n < end; ++n)
                                  writeTerms(pattern, relations, n);
                          });
    }

    // The nodes with dependent DOFs, by their place in the increasing order of the nodes.
    [[nodiscard]] std::size_t count() const { return m_nodes.size(); }
    [[nodiscard]] std::int32_t node(std::size_t place) const { return m_nodes[place]; }
    [[nodiscard]] std::optional<std::size_t> placeOf(std::int32_t node) const
    {
        const std::int32_t place = m_placeOfNode[static_cast<std::size_t>(node)];
        return place == 0 ? std::nullopt : std::optional<std::size_t>(static_cast<std::size_t>(place - 1));
    }
    // The components of the dependent DOFs of a node, increasing.
    [[nodiscard]] std::span<const std::uint8_t> componentsOf(std::size_t place) const
    {
        return m_components.span().subspan(static_cast<std::size_t>(m_firstRow[place]), rowCountOf(place));
    }
    [[nodiscard]] std::size_t rowCountOf(std::size_t place) const
    {
        return static_cast<std::size_t>(m_firstRow[place + 1] - m_firstRow[place]);
    }
    // C: the rows of Gm of these DOFs.
    [[nodiscard]] NodeRows rowsOf(std::size_t place) const
    {
        const auto first = static_cast<std::size_t>(m_firstTarget[place]);
        const std::size_t targetCount = static_cast<std::size_t>(m_firstTarget[place + 1]) - first;
        return {m_targets.span().subspan(first, targetCount), m_starts.span().subspan(first + place, targetCount + 1),
                m_values.data() + m_firstValue[place]};
    }

    // Finds the nodes that the products of a node read and those they are on. With the values of a matrix, only the
    // nodes coupled to it by a term other than zero count: the graph also couples the nodes that the relations join.
    void findNodes(const linalg::SparsePattern& pattern, const linalg::NodeGraph& graph, std::span<const double> values,
                   std::size_t place, NodeProducts& products) const
    {
        products.readNodes.clear();
        products.coupled.nodes.clear();
        products.reached.nodes.clear();
        const auto addNode = [&](std::int32_t other)
        {
            if (!values.empty() && !hasTerms(pattern, values, place, other))
                return;
            products.readNodes.push_back(other);
            const std::optional<std::size_t> dependent = placeOf(other);
            if (!dependent || rowCountOf(*dependent) < static_cast<std::size_t>(pattern.nodeDofCount(other)))
            {
                products.coupled.nodes.push_back(other);
                products.reached.nodes.push_back(other);
            }
            if (dependent)
            {
                const std::span<const std::int32_t> targets = rowsOf(*dependent).nodes;
                products.reached.nodes.insert(products.reached.nodes.end(), targets.begin(), targets.end());
            }
        };
        addNode(node(place));
        for (const std::int32_t neighbour : graph.neighbours(node(place)))
            addNode(neighbour);
        products.coupled.prepare(pattern, rowCountOf(place));
        products.reached.prepare(pattern, rowCountOf(place));
    }

    // Makes Z and V of a node from the values of a matrix, on the nodes found.
    void makeProducts(const linalg::SparsePattern& pattern, std::span<const double> values, std::size_t place,
                      NodeProducts& products) const
    {
        for (const std::int32_t other : products.readNodes)
        {
            const TermsOfTwoNodes terms = termsBetween(pattern, values, node(place), other);
            const std::optional<std::size_t> dependent = placeOf(other);
            std::size_t dependentRow = 0; // of `other`: its dependent DOFs come by increasing component
            for (std::size_t e = 0; e < static_cast<std::size_t>(pattern.nodeDofCount(other)); ++e)
            {
                const double* const column = terms.values + e * terms.columnStride;
                if (dependent && dependentRow < rowCountOf(*dependent) && componentsOf(*dependent)[dependentRow] == e)
                    addRelation(column, terms.rowStride, place, rowsOf(*dependent), dependentRow++, products.reached);
                else
                    addIndependent(column, terms.rowStride, place, other, e, products);
            }
        }
    }

private:
    static constexpr const char* LABEL = "relations of the dependent DOFs, by node";

    // The node of a DOF, `node` being that of a DOF before it.
    [[nodiscard]] static std::int32_t nodeFrom(const linalg::SparsePattern& pattern, std::int32_t node,
                                               base::DofIndex dof)
    {
        if (dof < pattern.firstDof(node + 1))
            return node;
        std::int32_t last = pattern.nodeCount(); // firstDof(node) <= dof < firstDof(last)
        while (last - node > 1)
        {
            const std::int32_t middle = node + (last - node) / 2;
            (pattern.firstDof(middle) <= dof ? node : last) = middle;
        }
        return node;
    }

    // Whether a dependent DOF of a node has a term other than zero on a DOF of another one (or on one of its own).
    [[nodiscard]] bool hasTerms(const linalg::SparsePattern& pattern, std::span<const double> values, std::size_t place,
                                std::int32_t other) const
    {
        const TermsOfTwoNodes terms = termsBetween(pattern, values, node(place), other);
        if (terms.values == nullptr)
            return false;
        for (std::size_t e = 0; e < static_cast<std::size_t>(pattern.nodeDofCount(other)); ++e)
            for (const std::uint8_t d : componentsOf(place))
                if (terms.values[d * terms.rowStride + e * terms.columnStride] != 0.0)
                    return true;
        return false;
    }

    // Z(d, i) = K(d, i) and V(d, i) += K(d, i) for an independent DOF i, the column of K given from its first DOF.
    void addIndependent(const double* column, std::size_t stride, std::size_t place, std::int32_t other,
                        std::size_t component, NodeProducts& products) const
    {
        double* coupled = products.coupled.values.data() + products.coupled.startOfNode(other) + component;
        double* reached = products.reached.values.data() + products.reached.startOfNode(other) + component;
        for (const std::uint8_t d : componentsOf(place))
        {
            *coupled = column[d * stride];
            *reached += column[d * stride];
            coupled += products.coupled.starts.back();
            reached += products.reached.starts.back();
        }
    }

    // V(d, :) += K(d, e)·Gm(e, :) for a dependent DOF e, row `row` of `relations`.
    void addRelation(const double* column, std::size_t stride, std::size_t place, const NodeRows& relations,
                     std::size_t row, OwnedNodeRows& reached) const
    {
        const double* const coefficients = relations.values + row * relations.length();
        const auto length = static_cast<std::size_t>(reached.starts.back());
        for (std::size_t target = 0; target < relations.nodes.size(); ++target)
        {
            const std::size_t first = reached.startOfNode(relations.nodes[target]);
            const std::size_t begin = relations.startOf(target);
            const std::size_t count = relations.startOf(target + 1) - begin;
            for (std::size_t r = 0; r < rowCountOf(place); ++r)
            {
                const double term = column[componentsOf(place)[r] * stride];
                double* const sums = reached.values.data() + r * length + first;
                for (std::size_t i = 0; i < count; ++i)
                    sums[i] += term * coefficients[begin + i];
            }
        }
    }

    void findDependentNodes(const linalg::SparsePattern& pattern, const RelationRows& relations,
                            base::MemoryBudget& budget)
    {
        std::vector<std::int32_t> nodes; // copied in a budgeted buffer below
        std::vector<std::int64_t> firstRow;
        std::int32_t node = 0;
        for (std::size_t r = 0; r < relations.dependents.size(); ++r)
        {
            const base::DofIndex dof = relations.dependents[r];
            node = nodeFrom(pattern, node, dof);
            if (nodes.empty() || nodes.back() != node)
            {
                nodes.push_back(node);
                firstRow.push_back(static_cast<std::int64_t>(r));
                m_placeOfNode[static_cast<std::size_t>(node)] = static_cast<std::int32_t>(nodes.size());
            }
            m_components[r] = static_cast<std::uint8_t>(dof - pattern.firstDof(node));
        }
        firstRow.push_back(static_cast<std::int64_t>(relations.dependents.size()));
        m_nodes = base::BudgetedBuffer<std::int32_t>(budget, nodes.size(), LABEL);
        std::copy(nodes.begin(), nodes.end(), m_nodes.data());
        m_firstRow = base::BudgetedBuffer<std::int64_t>(budget, firstRow.size(), LABEL);
        std::copy(firstRow.begin(), firstRow.end(), m_firstRow.data());
    }

    // The nodes the rows of a node read, increasing.
    void listTargets(const linalg::SparsePattern& pattern, const RelationRows& relations, std::size_t place,
                     std::vector<std::int32_t>& targets) const
    {
        targets.clear();
        for (auto r = static_cast<std::size_t>(m_firstRow[place]); r < static_cast<std::size_t>(m_firstRow[place + 1]);
             ++r)
        {
            std::int32_t node = 0;
            for (const ConstraintTerm& term : relations.termsOf(r))
            {
                node = nodeFrom(pattern, node, term.dof);
                if (targets.empty() || targets.back() != node)
                    targets.push_back(node);
            }
        }
        std::sort(targets.begin(), targets.end());
        targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
    }

    // The nodes read, in two passes (their number, then the nodes), and the place of the values.
    void findTargets(const linalg::SparsePattern& pattern, const RelationRows& relations, base::MemoryBudget& budget,
                     base::ThreadPool* pool)
    {
        m_firstTarget = base::BudgetedBuffer<std::int64_t>(budget, count() + 1, LABEL);
        const auto forEachList = [&](auto use)
        {
            base::parallelFor(pool, count(), NODES_PER_PIECE,
                              [&](std::size_t begin, std::size_t end)
                              {
                                  std::vector<std::int32_t> targets; // bounded by the terms of the rows of a node
                                  for (std::size_t n = begin; n < end; ++n)
                                  {
                                      listTargets(pattern, relations, n, targets);
                                      use(n, targets);
                                  }
                              });
        };
        forEachList([&](std::size_t n, const std::vector<std::int32_t>& targets)
                    { m_firstTarget[n + 1] = static_cast<std::int64_t>(targets.size()); });
        for (std::size_t n = 0; n < count(); ++n)
            m_firstTarget[n + 1] += m_firstTarget[n];
        const auto targetTotal = static_cast<std::size_t>(m_firstTarget[count()]);
        m_targets = base::BudgetedBuffer<std::int32_t>(budget, targetTotal, LABEL);
        m_starts = base::BudgetedBuffer<std::int32_t>(budget, targetTotal + count(), LABEL);
        forEachList(
            [&](std::size_t n, const std::vector<std::int32_t>& targets)
            {
                std::int32_t* const nodes = m_targets.data() + m_firstTarget[n];
                std::int32_t* const starts = m_starts.data() + m_firstTarget[n] + static_cast<std::int64_t>(n);
                for (std::size_t t = 0; t < targets.size(); ++t)
                {
                    nodes[t] = targets[t];
                    starts[t + 1] = starts[t] + pattern.nodeDofCount(targets[t]);
                }
            });
        m_firstValue = base::BudgetedBuffer<std::int64_t>(budget, count() + 1, LABEL);
        for (std::size_t n = 0; n < count(); ++n)
            m_firstValue[n + 1] = m_firstValue[n] + static_cast<std::int64_t>(rowCountOf(n) * rowsOf(n).length());
        m_values = base::BudgetedBuffer<double>(budget, static_cast<std::size_t>(m_firstValue[count()]), LABEL);
    }

    void writeTerms(const linalg::SparsePattern& pattern, const RelationRows& relations, std::size_t place)
    {
        const NodeRows rows = rowsOf(place);
        double* row = m_values.data() + m_firstValue[place];
        for (std::size_t r = 0; r < rowCountOf(place); ++r, row += rows.length())
        {
            std::size_t target = 0;
            for (const ConstraintTerm& term : relations.termsOf(static_cast<std::size_t>(m_firstRow[place]) + r))
            {
                while (term.dof >= pattern.firstDof(rows.nodes[target] + 1))
                    ++target;
                row[rows.startOf(target) + static_cast<std::size_t>(term.dof - pattern.firstDof(rows.nodes[target]))] =
                    term.coefficient;
            }
        }
    }

    base::BudgetedBuffer<std::int32_t> m_placeOfNode; // one more than the place of a node, 0 without dependent DOFs
    base::BudgetedBuffer<std::int32_t> m_nodes;
    base::BudgetedBuffer<std::int64_t> m_firstRow;   // of each node, and the number of rows
    base::BudgetedBuffer<std::uint8_t> m_components; // of each row
    base::BudgetedBuffer<std::int64_t> m_firstTarget;
    base::BudgetedBuffer<std::int32_t> m_targets;
    base::BudgetedBuffer<std::int32_t> m_starts; // NodeRows::starts: one more than the nodes read, for each node
    base::BudgetedBuffer<std::int64_t> m_firstValue;
    base::BudgetedBuffer<double> m_values;
};

MsetProducts::MsetProducts(const linalg::SparsePattern& pattern, const linalg::NodeGraph& graph,
                           const RelationRows& relations, base::MemoryBudget& budget, base::ThreadPool* pool)
    : m_pattern(&pattern),
      m_graph(&graph),
      m_pool(pool),
      m_relations(std::make_unique<const NodeRelations>(pattern, relations, budget, pool))
{
}

MsetProducts::~MsetProducts() = default;

template <typename Prepare, typename WriteColumns>
void MsetProducts::forEachBatch(Prepare prepare, WriteColumns writeColumns) const
{
    std::vector<NodeProducts> products(std::min(NODES_PER_BATCH, m_relations->count()));
    std::vector<NodeRows> relations;
    for (std::size_t first = 0; first < m_relations->count(); first += NODES_PER_BATCH)
    {
        const std::size_t count = std::min(NODES_PER_BATCH, m_relations->count() - first);
        base::parallelFor(m_pool, count, NODES_PER_PIECE,
                          [&](std::size_t begin, std::size_t end)
                          {
                              for (std::size_t n = begin; n < end; ++n)
                                  prepare(first + n, products[n]);
                          });
        relations.clear();
        for (std::size_t n = 0; n < count; ++n)
            relations.push_back(m_relations->rowsOf(first + n));
        const std::span<const NodeProducts> batch(products.data(), count);
        const std::vector<ColumnRange> ranges = shareColumns(batch, relations);
        base::parallelFor(m_pool, ranges.size(), 1, [&](std::size_t piece, std::size_t)
                          { writeColumns(first, batch, std::span<const NodeRows>(relations), ranges[piece]); });
    }
}

base::BudgetedBuffer<std::uint8_t> MsetProducts::changedBlocks(base::MemoryBudget& budget) const
{
    base::BudgetedBuffer<std::uint8_t> flags(budget, static_cast<std::size_t>(m_pattern->blockCount()),
                                             "blocks changed by the elimination of the dependent DOFs");
    const auto flagColumns = [&](const NodeRows& columns, const NodeRows& rows, ColumnRange range)
    {
        forEachColumn(columns, rows, range,
                      [&](std::size_t place, std::size_t firstRow)
                      {
                          forEachBlock(*m_pattern, columns.nodes[place], rows, firstRow,
                                       [&](std::optional<std::int64_t> block, std::size_t)
                                       {
                                           if (block)
                                               flags[static_cast<std::size_t>(*block)] = 1;
                                       });
                      });
    };
    forEachBatch(
        [&](std::size_t place, NodeProducts& products)
        { m_relations->findNodes(*m_pattern, *m_graph, {}, place, products); },
        [&](std::size_t, std::span<const NodeProducts> batch, std::span<const NodeRows> relations, ColumnRange range)
        {
            for (std::size_t n = 0; n < batch.size(); ++n)
            {
                flagColumns(relations[n], batch[n].reached.view(), range);
                flagColumns(batch[n].coupled.view(), relations[n], range);
            }
        });
    return flags;
}

void MsetProducts::addTo(std::span<double> values, std::span<const std::uint8_t> changedBlocks) const
{
    forEachBatch(
        [&](std::size_t place, NodeProducts& products)
        {
            m_relations->findNodes(*m_pattern, *m_graph, values, place, products);
            m_relations->makeProducts(*m_pattern, values, place, products);
        },
        [&](std::size_t first, std::span<const NodeProducts> batch, std::span<const NodeRows> relations,
            ColumnRange range)
        {
            ColumnWriter writer(*m_pattern, values, changedBlocks);
            for (std::size_t n = 0; n < batch.size(); ++n)
            {
                const std::size_t rowCount = m_relations->rowCountOf(first + n);
                writer.add(relations[n], batch[n].reached.view(), rowCount, range); // Vᵀ·C
                writer.add(batch[n].coupled.view(), relations[n], rowCount, range); // Cᵀ·Z
            }
        });
}

} // namespace oos::assembly
