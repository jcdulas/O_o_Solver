#include "oos/reduction/condense/LocalRelations.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/reduction/condense/SymmetricBlockAccess.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace oos::reduction
{

namespace
{

// The products of LocalRelations::eliminate, one node of the matrix at a time. With m the dependent DOFs, the rows of
// a node of Y = K̄(:, m)·Gm are made first, then added to K:
//     an independent DOF i:  K(i, j) += Y(i, j) and K(j, i) += Y(i, j)       (K̄nm·Gm and its transpose)
//     a dependent DOF e:     K(k, j) += Gm(e, k)·Y(e, j) for each term k of e (Gmᵀ·K̄mm·Gm)
// PERFORMANCE: the terms of K̄mm were once expanded pair by pair, terms(d) × terms(e) for each (d, e). The relations of
// a glued shell of the mixed hybrid formulation have hundreds of terms and couple hundreds of dependent DOFs to one
// another: in the static analysis of two glued sheets of 12 942 DOFs in 32 units, the stage of the interface took 37 s
// so, and 2.5 s with the two products. The rows of a node are dense and sorted, so a block is looked up once.
class RelationProducts
{
public:
    RelationProducts(const LocalRelations& relations, const linalg::SparsePattern& pattern,
                     std::span<const std::int64_t> firstDof, std::span<double> values, EliminatedBlocks blocks,
                     base::MemoryBudget& budget)
        : m_relations(&relations),
          m_firstDof(firstDof),
          m_access(pattern, firstDof, values),
          m_blocks(blocks),
          m_rowOfDof(budget, static_cast<std::size_t>(firstDof.back()), "relations row of DOF"),
          m_nodeOfDof(budget, static_cast<std::size_t>(firstDof.back()), "relations node of DOF"),
          m_columnOfDof(budget, static_cast<std::size_t>(firstDof.back()), "relations column of DOF")
    {
        std::fill(m_rowOfDof.data(), m_rowOfDof.data() + m_rowOfDof.size(), NONE);
        std::fill(m_columnOfDof.data(), m_columnOfDof.data() + m_columnOfDof.size(), NONE);
        for (std::size_t r = 0; r < relations.rowCount(); ++r)
            m_rowOfDof[static_cast<std::size_t>(relations.dependent(r))] = static_cast<std::int32_t>(r);
        for (std::size_t n = 0; n + 1 < firstDof.size(); ++n)
            for (std::int64_t dof = firstDof[n]; dof < firstDof[n + 1]; ++dof)
                m_nodeOfDof[static_cast<std::size_t>(dof)] = static_cast<std::int32_t>(n);
    }

    // Adds the products of every node, by increasing node.
    void addTo(const linalg::NodeGraph& graph)
    {
        for (std::int32_t node = 0; static_cast<std::size_t>(node) + 1 < m_firstDof.size(); ++node)
        {
            readDependentTerms(graph, node);
            if (m_read.empty())
                continue;
            makeProducts(node);
            for (std::int64_t i = firstDofOf(node); i < firstDofOf(node + 1); ++i)
                if (rowOf(i) == NONE)
                    addIndependentRow(i, node);
            addDependentRows(node);
            for (const std::int64_t column : m_columns)
                m_columnOfDof[static_cast<std::size_t>(column)] = NONE;
        }
    }

private:
    static constexpr std::int32_t NONE = -1;

    // A term K(i, d) other than 0 on a dependent DOF d: the component of i on its node, and the row of d.
    struct ReadTerm
    {
        std::size_t component = 0;
        std::size_t relation = 0;
        double value = 0.0;
    };
    // A term of the row of a dependent DOF of the node: the component of that DOF, the independent DOF, Gm(e, k).
    struct TargetTerm
    {
        std::int64_t dof = 0;
        std::size_t component = 0;
        double coefficient = 0.0;
    };

    [[nodiscard]] std::int64_t firstDofOf(std::int32_t node) const
    {
        return m_firstDof[static_cast<std::size_t>(node)];
    }
    [[nodiscard]] std::int32_t rowOf(std::int64_t dof) const { return m_rowOfDof[static_cast<std::size_t>(dof)]; }
    [[nodiscard]] std::int32_t nodeOf(std::int64_t dof) const { return m_nodeOfDof[static_cast<std::size_t>(dof)]; }
    [[nodiscard]] double* productsOf(std::size_t component) { return m_products.data() + component * m_columns.size(); }

    // The terms K(i, d) of the DOFs i of a node on the dependent DOFs d. No product is added to such a term, so the
    // values read are those before the elimination whatever the nodes done before.
    void readDependentTerms(const linalg::NodeGraph& graph, std::int32_t node)
    {
        m_read.clear();
        readDependentTermsOn(node, node);
        for (const std::int32_t neighbour : graph.neighbours(node))
            readDependentTermsOn(node, neighbour);
    }

    void readDependentTermsOn(std::int32_t node, std::int32_t neighbour)
    {
        SymmetricBlockAccess::BlockCursor cursor;
        for (std::int64_t d = firstDofOf(neighbour); d < firstDofOf(neighbour + 1); ++d)
        {
            if (rowOf(d) == NONE)
                continue;
            for (std::int64_t i = firstDofOf(node); i < firstDofOf(node + 1); ++i)
                if (const double value = m_access.read(i, node, d, neighbour, cursor); value != 0.0)
                    m_read.push_back(
                        {static_cast<std::size_t>(i - firstDofOf(node)), static_cast<std::size_t>(rowOf(d)), value});
        }
    }

    // The rows of Y of a node, dense on the independent DOFs its dependent neighbours depend on (m_columns).
    void makeProducts(std::int32_t node)
    {
        m_columns.clear();
        for (const ReadTerm& read : m_read)
            for (const LocalTerm& term : m_relations->terms(read.relation))
                if (std::int32_t& column = m_columnOfDof[static_cast<std::size_t>(term.dof)]; column == NONE)
                {
                    column = 0; // its place is known once the DOFs are sorted
                    m_columns.push_back(term.dof);
                }
        std::sort(m_columns.begin(), m_columns.end());
        for (std::size_t c = 0; c < m_columns.size(); ++c)
            m_columnOfDof[static_cast<std::size_t>(m_columns[c])] = static_cast<std::int32_t>(c);
        m_products.assign(static_cast<std::size_t>(firstDofOf(node + 1) - firstDofOf(node)) * m_columns.size(), 0.0);
        for (const ReadTerm& read : m_read)
        {
            double* const row = productsOf(read.component);
            for (const LocalTerm& term : m_relations->terms(read.relation))
                row[m_columnOfDof[static_cast<std::size_t>(term.dof)]] += read.value * term.coefficient;
        }
    }

    // The columns that a row of a node writes: the matrix stores the blocks of the nodes up to its own.
    [[nodiscard]] std::pair<std::size_t, std::size_t> writtenColumns(std::int32_t node) const
    {
        const auto placeOf = [this](std::int64_t dof)
        {
            return static_cast<std::size_t>(std::lower_bound(m_columns.begin(), m_columns.end(), dof) -
                                            m_columns.begin());
        };
        return {m_blocks == EliminatedBlocks::Diagonal ? placeOf(firstDofOf(node)) : 0, placeOf(firstDofOf(node + 1))};
    }

    // K(i, j) += Y(i, j) and K(j, i) += Y(i, j), each on the blocks stored.
    void addIndependentRow(std::int64_t i, std::int32_t node)
    {
        const double* const row = productsOf(static_cast<std::size_t>(i - firstDofOf(node)));
        const auto [first, last] = writtenColumns(node);
        SymmetricBlockAccess::BlockCursor cursor;
        for (std::size_t c = first; c < last; ++c)
            addTerm(i, node, m_columns[c], row[c], cursor);
        const std::size_t transposedLast = m_blocks == EliminatedBlocks::Diagonal ? last : m_columns.size();
        for (std::size_t c = 0; c < transposedLast; ++c)
            if (nodeOf(m_columns[c]) >= node)
                addTerm(m_columns[c], nodeOf(m_columns[c]), i, row[c], cursor);
    }

    // K(k, j) += Σ_e Gm(e, k)·Y(e, j) over the dependent DOFs e of the node: the rows of a node depend on much the same
    // DOFs k, so their sum is made on a dense row before it is added to the blocks.
    void addDependentRows(std::int32_t node)
    {
        m_targets.clear();
        for (std::int64_t e = firstDofOf(node); e < firstDofOf(node + 1); ++e)
            if (rowOf(e) != NONE)
                for (const LocalTerm& term : m_relations->terms(static_cast<std::size_t>(rowOf(e))))
                    m_targets.push_back({term.dof, static_cast<std::size_t>(e - firstDofOf(node)), term.coefficient});
        std::sort(m_targets.begin(), m_targets.end(), [](const TargetTerm& a, const TargetTerm& b)
                  { return a.dof != b.dof ? a.dof < b.dof : a.component < b.component; });
        m_sum.assign(m_columns.size(), 0.0);
        for (std::size_t t = 0; t < m_targets.size();)
        {
            const std::int64_t k = m_targets[t].dof;
            const auto [first, last] = writtenColumns(nodeOf(k));
            std::fill(m_sum.begin(), m_sum.end(), 0.0);
            for (; t < m_targets.size() && m_targets[t].dof == k; ++t)
            {
                const double* const row = productsOf(m_targets[t].component);
                for (std::size_t c = first; c < last; ++c)
                    m_sum[c] += m_targets[t].coefficient * row[c];
            }
            SymmetricBlockAccess::BlockCursor cursor;
            for (std::size_t c = first; c < last; ++c)
                addTerm(k, nodeOf(k), m_columns[c], m_sum[c], cursor);
        }
    }

    // Adds a product; one that is 0 needs no block.
    void addTerm(std::int64_t i, std::int32_t nodeOfI, std::int64_t j, double value,
                 SymmetricBlockAccess::BlockCursor& cursor) const
    {
        if (value != 0.0)
            m_access.add(i, nodeOfI, j, nodeOf(j), value, cursor);
    }

    const LocalRelations* m_relations;
    std::span<const std::int64_t> m_firstDof;
    SymmetricBlockAccess m_access;
    EliminatedBlocks m_blocks;
    base::BudgetedBuffer<std::int32_t> m_rowOfDof; // the row of a dependent DOF, NONE for the others
    base::BudgetedBuffer<std::int32_t> m_nodeOfDof;
    base::BudgetedBuffer<std::int32_t> m_columnOfDof; // the place of a DOF in m_columns, NONE outside a node's products
    // Of the current node (bounded by its degree and the terms of its relations).
    std::vector<ReadTerm> m_read;
    std::vector<std::int64_t> m_columns; // increasing
    std::vector<double> m_products;      // Y, one row of m_columns.size() values for each DOF of the node
    std::vector<TargetTerm> m_targets;
    std::vector<double> m_sum;
};

} // namespace

LocalRelations::LocalRelations(std::size_t rowCount, std::size_t termCount, base::MemoryBudget& budget,
                               const std::string& label)
    : m_dependents(budget, rowCount, label), m_offsets(budget, rowCount, label), m_terms(budget, termCount, label)
{
}

void LocalRelations::appendRow(std::int64_t dependent)
{
    if (m_rowCount == m_dependents.size())
        throw std::logic_error(base::concatenate({"LocalRelations: more than the ", std::to_string(m_dependents.size()),
                                                  " rows given (an internal error: report it)"}));
    if (m_rowCount > 0 && dependent <= m_dependents[m_rowCount - 1])
        throw std::logic_error(
            base::concatenate({"LocalRelations: dependent DOF ", std::to_string(dependent), " after ",
                               std::to_string(m_dependents[m_rowCount - 1]),
                               "; the rows come by increasing dependent DOF (an internal error: report it)"}));
    m_dependents[m_rowCount] = dependent;
    m_offsets[m_rowCount] = static_cast<std::int64_t>(m_termCount);
    ++m_rowCount;
}

void LocalRelations::appendTerm(LocalTerm term)
{
    if (m_rowCount == 0 || m_termCount == m_terms.size())
        throw std::logic_error(
            base::concatenate({"LocalRelations: a term before the first row or past the ",
                               std::to_string(m_terms.size()), " terms given (an internal error: report it)"}));
    m_terms[m_termCount++] = term;
}

void LocalRelations::eliminate(const linalg::SparsePattern& pattern, std::span<const std::int64_t> firstDof,
                               const linalg::NodeGraph& graph, std::span<double> values, base::MemoryBudget& budget,
                               EliminatedBlocks blocks) const
{
    if (m_rowCount > 0)
        RelationProducts(*this, pattern, firstDof, values, blocks, budget).addTo(graph);
}

void LocalRelations::reduce(std::span<double> loads) const noexcept
{
    for (std::size_t r = 0; r < m_rowCount; ++r)
    {
        double& dependentLoad = loads[static_cast<std::size_t>(m_dependents[r])];
        if (dependentLoad == 0.0)
            continue;
        for (const LocalTerm& term : terms(r))
            loads[static_cast<std::size_t>(term.dof)] += term.coefficient * dependentLoad;
        dependentLoad = 0.0;
    }
}

void LocalRelations::expand(std::span<double> values, std::span<const std::uint8_t> isSkipped) const noexcept
{
    for (std::size_t r = 0; r < m_rowCount; ++r)
    {
        if (!isSkipped.empty() && isSkipped[r] != 0)
            continue;
        double sum = 0.0;
        for (const LocalTerm& term : terms(r))
            sum += term.coefficient * values[static_cast<std::size_t>(term.dof)];
        values[static_cast<std::size_t>(m_dependents[r])] = sum;
    }
}

} // namespace oos::reduction
