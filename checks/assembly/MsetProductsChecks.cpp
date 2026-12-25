// The checks of the products that eliminate the dependent DOFs from a matrix (assembly::MsetProducts): against the
// same elimination made on the full matrix, term by term, on a chain of nodes of 6, 3 and 1 DOFs.

#include "CheckRunner.hpp"
#include "oos/assembly/constraints/MsetProducts.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>
#include <span>
#include <stdexcept>
#include <vector>

namespace
{

using oos::assembly::ConstraintTerm;
using oos::assembly::MsetProducts;
using oos::base::DofIndex;

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 28;
constexpr double TOLERANCE = 1.0e-13;

struct Groups
{
    std::vector<std::int64_t> offsets{0};
    std::vector<std::int32_t> nodes;

    void add(const std::set<std::int32_t>& group)
    {
        nodes.insert(nodes.end(), group.begin(), group.end());
        offsets.push_back(static_cast<std::int64_t>(nodes.size()));
    }
};

// A value that looks like nothing else, the same at every run.
double valueOf(std::size_t i, std::size_t j)
{
    return std::sin(1.0 + 12.9898 * static_cast<double>(i) + 78.233 * static_cast<double>(j));
}

// Nodes in a chain, each coupled to the next two. The nodes of the second half that `isDependent` names have DOFs that
// follow those of three nodes of the first half (so row nodes come before and after the column nodes), all their DOFs
// or some of them only; the pattern has the couplings the elimination needs.
class Chain
{
public:
    explicit Chain(std::int32_t nodeCount, bool hasCouplings = true) : m_nodeCount(nodeCount)
    {
        std::vector<std::int32_t> firstDof{0};
        for (std::int32_t n = 0; n < nodeCount; ++n)
        {
            dofCounts.push_back(n % 7 == 3 ? 1 : n % 5 == 2 ? 3 : 6);
            firstDof.push_back(firstDof.back() + dofCounts.back());
        }
        dofCount = static_cast<std::size_t>(firstDof.back());
        std::vector<std::set<std::int32_t>> read(static_cast<std::size_t>(nodeCount)); // by the relations of a node
        for (std::int32_t n = nodeCount / 2; n < nodeCount; ++n)
        {
            if (n % 3 == 0)
                continue;
            const std::int32_t base = (n - nodeCount / 2) / 4;
            const int dependentCount = n % 2 == 0 ? dofCounts[static_cast<std::size_t>(n)] : 1;
            for (int c = 0; c < dependentCount; ++c)
            {
                dependents.push_back(firstDof[static_cast<std::size_t>(n)] + c);
                rows.emplace_back();
                for (const std::int32_t target : {base, base + 1, base + 5})
                {
                    read[static_cast<std::size_t>(n)].insert(target);
                    for (DofIndex dof = firstDof[static_cast<std::size_t>(target)];
                         dof < firstDof[static_cast<std::size_t>(target) + 1]; ++dof)
                        if ((dof + c) % 4 != 0)
                            rows.back().push_back({dof, valueOf(dependents.size(), static_cast<std::size_t>(dof))});
                }
            }
        }
        for (std::int32_t n = 0; n + 2 < nodeCount; ++n)
        {
            std::set<std::int32_t> group{n, n + 1, n + 2};
            elements.add(group);
            for (const std::int32_t node : {n, n + 1, n + 2})
                if (hasCouplings)
                    group.insert(read[static_cast<std::size_t>(node)].begin(),
                                 read[static_cast<std::size_t>(node)].end());
            couplings.add(group);
        }
    }

    [[nodiscard]] oos::linalg::NodeGraph graph(oos::base::MemoryBudget& budget) const
    {
        const std::vector<oos::linalg::NodeGroupList> lists{{elements.offsets, elements.nodes},
                                                            {couplings.offsets, couplings.nodes}};
        return {m_nodeCount, lists, budget, nullptr};
    }
    [[nodiscard]] oos::assembly::RelationRows relations() const
    {
        return {dependents, [this](std::size_t row) { return std::span<const ConstraintTerm>(rows[row]); }};
    }

    // A symmetric matrix with terms between the nodes of the elements only.
    void fill(oos::linalg::BlockSparseMatrix& matrix) const
    {
        const oos::linalg::SparsePattern& pattern = matrix.pattern();
        for (std::int32_t column = 0; column < m_nodeCount; ++column)
            for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
            {
                const std::int32_t row = pattern.blockRow(block);
                if (row - column > 2)
                    continue;
                const auto rowCount = static_cast<std::size_t>(pattern.nodeDofCount(row));
                for (std::size_t j = 0; j < static_cast<std::size_t>(pattern.nodeDofCount(column)); ++j)
                    for (std::size_t i = 0; i < rowCount; ++i)
                    {
                        const std::size_t a = static_cast<std::size_t>(pattern.firstDof(row)) + i;
                        const std::size_t b = static_cast<std::size_t>(pattern.firstDof(column)) + j;
                        matrix.blockValues(block)[i + rowCount * j] = valueOf(std::max(a, b), std::min(a, b));
                    }
            }
    }

    // Kgg + K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm on the full matrix.
    [[nodiscard]] std::vector<double> eliminated(const std::vector<double>& full) const
    {
        std::vector<std::int32_t> rowOf(dofCount, -1);
        for (std::size_t r = 0; r < dependents.size(); ++r)
            rowOf[static_cast<std::size_t>(dependents[r])] = static_cast<std::int32_t>(r);
        // Each DOF as its combination of independent DOFs: itself, or its relation.
        const auto termsOf = [&](std::size_t dof)
        {
            return rowOf[dof] < 0 ? std::vector<ConstraintTerm>{{static_cast<DofIndex>(dof), 1.0}}
                                  : rows[static_cast<std::size_t>(rowOf[dof])];
        };
        std::vector<double> result = full;
        for (std::size_t i = 0; i < dofCount; ++i)
            for (std::size_t j = 0; j < dofCount; ++j)
            {
                if ((rowOf[i] < 0 && rowOf[j] < 0) || full[i + dofCount * j] == 0.0)
                    continue;
                for (const ConstraintTerm& a : termsOf(i))
                    for (const ConstraintTerm& b : termsOf(j))
                        result[static_cast<std::size_t>(a.dof) + dofCount * static_cast<std::size_t>(b.dof)] +=
                            a.coefficient * full[i + dofCount * j] * b.coefficient;
            }
        return result;
    }

    std::vector<std::uint8_t> dofCounts;
    std::size_t dofCount = 0;
    std::vector<DofIndex> dependents;
    std::vector<std::vector<ConstraintTerm>> rows;
    Groups elements;
    Groups couplings;

private:
    std::int32_t m_nodeCount;
};

std::vector<double> fullOf(const oos::linalg::BlockSparseMatrix& matrix)
{
    const oos::linalg::SparsePattern& pattern = matrix.pattern();
    const auto dofCount = static_cast<std::size_t>(pattern.dofCount());
    std::vector<double> full(dofCount * dofCount, 0.0);
    for (std::int32_t column = 0; column < pattern.nodeCount(); ++column)
        for (std::int64_t block = pattern.columnBegin(column); block < pattern.columnBegin(column + 1); ++block)
        {
            const std::int32_t row = pattern.blockRow(block);
            const auto rowCount = static_cast<std::size_t>(pattern.nodeDofCount(row));
            for (std::size_t j = 0; j < static_cast<std::size_t>(pattern.nodeDofCount(column)); ++j)
                for (std::size_t i = 0; i < rowCount; ++i)
                {
                    const std::size_t a = static_cast<std::size_t>(pattern.firstDof(row)) + i;
                    const std::size_t b = static_cast<std::size_t>(pattern.firstDof(column)) + j;
                    full[a + dofCount * b] = matrix.blockValues(block)[i + rowCount * j];
                    if (row != column)
                        full[b + dofCount * a] = full[a + dofCount * b];
                }
        }
    return full;
}

} // namespace

CHECK_CASE("elimination of the dependent DOFs: the products are those of the full matrix")
{
    const Chain chain(160);
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const oos::linalg::NodeGraph graph = chain.graph(budget);
    const oos::linalg::SparsePattern pattern(graph, chain.dofCounts, budget);
    oos::linalg::BlockSparseMatrix matrix(pattern, budget, "matrix");
    chain.fill(matrix);
    const std::vector<double> before(matrix.values().begin(), matrix.values().end());
    const std::vector<double> expected = chain.eliminated(fullOf(matrix));

    const MsetProducts products(pattern, graph, chain.relations(), budget, nullptr);
    const auto isChanged = products.changedBlocks(budget);
    products.addTo(matrix.values(), isChanged.span());

    const std::vector<double> found = fullOf(matrix);
    double largest = 0.0;
    double error = 0.0;
    for (std::size_t t = 0; t < found.size(); ++t)
    {
        largest = std::max(largest, std::abs(expected[t]));
        error = std::max(error, std::abs(found[t] - expected[t]));
    }
    runner.expectNear(error / largest, 0.0, TOLERANCE, "the largest difference of a term");
    std::size_t changedCount = 0;
    std::size_t unflaggedCount = 0;
    for (std::int64_t block = 0; block < pattern.blockCount(); ++block)
    {
        const auto first = static_cast<std::ptrdiff_t>(pattern.blockValueOffset(block));
        const auto values = matrix.blockValues(block);
        if (std::equal(values.begin(), values.end(), before.begin() + first))
            continue;
        ++changedCount;
        unflaggedCount += isChanged[static_cast<std::size_t>(block)] == 0 ? 1 : 0;
    }
    runner.expect(changedCount > 0 && unflaggedCount == 0, "every block changed is flagged");
}

CHECK_CASE("elimination of the dependent DOFs: the same bits on one thread and on several")
{
    const Chain chain(4000); // more nodes with dependent DOFs than two batches
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const oos::linalg::NodeGraph graph = chain.graph(budget);
    const oos::linalg::SparsePattern pattern(graph, chain.dofCounts, budget);
    oos::base::ThreadPool pool(4);
    oos::linalg::BlockSparseMatrix serial(pattern, budget, "one thread");
    oos::linalg::BlockSparseMatrix parallel(pattern, budget, "four threads");
    chain.fill(serial);
    chain.fill(parallel);
    const MsetProducts serialProducts(pattern, graph, chain.relations(), budget, nullptr);
    const MsetProducts parallelProducts(pattern, graph, chain.relations(), budget, &pool);
    serialProducts.addTo(serial.values(), {});
    parallelProducts.addTo(parallel.values(), {});
    runner.expect(std::equal(serial.values().begin(), serial.values().end(), parallel.values().begin()),
                  "the values of the matrix");
    const auto serialFlags = serialProducts.changedBlocks(budget);
    const auto parallelFlags = parallelProducts.changedBlocks(budget);
    runner.expect(std::equal(serialFlags.span().begin(), serialFlags.span().end(), parallelFlags.span().begin()),
                  "the flags of the blocks changed");
}

CHECK_CASE("elimination of the dependent DOFs: a product outside the pattern is refused")
{
    const Chain chain(40, false);
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const oos::linalg::NodeGraph graph = chain.graph(budget);
    const oos::linalg::SparsePattern pattern(graph, chain.dofCounts, budget);
    oos::linalg::BlockSparseMatrix matrix(pattern, budget, "matrix");
    chain.fill(matrix);
    bool isRefused = false;
    try
    {
        MsetProducts(pattern, graph, chain.relations(), budget, nullptr).addTo(matrix.values(), {});
    }
    catch (const std::invalid_argument&)
    {
        isRefused = true;
    }
    runner.expect(isRefused, "the couplings of the relations are not in the pattern");
}
