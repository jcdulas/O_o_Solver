// The checks of the terms of a block matrix read and written by node-major DOF (reduction::SymmetricBlockAccess) when
// the numbering gives a node more DOFs than the pattern stores for it: the interface problem numbers six DOFs a grid
// point and stores the three translations of a grid point of solids. The terms stored are those of the matrix stored
// whole, the others read 0 and take no value, and the elimination of a relation (reduction::LocalRelations) gives the
// terms it gives on the matrix stored whole. The elimination of relations whose dependent DOFs are coupled to one
// another gives Tᵀ·K·T, made here on dense matrices.

#include "CheckRunner.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"
#include "oos/reduction/condense/LocalRelations.hpp"
#include "oos/reduction/condense/SymmetricBlockAccess.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using oos::linalg::BlockSparseMatrix;
using oos::linalg::NodeGraph;
using oos::linalg::NodeGroupList;
using oos::linalg::SparsePattern;
using oos::reduction::EliminatedBlocks;
using oos::reduction::LocalRelations;
using oos::reduction::LocalTerm;
using oos::reduction::SymmetricBlockAccess;

namespace
{

constexpr std::uint64_t BUDGET_BYTES = std::uint64_t{1} << 24;
constexpr std::size_t NODE_COUNT = 3;
constexpr std::int64_t NUMBERED_DOFS = 6;
constexpr std::int64_t DOF_COUNT = NUMBERED_DOFS * static_cast<std::int64_t>(NODE_COUNT);
// The numbering: six DOFs a node. The storage: the three translations of the first and last nodes.
constexpr std::array<std::int64_t, NODE_COUNT + 1> FIRST_DOF{0, 6, 12, 18};
constexpr std::array<std::uint8_t, NODE_COUNT> STORED_COUNTS{3, 6, 3};
constexpr std::array<std::uint8_t, NODE_COUNT> EVERY_COUNT{6, 6, 6};
// Nodes 0 and 1 are coupled, and nodes 1 and 2; nodes 0 and 2 are not.
constexpr std::array<std::int64_t, 3> GROUP_OFFSETS{0, 2, 4};
constexpr std::array<std::int32_t, 4> GROUP_NODES{0, 1, 1, 2};

std::size_t nodeOf(std::int64_t dof)
{
    return static_cast<std::size_t>(dof / NUMBERED_DOFS);
}

bool isStored(std::int64_t dof)
{
    return dof % NUMBERED_DOFS < STORED_COUNTS[nodeOf(dof)];
}

bool isCoupled(std::int64_t i, std::int64_t j)
{
    const std::size_t a = nodeOf(i);
    const std::size_t b = nodeOf(j);
    return a == b || a + 1 == b || b + 1 == a;
}

// A value of the symmetric matrix of the checks: a term of two stored DOFs of coupled nodes, 0 elsewhere.
double termOf(std::int64_t i, std::int64_t j)
{
    if (!isStored(i) || !isStored(j) || !isCoupled(i, j))
        return 0.0;
    const std::int64_t low = i < j ? i : j;
    const std::int64_t high = i < j ? j : i;
    return 1.0 + static_cast<double>(low) + 0.01 * static_cast<double>(high) + (i == j ? 50.0 : 0.0);
}

NodeGraph graphOf(oos::base::MemoryBudget& budget)
{
    const std::vector<NodeGroupList> lists{{GROUP_OFFSETS, GROUP_NODES}};
    return NodeGraph(static_cast<std::int32_t>(NODE_COUNT), lists, budget, nullptr);
}

// Adds the matrix of the checks, both triangles, as the callers of SymmetricBlockAccess::add do.
void fill(const SymmetricBlockAccess& access)
{
    for (std::int64_t j = 0; j < DOF_COUNT; ++j)
        for (std::int64_t i = 0; i < DOF_COUNT; ++i)
            if (isCoupled(i, j))
                access.add(i, j, termOf(i, j));
}

} // namespace

CHECK_CASE("block access: a numbering wider than the storage reads the stored terms, and 0 on the other DOFs")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const NodeGraph graph = graphOf(budget);
    const SparsePattern pattern(graph, STORED_COUNTS, budget);
    BlockSparseMatrix matrix(pattern, budget, "check: narrow blocks");
    runner.expect(pattern.dofCount() == 12, "the pattern stores 3 + 6 + 3 DOFs");
    const SymmetricBlockAccess access(pattern, FIRST_DOF, matrix.values());
    fill(access);
    bool isSame = true;
    for (std::int64_t j = 0; j < DOF_COUNT; ++j)
        for (std::int64_t i = 0; i < DOF_COUNT; ++i)
            isSame = isSame && access.read(i, j) == termOf(i, j);
    runner.expect(isSame, "every term reads the value added, 0 on a DOF that is not stored or between nodes that are "
                          "not coupled");
    // With the cursor of a caller that knows its nodes: the same terms.
    SymmetricBlockAccess::BlockCursor cursor;
    bool isSameWithCursor = true;
    for (std::int64_t j = 0; j < DOF_COUNT; ++j)
        for (std::int64_t i = 0; i < DOF_COUNT; ++i)
            isSameWithCursor = isSameWithCursor && access.read(i, access.nodeOf(i), j, access.nodeOf(j), cursor) ==
                                                       termOf(i, j);
    runner.expect(isSameWithCursor, "the same terms with a cursor");
}

CHECK_CASE("block access: a DOF that is not stored takes 0 and refuses another value")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const NodeGraph graph = graphOf(budget);
    const SparsePattern pattern(graph, STORED_COUNTS, budget);
    BlockSparseMatrix matrix(pattern, budget, "check: narrow blocks");
    const SymmetricBlockAccess access(pattern, FIRST_DOF, matrix.values());
    // DOF 4 is a rotation of node 0, which stores its translations; DOF 7 is stored at node 1.
    constexpr std::int64_t ROTATION = 4;
    constexpr std::int64_t STORED = 7;
    access.add(ROTATION, STORED, 0.0);
    access.add(STORED, ROTATION, 0.0);
    access.setSymmetric(ROTATION, ROTATION, 0.0);
    runner.expect(access.read(ROTATION, STORED) == 0.0 && access.read(STORED, ROTATION) == 0.0, "it reads 0");
    for (const bool isUpper : {false, true})
    {
        bool isRefused = false;
        try
        {
            access.add(isUpper ? STORED : ROTATION, isUpper ? ROTATION : STORED, 1.0);
        }
        catch (const std::logic_error&)
        {
            isRefused = true;
        }
        runner.expect(isRefused, std::string("a value is refused in the ") + (isUpper ? "upper" : "lower") +
                                     " triangle");
    }
    bool isAllZero = true;
    for (const double value : matrix.values())
        isAllZero = isAllZero && value == 0.0;
    runner.expect(isAllZero, "nothing was written");
}

CHECK_CASE("block access: a relation eliminated on the narrow storage gives the terms of the matrix stored whole")
{
    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const NodeGraph graph = graphOf(budget);
    const SparsePattern narrowPattern(graph, STORED_COUNTS, budget);
    const SparsePattern wholePattern(graph, EVERY_COUNT, budget);
    BlockSparseMatrix narrow(narrowPattern, budget, "check: narrow blocks");
    BlockSparseMatrix whole(wholePattern, budget, "check: whole blocks");
    const SymmetricBlockAccess narrowAccess(narrowPattern, FIRST_DOF, narrow.values());
    const SymmetricBlockAccess wholeAccess(wholePattern, FIRST_DOF, whole.values());
    fill(narrowAccess);
    fill(wholeAccess);
    // DOF 1 (a translation of node 0) depends on a translation and on a rotation of node 1.
    LocalRelations relations(1, 2, budget, "check: relations");
    relations.appendRow(1);
    relations.appendTerm(LocalTerm{6, 0.5});
    relations.appendTerm(LocalTerm{10, 2.0});
    relations.eliminate(narrowPattern, FIRST_DOF, graph, narrow.values(), budget);
    relations.eliminate(wholePattern, FIRST_DOF, graph, whole.values(), budget);
    bool isSame = true;
    bool isChanged = false;
    for (std::int64_t j = 0; j < DOF_COUNT; ++j)
        for (std::int64_t i = 0; i < DOF_COUNT; ++i)
        {
            isSame = isSame && narrowAccess.read(i, j) == wholeAccess.read(i, j);
            isChanged = isChanged || narrowAccess.read(i, j) != termOf(i, j);
        }
    runner.expect(isChanged, "the elimination changes the matrix of the check");
    runner.expect(isSame, "every term is that of the matrix stored whole");
}

CHECK_CASE("local relations: dependent DOFs coupled to one another are eliminated as by the dense product")
{
    // Five nodes of six DOFs coupled to one another. Three dependent DOFs on node 1, one on node 2 and one on node 4;
    // the terms of two rows are given out of order, and two rows share a DOF.
    constexpr std::size_t COUPLED_NODES = 5;
    constexpr std::size_t DOFS = 30;
    constexpr std::array<std::int64_t, COUPLED_NODES + 1> OFFSETS{0, 6, 12, 18, 24, 30};
    constexpr std::array<std::uint8_t, COUPLED_NODES> COUNTS{6, 6, 6, 6, 6};
    constexpr std::array<std::int64_t, 2> ONE_GROUP{0, 5};
    constexpr std::array<std::int32_t, COUPLED_NODES> ALL_NODES{0, 1, 2, 3, 4};
    struct Row
    {
        std::int64_t dependent;
        std::vector<LocalTerm> terms;
    };
    const std::vector<Row> rows{{6, {{14, 0.5}, {18, 0.25}}},
                                {7, {{19, 1.0}, {9, -0.75}}},
                                {8, {{0, 0.2}, {18, -0.4}, {29, 3.0}}},
                                {13, {{24, 0.6}, {2, 1.5}}},
                                {28, {{27, -2.0}}}};
    using Dense = std::vector<double>; // DOFS × DOFS, by row
    const auto at = [](std::size_t i, std::size_t j) { return i * DOFS + j; };
    Dense k(DOFS * DOFS);
    for (std::size_t i = 0; i < DOFS; ++i)
        for (std::size_t j = 0; j <= i; ++j)
            k[at(i, j)] = k[at(j, i)] = std::sin(1.0 + 7.0 * static_cast<double>(i) + 3.0 * static_cast<double>(j));
    // u = T·u_n: the identity on the independent DOFs, Gm on the rows of the others.
    Dense t(DOFS * DOFS, 0.0);
    std::vector<bool> isDependent(DOFS, false);
    std::size_t termCount = 0;
    for (std::size_t i = 0; i < DOFS; ++i)
        t[at(i, i)] = 1.0;
    for (const Row& row : rows)
    {
        const auto d = static_cast<std::size_t>(row.dependent);
        isDependent[d] = true;
        t[at(d, d)] = 0.0;
        for (const LocalTerm& term : row.terms)
            t[at(d, static_cast<std::size_t>(term.dof))] = term.coefficient;
        termCount += row.terms.size();
    }
    Dense kt(DOFS * DOFS, 0.0);
    Dense expected(DOFS * DOFS, 0.0);
    for (std::size_t i = 0; i < DOFS; ++i)
        for (std::size_t l = 0; l < DOFS; ++l)
            for (std::size_t j = 0; j < DOFS; ++j)
                kt[at(i, j)] += k[at(i, l)] * t[at(l, j)];
    for (std::size_t l = 0; l < DOFS; ++l)
        for (std::size_t i = 0; i < DOFS; ++i)
            for (std::size_t j = 0; j < DOFS; ++j)
                expected[at(i, j)] += t[at(l, i)] * kt[at(l, j)];

    oos::base::MemoryBudget budget(BUDGET_BYTES);
    const std::vector<NodeGroupList> lists{{ONE_GROUP, ALL_NODES}};
    const NodeGraph graph(static_cast<std::int32_t>(COUPLED_NODES), lists, budget, nullptr);
    const SparsePattern pattern(graph, COUNTS, budget);
    LocalRelations relations(rows.size(), termCount, budget, "check: relations");
    for (const Row& row : rows)
    {
        relations.appendRow(row.dependent);
        for (const LocalTerm& term : row.terms)
            relations.appendTerm(term);
    }
    for (const EliminatedBlocks blocks : {EliminatedBlocks::All, EliminatedBlocks::Diagonal})
    {
        BlockSparseMatrix matrix(pattern, budget, "check: coupled dependents");
        const SymmetricBlockAccess access(pattern, OFFSETS, matrix.values());
        for (std::size_t i = 0; i < DOFS; ++i)
            for (std::size_t j = 0; j < DOFS; ++j)
                access.add(static_cast<std::int64_t>(i), static_cast<std::int64_t>(j), k[at(i, j)]);
        relations.eliminate(pattern, OFFSETS, graph, matrix.values(), budget, blocks);
        double error = 0.0;
        for (std::size_t i = 0; i < DOFS; ++i)
            for (std::size_t j = 0; j < DOFS; ++j)
            {
                if (isDependent[i] || isDependent[j] || (blocks == EliminatedBlocks::Diagonal && i / 6 != j / 6))
                    continue;
                const double value = access.read(static_cast<std::int64_t>(i), static_cast<std::int64_t>(j));
                error = std::max(error, std::abs(value - expected[at(i, j)]));
            }
        // The terms of the check are of order 1 to 10.
        runner.expect(error < 1e-13, std::string("the terms of the independent DOFs are those of Tᵀ·K·T, ") +
                                         (blocks == EliminatedBlocks::All ? "all blocks" : "diagonal blocks") +
                                         ": error " + std::to_string(error));
    }
}
