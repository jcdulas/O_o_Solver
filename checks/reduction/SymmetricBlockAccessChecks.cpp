// The checks of the terms of a block matrix read and written by node-major DOF (reduction::SymmetricBlockAccess) when
// the numbering gives a node more DOFs than the pattern stores for it: the interface problem numbers six DOFs a grid
// point and stores the three translations of a grid point of solids. The terms stored are those of the matrix stored
// whole, the others read 0 and take no value, and the elimination of a relation (reduction::LocalRelations) gives the
// terms it gives on the matrix stored whole.

#include "CheckRunner.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/ordering/NodeGroupList.hpp"
#include "oos/linalg/sparse/BlockSparseMatrix.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"
#include "oos/reduction/condense/LocalRelations.hpp"
#include "oos/reduction/condense/SymmetricBlockAccess.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

using oos::linalg::BlockSparseMatrix;
using oos::linalg::NodeGraph;
using oos::linalg::NodeGroupList;
using oos::linalg::SparsePattern;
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
