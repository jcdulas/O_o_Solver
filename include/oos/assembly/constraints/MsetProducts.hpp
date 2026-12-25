#pragma once

#include "oos/assembly/constraints/MpcEquations.hpp"
#include "oos/base/ids/EntityId.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/memory/MemoryBudget.hpp"
#include "oos/base/threading/ThreadPool.hpp"
#include "oos/linalg/ordering/NodeGraph.hpp"
#include "oos/linalg/sparse/SparsePattern.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>

namespace oos::assembly
{

// The rows of Gm (u_m = Gm·u_n) as MsetProducts reads them: the dependent DOFs, increasing, and the terms of the row of
// each, by increasing DOF, on independent DOFs only.
struct RelationRows
{
    std::span<const base::DofIndex> dependents;
    std::function<std::span<const ConstraintTerm>(std::size_t)> termsOf;
};

// The products K̄nm·Gm + Gmᵀ·K̄mn + Gmᵀ·K̄mm·Gm that MsetElimination adds to a matrix, made one node with dependent
// DOFs at a time. For the dependent DOFs d of a node D, with C the rows of Gm of d and
//     Z = K(d, n) on the independent DOFs n of the nodes coupled to D,
//     V = Z + Σ_e K(d, e)·Gm(e, :) over the dependent DOFs e of these nodes,
// the terms added are the sum over the nodes D of Vᵀ·C + Cᵀ·Z: Zᵀ·C and Cᵀ·Z are the products of K̄nm and K̄mn, the
// rest of Vᵀ·C is that of K̄mm. Only the blocks stored are written (row node >= column node).
//
// The nodes D come in batches of a fixed size. C, Z and V are made first, each node on its own; then the columns of the
// matrix are shared out, and the columns of a piece get the products of the nodes of the batch in the order of these.
// The terms read are in the rows of dependent DOFs, which no product changes: the batches before do not matter.
//
// PERFORMANCE: the products were once added one dependent DOF at a time, on one thread. For two shells glued by the
// point tie at the degree 4 of the mixed hybrid formulation (166 572 DOFs, 34 959 relations of 200 terms), that took
// 12.5 s of the 20.6 s of their static analysis; 0.8 s with the rows of a node made together, on 12 threads.
//
// Determinism: every term of the matrix gets the products of the nodes D in their order, whatever the pieces and the
// threads, so the bits do not depend on them.
//
// Thread-safety: immutable once built. Ownership: borrows the pattern, the graph and the pool, which must outlive it;
// owns the rows of Gm, by node (budgeted).
class MsetProducts
{
public:
    // `graph` is the graph of the pattern, whose DOFs are those of `relations`. `pool` may be null.
    // Throws MemoryBudgetError.
    MsetProducts(const linalg::SparsePattern& pattern, const linalg::NodeGraph& graph, const RelationRows& relations,
                 base::MemoryBudget& budget, base::ThreadPool* pool);
    ~MsetProducts();
    MsetProducts(const MsetProducts&) = delete;
    MsetProducts& operator=(const MsetProducts&) = delete;

    // One flag per block of the pattern: not zero for a block addTo() may change, whatever the values of the matrix.
    // Throws MemoryBudgetError.
    [[nodiscard]] base::BudgetedBuffer<std::uint8_t> changedBlocks(base::MemoryBudget& budget) const;

    // Adds the products to `values`, those of a BlockSparseMatrix on the pattern. A product other than zero outside the
    // pattern is refused (std::invalid_argument), as is one in a block that `changedBlocks` does not flag
    // (base::InternalError; empty: no check).
    void addTo(std::span<double> values, std::span<const std::uint8_t> changedBlocks) const;

private:
    class NodeRelations;

    // Calls prepare(place, products) for each node of a batch, on the pool, then writeColumns(first, batch, rows of
    // Gm, range) for each piece of the columns of the matrix, batch after batch.
    template <typename Prepare, typename WriteColumns>
    void forEachBatch(Prepare prepare, WriteColumns writeColumns) const;

    const linalg::SparsePattern* m_pattern;
    const linalg::NodeGraph* m_graph;
    base::ThreadPool* m_pool;
    std::unique_ptr<const NodeRelations> m_relations;
};

} // namespace oos::assembly
