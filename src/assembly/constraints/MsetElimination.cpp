#include "oos/assembly/constraints/MsetElimination.hpp"

#include "oos/base/errors/ErrorMessage.hpp"
#include "oos/base/errors/InternalError.hpp"

#include <algorithm>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace oos::assembly
{

namespace
{

// The terms of a symmetric matrix on a block pattern written as those of the full matrix: (i, j) and (j, i) are the
// same stored value when the nodes differ (the block of the larger node row holds it), and two values of the complete
// diagonal block when they are one node.
class FullMatrixAccess
{
public:
    // `changedBlocks`: the blocks a term may be added to (one flag per block), or empty for any block.
    FullMatrixAccess(const linalg::SparsePattern& pattern, std::span<const std::uint8_t> changedBlocks)
        : m_pattern(&pattern), m_changedBlocks(changedBlocks)
    {
    }

    // Adds `value` to term (a, b) of the full matrix, two DOFs given by their node and component (the terms of the
    // rows of Gm, looked up once per row): the caller adds (b, a) too, so a term of the upper triangle of two nodes is
    // skipped (its partner writes the stored value). The block of the last pair of nodes is remembered: the terms of
    // a row come by increasing DOF, so the six components of a node follow one another, and a relation of the
    // element formulation has hundreds of terms.
    void add(std::span<double> values, const linalg::NodeDof& a, const linalg::NodeDof& b, double value)
    {
        if (a.node < b.node)
            return; // the upper triangle of two nodes: its partner writes the stored value
        if (a.node != m_lastRowNode || b.node != m_lastColumnNode)
        {
            m_lastRowNode = a.node;
            m_lastColumnNode = b.node;
            m_lastBlock = m_pattern->findBlock(a.node, b.node);
        }
        if (m_lastBlock < 0)
            throw std::invalid_argument(base::concatenate(
                {"MsetElimination: a term of nodes ", std::to_string(a.node), " and ", std::to_string(b.node),
                 " of Knn is outside the pattern of the stiffness; build the node graph with MsetCouplings"}));
        requireChanged(m_lastBlock);
        values[static_cast<std::size_t>(m_pattern->blockValueOffset(m_lastBlock) + a.component +
                                        static_cast<std::int64_t>(m_pattern->nodeDofCount(a.node)) * b.component)] +=
            value;
    }

    // The values of the block of nodes (a, b), a ≥ b (column-major, nodeDofCount(a) rows), for terms to be added:
    // the run of a row's terms on one node against the run of another's, the block looked up once.
    [[nodiscard]] double* blockValues(std::span<double> values, std::int32_t a, std::int32_t b) const
    {
        const std::int64_t block = m_pattern->findBlock(a, b);
        if (block < 0)
            throw std::invalid_argument(base::concatenate(
                {"MsetElimination: a term of nodes ", std::to_string(a), " and ", std::to_string(b),
                 " of Knn is outside the pattern of the stiffness; build the node graph with MsetCouplings"}));
        requireChanged(block);
        return values.data() + m_pattern->blockValueOffset(block);
    }

private:
    // Refuses a term written in a block that was not flagged as one the elimination changes: the blocks saved from
    // the flags would not give the matrix before the elimination back.
    void requireChanged(std::int64_t block) const
    {
        if (!m_changedBlocks.empty() && m_changedBlocks[static_cast<std::size_t>(block)] == 0)
            throw base::InternalError(
                base::concatenate({"MsetElimination: the elimination of the dependent DOFs writes in block ",
                                   std::to_string(block),
                                   " of the matrix, which was not saved (a bug of O_o_Solver, report it)"}));
    }

    const linalg::SparsePattern* m_pattern;
    std::span<const std::uint8_t> m_changedBlocks;
    std::int32_t m_lastRowNode = -1;
    std::int32_t m_lastColumnNode = -1;
    std::int64_t m_lastBlock = -1;
};

// A DOF i coupled to the node D of the dependent DOFs being eliminated, with where K(i, d) lies in the values for a
// DOF d of D: at first + stride · (the component of d), first < 0 when the pattern does not couple the two nodes.
struct CoupledDof
{
    base::DofIndex dof = 0;
    linalg::NodeDof nodeDof;
    std::int64_t first = -1;
    std::int64_t stride = 0;
};

// Appends the DOFs of `node` coupled to `nodeD`, each with where its term in a column of D lies: the block of the two
// nodes looked up once for all their DOFs. A block holds the terms of two nodes, the larger the row node, column-major
// with the row node's DOF count rows (the full block of one node).
void appendCoupledDofs(const linalg::SparsePattern& pattern, const DofMap& dofMap, std::int32_t nodeD,
                       std::int32_t node, std::vector<CoupledDof>& coupled)
{
    const DofMap::NodeDofs nodeDofs = dofMap.dofsOfNode(node);
    const std::int64_t block = pattern.findBlock(std::max(node, nodeD), std::min(node, nodeD));
    const std::int64_t offset = block < 0 ? -1 : pattern.blockValueOffset(block);
    for (int c = 0; c < nodeDofs.count; ++c)
    {
        CoupledDof dof{nodeDofs.first + c, {node, c}, -1, 0};
        if (offset >= 0 && node >= nodeD)
        {
            dof.first = offset + c; // K(i, d) stored: row i, column d
            dof.stride = pattern.nodeDofCount(node);
        }
        else if (offset >= 0)
        {
            dof.first = offset + static_cast<std::int64_t>(pattern.nodeDofCount(nodeD)) * c; // its partner K(d, i)
            dof.stride = 1;
        }
        coupled.push_back(dof);
    }
}

// The nodes of the terms of the rows of Gm of the dependent DOFs of a node, each once, added to `nodes`; `isListed`
// (one flag per node) says which are there already.
void appendRowNodes(const RigidElimination& gm, const DofMap& dofMap, std::int32_t node,
                    std::vector<std::uint8_t>& isListed, std::vector<std::int32_t>& nodes)
{
    const DofMap::NodeDofs nodeDofs = dofMap.dofsOfNode(node);
    for (int c = 0; c < nodeDofs.count; ++c)
    {
        const std::optional<std::size_t> row = gm.findRow(nodeDofs.first + c);
        if (!row)
            continue;
        for (const ConstraintTerm& term : gm.row(*row))
        {
            const std::int32_t termNode = dofMap.nodeDofOf(term.dof).node;
            if (isListed[static_cast<std::size_t>(termNode)] != 0)
                continue;
            isListed[static_cast<std::size_t>(termNode)] = 1;
            nodes.push_back(termNode);
        }
    }
}

// Empties a list of nodes and clears their flags (the flags of the other nodes are zero already).
void clearListed(std::vector<std::uint8_t>& isListed, std::vector<std::int32_t>& nodes)
{
    for (const std::int32_t node : nodes)
        isListed[static_cast<std::size_t>(node)] = 0;
    nodes.clear();
}

// Flags the block of two nodes, when the pattern couples them.
void flagBlock(const linalg::SparsePattern& pattern, std::int32_t a, std::int32_t b, std::span<std::uint8_t> flags)
{
    const std::int64_t block = pattern.findBlock(std::max(a, b), std::min(a, b));
    if (block >= 0)
        flags[static_cast<std::size_t>(block)] = 1;
}

} // namespace

// The terms reduce() writes, seen node by node. For a dependent DOF d of node D, with T(D) the nodes of the rows of
// the dependent DOFs of D:
// - K(i, j) and K(j, i), i a DOF of D or of a node coupled to D, j a term of the row of d: the blocks of T(D) with D
//   and with the nodes coupled to D;
// - K(j, k), j a term of the row of d, k a term of the row of a dependent DOF e of D or of a node E coupled to D: the
//   blocks of T(D) with T(D) and with T(E).
base::BudgetedBuffer<std::uint8_t> MsetElimination::changedBlocks(const linalg::SparsePattern& pattern,
                                                                  const linalg::NodeGraph& graph,
                                                                  const RigidElimination& gm, const DofMap& dofMap,
                                                                  base::MemoryBudget& budget)
{
    base::BudgetedBuffer<std::uint8_t> flags(budget, static_cast<std::size_t>(pattern.blockCount()),
                                             "blocks changed by the elimination of the dependent DOFs");
    const std::span<std::uint8_t> isChanged = flags.span();
    std::fill(isChanged.begin(), isChanged.end(), std::uint8_t{0});
    const auto nodeCount = static_cast<std::size_t>(pattern.nodeCount());
    std::vector<std::uint8_t> isRowNode(nodeCount, 0);   // one per node
    std::vector<std::uint8_t> isOtherNode(nodeCount, 0); // one per node
    std::vector<std::int32_t> rowNodes;   // T(D): bounded by the terms of the rows of a node
    std::vector<std::int32_t> otherNodes; // D, its neighbours and their T: bounded by the rows coupled to a node
    std::int32_t lastNode = -1;
    for (const base::DofIndex d : gm.mDofs())
    {
        // The dependent DOFs come by increasing DOF: those of a node follow one another.
        const std::int32_t node = dofMap.nodeDofOf(d).node;
        if (node == lastNode)
            continue;
        lastNode = node;
        appendRowNodes(gm, dofMap, node, isRowNode, rowNodes);
        const auto addOther = [&](std::int32_t other)
        {
            if (isOtherNode[static_cast<std::size_t>(other)] != 0)
                return;
            isOtherNode[static_cast<std::size_t>(other)] = 1;
            otherNodes.push_back(other);
        };
        addOther(node);
        for (const std::int32_t neighbour : graph.neighbours(node))
            addOther(neighbour);
        // The nodes of the rows of the dependent DOFs of D and of its neighbours (those of D are T(D) itself).
        const std::size_t coupledCount = otherNodes.size();
        for (std::size_t n = 0; n < coupledCount; ++n)
            appendRowNodes(gm, dofMap, otherNodes[n], isOtherNode, otherNodes);
        for (const std::int32_t rowNode : rowNodes)
            for (const std::int32_t other : otherNodes)
                flagBlock(pattern, rowNode, other, isChanged);
        clearListed(isRowNode, rowNodes);
        clearListed(isOtherNode, otherNodes);
    }
    return flags;
}

void MsetElimination::reduce(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph,
                             const RigidElimination& gm, const DofMap& dofMap,
                             std::span<const std::uint8_t> changedBlocks)
{
    if (!changedBlocks.empty() && changedBlocks.size() != static_cast<std::size_t>(matrix.pattern().blockCount()))
        throw std::invalid_argument("MsetElimination: expected one flag per block of the matrix");
    // Read and written in place: the terms read are in the columns of the m DOFs, those written are of two n DOFs.
    const std::span<double> out = matrix.values();
    const std::span<const double> k = out;
    FullMatrixAccess access(matrix.pattern(), changedBlocks);
    // The node and component of every term of Gm, by row (bounded by Gm's terms).
    std::vector<std::size_t> termOffsets(gm.rowCount() + 1, 0);
    for (std::size_t r = 0; r < gm.rowCount(); ++r)
        termOffsets[r + 1] = termOffsets[r] + gm.row(r).size();
    std::vector<linalg::NodeDof> termNodes(termOffsets.back());
    for (std::size_t r = 0; r < gm.rowCount(); ++r)
    {
        const std::span<const ConstraintTerm> row = gm.row(r);
        for (std::size_t t = 0; t < row.size(); ++t)
            termNodes[termOffsets[r] + t] = dofMap.nodeDofOf(row[t].dof);
    }

    // Gmᵀ·K̄mm·Gm is summed in two steps for each m DOF d: y = Σ_e K(d, e)·(the row of e) over the m DOFs e coupled
    // to d, then K(j, k) += c_j·y_k for the terms c_j of the row of d. Summed pair by pair, (d, e) costs the product
    // of the lengths of their two rows, and the relations of an element formulation have hundreds of terms each with
    // tens of dependent DOFs coupled to one another (the edges and the interior of a glued element). `sums` is y
    // over the g set, `reached` the DOFs where it is written (increasing once sorted), both cleared after each d.
    std::vector<double> sums(static_cast<std::size_t>(dofMap.gSetSize()), 0.0);
    std::vector<std::uint8_t> isReached(sums.size(), 0);
    std::vector<base::DofIndex> reached;         // bounded by the terms of the rows coupled to one m DOF
    std::vector<linalg::NodeDof> reachedNodes;   // their nodes and components
    // The DOFs of the nodes coupled to the node of the m DOFs eliminated (bounded by a node's degree), increasing,
    // gathered once for the m DOFs of that node: K(i, d) read term by term, with a block looked up for each, took most
    // of the time of the elimination of the relations of a glued shell (hundreds of DOFs coupled to each m DOF).
    std::vector<CoupledDof> coupled;
    std::int32_t coupledNode = -1;
    for (std::size_t r = 0; r < gm.rowCount(); ++r)
    {
        const base::DofIndex d = gm.mDofs()[r];
        const std::span<const ConstraintTerm> rowD = gm.row(r);
        const linalg::NodeDof* nodesD = termNodes.data() + termOffsets[r];
        const linalg::NodeDof nodeDofD = dofMap.nodeDofOf(d);
        const std::int32_t nodeD = nodeDofD.node;
        if (nodeD != coupledNode)
        {
            coupledNode = nodeD;
            coupled.clear();
            appendCoupledDofs(matrix.pattern(), dofMap, nodeD, nodeD, coupled);
            for (const std::int32_t neighbour : graph.neighbours(nodeD))
                appendCoupledDofs(matrix.pattern(), dofMap, nodeD, neighbour, coupled);
            std::sort(coupled.begin(), coupled.end(),
                      [](const CoupledDof& a, const CoupledDof& b) { return a.dof < b.dof; });
        }
        for (const CoupledDof& coupledDof : coupled)
        {
            const base::DofIndex i = coupledDof.dof;
            const double kid =
                coupledDof.first < 0
                    ? 0.0
                    : k[static_cast<std::size_t>(coupledDof.first + coupledDof.stride * nodeDofD.component)];
            if (kid == 0.0)
                continue;
            if (const std::optional<std::size_t> rowE = gm.findRow(i))
            {
                // Gmᵀ·K̄mm·Gm: d and e = i both dependent; the first step, y += K(d, e)·(the row of e).
                for (const ConstraintTerm& term : gm.row(*rowE))
                {
                    const auto at = static_cast<std::size_t>(term.dof);
                    if (isReached[at] == 0)
                    {
                        isReached[at] = 1;
                        reached.push_back(term.dof);
                    }
                    sums[at] += kid * term.coefficient;
                }
                continue;
            }
            // K̄nm·Gm and its transpose: i independent. The terms (i, j) first, then (j, i): the cached add looks a
            // block up once for each node of the row (each term goes to its own value, so the order of the two passes
            // leaves the sums as they were).
            const linalg::NodeDof& nodeI = coupledDof.nodeDof;
            for (std::size_t t = 0; t < rowD.size(); ++t)
                access.add(out, nodeI, nodesD[t], kid * rowD[t].coefficient);
            for (std::size_t t = 0; t < rowD.size(); ++t)
                access.add(out, nodesD[t], nodeI, kid * rowD[t].coefficient);
        }
        if (reached.empty())
            continue;
        // the second step, K(j, k) += c_j·y_k, node by node: the terms of the row and the reached DOFs come by
        // increasing DOF, so by node, and each pair of nodes (a ≥ b: the lower triangle the blocks store) is one
        // block, looked up once for the outer product of the two runs (a relation of the element formulation reaches
        // hundreds of DOFs: looked up term by term, the blocks took most of the time of the elimination)
        std::sort(reached.begin(), reached.end());
        reachedNodes.clear();
        for (const base::DofIndex dof : reached)
            reachedNodes.push_back(dofMap.nodeDofOf(dof));
        for (std::size_t j0 = 0; j0 < rowD.size();)
        {
            std::size_t j1 = j0;
            while (j1 < rowD.size() && nodesD[j1].node == nodesD[j0].node)
                ++j1;
            const std::int32_t rowNode = nodesD[j0].node;
            const auto rowCount = static_cast<std::size_t>(matrix.pattern().nodeDofCount(rowNode));
            for (std::size_t m0 = 0; m0 < reached.size();)
            {
                std::size_t m1 = m0;
                while (m1 < reached.size() && reachedNodes[m1].node == reachedNodes[m0].node)
                    ++m1;
                const std::int32_t columnNode = reachedNodes[m0].node;
                if (rowNode >= columnNode)
                {
                    double* const block = access.blockValues(out, rowNode, columnNode);
                    for (std::size_t j = j0; j < j1; ++j)
                        for (std::size_t m = m0; m < m1; ++m)
                            block[static_cast<std::size_t>(nodesD[j].component) +
                                  rowCount * static_cast<std::size_t>(reachedNodes[m].component)] +=
                                rowD[j].coefficient * sums[static_cast<std::size_t>(reached[m])];
                }
                m0 = m1;
            }
            j0 = j1;
        }
        for (const base::DofIndex dof : reached)
        {
            sums[static_cast<std::size_t>(dof)] = 0.0;
            isReached[static_cast<std::size_t>(dof)] = 0;
        }
        reached.clear();
    }
}

linalg::SavedBlocks MsetElimination::reduceSaving(linalg::BlockSparseMatrix& matrix, const linalg::NodeGraph& graph,
                                                  const RigidElimination& gm, const DofMap& dofMap,
                                                  base::MemoryBudget& budget, const std::string& label)
{
    if (gm.rowCount() == 0)
        return {};
    // The flags live through the elimination, which checks every term it writes against them.
    const base::BudgetedBuffer<std::uint8_t> isChanged = changedBlocks(matrix.pattern(), graph, gm, dofMap, budget);
    linalg::SavedBlocks saved(matrix, isChanged.span(), budget, label);
    reduce(matrix, graph, gm, dofMap, isChanged.span());
    return saved;
}

} // namespace oos::assembly
