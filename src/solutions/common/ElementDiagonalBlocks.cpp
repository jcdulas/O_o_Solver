#include "oos/solutions/common/ElementDiagonalBlocks.hpp"

#include "oos/assembly/assemble/ElementSet.hpp"
#include "oos/assembly/dofs/DofMap.hpp"
#include "oos/base/memory/BudgetedBuffer.hpp"
#include "oos/base/threading/ParallelFor.hpp"
#include "oos/elements/core/ElementMatrixBlock.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace oos::solutions
{
namespace
{

// The values of the two 3 × 3 blocks of a grid point (translations, then rotations).
constexpr std::size_t GRID_BLOCK_VALUES = 18;
// PERFORMANCE: the elements' matrices made in pieces of this many rows on the pool, their contributions summed in
// element order after each wave: the same sums whatever the threads, the matrices off the calling thread.
constexpr std::int64_t PIECE_ROWS = 1024;
// The pieces of one wave: four a thread.
constexpr std::size_t PIECES_PER_THREAD = 4;

// One element's contribution to the blocks: a 3 × 3 block of a grid point, or the diagonal of a scalar point.
struct Contribution
{
    std::size_t offset = 0; // the block's first value, or the scalar point
    std::array<double, 9> values{};
    bool isScalar = false;
};

struct Piece
{
    std::size_t batch = 0;
    elements::ElementRange range;
    std::vector<Contribution> contributions; // bounded by the piece
};

// What a thread holds to carry the elements of its pieces onto the n set.
struct Scratch
{
    elements::ElementMatrixBlock block;
    std::vector<base::DofIndex> nDofs;                              // the n-set DOFs reached, sorted
    std::vector<double> reduced;                                    // the element's Knn terms on them
    std::vector<std::vector<std::pair<std::size_t, double>>> terms; // per element DOF: (n DOF, coefficient)
};

// K_red = Tᵀ·K_e·T of one element on the n-set DOFs it reaches (scratch.nDofs, scratch.reduced: m × m, row-major).
void reduceToNset(const assembly::DofMap& dofMap, const assembly::RigidElimination& gm,
                  std::span<const elements::ElementDof> dofs, std::span<const double> matrix, Scratch& scratch)
{
    const std::size_t n = dofs.size();
    scratch.nDofs.clear();
    scratch.terms.assign(n, {});
    for (std::size_t i = 0; i < n; ++i)
    {
        const base::DofIndex dof = dofMap.dofOf(dofs[i]);
        if (const std::optional<std::size_t> row = gm.findRow(dof))
            for (const assembly::ConstraintTerm& term : gm.row(*row))
            {
                scratch.terms[i].push_back({static_cast<std::size_t>(term.dof), term.coefficient});
                scratch.nDofs.push_back(term.dof);
            }
        else
        {
            scratch.terms[i].push_back({static_cast<std::size_t>(dof), 1.0});
            scratch.nDofs.push_back(dof);
        }
    }
    std::sort(scratch.nDofs.begin(), scratch.nDofs.end());
    scratch.nDofs.erase(std::unique(scratch.nDofs.begin(), scratch.nDofs.end()), scratch.nDofs.end());
    const std::size_t m = scratch.nDofs.size();
    const auto local = [&](std::size_t dof)
    {
        return static_cast<std::size_t>(
            std::lower_bound(scratch.nDofs.begin(), scratch.nDofs.end(), static_cast<base::DofIndex>(dof)) -
            scratch.nDofs.begin());
    };
    scratch.reduced.assign(m * m, 0.0);
    for (std::size_t i = 0; i < n; ++i)
        for (const auto& [di, ci] : scratch.terms[i])
            for (std::size_t j = 0; j < n; ++j)
                for (const auto& [dj, cj] : scratch.terms[j])
                    scratch.reduced[local(di) * m + local(dj)] += ci * cj * matrix[i * n + j];
}

// The diagonal blocks of each node the reduced element reaches: the translations' and the rotations' 3 × 3 of a grid
// point, the diagonal of a scalar point, nothing for a node of an entity.
void addContributions(const assembly::DofMap& dofMap, const Scratch& scratch, std::vector<Contribution>& out)
{
    const std::vector<base::DofIndex>& nDofs = scratch.nDofs;
    const std::size_t m = nDofs.size();
    for (std::size_t p0 = 0; p0 < m;)
    {
        const linalg::NodeDof first = dofMap.nodeDofOf(nDofs[p0]);
        std::size_t p1 = p0;
        while (p1 < m && dofMap.nodeDofOf(nDofs[p1]).node == first.node)
            ++p1;
        if (dofMap.isEntityNode(first.node))
        {
            p0 = p1;
            continue;
        }
        if (first.node >= dofMap.gridCount())
        {
            Contribution scalar;
            scalar.isScalar = true;
            scalar.offset = static_cast<std::size_t>(first.node - dofMap.gridCount());
            scalar.values[0] = scratch.reduced[p0 * m + p0];
            out.push_back(scalar);
            p0 = p1;
            continue;
        }
        for (std::size_t half = 0; half < 2; ++half)
        {
            Contribution block3;
            block3.offset = GRID_BLOCK_VALUES * static_cast<std::size_t>(first.node) + 9 * half;
            bool hasTerm = false;
            for (std::size_t a = p0; a < p1; ++a)
                for (std::size_t c = p0; c < p1; ++c)
                {
                    const auto ia = static_cast<std::size_t>(dofMap.nodeDofOf(nDofs[a]).component);
                    const auto ic = static_cast<std::size_t>(dofMap.nodeDofOf(nDofs[c]).component);
                    if (ia / 3 != half || ic / 3 != half)
                        continue;
                    block3.values[3 * (ia % 3) + ic % 3] += scratch.reduced[a * m + c];
                    hasTerm = true;
                }
            if (hasTerm)
                out.push_back(block3);
        }
        p0 = p1;
    }
}

} // namespace

assembly::NodeDiagonalBlockSet elementDiagonalBlocks(const AnalysisModel& model, const assembly::RigidElimination& gm,
                                                     const assembly::PreloadState& constantPreload,
                                                     base::MemoryBudget& budget, base::ThreadPool* pool,
                                                     const base::CancellationToken* cancellation)
{
    const assembly::DofMap& dofMap = model.dofMap();
    std::optional<assembly::PreloadOnElements> preload;
    if (!constantPreload.isEmpty())
        preload = constantPreload.onElements(dofMap);
    const auto grids = static_cast<std::size_t>(dofMap.gridCount());
    base::BudgetedBuffer<double> gridBlocks(budget, GRID_BLOCK_VALUES * grids, "node diagonal blocks from the elements");
    base::BudgetedBuffer<double> scalarDiagonals(budget, static_cast<std::size_t>(dofMap.scalarCount()),
                                                 "node diagonal blocks from the elements");
    const auto batches = model.elementSet().batches();
    std::vector<Piece> pieces; // bounded by the elements over PIECE_ROWS
    for (std::size_t b = 0; b < batches.size(); ++b)
        if (batches[b].family->facets().has(elements::Facet::Stiffness) || (preload && preload->reaches(batches[b])))
            for (std::int64_t first = 0; first < batches[b].view.rowCount(); first += PIECE_ROWS)
                pieces.push_back({b, {first, std::min(first + PIECE_ROWS, batches[b].view.rowCount())}, {}});
    const std::size_t threads = pool != nullptr ? pool->threadCount() : 1;
    const std::size_t wave = std::max<std::size_t>(PIECES_PER_THREAD * threads, 1);
    for (std::size_t begin = 0; begin < pieces.size(); begin += wave)
    {
        const std::size_t end = std::min(begin + wave, pieces.size());
        base::parallelFor(
            pool, end - begin, 1,
            [&](std::size_t first, std::size_t last)
            {
                Scratch scratch;
                for (std::size_t p = begin + first; p < begin + last; ++p)
                {
                    Piece& piece = pieces[p];
                    const assembly::AssemblyBatch& batch = batches[piece.batch];
                    scratch.block.clear();
                    if (batch.family->facets().has(elements::Facet::Stiffness))
                        batch.family->computeStiffness(batch.view, piece.range, scratch.block);
                    if (preload)
                        preload->appendDifferentialStiffness(piece.batch, batch, piece.range, scratch.block);
                    for (std::size_t e = 0; e < scratch.block.size(); ++e)
                    {
                        reduceToNset(dofMap, gm, scratch.block.dofs(e), scratch.block.matrix(e), scratch);
                        addContributions(dofMap, scratch, piece.contributions);
                    }
                }
            },
            cancellation);
        for (std::size_t p = begin; p < end; ++p)
        {
            for (const Contribution& contribution : pieces[p].contributions)
            {
                if (contribution.isScalar)
                    scalarDiagonals[contribution.offset] += contribution.values[0];
                else
                    for (std::size_t v = 0; v < 9; ++v)
                        gridBlocks[contribution.offset + v] += contribution.values[v];
            }
            pieces[p].contributions = {};
        }
    }
    return assembly::NodeDiagonalBlockSet(std::move(gridBlocks), std::move(scalarDiagonals), dofMap);
}

} // namespace oos::solutions
